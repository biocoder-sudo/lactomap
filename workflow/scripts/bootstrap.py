"""bootstrap.py — launch-agnostic entry point for Python analysis scripts.

The Python twin of scripts/utils/snakemake_bootstrap.R. Exposes the same uniform
API whether the script runs under Snakemake or in interactive debug mode, so
analysis code never contains a path or a parameter literal:

    boot = init(globals().get("snakemake"))   # None in debug mode
    boot.IN("vst_matrix")                      # input path (light-validated)
    boot.OUT("risk_scores")                    # output path (parent dir ensured)
    boot.art("geo_expr", geo_acc="GSE44001")   # any artifact + placeholder
    boot.PAR("survival", "lasso", "nfolds", default=10)
    boot.CFG, boot.THREADS, boot.SEED, boot.set_seed()

Outputs written through OUT() are automatically stamped with a provenance
sidecar (X.metadata.json) when the script finishes.

Header a Python analysis script uses (no paths/params, never drifts):

    import os, sys
    _d = os.getcwd()
    while not os.path.exists(os.path.join(_d, "config", "paths.yaml")):
        _d = os.path.dirname(_d)
    sys.path.insert(0, os.path.join(_d, "workflow", "scripts"))
    from bootstrap import init
    boot = init(globals().get("snakemake"))
"""
from __future__ import annotations

import atexit
import sys
from pathlib import Path
from typing import Any, Dict

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import registry as _registry      # noqa: E402
import provenance as _prov        # noqa: E402


def _find_root() -> Path:
    d = Path.cwd()
    for cand in [d, *d.parents]:
        if (cand / "config" / "paths.yaml").exists():
            return cand
    raise RuntimeError("project root (config/paths.yaml) not found above " + str(Path.cwd()))


def _named(coll: Any, key: str):
    try:
        return coll[key]
    except (KeyError, TypeError, IndexError):
        return getattr(coll, key, None)


class Boot:
    def __init__(self, sm: Any = None):
        self.sm = sm
        self.root = _find_root()
        self._reg, self._ctx, self._project = _registry.load_config(self.root / "config")

        if sm is not None and getattr(sm, "config", None):
            self.CFG = dict(sm.config)
        else:
            self.CFG = yaml.safe_load((self.root / "config" / "params.yaml").read_text())

        self.THREADS = int(getattr(sm, "threads", 1) or 1) if sm is not None else 1
        self.SEED = int(self.PAR("project", "seed", default=42))
        self.rule = getattr(sm, "rule", None) if sm is not None else None

        self._outputs: Dict[str, str] = {}     # id -> path, for provenance
        atexit.register(self._finalize)

        self._logf = None
        if sm is not None and getattr(sm, "log", None):
            logs = list(sm.log)
            if logs:
                Path(logs[0]).parent.mkdir(parents=True, exist_ok=True)
                self._logf = open(logs[0], "w")
                sys.stdout = self._logf
                sys.stderr = self._logf

    # --- parameters ---------------------------------------------------------
    def PAR(self, *keys: str, default: Any = None) -> Any:
        node: Any = self.CFG
        for k in keys:
            if not isinstance(node, dict) or k not in node:
                return default
            node = node[k]
        return node

    # --- artifacts ----------------------------------------------------------
    def art(self, key: str, **overrides: Any) -> str:
        p = _registry.resolve(self._reg, self._ctx, key, **overrides)
        return p if self.sm is not None else str(self.root / p)

    def meta(self, key: str) -> Dict[str, Any]:
        return _registry.meta(self._reg, key)

    def IN(self, key: str, *, check: bool = True, schema: bool = True, **over: Any) -> str:
        if self.sm is not None and not over:
            v = _named(self.sm.input, key)
            if v is None:
                raise KeyError(f"rule '{self.rule}' declares no input named '{key}'")
            p = v
        else:
            p = self.art(key, **over)
        if check:
            probs = _registry.validate_path(self.meta(key), p, must_exist=True)
            if probs:
                raise FileNotFoundError(f"artifact '{key}': " + "; ".join(probs))
        if schema:
            self._check_schema(key, p)   # deep: declared columns must be present (parity with R IN())
        return p

    def OUT(self, key: str, **over: Any) -> str:
        if self.sm is not None and not over:
            v = _named(self.sm.output, key)
            if v is None:
                raise KeyError(f"rule '{self.rule}' declares no output named '{key}'")
            p = v
        else:
            p = self.art(key, **over)
        Path(p).parent.mkdir(parents=True, exist_ok=True)
        self._outputs[key] = p       # register for provenance stamping
        return p

    def _check_schema(self, key: str, path: str) -> None:
        spec = self.meta(key)
        schema = spec.get("schema")
        if not schema or spec.get("format") not in ("tsv", "csv"):
            return
        try:
            import pandas as pd
        except ImportError:
            return
        sep = "\t" if spec["format"] == "tsv" else ","
        df = pd.read_csv(path, sep=sep, nrows=schema.get("min_rows", 5) or 5)
        missing = [c for c in schema.get("columns", []) if c not in df.columns]
        if missing:
            raise ValueError(f"artifact '{key}': missing expected columns {missing}")

    # --- reproducibility ----------------------------------------------------
    def set_seed(self, seed: int | None = None) -> int:
        seed = self.SEED if seed is None else seed
        import random
        random.seed(seed)
        try:
            import numpy as np
            np.random.seed(seed)
        except ImportError:
            pass
        print(f"[bootstrap] seed = {seed}")
        return seed

    # --- provenance (auto at exit) ------------------------------------------
    def _finalize(self) -> None:
        for key, path in self._outputs.items():
            try:
                _prov.stamp(path, artifact_id=key, spec=self.meta(key),
                            project=self._project, context=self._ctx,
                            rule=self.rule, seed=self.SEED,
                            root=str(self.root), config_dir=str(self.root / "config"))
            except Exception as e:  # noqa: BLE001 — provenance must never fail a run
                sys.stderr.write(f"[provenance] warning for {key}: {e}\n")


def init(sm: Any = None) -> Boot:
    return Boot(sm)
