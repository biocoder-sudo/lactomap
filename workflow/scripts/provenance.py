"""provenance.py — automatic per-artifact provenance sidecars.

For every generated artifact ``X.tsv`` the pipeline writes ``X.metadata.json``
describing how it was produced: generating rule, pipeline/config versions, Git
commit, timestamp, seed, software versions, config hash and the artifact's own
checksum. Engine-independent (no Snakemake import); the R twin is
``scripts/utils/provenance.R``. Wired into the bootstraps so it runs
automatically when a script finishes writing its outputs.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Optional


def sidecar_path(path: str) -> str:
    """`.../risk_scores.tsv` -> `.../risk_scores.metadata.json`."""
    return re.sub(r"\.[^.]+$", "", str(path)) + ".metadata.json"


def sha256(path: str) -> Optional[str]:
    p = Path(path)
    if not p.is_file():
        return None
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_commit(root: str = ".") -> Optional[str]:
    try:
        out = subprocess.run(
            ["git", "-C", str(root), "rev-parse", "HEAD"],
            capture_output=True, text=True, timeout=5,
        )
        return out.stdout.strip() if out.returncode == 0 else None
    except Exception:  # noqa: BLE001 — not a git repo / git absent
        return None


def config_hash(config_dir: str = "config") -> Optional[str]:
    cfg = Path(config_dir)
    h = hashlib.sha256()
    found = False
    for name in ("project.yaml", "paths.yaml", "params.yaml"):
        f = cfg / name
        if f.is_file():
            h.update(f.read_bytes())
            found = True
    return h.hexdigest() if found else None


def software_versions() -> Dict[str, str]:
    versions = {"python": sys.version.split()[0]}
    for mod in ("pandas", "numpy", "yaml", "sklearn", "lifelines"):
        try:
            m = __import__(mod)
            versions[mod] = getattr(m, "__version__", "unknown")
        except Exception:  # noqa: BLE001
            pass
    return versions


def build_record(*, artifact_id: str, path: str, spec: Dict[str, Any],
                 project: Dict[str, Any], context: Dict[str, Any],
                 rule: Optional[str] = None, seed: Optional[int] = None,
                 root: str = ".", config_dir: str = "config",
                 extra: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    proj = project.get("project", {}) or {}
    record = {
        "artifact_id": artifact_id,
        "path": str(path),
        "format": spec.get("format"),
        "producer_rule": rule or spec.get("producer"),
        "description": spec.get("description"),
        "upstream": spec.get("upstream", []),
        "pipeline_version": proj.get("version"),
        "project": context.get("project"),
        "dataset": context.get("dataset"),
        "cohort": context.get("cohort"),
        "genome": context.get("genome"),
        "artifact_version": context.get("version"),
        "seed": seed,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "git_commit": git_commit(root),
        "config_sha256": config_hash(config_dir),
        "checksum_sha256": sha256(path),
        "software": software_versions(),
    }
    if extra:
        record.update(extra)
    return record


def write_sidecar(path: str, record: Dict[str, Any]) -> str:
    out = sidecar_path(path)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    with open(out, "w") as fh:
        json.dump(record, fh, indent=2, default=str)
    return out


def stamp(path: str, *, artifact_id: str, spec: Dict[str, Any],
          project: Dict[str, Any], context: Dict[str, Any], **kw: Any) -> Optional[str]:
    """Build and write the sidecar for `path`; returns its path (None if artifact absent)."""
    if not Path(path).exists():
        return None
    rec = build_record(artifact_id=artifact_id, path=path, spec=spec,
                       project=project, context=context, **kw)
    return write_sidecar(path, rec)
