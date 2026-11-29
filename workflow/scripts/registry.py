"""registry.py — workflow-engine-independent resolver for the artifact registry.

Single source of truth for every pipeline filename is ``config/paths.yaml``.
This module resolves logical artifact ids into concrete paths and exposes their
metadata; it never defines paths itself and never imports Snakemake, so it is
equally usable from Snakemake, plain scripts, notebooks, unit tests, or an API.

Imported by:
  * ``workflow/rules/common.smk``  -> exposes ``A(key, **overrides)`` to rules
  * Python analysis scripts        -> ``from registry import artifact``
  * ``workflow/scripts/bootstrap.py`` (via the same import)

The resolution core (:func:`resolve`) is a pure function of its arguments so it
can be unit-tested without any YAML on disk. YAML I/O lives only in
:func:`load_config` / :func:`artifact`. The R twin ``scripts/utils/artifacts.R``
mirrors this logic exactly.
"""
from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Dict, List, Tuple

import yaml

_PLACEHOLDER = re.compile(r"\{([A-Za-z_][A-Za-z0-9_]*)\}")

# Placeholder keys pulled from project.yaml's `active`/`project` blocks.
_ACTIVE_KEYS = ("dataset", "cohort", "species", "genome", "version")

# format -> acceptable filename extensions (light validation).
_EXT_BY_FORMAT: Dict[str, List[str]] = {
    "rds": [".rds"], "tsv": [".tsv"], "csv": [".csv"], "xlsx": [".xlsx"],
    "pdf": [".pdf"], "png": [".png"], "json": [".json"], "gmt": [".gmt"],
    "maf": [".maf", ".maf.gz"], "html": [".html"], "md": [".md"],
}


# --------------------------------------------------------------------------- #
# Registry shaping: flatten grouped artifacts into a single id -> spec map
# --------------------------------------------------------------------------- #
def flatten(registry: Dict[str, Any]) -> Dict[str, Any]:
    """Return {id: spec(+group)} from the grouped registry; error on duplicates.

    Back-compatible with a flat ``artifacts:`` map if ``groups:`` is absent.
    """
    groups = registry.get("groups")
    if groups is None:
        return dict(registry.get("artifacts", {}))
    flat: Dict[str, Any] = {}
    for gname, arts in groups.items():
        for aid, spec in (arts or {}).items():
            if aid in flat:
                raise ValueError(
                    f"duplicate artifact id '{aid}' in groups "
                    f"'{flat[aid].get('group')}' and '{gname}' — ids must be unique."
                )
            s = dict(spec)
            s["group"] = gname
            flat[aid] = s
    return flat


# --------------------------------------------------------------------------- #
# Pure resolution core (no I/O — unit-testable in isolation)
# --------------------------------------------------------------------------- #
def _substitute(template: str, context: Dict[str, Any], key: str) -> str:
    def _repl(match: "re.Match[str]") -> str:
        name = match.group(1)
        val = context.get(name)
        if val is None or val == "":
            raise KeyError(
                f"artifact '{key}': no value for placeholder '{{{name}}}' in "
                f"template '{template}'. Set it in config/project.yaml or pass it "
                f"as an override, e.g. artifact('{key}', {name}=...)."
            )
        return str(val)

    return _PLACEHOLDER.sub(_repl, template)


def resolve(registry: Dict[str, Any], context: Dict[str, Any], key: str,
            **overrides: Any) -> str:
    """Resolve artifact *key* to a path string. Pure; no disk access."""
    artifacts = registry["artifacts"]
    if key not in artifacts:
        raise KeyError(
            f"unknown artifact '{key}'. It must be declared in config/paths.yaml. "
            f"Known ids include: {sorted(artifacts)[:8]}..."
        )
    spec = artifacts[key]
    roots = registry.get("roots", {})
    root_key = spec["root"]
    if root_key not in roots:
        raise KeyError(f"artifact '{key}': unknown root '{root_key}'")

    ctx = dict(context)
    # a per-artifact `version` pin overrides the ambient version
    if "version" in spec and spec["version"] is not None:
        ctx["version"] = spec["version"]
    ctx.update({k: v for k, v in overrides.items() if v is not None})

    root = _substitute(roots[root_key], ctx, key)
    name = _substitute(spec["name"], ctx, key)
    return str(Path(root) / name)


def meta(registry: Dict[str, Any], key: str) -> Dict[str, Any]:
    """Return the full metadata spec for *key* (root, name, format, producer, ...)."""
    artifacts = registry["artifacts"]
    if key not in artifacts:
        raise KeyError(f"unknown artifact '{key}'")
    return artifacts[key]


def validate_path(spec: Dict[str, Any], path: str, must_exist: bool = True) -> List[str]:
    """Light, language-agnostic checks. Returns a list of problem strings (empty = ok).

    Deep checks (columns / dims / object class) require reading the file and are
    performed by the R/Python bootstraps using ``spec['schema']``.
    """
    problems: List[str] = []
    fmt = spec.get("format")
    exts = _EXT_BY_FORMAT.get(fmt) if fmt else None
    if exts and not any(str(path).endswith(e) for e in exts):
        problems.append(f"extension mismatch: format '{fmt}' expects {exts}, got '{path}'")
    if must_exist and not Path(path).exists():
        problems.append(f"missing file: {path}")
    return problems


def default_context(project: Dict[str, Any]) -> Dict[str, Any]:
    """Build the default placeholder context from a parsed project.yaml."""
    active = project.get("active", {}) or {}
    ctx: Dict[str, Any] = {"project": (project.get("project", {}) or {}).get("name")}
    for k in _ACTIVE_KEYS:
        if active.get(k) is not None:
            ctx[k] = active[k]
    ctx.update(project.get("registry", {}) or {})  # omics, analysis, ...
    return {k: v for k, v in ctx.items() if v is not None}


# --------------------------------------------------------------------------- #
# YAML I/O + cached convenience API
# --------------------------------------------------------------------------- #
def load_config(config_dir: str | Path = "config") -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Any]]:
    """Return ``(registry, context, project)`` parsed from *config_dir*.

    The returned registry has a flattened, validated ``artifacts`` map added.
    """
    cfg = Path(config_dir)
    registry = yaml.safe_load((cfg / "paths.yaml").read_text())
    project = yaml.safe_load((cfg / "project.yaml").read_text())
    registry["artifacts"] = flatten(registry)
    return registry, default_context(project), project


_CACHE: Dict[str, Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Any]]] = {}


def _cached(config_dir: str | Path):
    cd = str(config_dir)
    if cd not in _CACHE:
        _CACHE[cd] = load_config(cd)
    return _CACHE[cd]


def artifact(key: str, *, config_dir: str | Path = "config", **overrides: Any) -> str:
    """Resolve *key* to a path, loading (and caching) config from *config_dir*."""
    registry, context, _ = _cached(config_dir)
    return resolve(registry, context, key, **overrides)


def artifact_meta(key: str, *, config_dir: str | Path = "config") -> Dict[str, Any]:
    registry, _, _ = _cached(config_dir)
    return meta(registry, key)


def clear_cache() -> None:
    """Drop cached config (used by tests that swap config on disk)."""
    _CACHE.clear()
