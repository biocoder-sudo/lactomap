# common.smk — registry resolver, config helpers, log/benchmark patterns.
#
# Canonical artifact paths come from config/paths.yaml via the shared Python
# resolver (workflow/scripts/registry.py). Rules call A("<artifact_id>") and
# never hardcode a path. Rule input/output KEYS equal the artifact id, so the
# same logical name works under Snakemake and in a script's debug mode.

import sys
from pathlib import Path

# --- make the shared resolver importable, then load the registry once --------
_SCRIPTS = Path("workflow/scripts")
if str(_SCRIPTS) not in sys.path:
    sys.path.insert(0, str(_SCRIPTS))
import registry as _registry            # noqa: E402

_REG, _CTX, PROJECT = _registry.load_config("config")


def A(key, **overrides):
    """Resolve a canonical artifact id to its path (single source of truth)."""
    return _registry.resolve(_REG, _CTX, key, **overrides)


def A_many(key, values, wildcard):
    """Resolve `key` once per value of a placeholder wildcard.

    e.g. A_many("geo_val_metrics", GEO_COHORTS, "geo_acc").
    """
    return [A(key, **{wildcard: v}) for v in values]


# --- project.yaml convenience helpers ---------------------------------------
def project_get(*keys, default=None):
    """Nested lookup into project.yaml, e.g. project_get('active', 'cohort')."""
    node = PROJECT
    for k in keys:
        if not isinstance(node, dict) or k not in node:
            return default
        node = node[k]
    return node


DATASET = project_get("active", "dataset")
COHORT  = project_get("active", "cohort")
GENOME  = project_get("active", "genome")
MODULES = project_get("modules", default={}) or {}


def module_enabled(name):
    """True if optional module `name` is switched on in project.yaml."""
    return bool(MODULES.get(name, False))


# --- logging / benchmark path helpers (registry-namespaced) ------------------
_LOG_ROOT   = _registry._substitute(_REG["roots"]["logs"], _CTX, "logs")
_BENCH_ROOT = _registry._substitute(_REG["roots"]["bench"], _CTX, "bench")
_CKPT_ROOT  = _registry._substitute(_REG["roots"]["checkpoints"], _CTX, "checkpoints")


def log_path(rule_name, ext="log"):
    return str(Path(_LOG_ROOT) / f"{rule_name}.{ext}")


def bench_path(rule_name):
    return str(Path(_BENCH_ROOT) / f"{rule_name}.tsv")


def checkpoint_flag(name):
    return str(Path(_CKPT_ROOT) / f"{name}.done")
