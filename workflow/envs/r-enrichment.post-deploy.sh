#!/usr/bin/env bash
## Post-deployment hook for r-enrichment. Snakemake auto-runs this inside the
## env immediately after every (re)build -- naming convention is fixed:
## <envfile>.post-deploy.sh next to <envfile>.yaml (see snakemake/deployment/
## conda.py: Env.post_deploy_file / Env.execute_deployment_script).
##
## Added 2026-08-13 to permanently fix a recurring problem: `estimate`
## (Yoshihara et al.) isn't on conda/bioconda (confirmed via `conda search`),
## so it can't go in r-enrichment.yaml's dependencies: -- it has to be
## installed via R-Forge into the already-built env. That manual step was
## silently wiped every time r-enrichment.yaml changed (env content hash
## changes -> Snakemake rebuilds the env from scratch), which happened twice
## in one day (2026-08-12 CIBERSORT deps, 2026-08-13 unrelated cascade) and
## both times nobody remembered to reinstall it until a downstream rule
## (immune_infiltration / tme_phenotype) silently fell back to its
## placeholder. This script makes the reinstall automatic instead of a
## manual step someone has to remember.
##
## Best-effort, NEVER fails the env build: 05_immune_infiltration.R already
## checks requireNamespace("estimate") at runtime and writes a clean
## placeholder + install instructions if it's missing, so this script always
## exits 0 even if R-Forge is briefly unreachable or the install fails after
## retries -- worst case is the same graceful placeholder fallback that
## existed before this hook, never a broken/half-built environment.
set -uo pipefail

Rscript -e '
options(timeout = 300)
if (!requireNamespace("estimate", quietly = TRUE)) {
  ok <- FALSE
  for (attempt in 1:3) {
    ok <- tryCatch({
      install.packages("estimate", repos = "http://r-forge.r-project.org", type = "source")
      requireNamespace("estimate", quietly = TRUE)
    }, error = function(e) { message("  error: ", conditionMessage(e)); FALSE })
    if (isTRUE(ok)) { message("estimate installed successfully."); break }
    message(sprintf("estimate install attempt %d/3 failed.", attempt))
    if (attempt < 3) Sys.sleep(5)
  }
  if (!isTRUE(ok))
    message("WARNING: estimate could not be installed after 3 attempts -- 05_immune_infiltration.R will fall back to its placeholder ESTIMATE output until the next successful rebuild or manual install.")
} else {
  message("estimate already installed, skipping.")
}
'

## Always succeed -- see header: estimate is soft-optional, this is best-effort.
exit 0
