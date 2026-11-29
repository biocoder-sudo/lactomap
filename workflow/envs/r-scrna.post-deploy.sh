#!/usr/bin/env bash
## Post-deployment hook for r-scrna. Snakemake auto-runs this inside the env
## immediately after every (re)build -- naming convention is fixed:
## <envfile>.post-deploy.sh next to <envfile>.yaml (see snakemake/deployment/
## conda.py: Env.post_deploy_file / Env.execute_deployment_script). Same
## mechanism and precedent as r-enrichment.post-deploy.sh (estimate package).
##
## Added 2026-08-14: CellChat (github.com/jinworks/CellChat) isn't on conda/
## bioconda, so it has to be installed via remotes::install_github() into
## the already-built env, same reason estimate needs R-Forge. Uses `remotes`
## directly, NOT `devtools::install_github()` -- the first attempt used
## devtools and failed with 'The package "remotes" is required" (devtools's
## install_github is just a thin wrapper around remotes and doesn't pull it
## in as a hard dependency on its own); r-remotes is now r-scrna.yaml's own
## explicit conda dependency instead.
##
## BEST-EFFORT, NEVER fails the env build: this env is shared by every
## scRNA Tier 1/2 rule (QC, annotation, scoring, subclustering, validation),
## none of which need CellChat -- a transient GitHub outage during a rebuild
## must not break those. UNLIKE estimate, though, there is no meaningful
## degraded/placeholder output for a missing cell-communication analysis, so
## 08_cellchat_analysis.R itself checks requireNamespace("CellChat") at
## startup and stops with a clear, actionable message if this install
## didn't succeed -- it does NOT silently produce empty output.
##
## NMF pre-step added 2026-08-14 after two rebuilds both left CellChat
## missing with NO visible error anywhere in the Snakemake log (quiet = TRUE
## on install_github() was swallowing it). Ran the install manually
## (`Rscript -e 'remotes::install_github(...)'`, no quiet) to see the real
## error: `namespace 'NMF' 0.21.0 is being loaded, but >= 0.23.0 is
## required`. conda-forge's r-nmf tops out at 0.21.0 (confirmed via `mamba
## search r-nmf` -- 0.21.0 and 0.20.6 are the only builds that exist), so
## >=0.23.0 is NOT obtainable from conda at all -- r-nmf was dropped from
## r-scrna.yaml's dependencies entirely and NMF is installed from CRAN
## source here instead, unconditionally reinstalled if whatever version is
## present (from any source) is too old. quiet = TRUE also removed from the
## CellChat install below for the same reason -- if this ever fails again,
## the real compiler/R error needs to actually show up in the log instead of
## being swallowed a third time.
set -uo pipefail

Rscript -e '
options(timeout = 300)

nmf_ok <- requireNamespace("NMF", quietly = TRUE) && packageVersion("NMF") >= "0.23.0"
if (!nmf_ok) {
  message(sprintf("NMF %s present (or missing) -- CellChat requires >= 0.23.0, not available via conda. Installing from CRAN source...",
                   if (requireNamespace("NMF", quietly = TRUE)) as.character(packageVersion("NMF")) else "none"))
  tryCatch(
    install.packages("NMF", repos = "https://cloud.r-project.org", type = "source"),
    error = function(e) message("  NMF install error: ", conditionMessage(e))
  )
  nmf_ok <- requireNamespace("NMF", quietly = TRUE) && packageVersion("NMF") >= "0.23.0"
  message(if (nmf_ok) "NMF >= 0.23.0 installed successfully." else "WARNING: NMF >= 0.23.0 install failed -- CellChat install below will likely fail too.")
}

if (!requireNamespace("CellChat", quietly = TRUE)) {
  ok <- FALSE
  for (attempt in 1:3) {
    ok <- tryCatch({
      remotes::install_github("jinworks/CellChat", upgrade = "never", quiet = FALSE)
      requireNamespace("CellChat", quietly = TRUE)
    }, error = function(e) { message("  error: ", conditionMessage(e)); FALSE })
    if (isTRUE(ok)) { message("CellChat installed successfully."); break }
    message(sprintf("CellChat install attempt %d/3 failed.", attempt))
    if (attempt < 3) Sys.sleep(5)
  }
  if (!isTRUE(ok))
    message("WARNING: CellChat could not be installed after 3 attempts -- 08_cellchat_analysis.R will stop with an explicit error (not a placeholder) until the next successful rebuild or manual install: Rscript -e \"remotes::install_github(\x27jinworks/CellChat\x27)\"")
} else {
  message("CellChat already installed, skipping.")
}
'

## Always succeed -- see header: best-effort, env build must not fail.
exit 0
