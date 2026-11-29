## Stage B.5 — Optional batch correction (ComBat / limma / SVA).
##
## Reference LactoMap_rerun's version of this script was a dead stub
## (`stop("NOT IMPLEMENTED")`) that unconditionally failed, even when
## batch_correction.enabled was false — which would have blocked the whole
## Stage B DAG at `preprocessing_done`. This implements the pass-through case
## the stub's own comment already prescribed; the enabled-with-a-real-method
## case is intentionally still out of scope (raises an informative error
## rather than silently doing nothing) — see CLAUDE.md, this was scoped
## tightly to unblocking the DAG for the current dataset (batch_correction is
## disabled in config/params.yaml; there's no batch_variable to correct for
## yet).
##
## Params : preprocessing.batch_correction.{enabled, method, batch_variable}
## Inputs : vst_matrix, vst_metadata
## Outputs: vst_batch_corrected (pass-through of vst_matrix when disabled)

.root <- local({
  d <- getwd()
  while (!file.exists(file.path(d, "config", "paths.yaml")) && d != dirname(d))
    d <- dirname(d)
  d
})
source(file.path(.root, "scripts", "utils", "snakemake_bootstrap.R"))
boot <- boot_init(if (exists("snakemake", inherits = FALSE)) snakemake else NULL)
boot$set_seed()

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

enabled        <- isTRUE(boot$PAR("preprocessing", "batch_correction", "enabled", default = FALSE))
method         <- boot$PAR("preprocessing", "batch_correction", "method", default = "combat")
batch_variable <- boot$PAR("preprocessing", "batch_correction", "batch_variable", default = NULL)

in_vst_path  <- boot$IN("vst_matrix")
in_meta_path <- boot$IN("vst_metadata")
out_path     <- boot$OUT("vst_batch_corrected")

log_msg("Batch correction: enabled=%s method=%s batch_variable=%s",
        enabled, method, batch_variable %||% "(none)")

if (!enabled) {
  log_msg("Batch correction disabled — passing vst_matrix through unchanged.")
  vst_mat <- readRDS(in_vst_path)
  saveRDS(vst_mat, out_path)
  log_msg("Wrote pass-through matrix (%d genes x %d samples) -> %s",
          nrow(vst_mat), ncol(vst_mat), out_path)
} else {
  stop(sprintf(
    paste(
      "Batch correction is enabled (method='%s') but no correction method is",
      "implemented yet in this pipeline — only the disabled pass-through case",
      "is built. Implement the '%s' branch (ComBat via sva::ComBat, limma's",
      "removeBatchEffect, or sva::sva) before enabling batch_correction, and",
      "make sure preprocessing.batch_correction.batch_variable ('%s') names an",
      "actual column in vst_metadata."
    ),
    method, method, batch_variable %||% "<unset>"
  ))
}

boot$finalize()
