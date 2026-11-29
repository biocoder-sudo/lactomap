## Stage D — 10x10 (100-fold) nested-CV diagnostic on the framework_full arm
## ONLY, on the primary TCGA-CESC cohort.
##
## Added 2026-08-14, user-requested, explicitly STANDALONE: does NOT replace
## or alter the canonical optimism-corrected validation in 08_optimism_cv.R
## (survival.optimism, n_repeats=50, k_folds=10 -> 500 total folds), which
## remains the documented basis for choosing framework_full (13 genes) over
## framework_reduced/framework_rsf -- see CLAUDE.md's "Stage D is DONE"
## section. survival.optimism_diagnostic (n_repeats=10, k_folds=10 -> 100
## total folds) is a SEPARATE, lighter, faster comparison check, using the
## exact same nested selection methodology (univariate Cox screen -> LASSO ->
## full multivariate Cox, re-run inside every training fold from scratch, no
## leakage -- genes are NOT fixed across folds, "13-gene framework" refers to
## how many genes the FULL-DATA fit selects, same as framework_full's own
## naming). Only the "full" arm is evaluated here -- framework_reduced and
## framework_rsf are out of scope for this diagnostic.
##
## Extends beyond 08_optimism_cv.R's own scope in two ways (user asked for
## "C-index and other parameters"):
##   1. Optimism-corrected time-dependent AUC (timeROC, IPCW cumulative/
##      dynamic, matching 02_time_roc.R's method exactly -- NOT the CGCI
##      script's simpler hand-rolled td_auc, since this is the internal TCGA
##      cohort where the proper IPCW estimator is already this pipeline's own
##      established standard) at validation.time_roc_points horizons (default
##      1/3/5yr), computed per fold on train AND test exactly like the
##      C-index optimism correction (mean_train_auc - mean_test_auc =
##      optimism_auc; apparent_auc_full - optimism_auc = corrected_auc).
##      CAVEAT logged explicitly: test folds are tiny (~25 samples, ~11
##      events) -- per-fold time-dependent AUC at some horizons may be
##      unstable/NA (insufficient at-risk subjects), tracked via
##      n_folds_with_valid_auc per horizon rather than hidden.
##   2. Gene-selection-frequency table: how often each candidate gene gets
##      reselected by the fold-local univariate->LASSO->multivariate pipeline
##      across the 100 folds -- a stability readout the canonical run's
##      output table doesn't separately expose (it only ever reports the
##      FULL-DATA gene list, not the per-fold selection frequency).
##
## Reuses 08_optimism_cv.R's helper functions verbatim (same fit_cox_genes /
## predict_lp_genes / safe_cindex / make_fold_assignment / run_selection_
## pipeline / summarize_arm logic) -- duplicated here rather than sourced,
## since 08_optimism_cv.R has no exported-functions file of its own and this
## diagnostic must stay fully independent of the canonical script (editing
## 08 was explicitly ruled out per the 2026-08-14 decision to keep this
## standalone).
##
## Inputs (registry): vst_batch_corrected, survival_table (.rds), biology_pool
## Outputs (registry):
##   optimism_cv_10x10_full           (tables/optimism_cv_10x10_full.tsv)      -- C-index summary, 1 row
##   optimism_cv_10x10_auc            (tables/optimism_cv_10x10_auc.tsv)       -- AUC summary, 1 row/horizon
##   optimism_cv_10x10_gene_frequency (tables/optimism_cv_10x10_gene_frequency.tsv) -- per-gene selection stability
##
## Standalone : Rscript scripts/04_prognostic_modeling/09_optimism_cv_10x10_full.R
## Snakemake  : workflow/rules/stage_d_modeling.smk -> optimism_cv_10x10_full

.root <- local({
  d <- getwd()
  while (!file.exists(file.path(d, "config", "paths.yaml")) && d != dirname(d))
    d <- dirname(d)
  d
})
source(file.path(.root, "scripts", "utils", "snakemake_bootstrap.R"))
boot <- boot_init(if (exists("snakemake", inherits = FALSE)) snakemake else NULL)
boot$set_seed()

suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
  library(timeROC)
  library(dplyr)
  library(readr)
  library(tibble)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

vst_path  <- boot$IN("vst_batch_corrected")
surv_path <- boot$IN("survival_table")
pool_path <- boot$IN("biology_pool")

cindex_out <- boot$OUT("optimism_cv_10x10_full")
auc_out    <- boot$OUT("optimism_cv_10x10_auc")
genefreq_out <- boot$OUT("optimism_cv_10x10_gene_frequency")

n_repeats <- as.integer(boot$PAR("survival", "optimism_diagnostic", "n_repeats", default = 10))
k_folds   <- as.integer(boot$PAR("survival", "optimism_diagnostic", "k_folds",   default = 10))

uni_p_thr    <- boot$PAR("survival", "univariate_p_threshold",  default = 0.05)
lasso_nfolds <- as.integer(boot$PAR("survival", "lasso", "nfolds",       default = 10))
lasso_meas   <- boot$PAR("survival", "lasso", "type_measure",            default = "deviance")
lasso_rule   <- boot$PAR("survival", "lasso", "lambda_rule",             default = "lambda.min")
reduced_p_thr<- boot$PAR("survival", "reduced_model_p_threshold",        default = 0.05)

time_pts <- unlist(boot$PAR("validation", "time_roc_points", default = list(1, 3, 5)))
times_yr <- as.numeric(time_pts)
times_day <- times_yr * 365.25

## Canonical full-model gene list, for CROSS-REFERENCE/display in the gene-
## frequency table ONLY -- never read into the fold loop itself (that would
## violate 08_optimism_cv.R's own "never depends on the candidate's own
## in-sample fit" discipline, which this diagnostic preserves).
CANONICAL_13 <- c("ALDOC","CA12","JUN","PFKFB3","PGM2","ISG20","CAVIN3",
                   "IER3","PVR","SCARB1","STC1","DPYSL4","PAM")

log_msg("=== Stage D — 10x10 (100-fold) nested-CV diagnostic, framework_full only ===")
log_msg(sprintf("n_repeats=%d  k_folds=%d  (total folds=%d)  seed=%d",
                n_repeats, k_folds, n_repeats * k_folds, boot$SEED))
log_msg("STANDALONE diagnostic -- does not alter the canonical 50x10 optimism_cv_metrics.tsv result.")

# ============================================================================
# 1. LOAD + ALIGN
# ============================================================================
vst  <- readRDS(vst_path)
surv <- as.data.frame(readRDS(surv_path))
pool <- read_tsv(pool_path, show_col_types = FALSE)

shared <- intersect(colnames(vst), surv$sample_id)
vst  <- vst[, shared, drop = FALSE]
surv <- surv[match(shared, surv$sample_id), ]
stopifnot(identical(colnames(vst), surv$sample_id))

n_samples <- ncol(vst)
n_events  <- sum(surv$OS.event, na.rm = TRUE)
log_msg(sprintf("Samples=%d  Events=%d (%.1f%%)", n_samples, n_events, 100 * n_events / n_samples))

pool_genes <- intersect(pool$gene, rownames(vst))
log_msg(sprintf("Biology pool genes present in VST: %d / %d", length(pool_genes), nrow(pool)))

# ============================================================================
# 2. HELPERS (verbatim from 08_optimism_cv.R -- see that script for rationale)
# ============================================================================
fit_cox_genes <- function(vst_sub, surv_df, genes) {
  df <- as.data.frame(t(vst_sub[genes, , drop = FALSE]))
  colnames(df) <- genes
  df$.time  <- surv_df$OS.time
  df$.event <- surv_df$OS.event
  form <- as.formula(paste("Surv(.time, .event) ~", paste(paste0("`", genes, "`"), collapse = " + ")))
  tryCatch(coxph(form, data = df, ties = "efron"),
           error = function(e) NULL, warning = function(w) NULL)
}

predict_lp_genes <- function(fit, vst_sub, genes) {
  newdf <- as.data.frame(t(vst_sub[genes, , drop = FALSE]))
  colnames(newdf) <- genes
  tryCatch(as.numeric(predict(fit, newdata = newdf, type = "lp")),
           error = function(e) rep(NA_real_, ncol(vst_sub)))
}

safe_cindex <- function(time, event, lp) {
  if (length(lp) < 3 || length(unique(lp)) < 2 || any(!is.finite(lp))) return(NA_real_)
  tryCatch(survival::concordance(Surv(time, event) ~ lp, reverse = TRUE)$concordance,
           error = function(e) NA_real_)
}

## IPCW cumulative/dynamic AUC per horizon, matching 02_time_roc.R's method
## exactly. Returns a vector (length(times_day)) of NAs on any failure --
## small test folds (~25 samples) are expected to occasionally fail at some
## horizons (too few at-risk subjects), tracked via n_folds_with_valid_auc
## downstream rather than silently dropped.
safe_time_auc <- function(time, event, marker, times_days) {
  if (length(marker) < 5 || length(unique(marker)) < 2 || any(!is.finite(marker)))
    return(rep(NA_real_, length(times_days)))
  tryCatch({
    troc <- timeROC(T = time, delta = event, marker = marker, cause = 1,
                     times = times_days, iid = FALSE)
    as.numeric(troc$AUC)
  }, error = function(e) rep(NA_real_, length(times_days)))
}

make_fold_assignment <- function(n, k, seed) {
  set.seed(seed)
  sample(rep(seq_len(k), length.out = n))
}

run_selection_pipeline <- function(vst_sub, surv_sub, pool_genes, seed) {
  surv_obj <- Surv(surv_sub$OS.time, surv_sub$OS.event)

  uni_p <- vapply(pool_genes, function(g) {
    x <- as.numeric(vst_sub[g, ])
    if (sd(x, na.rm = TRUE) < 1e-8) return(NA_real_)
    f <- tryCatch(coxph(surv_obj ~ x), error = function(e) NULL, warning = function(w) NULL)
    if (is.null(f)) return(NA_real_)
    summary(f)$coefficients[1, "Pr(>|z|)"]
  }, numeric(1))
  uni_genes <- pool_genes[!is.na(uni_p) & uni_p < uni_p_thr]
  if (length(uni_genes) < 2) return(NULL)

  x <- t(vst_sub[uni_genes, , drop = FALSE])
  ctr <- colMeans(x); scl <- apply(x, 2, sd); scl[scl == 0 | !is.finite(scl)] <- 1
  x_s <- scale(x, center = ctr, scale = scl)
  y   <- Surv(surv_sub$OS.time, surv_sub$OS.event)

  set.seed(seed)
  cvfit <- tryCatch(
    cv.glmnet(x_s, y, family = "cox", alpha = 1,
              nfolds = lasso_nfolds, type.measure = lasso_meas, standardize = FALSE),
    error = function(e) NULL
  )
  if (is.null(cvfit)) return(NULL)
  lam <- cvfit[[lasso_rule]]
  cf  <- as.numeric(coef(cvfit, s = lam))
  names(cf) <- colnames(x_s)
  lasso_genes <- names(cf)[cf != 0]
  if (length(lasso_genes) < 2) return(NULL)

  fit_full <- fit_cox_genes(vst_sub, surv_sub, lasso_genes)
  if (is.null(fit_full)) return(NULL)

  list(uni_genes = uni_genes, full_genes = lasso_genes, full_fit = fit_full)
}

# ============================================================================
# 3. FULL-DATA (APPARENT) FIT
# ============================================================================
log_msg("Full-data (apparent) selection pipeline...")
full_data_sel <- run_selection_pipeline(vst, surv, pool_genes, seed = boot$SEED)
if (is.null(full_data_sel))
  stop("Selection pipeline failed on the full dataset -- check biology_pool / univariate_p_threshold")

lp_full <- predict(full_data_sel$full_fit, type = "lp")
apparent_c_full   <- safe_cindex(surv$OS.time, surv$OS.event, lp_full)
apparent_auc_full <- safe_time_auc(surv$OS.time, surv$OS.event, lp_full, times_day)
log_msg(sprintf("Apparent C (full data, %d genes): %.4f", length(full_data_sel$full_genes), apparent_c_full))
log_msg(sprintf("Apparent AUC (full data): %s",
                paste(sprintf("%d-yr=%.3f", times_yr, apparent_auc_full), collapse = "  ")))
log_msg(sprintf("Full-data genes: %s", paste(full_data_sel$full_genes, collapse = ", ")))

# ============================================================================
# 4. 10x10 NESTED CV LOOP (framework_full only)
# ============================================================================
fold_records   <- list()
fold_auc_train <- list()
fold_auc_test  <- list()
gene_hits      <- character(0)
n_folds_attempted <- 0L

for (r in seq_len(n_repeats)) {
  fold_assign <- make_fold_assignment(n_samples, k_folds, seed = boot$SEED + r)
  for (k in seq_len(k_folds)) {
    n_folds_attempted <- n_folds_attempted + 1L
    test_idx  <- which(fold_assign == k)
    train_idx <- setdiff(seq_len(n_samples), test_idx)
    vst_tr <- vst[, train_idx, drop = FALSE]; surv_tr <- surv[train_idx, ]
    vst_te <- vst[, test_idx,  drop = FALSE]; surv_te <- surv[test_idx, ]

    sel <- run_selection_pipeline(vst_tr, surv_tr, pool_genes, seed = boot$SEED + r * 100L + k)
    if (is.null(sel)) {
      fold_records   <- c(fold_records,   list(NULL))
      fold_auc_train <- c(fold_auc_train, list(NULL))
      fold_auc_test  <- c(fold_auc_test,  list(NULL))
      next
    }
    gene_hits <- c(gene_hits, sel$full_genes)

    lp_tr <- predict(sel$full_fit, type = "lp")
    lp_te <- predict_lp_genes(sel$full_fit, vst_te, sel$full_genes)

    fold_records <- c(fold_records, list(list(
      apparent = safe_cindex(surv_tr$OS.time, surv_tr$OS.event, lp_tr),
      test     = safe_cindex(surv_te$OS.time, surv_te$OS.event, lp_te)
    )))
    fold_auc_train <- c(fold_auc_train, list(safe_time_auc(surv_tr$OS.time, surv_tr$OS.event, lp_tr, times_day)))
    fold_auc_test  <- c(fold_auc_test,  list(safe_time_auc(surv_te$OS.time, surv_te$OS.event, lp_te, times_day)))
  }
  log_msg(sprintf("  repeat %d/%d done", r, n_repeats))
}

# ============================================================================
# 5. C-INDEX SUMMARY
# ============================================================================
valid_records <- Filter(Negate(is.null), fold_records)
n_folds_used <- length(valid_records)
train_c <- vapply(valid_records, function(r) r$apparent, numeric(1))
test_c  <- vapply(valid_records, function(r) r$test,     numeric(1))
mean_train_c <- mean(train_c, na.rm = TRUE)
mean_test_c  <- mean(test_c,  na.rm = TRUE)
optimism_c   <- mean_train_c - mean_test_c
corrected_c  <- apparent_c_full - optimism_c

cindex_tbl <- tibble(
  arm = "framework_full_10x10", n_genes = length(full_data_sel$full_genes),
  genes = paste(full_data_sel$full_genes, collapse = ","),
  apparent_c = apparent_c_full, mean_train_c = mean_train_c, mean_test_c = mean_test_c,
  optimism = optimism_c, corrected_c = corrected_c,
  n_folds_used = n_folds_used, n_folds_attempted = n_folds_attempted,
  n_repeats = n_repeats, k_folds = k_folds,
  note = "Standalone 10x10 diagnostic -- see 08_optimism_cv.R's 50x10 canonical run for the documented model-selection decision."
)
write_tsv(cindex_tbl, cindex_out)
log_msg(sprintf("C-index summary -> %s", cindex_out))
log_msg(sprintf("  apparent=%.4f  mean_train=%.4f  mean_test=%.4f  optimism=%.4f  corrected=%.4f  (folds used: %d/%d)",
                apparent_c_full, mean_train_c, mean_test_c, optimism_c, corrected_c, n_folds_used, n_folds_attempted))

# ============================================================================
# 6. AUC SUMMARY (per horizon)
# ============================================================================
valid_auc_train <- Filter(Negate(is.null), fold_auc_train)
valid_auc_test  <- Filter(Negate(is.null), fold_auc_test)
auc_train_mat <- do.call(rbind, valid_auc_train)
auc_test_mat  <- do.call(rbind, valid_auc_test)

mean_train_auc <- colMeans(auc_train_mat, na.rm = TRUE)
mean_test_auc  <- colMeans(auc_test_mat,  na.rm = TRUE)
sd_test_auc    <- apply(auc_test_mat, 2, sd, na.rm = TRUE)
n_valid_auc    <- colSums(!is.na(auc_test_mat))
optimism_auc   <- mean_train_auc - mean_test_auc
corrected_auc  <- apparent_auc_full - optimism_auc

auc_tbl <- tibble(
  year = times_yr, time_days = times_day,
  apparent_auc = apparent_auc_full,
  mean_train_auc = mean_train_auc, mean_test_auc = mean_test_auc, sd_test_auc = sd_test_auc,
  optimism_auc = optimism_auc, corrected_auc = corrected_auc,
  n_folds_with_valid_auc = n_valid_auc, n_folds_used = n_folds_used,
  n_repeats = n_repeats, k_folds = k_folds
)
write_tsv(auc_tbl, auc_out)
log_msg(sprintf("AUC summary -> %s", auc_out))
for (i in seq_along(times_yr)) {
  log_msg(sprintf("  %d-yr  apparent=%.3f  mean_train=%.3f  mean_test=%.3f (n_valid=%d/%d)  optimism=%.3f  corrected=%.3f",
                  times_yr[i], apparent_auc_full[i], mean_train_auc[i], mean_test_auc[i],
                  n_valid_auc[i], n_folds_used, optimism_auc[i], corrected_auc[i]))
}
if (any(n_valid_auc < 0.5 * n_folds_used))
  log_msg("CAVEAT: at least one horizon has valid AUC in fewer than half the completed folds -- test folds are small (~n/10), treat that horizon's optimism-corrected AUC as unstable, not as a clean estimate.")

# ============================================================================
# 7. GENE-SELECTION-FREQUENCY TABLE
# ============================================================================
gene_freq <- as.data.frame(table(gene_hits), stringsAsFactors = FALSE)
colnames(gene_freq) <- c("gene", "n_folds_selected")
gene_freq_tbl <- as_tibble(gene_freq) %>%
  mutate(
    frequency = n_folds_selected / n_folds_used,
    in_canonical_13 = gene %in% CANONICAL_13
  ) %>%
  arrange(desc(frequency))

write_tsv(gene_freq_tbl, genefreq_out)
log_msg(sprintf("Gene-selection-frequency table -> %s (%d unique genes selected at least once)",
                genefreq_out, nrow(gene_freq_tbl)))
canonical_freq <- gene_freq_tbl %>% filter(in_canonical_13)
missing_canonical <- setdiff(CANONICAL_13, gene_freq_tbl$gene)
log_msg("Canonical 13-gene selection frequency across the 100 folds:")
for (i in seq_len(nrow(canonical_freq))) {
  r <- canonical_freq[i, ]
  log_msg(sprintf("  %-10s selected in %d/%d folds (%.0f%%)", r$gene, r$n_folds_selected, n_folds_used, 100 * r$frequency))
}
if (length(missing_canonical) > 0)
  log_msg(sprintf("  NEVER selected in any fold: %s", paste(missing_canonical, collapse = ", ")))

log_msg("=== DONE ===")
boot$finalize()
