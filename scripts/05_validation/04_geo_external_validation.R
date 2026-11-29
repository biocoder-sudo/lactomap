## Stage E.4 — External validation on GEO cohort GSE44001.
##
## Built out 2026-08-13 (previously a stop()-placeholder blocked on
## config/params.yaml's validation_cohorts being empty). Mirrors
## 14_cgci_external_validation.R's 3-arm structure exactly, including two
## fixes learned while building that script:
##   - z_formula's LHS is built as Surv(DFS.time, DFS.event) so it
##     re-evaluates against whatever `data=` is passed (dat vs. a CV fold's
##     `tr`), not a fixed-length global Surv object -- referencing a global
##     Surv() object here silently breaks every CV fold (mismatched n).
##   - ZN (coxph term names for lookup into s_refit$conf.int/$coefficients)
##     is NOT backtick-wrapped -- confirmed empirically that coxph's fitted
##     term names are the plain deparsed variable names even when the
##     formula string used backtick-quoted terms.
##
## Cohort: GSE44001 (Mao et al. 2013, PMID 24145113)
##   - 300 Stage-IB cervical cancer patients (Samsung Medical Center, Seoul)
##   - Illumina HumanHT-12 WG-DASL V4.0 R2 beadchip (GPL14951) -- a TARGETED
##     panel, not whole-genome; probe coverage of our 13-gene signature was
##     verified directly against the real annotation file (13/13 covered,
##     CAVIN3 only under its legacy symbol PRKCDBP) in 07_preprocess_geo.R.
##   - Endpoint: DISEASE-FREE SURVIVAL (DFS, months) -- verified directly
##     against this cohort's own GEO sample records, NOT overall survival.
##     multivariate_coefficients_full was trained on OS: this is a genuine
##     endpoint mismatch, reported as such below, never silently treated as
##     an OS validation.
##
## Two caveats stack here that CGCI-HTMCP-CC's validation didn't have to
## contend with together:
##   1. Endpoint mismatch (OS train -> DFS here) -- CGCI validated on OS too.
##   2. Platform mismatch: RNA-seq VST (train) -> Illumina DASL normalized
##      log2 intensity (here). CGCI was RNA-seq -> RNA-seq (a cross-cohort
##      VST-scale approximation, still same assay family); this is a
##      cross-PLATFORM comparison, a strictly bigger scale gap. No attempt is
##      made to correct for this beyond the same z-score-transfer arm (B)
##      already used for CGCI -- flagged, not solved.
##
## Validation strategy (same 3 arms as CGCI, applied to geo_counts as-is --
## no VST/size-factor step needed, since GEO's values are already normalized
## processed intensities, not raw counts):
##   A) fixed-beta (as-is)  : FIXED TCGA coefficients (weighted sum, same
##                             reuse pattern as 07b_full_model_signature.R)
##                             on GSE44001 log2 intensities   [PRIMARY]
##   B) zscore-transfer      : z-score genes, fixed TCGA directions
##   C) refit + 10-fold CV   : recalibration upper bound (optimistic) + honest CV
##
## Inputs (registry):   multivariate_coefficients_full, geo_counts, geo_survival
## Outputs (registry):  geo_val_metrics, geo_val_coefficients, geo_val_km, geo_val_roc
##
## Standalone : Rscript scripts/05_validation/04_geo_external_validation.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> geo_external_validation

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
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(scales)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

log_msg("=== Stage E.4 -- GSE44001 External Validation (Illumina DASL, DFS) ===")

coef_path  <- boot$IN("multivariate_coefficients_full")
counts_path   <- boot$IN("geo_counts")
survival_path <- boot$IN("geo_survival")

metrics_out <- boot$OUT("geo_val_metrics")
coef_out    <- boot$OUT("geo_val_coefficients")
km_out      <- boot$OUT("geo_val_km")
roc_out     <- boot$OUT("geo_val_roc")

ROC_YR <- unlist(boot$PAR("validation", "time_roc_points", default = c(1, 3, 5)))

# ============================================================================
# 1. LOAD
# ============================================================================
tcga_coef <- read_tsv(coef_path, show_col_types = FALSE)
GENES <- tcga_coef$gene
TCGA_BETA <- setNames(tcga_coef$coef, tcga_coef$gene)
log_msg("TCGA full model: %d genes: %s", length(GENES), paste(GENES, collapse = ", "))

gene_expr <- readRDS(counts_path)          # genes x samples, log2 intensity
surv <- readRDS(survival_path) %>%
  filter(!is.na(DFS.time), DFS.time > 0, !is.na(DFS.event))
log_msg("GSE44001 expression: %d genes x %d samples | clinical usable DFS: %d cases (events=%d)",
        nrow(gene_expr), ncol(gene_expr), nrow(surv), sum(surv$DFS.event))

missing_genes <- setdiff(GENES, rownames(gene_expr))
if (length(missing_genes) > 0)
  log_msg("WARNING: %d model genes absent from GSE44001 expression (no probe on GPL14951): %s",
          length(missing_genes), paste(missing_genes, collapse = ", "))
present_genes <- intersect(GENES, rownames(gene_expr))
log_msg("Signature genes available: %d/%d", length(present_genes), length(GENES))

# ============================================================================
# 2. JOIN, TRACK SAMPLE COUNTS
# ============================================================================
shared <- intersect(colnames(gene_expr), surv$sample_id)
log_msg("Expression intersect usable-DFS clinical: %d cases", length(shared))
if (length(shared) < 10)
  stop("Too few cases with both expression and usable DFS (n=", length(shared), ") to evaluate.")

sig_expr <- gene_expr[present_genes, shared, drop = FALSE]
z_expr <- t(scale(t(sig_expr)))
surv_s <- surv[match(shared, surv$sample_id), ]

expr_df <- as.data.frame(t(sig_expr))
names(expr_df) <- present_genes
z_df <- as.data.frame(t(z_expr))
names(z_df) <- paste0("z", present_genes)

dat <- bind_cols(tibble(sample_id = shared), expr_df, z_df,
                  tibble(DFS.time = surv_s$DFS.time, DFS.event = surv_s$DFS.event))
surv_obj <- Surv(dat$DFS.time, dat$DFS.event)
log_msg("Analysable: n=%d events=%d (%.1f%%) | DFS.time range [%.0f, %.0f] days",
        nrow(dat), sum(dat$DFS.event), 100 * mean(dat$DFS.event), min(dat$DFS.time), max(dat$DFS.time))

# ============================================================================
# 3. EVALUATION HELPER (median-split HR, C-index, time-dependent AUC)
# ============================================================================
td_auc <- function(time, event, marker, t0) {
  cases <- which(event == 1 & time <= t0); controls <- which(time > t0)
  if (length(cases) < 2 || length(controls) < 2) return(NA_real_)
  (sum(outer(marker[cases], marker[controls], ">")) +
     0.5 * sum(outer(marker[cases], marker[controls], "=="))) /
    (length(cases) * length(controls))
}
eval_score <- function(score, label) {
  cutoff <- median(score, na.rm = TRUE)
  grp <- factor(ifelse(score >= cutoff, "High", "Low"), levels = c("Low", "High"))
  sg <- summary(coxph(surv_obj ~ grp))
  hr <- sg$conf.int["grpHigh", "exp(coef)"]
  ci_lo <- sg$conf.int["grpHigh", "lower .95"]; ci_hi <- sg$conf.int["grpHigh", "upper .95"]
  p <- sg$coefficients["grpHigh", "Pr(>|z|)"]
  lr <- survdiff(surv_obj ~ grp); lr_p <- pchisq(lr$chisq, 1, lower.tail = FALSE)
  cidx <- summary(coxph(surv_obj ~ score))$concordance["C"]
  auc <- sapply(ROC_YR * 365.25, function(t) td_auc(dat$DFS.time, dat$DFS.event, score, t))
  names(auc) <- paste0("AUC_", ROC_YR, "yr")
  log_msg("  [%s] HR=%.2f [%.2f,%.2f] p=%.4g | logrank p=%.4g | C=%.3f | AUC %s",
          label, hr, ci_lo, ci_hi, p, lr_p, cidx, paste(sprintf("%.3f", auc), collapse = "/"))
  list(label = label, cutoff = cutoff, grp = grp, score = score, HR = hr,
       HR_lo = ci_lo, HR_hi = ci_hi, p = p, logrank_p = lr_p, cindex = cidx, AUC = auc,
       n_high = sum(grp == "High"), n_low = sum(grp == "Low"),
       ev_high = sum(dat$DFS.event[grp == "High"]), ev_low = sum(dat$DFS.event[grp == "Low"]))
}

log_msg("--- Arm evaluations ---")
# Arm A: PRIMARY external test -- FIXED TCGA coefficients (weighted sum,
# same reuse pattern as 07b_full_model_signature.R) on GSE44001 as-is.
score_A <- as.numeric(as.matrix(expr_df) %*% TCGA_BETA[present_genes])
armA <- eval_score(score_A, "A fixed-beta (PRIMARY)")

# Arm B: z-score transfer (scale-robust), fixed TCGA directions/magnitudes.
score_B <- as.numeric(as.matrix(z_df) %*% TCGA_BETA[present_genes])
armB <- eval_score(score_B, "B zscore-transfer")

# Arm C: refit on GSE44001 (recalibration upper bound) + 10-fold CV.
z_formula <- as.formula(paste("Surv(DFS.time, DFS.event) ~",
                               paste(paste0("`", paste0("z", present_genes), "`"), collapse = " + ")))
fit_refit <- coxph(z_formula, data = dat, ties = "efron")
s_refit <- summary(fit_refit)
refit_beta <- coef(fit_refit); names(refit_beta) <- present_genes
log_msg("Refit betas (z-scored): %s",
        paste(sprintf("%s=%+.3f(TCGA%+.3f,%s)", present_genes, refit_beta, TCGA_BETA[present_genes],
                       ifelse(sign(refit_beta) == sign(TCGA_BETA[present_genes]), "ok", "FLIP")),
              collapse = " "))
score_C <- as.numeric(predict(fit_refit, type = "lp"))
armC <- eval_score(score_C, "C refit (apparent)")

set.seed(42)
folds <- sample(rep(seq_len(10), length.out = nrow(dat)))
cv_lp <- rep(NA_real_, nrow(dat))
for (k in 1:10) {
  tr <- dat[folds != k, ]; idx <- which(folds == k)
  f <- tryCatch(coxph(z_formula, data = tr), error = function(e) NULL)
  if (!is.null(f)) cv_lp[idx] <- as.numeric(predict(f, newdata = dat[idx, ], type = "lp"))
}
ok <- !is.na(cv_lp)
cv_cindex <- summary(coxph(Surv(dat$DFS.time[ok], dat$DFS.event[ok]) ~ cv_lp[ok]))$concordance["C"]
cv_auc <- sapply(ROC_YR * 365.25, function(t) td_auc(dat$DFS.time[ok], dat$DFS.event[ok], cv_lp[ok], t))
log_msg("Refit 10-fold CV: C=%.3f (apparent %.3f, %d/%d folds completed) | CV AUC %s",
        cv_cindex, armC$cindex, sum(ok), nrow(dat), paste(sprintf("%.3f", cv_auc), collapse = "/"))

# ============================================================================
# 4. SAVE COEFFICIENTS + METRICS
# ============================================================================
ZN <- paste0("z", present_genes)   # NOT backtick-wrapped -- see header note.
coef_tbl <- tibble(
  gene = present_genes, tcga_beta = TCGA_BETA[present_genes], refit_beta_zscore = refit_beta[present_genes],
  refit_HR    = s_refit$conf.int[ZN, "exp(coef)"],
  refit_HR_lo = s_refit$conf.int[ZN, "lower .95"],
  refit_HR_hi = s_refit$conf.int[ZN, "upper .95"],
  refit_p     = s_refit$coefficients[ZN, "Pr(>|z|)"],
  direction_concordant = sign(refit_beta[present_genes]) == sign(TCGA_BETA[present_genes]))
write_tsv(coef_tbl, coef_out)
log_msg("Coefficients -> %s", coef_out)
log_msg("Direction concordance: %d/%d genes", sum(coef_tbl$direction_concordant), nrow(coef_tbl))

auc_cols <- setNames(as.list(rep(NA_real_, length(ROC_YR))), paste0("AUC_", ROC_YR, "yr"))
arm_row <- function(a, note) {
  row <- tibble(
    arm = a$label, n = nrow(dat), events = sum(dat$DFS.event), cutoff = a$cutoff,
    n_high = a$n_high, n_low = a$n_low, ev_high = a$ev_high, ev_low = a$ev_low,
    HR_High_vs_Low = a$HR, HR_lo = a$HR_lo, HR_hi = a$HR_hi, wald_p = a$p,
    logrank_p = a$logrank_p, cindex = a$cindex)
  for (nm in names(auc_cols)) row[[nm]] <- unname(a$AUC[nm])
  row$note <- note
  row
}
cv_row <- tibble(arm = "C refit (10-fold CV)", n = nrow(dat), events = sum(dat$DFS.event),
                  cutoff = NA, n_high = NA, n_low = NA, ev_high = NA, ev_low = NA,
                  HR_High_vs_Low = NA, HR_lo = NA, HR_hi = NA, wald_p = NA, logrank_p = NA,
                  cindex = cv_cindex)
for (i in seq_along(ROC_YR)) cv_row[[paste0("AUC_", ROC_YR[i], "yr")]] <- unname(cv_auc[i])
cv_row$note <- sprintf("leakage-corrected refit discrimination (10-fold CV, %d/%d folds)", sum(ok), nrow(dat))

metrics_tbl <- bind_rows(
  arm_row(armA, "FIXED TCGA coefficients on GSE44001 as-is -- genuine external validation. ENDPOINT MISMATCH: trained on OS, this cohort is DFS. PLATFORM MISMATCH: RNA-seq VST vs Illumina DASL log2 intensity."),
  arm_row(armB, "z-score transfer, fixed TCGA directions (scale-robust)"),
  arm_row(armC, "Cox refit on GSE44001 DFS (apparent; optimistic)"),
  cv_row)
write_tsv(metrics_tbl, metrics_out)
log_msg("Metrics -> %s", metrics_out)

# ============================================================================
# 5. KM + ROC PLOTS (primary fixed-beta arm)
# ============================================================================
dat$risk_group <- armA$grp
km_fit <- survfit(Surv(DFS.time, DFS.event) ~ risk_group, data = dat)
s_km <- summary(km_fit)
km_df <- tibble(time = s_km$time / 30.44, surv = s_km$surv, lower = s_km$lower,
                 upper = s_km$upper, strata = sub("risk_group=", "", as.character(s_km$strata)))
t0 <- km_df %>% group_by(strata) %>% slice(1) %>% mutate(time = 0, surv = 1, lower = 1, upper = 1)
km_df <- bind_rows(t0, km_df) %>% arrange(strata, time)
pval_label <- if (armA$logrank_p < 0.001) "p < 0.001" else sprintf("p = %.4f", armA$logrank_p)
hr_label <- sprintf("HR = %.2f [%.2f, %.2f]", armA$HR, armA$HR_lo, armA$HR_hi)

p_km <- ggplot(km_df, aes(time, surv, color = strata, fill = strata)) +
  geom_step(linewidth = 1) + geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.1, color = NA) +
  scale_color_manual(values = c(High = "#D55E00", Low = "#0072B2"),
    labels = c(High = sprintf("High risk (n=%d, events=%d)", armA$n_high, armA$ev_high),
               Low  = sprintf("Low risk  (n=%d, events=%d)", armA$n_low,  armA$ev_low))) +
  scale_fill_manual(values = c(High = "#D55E00", Low = "#0072B2"), guide = "none") +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  annotate("text", x = max(km_df$time) * 0.55, y = 0.92,
           label = paste("Log-rank", pval_label), hjust = 0, size = 3.8, fontface = "italic") +
  annotate("text", x = max(km_df$time) * 0.55, y = 0.84, label = hr_label, hjust = 0, size = 3.8) +
  labs(x = "Time (months)", y = "Disease-Free Survival Probability", color = NULL,
       title = "External Validation: 13-Gene Full Model -- GSE44001",
       subtitle = sprintf("Fixed TCGA coefficients | DFS endpoint (mismatch: trained on OS) | n=%d | C=%.3f",
                           nrow(dat), armA$cindex)) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", legend.text = element_text(size = 9))
ggsave(km_out, p_km, width = 7, height = 5.5)
log_msg("KM -> %s", km_out)

roc_df <- bind_rows(lapply(seq_along(ROC_YR), function(i) {
  t0v <- ROC_YR[i] * 365.25
  cases <- which(dat$DFS.event == 1 & dat$DFS.time <= t0v); controls <- which(dat$DFS.time > t0v)
  if (length(cases) < 2 || length(controls) < 2) return(NULL)
  thr <- sort(unique(score_A), decreasing = TRUE)
  tibble(FPR = sapply(thr, function(t) mean(score_A[controls] >= t)),
         TPR = sapply(thr, function(t) mean(score_A[cases] >= t)),
         label = sprintf("%d-yr AUC=%.3f", ROC_YR[i], armA$AUC[i])) %>%
    bind_rows(tibble(FPR = 0, TPR = 0), ., tibble(FPR = 1, TPR = 1))
}))
if (is.null(roc_df) || nrow(roc_df) == 0) {
  log_msg("WARNING: not enough cases/controls at any ROC_YR horizon -- writing placeholder ROC plot.")
  p_roc <- ggplot() + labs(title = "GSE44001 time-dependent ROC -- insufficient cases/controls") + theme_void()
} else {
  roc_df$label <- factor(roc_df$label, levels = unique(roc_df$label))
  p_roc <- ggplot(roc_df, aes(FPR, TPR, color = label)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
    geom_line(linewidth = 1) +
    scale_color_manual(values = c("#E66100", "#5D3A9B", "#009E73")[seq_along(levels(roc_df$label))]) +
    scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
    scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
    labs(x = "1 - Specificity", y = "Sensitivity", color = NULL,
         title = "Time-Dependent ROC -- GSE44001", subtitle = "Fixed TCGA coefficients, DFS endpoint") +
    theme_classic(base_size = 12) +
    theme(legend.position = c(0.66, 0.18), legend.background = element_rect(fill = "white", color = "grey80"))
}
ggsave(roc_out, p_roc, width = 5.5, height = 5)
log_msg("ROC -> %s", roc_out)

# ============================================================================
# 6. SUMMARY
# ============================================================================
log_msg("=== SUMMARY: GSE44001 external validation (Illumina DASL, DFS) ===")
log_msg("n=%d events=%d", nrow(dat), sum(dat$DFS.event))
log_msg("Arm A fixed-beta (PRIMARY): HR=%.2f [%.2f,%.2f] p=%.4g  C=%.3f",
        armA$HR, armA$HR_lo, armA$HR_hi, armA$p, armA$cindex)
log_msg("Arm B zscore-transfer:      HR=%.2f p=%.4g  C=%.3f", armB$HR, armB$p, armB$cindex)
log_msg("Arm C refit apparent:       HR=%.2f p=%.4g  C=%.3f", armC$HR, armC$p, armC$cindex)
log_msg("Arm C refit 10-fold CV:                      C=%.3f", cv_cindex)
log_msg("Direction concordance vs TCGA: %d/%d genes", sum(coef_tbl$direction_concordant), nrow(coef_tbl))
log_msg("NOTE: endpoint mismatch (OS->DFS) and platform mismatch (RNA-seq VST -> Illumina DASL) both apply -- read as a sensitivity analysis, not a like-for-like OS validation.")
log_msg("=== STAGE E.4 COMPLETE ===")
boot$finalize()
