## Stage D — Reduced Cox model: THE published prognostic signature.
##
## Rationale: the full LASSO-multivariate model has thin EPV and most genes
## don't hold up jointly. Refitting with only the genes that reached p<0.05
## in the full multivariate model (survival.reduced_model_p_threshold) gives
## a smaller, more defensible, more interpretable model — this reduced model,
## not the full LASSO one, is THE canonical published signature.
##
## Inputs (registry, not the reference's literal paths):
##   vst_batch_corrected, survival_table (.rds), multivariate_coefficients_full
##
## Outputs:
##   signature_genes  (models/signature_genes_{version}.tsv — HR/CI/p per gene)
##   final_model      (models/final_model.rds — coxph object)
##   risk_scores      (tables/risk_scores.tsv — per-patient risk score)
##   risk_scores_rds  (models/risk_scores.rds — same, RDS form)
##   patient_strata   (tables/patient_strata.tsv — + risk_group, cutoff)
##   signature_forest (figures/modeling/signature_forest.pdf)
##   km_risk_groups   (figures/modeling/km_risk_groups.pdf)
##   signature_roc    (figures/modeling/signature_roc.pdf — 1/3/5-yr AUC)
##
## Standalone : Rscript scripts/04_prognostic_modeling/07_reduced_model.R
## Snakemake  : workflow/rules/stage_d_modeling.smk -> reduced_model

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
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

vst_path      <- boot$IN("vst_batch_corrected")
surv_path     <- boot$IN("survival_table")
full_coef_path <- boot$IN("multivariate_coefficients_full")

model_out     <- boot$OUT("final_model")
sig_out       <- boot$OUT("signature_genes")
scores_out    <- boot$OUT("risk_scores")
scores_rds_out <- boot$OUT("risk_scores_rds")
strata_out    <- boot$OUT("patient_strata")
forest_out    <- boot$OUT("signature_forest")
km_out        <- boot$OUT("km_risk_groups")
roc_out       <- boot$OUT("signature_roc")

p_thr    <- boot$PAR("survival", "reduced_model_p_threshold", default = 0.05)
strategy <- boot$PAR("survival", "cutoff_strategy", default = "median")

log_msg("=== Stage D — Reduced Cox model (CANONICAL published signature) ===")

# ============================================================================
# 1. SELECT SIGNATURE GENES
# ============================================================================
full_df <- read_tsv(full_coef_path, show_col_types = FALSE)
sig_genes <- full_df %>% filter(!is.na(p), p < p_thr) %>% arrange(p) %>% pull(gene)
log_msg(sprintf("Genes selected (p<%.2f in full model): %d -- %s",
                p_thr, length(sig_genes), paste(sig_genes, collapse = ", ")))
if (length(sig_genes) < 2)
  stop("Fewer than 2 significant genes -- cannot fit reduced model")

vst  <- readRDS(vst_path)
surv <- as.data.frame(readRDS(surv_path))

shared <- intersect(colnames(vst), surv$sample_id)
vst  <- vst[, shared, drop = FALSE]
surv <- surv[match(shared, surv$sample_id), ]
stopifnot(identical(colnames(vst), surv$sample_id))

n_events <- sum(surv$OS.event, na.rm = TRUE)
epv <- n_events / length(sig_genes)
log_msg(sprintf("Events=%d  Genes=%d  EPV=%.1f  (target EPV>=10)", n_events, length(sig_genes), epv))

# ============================================================================
# 2. FIT REDUCED COX MODEL
# ============================================================================
expr_df <- as.data.frame(t(vst[sig_genes, , drop = FALSE]))
cox_data <- cbind(surv %>% select(sample_id, OS.time, OS.event), expr_df)
surv_obj <- Surv(time = cox_data$OS.time, event = cox_data$OS.event)

formula_str <- paste("surv_obj ~", paste(paste0("`", sig_genes, "`"), collapse = " + "))
log_msg(sprintf("Fitting reduced model: %s", formula_str))

fit <- coxph(as.formula(formula_str), data = cox_data, ties = "efron")
s <- summary(fit)

cindex    <- s$concordance["C"]
cindex_se <- s$concordance["se(C)"]
lrt_p     <- s$logtest["pvalue"]
wald_p    <- s$waldtest["pvalue"]

log_msg(sprintf("C-index: %.3f (SE=%.3f)", cindex, cindex_se))
log_msg(sprintf("LRT p-value: %.4g", lrt_p))
log_msg(sprintf("Wald p-value: %.4g", wald_p))

# ============================================================================
# 3. COEFFICIENT TABLE
# ============================================================================
coef_df <- as.data.frame(s$conf.int) %>%
  rownames_to_column("term") %>%
  rename(HR = `exp(coef)`, HR_lo = `lower .95`, HR_hi = `upper .95`)

wald_df <- as.data.frame(s$coefficients) %>%
  rownames_to_column("term") %>%
  select(term, coef, se = `se(coef)`, z, p = `Pr(>|z|)`)

coef_tbl <- coef_df %>%
  left_join(wald_df, by = "term") %>%
  mutate(
    gene      = gsub("`", "", term),
    n_samples = fit$n,
    n_events  = fit$nevent,
    epv       = round(fit$nevent / length(sig_genes), 1),
    cindex    = round(cindex, 4),
    direction = ifelse(HR > 1, "risky", "protective")
  ) %>%
  select(gene, HR, HR_lo, HR_hi, coef, se, z, p, n_samples, n_events, epv, cindex, direction)

log_msg("Reduced model coefficients:")
for (i in seq_len(nrow(coef_tbl)))
  log_msg(sprintf("  %-8s  HR=%.2f [%.2f, %.2f]  p=%.4g  %s",
                  coef_tbl$gene[i], coef_tbl$HR[i], coef_tbl$HR_lo[i], coef_tbl$HR_hi[i],
                  coef_tbl$p[i], coef_tbl$direction[i]))

# ============================================================================
# 4. RISK SCORES
# ============================================================================
beta <- setNames(coef_tbl$coef, coef_tbl$gene)
log_msg("Risk score formula:")
log_msg(sprintf("  Risk = %s", paste(sprintf("(%+.4f x %s)", beta, names(beta)), collapse = " + ")))

expr_sub <- vst[names(beta), , drop = FALSE]
risk_vec <- colSums(beta * expr_sub)

scores_tbl <- tibble(
  sample_id  = names(risk_vec),
  risk_score = as.numeric(risk_vec),
  rank       = rank(risk_vec, ties.method = "average")
) %>% arrange(desc(risk_score))

log_msg(sprintf("Risk scores: n=%d  range=[%.3f, %.3f]  median=%.3f  SD=%.3f",
                length(risk_vec), min(risk_vec), max(risk_vec), median(risk_vec), sd(risk_vec)))

# ============================================================================
# 5. STRATIFY PATIENTS
# ============================================================================
merged <- inner_join(scores_tbl, surv %>% select(sample_id, OS.time, OS.event), by = "sample_id")

cutoff_val <- median(merged$risk_score, na.rm = TRUE)
log_msg(sprintf("Median risk score cutoff: %.6f", cutoff_val))

merged <- merged %>%
  mutate(risk_group = ifelse(risk_score >= cutoff_val, "High", "Low"),
         cutoff = cutoff_val, strategy = strategy, model = "reduced_signature")

n_high  <- sum(merged$risk_group == "High")
n_low   <- sum(merged$risk_group == "Low")
ev_high <- sum(merged$OS.event[merged$risk_group == "High"])
ev_low  <- sum(merged$OS.event[merged$risk_group == "Low"])
log_msg(sprintf("High risk: n=%d, events=%d  |  Low risk: n=%d, events=%d", n_high, ev_high, n_low, ev_low))

surv_strat <- Surv(time = merged$OS.time, event = merged$OS.event)
km_fit  <- survfit(surv_strat ~ risk_group, data = merged)
lr_test <- survdiff(surv_strat ~ risk_group, data = merged)
lr_p    <- pchisq(lr_test$chisq, df = 1, lower.tail = FALSE)

cox_grp     <- coxph(surv_strat ~ risk_group, data = merged)
hr_low_high <- exp(coef(cox_grp))
ci_low_high <- exp(confint(cox_grp))
hr_grp <- 1 / hr_low_high
ci_grp <- rev(1 / ci_low_high)

log_msg(sprintf("Log-rank: chi2=%.2f  p=%.4g", lr_test$chisq, lr_p))
log_msg(sprintf("High-vs-Low HR=%.2f [%.2f, %.2f]  p=%.4g",
                hr_grp, ci_grp[1], ci_grp[2], summary(cox_grp)$coefficients[1, "Pr(>|z|)"]))

# ============================================================================
# 6. SAVE TABLES
# ============================================================================
saveRDS(fit, model_out)
log_msg(sprintf("Reduced Cox model RDS -> %s", model_out))

write_tsv(coef_tbl, sig_out)
log_msg(sprintf("Signature genes table -> %s", sig_out))

write_tsv(scores_tbl, scores_out)
log_msg(sprintf("Risk scores (tsv) -> %s (%d rows)", scores_out, nrow(scores_tbl)))

saveRDS(scores_tbl, scores_rds_out)
log_msg(sprintf("Risk scores (rds) -> %s", scores_rds_out))

write_tsv(merged, strata_out)
log_msg(sprintf("Patient strata -> %s", strata_out))

# ============================================================================
# 7. FOREST PLOT
# ============================================================================
plot_df <- coef_tbl %>% mutate(gene = factor(gene, levels = rev(gene)))

p_forest <- ggplot(plot_df, aes(x = HR, y = gene, color = direction)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = HR_lo, xmax = HR_hi), orientation = "y", width = 0.18, linewidth = 0.8) +
  geom_point(size = 4) +
  scale_color_manual(values = c(risky = "#D55E00", protective = "#0072B2")) +
  scale_x_log10() +
  geom_text(aes(x = HR_hi * 1.05, label = sprintf("HR=%.2f [%.2f-%.2f]\np=%.4g", HR, HR_lo, HR_hi, p)),
            hjust = 0, size = 3, color = "grey20", lineheight = 0.9) +
  expand_limits(x = max(plot_df$HR_hi) * 1.9) +
  labs(x = "Hazard Ratio (log scale)", y = NULL, color = "Effect",
       title = "Reduced Cox Model -- Published Prognostic Signature",
       subtitle = sprintf("n=%d  events=%d  EPV=%.1f  C-index=%.3f (LRT p=%.4g)",
                          fit$n, fit$nevent, epv, cindex, lrt_p)) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 12, face = "bold"))

ggsave(forest_out, p_forest, width = 7, height = 3.5)
log_msg(sprintf("Forest plot -> %s", forest_out))

# ============================================================================
# 8. KAPLAN-MEIER PLOT
# ============================================================================
km_tidy <- function(km_obj) {
  ss <- summary(km_obj)
  tibble(time = ss$time, surv = ss$surv, lower = ss$lower, upper = ss$upper,
         strata = sub("risk_group=", "", as.character(ss$strata)))
}

km_df <- km_tidy(km_fit)
t0 <- km_df %>% group_by(strata) %>% slice(1) %>%
  mutate(time = 0, surv = 1, lower = 1, upper = 1)
km_df <- bind_rows(t0, km_df) %>% arrange(strata, time)

pval_label <- if (lr_p < 0.001) "p < 0.001" else sprintf("p = %.4f", lr_p)

p_km <- ggplot(km_df, aes(x = time, y = surv, color = strata, fill = strata)) +
  geom_step(linewidth = 1.0) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.12, color = NA) +
  scale_color_manual(
    values = c("High" = "#D55E00", "Low" = "#0072B2"),
    labels = c("High" = sprintf("High risk (n=%d, events=%d)", n_high, ev_high),
               "Low"  = sprintf("Low risk  (n=%d, events=%d)", n_low, ev_low))
  ) +
  scale_fill_manual(values = c("High" = "#D55E00", "Low" = "#0072B2"), guide = "none") +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent_format(accuracy = 1)) +
  annotate("text", x = max(km_df$time) * 0.50, y = 0.88,
           label = paste("Log-rank\n", pval_label), hjust = 0, size = 3.8, fontface = "italic") +
  annotate("text", x = max(km_df$time) * 0.50, y = 0.76,
           label = sprintf("HR = %.2f\n[%.2f, %.2f]", hr_grp, ci_grp[1], ci_grp[2]), hjust = 0, size = 3.8) +
  labs(x = "Time (days)", y = "Overall Survival Probability", color = "Risk group",
       title = sprintf("Kaplan-Meier -- Risk Score (%s)", paste(sig_genes, collapse = " + ")),
       subtitle = sprintf("TCGA-CESC  n=%d  events=%d  EPV=%.1f  C-index=%.3f", fit$n, fit$nevent, epv, cindex)) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", legend.text = element_text(size = 9))

ggsave(km_out, p_km, width = 7, height = 5.5)
log_msg(sprintf("KM plot -> %s", km_out))

# ============================================================================
# 9. TIME-DEPENDENT ROC (1, 3, 5 years)
# ============================================================================
has_timeroc <- requireNamespace("timeROC", quietly = TRUE)
if (has_timeroc) {
  library(timeROC)
  times_yr  <- c(1, 3, 5)
  times_day <- times_yr * 365.25

  roc_res <- timeROC(T = merged$OS.time, delta = merged$OS.event, marker = merged$risk_score,
                      cause = 1, times = times_day, iid = TRUE)

  auc_df <- tibble(year = times_yr, AUC = as.numeric(roc_res$AUC), time = times_day)
  log_msg("Time-dependent AUC (timeROC):")
  for (i in seq_len(nrow(auc_df))) log_msg(sprintf("  %d-year AUC: %.3f", auc_df$year[i], auc_df$AUC[i]))

  roc_plot_list <- lapply(seq_along(times_day), function(i) {
    tibble(FPR = as.numeric(roc_res$FP[, i]), TPR = as.numeric(roc_res$TP[, i]),
           year = times_yr[i], AUC = round(auc_df$AUC[i], 3),
           label = sprintf("%d-yr AUC=%.3f", times_yr[i], auc_df$AUC[i]))
  })
  roc_df <- bind_rows(roc_plot_list)
  roc_df$label <- factor(roc_df$label, levels = unique(roc_df$label[order(roc_df$year)]))
} else {
  log_msg("timeROC not installed -- using native cumulative/dynamic AUC implementation")

  td_auc <- function(time, event, marker, t0) {
    cases    <- which(event == 1 & time <= t0)
    controls <- which(time  > t0)
    if (length(cases) < 2 || length(controls) < 2) return(NA_real_)
    concordant <- sum(outer(marker[cases], marker[controls], ">")) +
                  0.5 * sum(outer(marker[cases], marker[controls], "=="))
    concordant / (length(cases) * length(controls))
  }
  td_roc_df <- function(time, event, marker, t0, yr) {
    cases    <- which(event == 1 & time <= t0)
    controls <- which(time  > t0)
    if (length(cases) < 2 || length(controls) < 2) return(NULL)
    thresholds <- sort(unique(marker), decreasing = TRUE)
    tpr <- sapply(thresholds, function(th) mean(marker[cases]    >= th))
    fpr <- sapply(thresholds, function(th) mean(marker[controls] >= th))
    auc <- td_auc(time, event, marker, t0)
    bind_rows(tibble(FPR = 0, TPR = 0), tibble(FPR = fpr, TPR = tpr), tibble(FPR = 1, TPR = 1)) %>%
      mutate(label = sprintf("%d-yr AUC=%.3f", yr, auc))
  }

  times_yr  <- c(1, 3, 5)
  times_day <- times_yr * 365.25
  auc_vals  <- sapply(times_day, function(t) td_auc(merged$OS.time, merged$OS.event, merged$risk_score, t))
  log_msg("Time-dependent AUC (cumulative/dynamic):")
  for (i in seq_along(times_yr)) log_msg(sprintf("  %d-year AUC: %.3f", times_yr[i], auc_vals[i]))

  roc_df <- bind_rows(lapply(seq_along(times_day), function(i)
    td_roc_df(merged$OS.time, merged$OS.event, merged$risk_score, times_day[i], times_yr[i])))
  roc_df$label <- factor(roc_df$label, levels = unique(roc_df$label))
}

pal_roc <- c("#E66100", "#5D3A9B", "#009E73")
p_roc <- ggplot(roc_df, aes(x = FPR, y = TPR, color = label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.5) +
  geom_line(linewidth = 0.9) +
  scale_color_manual(values = setNames(pal_roc, levels(roc_df$label))) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)", color = NULL,
       title = "Time-Dependent ROC -- Risk Score", subtitle = "TCGA-CESC internal validation") +
  theme_classic(base_size = 12) +
  theme(legend.position = c(0.68, 0.18), legend.background = element_rect(fill = "white", color = "grey80"))

ggsave(roc_out, p_roc, width = 5.5, height = 5)
log_msg(sprintf("ROC plot -> %s", roc_out))

# ============================================================================
# 10. SUMMARY
# ============================================================================
log_msg("=== REDUCED MODEL SUMMARY ===")
log_msg(sprintf("Signature: %s", paste(sig_genes, collapse = " + ")))
log_msg(sprintf("C-index:   %.3f +/- %.3f", cindex, cindex_se))
log_msg(sprintf("LRT p:     %.4g", lrt_p))
log_msg(sprintf("EPV:       %.1f  (%d events / %d genes)", epv, fit$nevent, length(sig_genes)))
log_msg(sprintf("Cutoff:    %.6f (median risk score, reproducible)", cutoff_val))
log_msg(sprintf("Log-rank:  chi2=%.2f  p=%.4g", lr_test$chisq, lr_p))
log_msg(sprintf("HR:        %.2f [%.2f, %.2f]  (High vs Low)", hr_grp, ci_grp[1], ci_grp[2]))
log_msg("=== DONE ===")

boot$finalize()
