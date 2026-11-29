## Stage D — Multivariate Cox on LASSO-selected genes (INTERMEDIATE model).
##
## Inputs (registry, not the reference's literal paths):
##   vst_batch_corrected, survival_table (.rds), lasso_signature
##
## Outputs:
##   multivariate_model_full        (models/multivariate_cox_full.rds — coxph object)
##   multivariate_coefficients_full (tables/multivariate_coef_full.tsv — HR, CI, p, C-index)
##   multivariate_forest_full       (figures/modeling/multivariate_forest_full.pdf)
##
## This is the INTERMEDIATE model on all LASSO-selected genes — reduced_model
## (next) refits the p<0.05 subset as the CANONICAL published signature.
##
## Standalone : Rscript scripts/04_prognostic_modeling/03_multivariate_cox.R
## Snakemake  : workflow/rules/stage_d_modeling.smk -> multivariate_full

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

vst_path   <- boot$IN("vst_batch_corrected")
surv_path  <- boot$IN("survival_table")
lasso_path <- boot$IN("lasso_signature")

model_out  <- boot$OUT("multivariate_model_full")
coef_out   <- boot$OUT("multivariate_coefficients_full")
forest_out <- boot$OUT("multivariate_forest_full")

log_msg("=== Stage D — Multivariate Cox (INTERMEDIATE, all LASSO genes) ===")

# ============================================================================
# 1. LOAD
# ============================================================================
vst  <- readRDS(vst_path)
surv <- as.data.frame(readRDS(surv_path))
lasso_coef <- read_tsv(lasso_path, show_col_types = FALSE)

if (nrow(lasso_coef) == 0)
  stop("LASSO selected 0 genes — cannot fit multivariate Cox. Check Stage D.2.")

selected_genes <- lasso_coef$gene
log_msg(sprintf("LASSO-selected genes (%d): %s", length(selected_genes), paste(selected_genes, collapse = ", ")))

# ============================================================================
# 2. ALIGN
# ============================================================================
shared <- intersect(colnames(vst), surv$sample_id)
log_msg(sprintf("Shared samples: %d", length(shared)))

vst  <- vst[, shared, drop = FALSE]
surv <- surv[match(shared, surv$sample_id), ]
stopifnot(identical(colnames(vst), surv$sample_id))

missing_genes <- setdiff(selected_genes, rownames(vst))
if (length(missing_genes) > 0) {
  log_msg(sprintf("WARNING: %d selected genes absent from VST, dropping: %s",
                  length(missing_genes), paste(missing_genes, collapse = ", ")))
  selected_genes <- intersect(selected_genes, rownames(vst))
}
if (length(selected_genes) == 0) stop("No LASSO-selected genes found in VST matrix")

n_events <- sum(surv$OS.event == 1, na.rm = TRUE)
epv <- n_events / length(selected_genes)
log_msg(sprintf("Events=%d  Genes=%d  EPV=%.1f", n_events, length(selected_genes), epv))
if (epv < 5)
  log_msg(sprintf("WARNING: EPV=%.1f < 5 — interpret multivariate results cautiously", epv))

expr_df <- as.data.frame(t(vst[selected_genes, , drop = FALSE]))
cox_data <- cbind(surv %>% select(sample_id, OS.time, OS.event), expr_df)

# ============================================================================
# 3. FIT
# ============================================================================
surv_obj <- Surv(time = cox_data$OS.time, event = cox_data$OS.event)
formula_str <- paste("surv_obj ~", paste(paste0("`", selected_genes, "`"), collapse = " + "))
log_msg(sprintf("Fitting: %s", formula_str))

fit <- tryCatch(
  coxph(as.formula(formula_str), data = cox_data, ties = "efron"),
  error = function(e) stop(sprintf("coxph failed: %s", conditionMessage(e)))
)

s <- summary(fit)
cindex    <- s$concordance["C"]
cindex_se <- s$concordance["se(C)"]
log_msg(sprintf("C-index: %.3f (SE=%.3f)", cindex, cindex_se))
log_msg(sprintf("Global LRT p-value: %.4g", s$logtest["pvalue"]))
log_msg(sprintf("Global Wald p-value: %.4g", s$waldtest["pvalue"]))
log_msg(sprintf("Global Score p-value: %.4g", s$sctest["pvalue"]))

# ============================================================================
# 4. COEFFICIENT TABLE
# ============================================================================
coef_df <- as.data.frame(s$conf.int) %>%
  rownames_to_column("term") %>%
  rename(HR = `exp(coef)`, HR_lo = `lower .95`, HR_hi = `upper .95`)

wald_df <- as.data.frame(s$coefficients) %>%
  rownames_to_column("term") %>%
  select(term, coef, `se(coef)`, z = `z`, p = `Pr(>|z|)`)

coef_tbl <- coef_df %>%
  left_join(wald_df, by = "term") %>%
  mutate(
    gene      = gsub("`", "", term),
    n_samples = fit$n,
    n_events  = fit$nevent,
    cindex    = round(cindex, 4),
    direction = ifelse(HR > 1, "risky", "protective")
  ) %>%
  select(gene, HR, HR_lo, HR_hi, coef, `se(coef)`, z, p, n_samples, n_events, cindex, direction)

log_msg("Multivariate Cox coefficients:")
for (i in seq_len(nrow(coef_tbl)))
  log_msg(sprintf("  %-10s  HR=%.2f [%.2f, %.2f]  p=%.4g  %s",
                  coef_tbl$gene[i], coef_tbl$HR[i], coef_tbl$HR_lo[i], coef_tbl$HR_hi[i],
                  coef_tbl$p[i], coef_tbl$direction[i]))

n_sig <- sum(coef_tbl$p < 0.05, na.rm = TRUE)
log_msg(sprintf("Genes with p<0.05 in multivariate model: %d / %d (these form the reduced/canonical signature next)",
                n_sig, nrow(coef_tbl)))

# ============================================================================
# 5. SAVE
# ============================================================================
saveRDS(fit, model_out)
log_msg(sprintf("coxph model RDS -> %s", model_out))

write_tsv(coef_tbl, coef_out)
log_msg(sprintf("Coefficient table -> %s", coef_out))

# ============================================================================
# 6. FOREST PLOT
# ============================================================================
plot_df <- coef_tbl %>%
  filter(is.finite(HR), is.finite(HR_lo), is.finite(HR_hi)) %>%
  mutate(gene = factor(gene, levels = rev(gene)))

p_forest <- ggplot(plot_df, aes(x = HR, y = gene, color = direction)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = HR_lo, xmax = HR_hi), height = 0.25, linewidth = 0.7) +
  geom_point(size = 3) +
  scale_color_manual(values = c(risky = "#D55E00", protective = "#0072B2"), na.translate = FALSE) +
  scale_x_log10() +
  labs(x = "Hazard Ratio (log scale)", y = NULL, color = "Effect",
       title = sprintf("Multivariate Cox (%d genes, C-index=%.3f)", nrow(plot_df), cindex),
       subtitle = sprintf("n=%d, events=%d, EPV=%.1f", fit$n, fit$nevent, fit$nevent / length(selected_genes))) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom")

ggsave(forest_out, p_forest, width = 6, height = max(3, 0.35 * nrow(plot_df) + 2))
log_msg(sprintf("Forest plot -> %s", forest_out))

log_msg("=== DONE ===")
boot$finalize()
