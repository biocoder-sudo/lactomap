## Stage D — LASSO-penalized Cox feature selection on uni-Cox survivors.
##
## Inputs (registry, not the reference's literal paths):
##   vst_batch_corrected, survival_table (.rds), univariate_cox
##
## Outputs:
##   lasso_model     (models/lasso_model.rds — cv.glmnet object)
##   lasso_signature (tables/lasso_signature.tsv — selected genes + coefficients)
##   lasso_cv_curve  (figures/modeling/lasso_cv_curve.pdf)
##
## Config: survival.lasso.{nfolds, type_measure, lambda_rule},
##         survival.univariate_p_threshold
##
## Standalone : Rscript scripts/04_prognostic_modeling/02_lasso_selection.R
## Snakemake  : workflow/rules/stage_d_modeling.smk -> lasso_selection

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
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

vst_path  <- boot$IN("vst_batch_corrected")
surv_path <- boot$IN("survival_table")
uni_path  <- boot$IN("univariate_cox")

model_out <- boot$OUT("lasso_model")
sig_out   <- boot$OUT("lasso_signature")
cv_out    <- boot$OUT("lasso_cv_curve")

nfolds    <- boot$PAR("survival", "lasso", "nfolds",        default = 10L)
type_meas <- boot$PAR("survival", "lasso", "type_measure",  default = "deviance")
lam_rule  <- boot$PAR("survival", "lasso", "lambda_rule",   default = "lambda.1se")
uni_p_thr <- boot$PAR("survival", "univariate_p_threshold", default = 0.05)

log_msg("=== Stage D — LASSO Cox feature selection ===")
log_msg(sprintf("Config: nfolds=%d  type_measure=%s  lambda_rule=%s", nfolds, type_meas, lam_rule))

# ============================================================================
# 1. LOAD + ALIGN
# ============================================================================
vst <- readRDS(vst_path)
surv <- as.data.frame(readRDS(surv_path))
uni_cox <- read_tsv(uni_path, show_col_types = FALSE)

sig_genes <- uni_cox %>% filter(!is.na(p), p < uni_p_thr) %>% pull(gene)
log_msg(sprintf("Uni-Cox significant genes (p<%.3f): %d", uni_p_thr, length(sig_genes)))

shared <- intersect(colnames(vst), surv$sample_id)
log_msg(sprintf("Shared samples (VST ∩ survival): %d", length(shared)))
if (length(shared) < 50) stop("Too few shared samples for LASSO fitting")

vst  <- vst[, shared, drop = FALSE]
surv <- surv[match(shared, surv$sample_id), ]
stopifnot(identical(colnames(vst), surv$sample_id))

lasso_genes <- intersect(sig_genes, rownames(vst))
log_msg(sprintf("Genes available in VST for LASSO: %d / %d", length(lasso_genes), length(sig_genes)))
if (length(lasso_genes) < 2)
  stop("Fewer than 2 LASSO candidate genes — check VST matrix row names")

n_events <- sum(surv$OS.event == 1, na.rm = TRUE)
log_msg(sprintf("Events / total: %d / %d (EPV ~ %.1f per LASSO variable)",
                n_events, nrow(surv), n_events / length(lasso_genes)))

# ============================================================================
# 2. PREPARE MATRICES
# ============================================================================
x <- t(vst[lasso_genes, , drop = FALSE])
x <- scale(x)
y <- Surv(time = surv$OS.time, event = surv$OS.event)
log_msg(sprintf("LASSO matrix: %d samples x %d genes", nrow(x), ncol(x)))

# ============================================================================
# 3. CROSS-VALIDATED LASSO COX
# ============================================================================
log_msg(sprintf("Running cv.glmnet (Cox, nfolds=%d, alpha=1, seed=%d)...", nfolds, boot$SEED))
set.seed(boot$SEED)
cv_fit <- cv.glmnet(
  x = x, y = y, family = "cox", alpha = 1,
  nfolds = nfolds, type.measure = type_meas, standardize = FALSE
)

lambda_val <- cv_fit[[lam_rule]]
log_msg(sprintf("lambda.min = %.6f  |  lambda.1se = %.6f", cv_fit$lambda.min, cv_fit$lambda.1se))
log_msg(sprintf("Selected lambda (%s) = %.6f", lam_rule, lambda_val))

# ============================================================================
# 4. EXTRACT SELECTED GENES
# ============================================================================
coef_mat  <- coef(cv_fit, s = lambda_val)
coef_vals <- as.numeric(coef_mat)
names(coef_vals) <- rownames(coef_mat)
selected <- names(coef_vals)[coef_vals != 0]
log_msg(sprintf("Genes selected by LASSO (%s): %d", lam_rule, length(selected)))

if (length(selected) == 0) {
  log_msg("LASSO selected 0 genes -- falling back to lambda.min")
  lambda_val <- cv_fit$lambda.min
  coef_mat   <- coef(cv_fit, s = lambda_val)
  coef_vals  <- as.numeric(coef_mat)
  names(coef_vals) <- rownames(coef_mat)
  selected   <- names(coef_vals)[coef_vals != 0]
  log_msg(sprintf("Genes selected at lambda.min: %d", length(selected)))
}

coef_tbl <- tibble(gene = selected, lasso_coef = coef_vals[selected]) %>%
  left_join(uni_cox %>% select(gene, HR, HR_lo, HR_hi, p, padj, direction, wgcna_module),
            by = "gene") %>%
  arrange(desc(abs(lasso_coef)))

log_msg("Selected genes and LASSO coefficients:")
for (i in seq_len(nrow(coef_tbl)))
  log_msg(sprintf("  %-10s  lasso_coef=% .4f  HR=%.2f [%.2f,%.2f]  p=%.4g  module=%s",
                  coef_tbl$gene[i], coef_tbl$lasso_coef[i],
                  coef_tbl$HR[i], coef_tbl$HR_lo[i], coef_tbl$HR_hi[i],
                  coef_tbl$p[i], coef_tbl$wgcna_module[i]))

# ============================================================================
# 5. SAVE
# ============================================================================
saveRDS(cv_fit, model_out)
log_msg(sprintf("cv.glmnet model RDS -> %s", model_out))

write_tsv(coef_tbl, sig_out)
log_msg(sprintf("LASSO signature table -> %s", sig_out))

# ============================================================================
# 6. CV CURVE PLOT
# ============================================================================
cv_df <- tibble(log_lambda = log(cv_fit$lambda), cvm = cv_fit$cvm,
                cvsd = cv_fit$cvsd, nzero = cv_fit$nzero)
log_lambda_min <- log(cv_fit$lambda.min)
log_lambda_1se <- log(cv_fit$lambda.1se)

p_cv <- ggplot(cv_df, aes(x = log_lambda, y = cvm)) +
  geom_ribbon(aes(ymin = cvm - cvsd, ymax = cvm + cvsd), fill = "grey80", alpha = 0.5) +
  geom_line(color = "steelblue", linewidth = 0.8) +
  geom_vline(xintercept = log_lambda_min, linetype = "dashed", color = "tomato", linewidth = 0.7) +
  geom_vline(xintercept = log_lambda_1se, linetype = "dotted", color = "darkorange", linewidth = 0.7) +
  annotate("text", x = log_lambda_min, y = max(cv_df$cvm), label = "lambda.min",
           hjust = -0.1, color = "tomato", size = 3) +
  annotate("text", x = log_lambda_1se, y = max(cv_df$cvm) * 0.97, label = "lambda.1se",
           hjust = -0.1, color = "darkorange", size = 3) +
  labs(x = "log(lambda)",
       y = sprintf("Partial likelihood deviance (%d-fold CV)", nfolds),
       title = sprintf("LASSO Cox CV -- %d genes selected at %s", length(selected), lam_rule)) +
  theme_classic(base_size = 11)

ggsave(cv_out, p_cv, width = 6, height = 4)
log_msg(sprintf("CV curve -> %s", cv_out))

log_msg("=== DONE ===")
boot$finalize()
