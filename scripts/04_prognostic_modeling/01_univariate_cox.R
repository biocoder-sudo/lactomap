## Stage D — Univariate Cox screening on the biology-driven candidate pool.
##
## Fits one Cox proportional-hazards model per biology_pool gene against OS,
## before LASSO — 96 correlated genes is too many/unstable for LASSO alone at
## this sample size without first narrowing to genes with at least a marginal
## individual survival association.
##
## Inputs (registry, not the reference's literal paths):
##   vst_batch_corrected  (not vst_matrix — same substitution as WGCNA/Stage C)
##   survival_table       (.rds here, not the reference's .csv)
##   biology_pool
##
## Outputs:
##   univariate_cox.tsv  — all pool genes: HR, 95% CI, p, padj (BH), direction,
##                          annotated with in_hypoxia/in_lactylation/wgcna_module
##   uni_cox_forest.pdf  — forest plot of significant genes (or top-20 by p)
##
## Standalone : Rscript scripts/04_prognostic_modeling/01_univariate_cox.R
## Snakemake  : workflow/rules/stage_d_modeling.smk -> univariate_cox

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
  library(tidyr)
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
pool_path <- boot$IN("biology_pool")

table_out  <- boot$OUT("univariate_cox")
forest_out <- boot$OUT("uni_cox_forest")

p_thresh <- boot$PAR("survival", "univariate_p_threshold", default = 0.05)

log_msg("=== Stage D — Univariate Cox screening ===")
log_msg(sprintf("Univariate p-threshold: %.3f", p_thresh))

# ============================================================================
# 1. LOAD + ALIGN
# ============================================================================
vst <- readRDS(vst_path)
log_msg(sprintf("VST: %d genes x %d samples", nrow(vst), ncol(vst)))

surv <- readRDS(surv_path)
surv <- as.data.frame(surv)
log_msg(sprintf("Survival: %d patients", nrow(surv)))

pool <- read_tsv(pool_path, show_col_types = FALSE)
log_msg(sprintf("Biology pool: %d genes", nrow(pool)))

shared_samples <- intersect(colnames(vst), surv$sample_id)
log_msg(sprintf("Samples in both VST and survival table: %d", length(shared_samples)))
if (length(shared_samples) < 50)
  stop("Too few shared samples to fit Cox models")

vst  <- vst[, shared_samples, drop = FALSE]
surv <- surv[match(shared_samples, surv$sample_id), ]
stopifnot(identical(colnames(vst), surv$sample_id))

pool_genes <- intersect(pool$gene, rownames(vst))
log_msg(sprintf("Biology-pool genes present in VST: %d / %d", length(pool_genes), nrow(pool)))
if (length(pool_genes) < 5)
  stop("Too few biology-pool genes present in VST to screen")

n_events <- sum(surv$OS.event == 1, na.rm = TRUE)
log_msg(sprintf("Events / total: %d / %d (event rate %.1f%%)",
                n_events, nrow(surv), 100 * n_events / nrow(surv)))

# ============================================================================
# 2. PER-GENE COX
# ============================================================================
log_msg(sprintf("Fitting univariate Cox models for %d genes...", length(pool_genes)))
surv_obj <- Surv(time = surv$OS.time, event = surv$OS.event)

fit_one <- function(gene) {
  x <- as.numeric(vst[gene, ])
  if (sd(x, na.rm = TRUE) < 1e-8) {
    return(tibble(gene = gene, HR = NA_real_, HR_lo = NA_real_, HR_hi = NA_real_,
                  coef = NA_real_, se = NA_real_, z = NA_real_, p = NA_real_,
                  n = sum(!is.na(x)), n_events = NA_integer_, note = "zero_variance"))
  }
  fit <- tryCatch(coxph(surv_obj ~ x), error = function(e) NULL, warning = function(w) NULL)
  if (is.null(fit) || is.null(fit$coefficients) || !is.finite(fit$coefficients[1])) {
    return(tibble(gene = gene, HR = NA_real_, HR_lo = NA_real_, HR_hi = NA_real_,
                  coef = NA_real_, se = NA_real_, z = NA_real_, p = NA_real_,
                  n = sum(!is.na(x)), n_events = NA_integer_, note = "fit_failed"))
  }
  s <- summary(fit)
  ci <- s$conf.int[1, , drop = TRUE]
  cf <- s$coefficients[1, , drop = TRUE]
  tibble(
    gene = gene,
    HR = unname(ci["exp(coef)"]), HR_lo = unname(ci["lower .95"]), HR_hi = unname(ci["upper .95"]),
    coef = unname(cf["coef"]), se = unname(cf["se(coef)"]), z = unname(cf["z"]), p = unname(cf["Pr(>|z|)"]),
    n = fit$n, n_events = fit$nevent, note = ""
  )
}

uni_cox <- bind_rows(lapply(pool_genes, fit_one))

uni_cox$padj <- p.adjust(uni_cox$p, method = "BH")
uni_cox$significant <- !is.na(uni_cox$p) & uni_cox$p < p_thresh
uni_cox$direction <- dplyr::case_when(
  is.na(uni_cox$HR) ~ NA_character_,
  uni_cox$HR > 1     ~ "risky",
  uni_cox$HR < 1     ~ "protective",
  TRUE               ~ "neutral"
)

pool_anno <- pool %>% select(gene, in_hypoxia, hypoxia_sources, in_lactylation,
                             lactylation_categories, wgcna_module)
uni_cox <- uni_cox %>% left_join(pool_anno, by = "gene") %>% arrange(p)

dir.create(dirname(table_out), recursive = TRUE, showWarnings = FALSE)
write_tsv(uni_cox, table_out)
log_msg(sprintf("Univariate Cox table -> %s", table_out))

# ============================================================================
# 3. SUMMARY
# ============================================================================
n_sig   <- sum(uni_cox$significant, na.rm = TRUE)
n_fdr05 <- sum(!is.na(uni_cox$padj) & uni_cox$padj < 0.05)
log_msg("--- Univariate Cox summary ---")
log_msg(sprintf("  Genes screened  : %d", nrow(uni_cox)))
log_msg(sprintf("  p < %.3f        : %d (%.1f%%)", p_thresh, n_sig, 100 * n_sig / nrow(uni_cox)))
log_msg(sprintf("  FDR < 0.05 (BH) : %d", n_fdr05))
if (n_sig > 0) {
  sig_df <- uni_cox %>% filter(significant) %>% arrange(p) %>% head(15)
  log_msg("  Top significant genes (p<threshold):")
  for (i in seq_len(nrow(sig_df)))
    log_msg(sprintf("    %-10s  HR=%.2f [%.2f, %.2f]  p=%.4g  %s  module=%s",
                    sig_df$gene[i], sig_df$HR[i], sig_df$HR_lo[i], sig_df$HR_hi[i],
                    sig_df$p[i], sig_df$direction[i], sig_df$wgcna_module[i]))
}

# ============================================================================
# 4. FOREST PLOT
# ============================================================================
plot_df <- uni_cox %>% filter(!is.na(HR), is.finite(HR_lo), is.finite(HR_hi))
if (n_sig > 0) {
  plot_df <- plot_df %>% filter(significant) %>% arrange(p)
} else {
  log_msg("No genes significant at threshold -- plotting top 20 by p-value")
  plot_df <- plot_df %>% arrange(p) %>% head(20)
}
if (nrow(plot_df) > 30) plot_df <- plot_df %>% head(30)
plot_df$gene <- factor(plot_df$gene, levels = rev(plot_df$gene))

log_msg(sprintf("Generating forest plot for %d genes...", nrow(plot_df)))
p_forest <- ggplot(plot_df, aes(x = HR, y = gene, color = direction)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = HR_lo, xmax = HR_hi), height = 0.25, linewidth = 0.6) +
  geom_point(size = 2.2) +
  scale_color_manual(values = c(risky = "#D55E00", protective = "#0072B2"), na.translate = FALSE) +
  scale_x_log10() +
  labs(x = "Hazard Ratio (log scale)", y = NULL, color = "Effect",
       title = sprintf("Univariate Cox: %d genes (%s)", nrow(plot_df),
                       if (n_sig > 0) sprintf("p<%.3f", p_thresh) else "top-20 by p")) +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom")

dir.create(dirname(forest_out), recursive = TRUE, showWarnings = FALSE)
ggsave(forest_out, p_forest, width = 6, height = max(3, 0.22 * nrow(plot_df) + 1.5))
log_msg(sprintf("Forest plot -> %s", forest_out))

log_msg("=== DONE ===")
boot$finalize()
