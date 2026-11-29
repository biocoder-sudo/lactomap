## Stage E.9 — Immune checkpoint gene expression by risk group.
##
## Added 2026-08-12 to close a gap found while reviewing the reference: this
## replica's immune_infiltration branch (05_immune_infiltration.R) computed
## ssGSEA cell-type infiltration but nothing on immune checkpoint expression,
## unlike LactoMap_rerun's scripts/06_reporting/06_estimate_immune_
## checkpoint.R (sections 6-10), which tests 13 checkpoint genes against its
## risk groups. No acquisition blocker here at all -- it's pure VST expression
## + Wilcoxon + Spearman, the same toolkit already used throughout Stage E, so
## built immediately rather than left as a documented gap (per CLAUDE.md:
## surface reference gaps and address them, don't silently reproduce them).
##
## Why this matters biologically: immune_infiltration found High-risk tumors
## are lymphocyte-DEPLETED across CD8/CD4/Treg/B/DC (all padj<0.05, all lower
## in High). Checkpoint expression answers a distinct question on top of that:
## among whatever T cells ARE present, are they held in check by checkpoint
## signaling (which would argue for checkpoint-inhibitor responsiveness) or
## is checkpoint expression also just depleted along with everything else
## (consistent with a genuinely empty, not actively-suppressed, TME)? PD-L1
## (CD274) is expressed by tumor/myeloid cells, not just T cells, so its
## direction is not automatically implied by the T-cell depletion result.
##
## Checkpoint genes (13, matching the reference exactly): CD274 (PD-L1),
## PDCD1 (PD-1), CTLA4, LAG3, HAVCR2 (TIM-3), TIGIT, CD276 (B7-H3), PDCD1LG2
## (PD-L2), IDO1, IDO2, VSIR (VISTA), BTLA, CD244 (2B4).
##
## Inputs (registry):  vst_batch_corrected, patient_strata_full
## Outputs:             checkpoint_expression (tables/checkpoint_expression.tsv)
##                       checkpoint_boxplot    (figures/validation/checkpoint_boxplot.pdf)
##
## Standalone : Rscript scripts/05_validation/08_immune_checkpoint.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> immune_checkpoint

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

vst_path    <- boot$IN("vst_batch_corrected")
strata_path <- boot$IN("patient_strata_full")

expr_out    <- boot$OUT("checkpoint_expression")
box_out     <- boot$OUT("checkpoint_boxplot")

padj_cut <- boot$PAR("validation", "enrichment", "pvalue_cutoff", default = 0.05)

log_msg("=== Stage E.9 — Immune checkpoint gene expression ===")

vst    <- readRDS(vst_path)
strata <- read_tsv(strata_path, show_col_types = FALSE)

shared <- intersect(colnames(vst), strata$sample_id)
vst    <- vst[, shared, drop = FALSE]
strata <- strata[match(shared, strata$sample_id), ]
stopifnot(identical(colnames(vst), strata$sample_id))
log_msg(sprintf("Samples: %d  (High=%d, Low=%d)", length(shared),
                sum(strata$risk_group == "High"), sum(strata$risk_group == "Low")))

CHECKPOINT_GENES <- c("CD274","PDCD1","CTLA4","LAG3","HAVCR2","TIGIT",
                       "CD276","PDCD1LG2","IDO1","IDO2","VSIR","BTLA","CD244")
GENE_LABELS <- c(
  CD274="PD-L1 (CD274)", PDCD1="PD-1 (PDCD1)", CTLA4="CTLA-4", LAG3="LAG-3",
  HAVCR2="TIM-3 (HAVCR2)", TIGIT="TIGIT", CD276="B7-H3 (CD276)",
  PDCD1LG2="PD-L2 (PDCD1LG2)", IDO1="IDO1", IDO2="IDO2", VSIR="VISTA (VSIR)",
  BTLA="BTLA", CD244="2B4 (CD244)"
)

present <- intersect(CHECKPOINT_GENES, rownames(vst))
log_msg(sprintf("Checkpoint genes present in VST: %d/%d (missing: %s)",
                length(present), length(CHECKPOINT_GENES),
                paste(setdiff(CHECKPOINT_GENES, present), collapse=", ")))

chk_expr <- as.data.frame(t(vst[present, , drop = FALSE])) %>%
  rownames_to_column("sample_id") %>%
  as_tibble() %>%
  left_join(strata %>% select(sample_id, risk_group, risk_score), by = "sample_id")

# ============================================================================
# WILCOXON per gene (High vs Low) + Spearman vs continuous risk_score
# ============================================================================
chk_stats <- lapply(present, function(g) {
  hi <- chk_expr[[g]][chk_expr$risk_group == "High"]
  lo <- chk_expr[[g]][chk_expr$risk_group == "Low"]
  wt <- wilcox.test(hi, lo)
  ct <- suppressWarnings(cor.test(chk_expr$risk_score, chk_expr[[g]], method = "spearman"))
  tibble(gene = g, gene_label = GENE_LABELS[g],
         median_High = median(hi), median_Low = median(lo),
         log2FC = log2((median(hi) + 0.01) / (median(lo) + 0.01)),
         pval = wt$p.value, rho_risk_score = unname(ct$estimate), rho_pval = ct$p.value)
}) %>% bind_rows() %>%
  mutate(padj = p.adjust(pval, method = "BH"),
         direction = ifelse(median_High > median_Low, "up_in_high", "up_in_low")) %>%
  arrange(pval)

write_tsv(chk_stats, expr_out)
log_msg(sprintf("Checkpoint expression table -> %s", expr_out))

log_msg("=== Checkpoint genes: High vs Low risk ===")
for (i in seq_len(nrow(chk_stats))) {
  r <- chk_stats[i, ]
  star <- if (r$pval < 0.001) "***" else if (r$pval < 0.01) "**" else if (r$pval < 0.05) "*" else ""
  log_msg(sprintf("  %-18s High=%.2f  Low=%.2f  log2FC=%+.2f  p=%.4g padj=%.4g %s  rho(risk_score)=%.2f",
                  r$gene_label, r$median_High, r$median_Low, r$log2FC, r$pval, r$padj, star, r$rho_risk_score))
}
n_sig <- sum(chk_stats$padj < padj_cut)
log_msg(sprintf("%d/%d checkpoint genes significant at padj<%.2f", n_sig, nrow(chk_stats), padj_cut))

# ============================================================================
# BOXPLOT — all present checkpoint genes, ordered by p-value
# ============================================================================
plot_df <- chk_expr %>%
  pivot_longer(cols = all_of(present), names_to = "gene", values_to = "expr") %>%
  left_join(chk_stats %>% select(gene, gene_label, pval, padj), by = "gene") %>%
  mutate(
    star = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**", pval < 0.05 ~ "*", TRUE ~ "ns"),
    gene_label = factor(sprintf("%s (%s)", gene_label, star),
                         levels = sprintf("%s (%s)", chk_stats$gene_label,
                                          case_when(chk_stats$pval < 0.001 ~ "***", chk_stats$pval < 0.01 ~ "**",
                                                    chk_stats$pval < 0.05 ~ "*", TRUE ~ "ns"))),
    risk_group = factor(risk_group, levels = c("High", "Low"))
  )

p_box <- ggplot(plot_df, aes(x = risk_group, y = expr, fill = risk_group)) +
  geom_boxplot(outlier.alpha = 0.4, width = 0.6) +
  facet_wrap(~ gene_label, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = c(High = "#D55E00", Low = "#0072B2")) +
  labs(x = NULL, y = "Expression (VST)",
       title = "Immune Checkpoint Gene Expression by Risk Group",
       subtitle = "TCGA-CESC | full 13-gene signature risk group | panels ordered by p-value") +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom", strip.text = element_text(size = 7.5))

ggsave(box_out, p_box, width = 14, height = max(6, 2.4 * ceiling(length(present) / 5)))
log_msg(sprintf("Checkpoint boxplot -> %s", box_out))

log_msg("=== STAGE E.9 COMPLETE ===")
boot$finalize()
