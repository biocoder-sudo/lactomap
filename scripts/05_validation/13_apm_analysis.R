## Stage E.14 — Antigen Presentation Machinery (APM) score analysis.
##
## Added 2026-08-13, closing a reference gap identified during a full
## cross-check of LactoMap_rerun's scripts/05_validation/20_apm_analysis.R.
## APM downregulation is a well-established immune evasion mechanism in HPV+
## cervical cancer specifically (HPV E5/E7 are documented suppressors of
## MHC-I and STAT1/IFN-gamma signaling), so this closes a real, biologically
## grounded gap rather than an arbitrary one.
##
## Three functional modules scored (mean per-gene z-score, VST):
##   apm_mhc1 -- MHC class I pathway (9 genes: HLA-A/B/C, B2M, TAP1, TAP2,
##               TAPBP, PSMB8, PSMB9) -- primary CD8 T-cell antigen
##               presentation machinery.
##   apm_mhc2 -- MHC class II pathway (9 genes: HLA-DRA, HLA-DRB1, HLA-DQA1,
##               HLA-DQB1, HLA-DPA1, HLA-DPB1, HLA-DMA, HLA-DMB, CD74) --
##               CD4 T-cell / antigen-presenting-cell function.
##   apm_ifn  -- IFN-gamma signaling (5 genes: STAT1, IRF1, IFNG, JAK1, JAK2)
##               -- the upstream inducer of MHC-I upregulation.
## These are canonical, textbook antigen-presentation-pathway gene sets (not
## a disputed/ambiguous published "signature" the way the TLS gene sets
## were) -- no citation-verification issue here, carried over from the
## reference unmodified.
##
## Adaptations from the reference:
##   - Reuses patient_strata_full for risk_group/risk_score/OS.time/OS.event
##     (already carries all four columns -- no separate survival_table read
##     needed, matching the pattern established in 10_tme_phenotype.R) and
##     immune_ssgsea for the 12 ssGSEA cell types -- nothing recomputed.
##   - Adds an explicit continuous risk_score correlation table for all 3
##     modules (apm_risk_score_correlation), not just the reference's ad hoc
##     2-module scatter figure -- matches the binary-AND-continuous testing
##     convention used everywhere else in this replica's Stage E (CYT,
##     hypoxia/Warburg, TLS all get both).
##   - Gene-expression heatmap and immune-correlation heatmap use plain
##     ggplot2 (geom_tile / bubble chart) instead of the reference's
##     ComplexHeatmap -- reuses the exact heatmap pattern already built in
##     11_methylation_analysis.R and the bubble-chart pattern from
##     09_mechanism_immune_correlation.R / 12_tls_analysis.R, so this runs
##     under r-survival (survival+survminer for the KM figure) with NO env
##     changes needed -- avoids adding ComplexHeatmap/circlize to a second
##     env for one script.
##   - BH correction: group comparison and risk_score correlation each
##     correct across their own 3-module family; immune correlation
##     corrects within each module's 12-measure family (matching the
##     per-mechanism convention used throughout Stage E).
##
## Inputs (registry):  vst_batch_corrected, patient_strata_full, immune_ssgsea
## Outputs (registry):  apm_scores, apm_group_comparison,
##                       apm_risk_score_correlation, apm_immune_correlation,
##                       apm_violin, apm_gene_heatmap, apm_immune_corr_plot,
##                       apm_survival_plot
##
## Standalone : Rscript scripts/05_validation/13_apm_analysis.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> apm_analysis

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
  library(survival)
  library(survminer)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

log_msg("=== Stage E.14 — Antigen Presentation Machinery (APM) score analysis ===")

vst_path    <- boot$IN("vst_batch_corrected")
strata_path <- boot$IN("patient_strata_full")
ssgsea_path <- boot$IN("immune_ssgsea")

scores_out    <- boot$OUT("apm_scores")
group_out     <- boot$OUT("apm_group_comparison")
riskcorr_out  <- boot$OUT("apm_risk_score_correlation")
immunecorr_out <- boot$OUT("apm_immune_correlation")
violin_out    <- boot$OUT("apm_violin")
heatmap_out   <- boot$OUT("apm_gene_heatmap")
corrplot_out  <- boot$OUT("apm_immune_corr_plot")
survplot_out  <- boot$OUT("apm_survival_plot")

padj_cut <- boot$PAR("validation", "enrichment", "pvalue_cutoff", default = 0.05)

vst    <- readRDS(vst_path)
strata <- read_tsv(strata_path, show_col_types = FALSE)
ssgsea <- read_tsv(ssgsea_path, show_col_types = FALSE)

shared <- Reduce(intersect, list(colnames(vst), strata$sample_id, ssgsea$sample_id))
vst    <- vst[, shared, drop = FALSE]
strata <- strata[match(shared, strata$sample_id), ]
ssgsea <- ssgsea[match(shared, ssgsea$sample_id), ]
stopifnot(identical(colnames(vst), strata$sample_id), identical(strata$sample_id, ssgsea$sample_id))
log_msg("Samples (VST ∩ strata ∩ ssGSEA): %d", length(shared))

# ============================================================================
# 1. APM SCORES -- canonical antigen-presentation gene sets, mean z-score
# ============================================================================
APM_SETS <- list(
  apm_mhc1 = c("HLA-A","HLA-B","HLA-C","B2M","TAP1","TAP2","TAPBP","PSMB8","PSMB9"),
  apm_mhc2 = c("HLA-DRA","HLA-DRB1","HLA-DQA1","HLA-DQB1","HLA-DPA1","HLA-DPB1","HLA-DMA","HLA-DMB","CD74"),
  apm_ifn  = c("STAT1","IRF1","IFNG","JAK1","JAK2")
)
APM_LABELS <- c(apm_mhc1 = "MHC Class I (9 genes)", apm_mhc2 = "MHC Class II (9 genes)", apm_ifn = "IFN-gamma Signaling (5 genes)")

mean_zscore <- function(mat, genes) {
  present <- intersect(genes, rownames(mat))
  sub <- mat[present, , drop = FALSE]
  z <- t(scale(t(sub)))
  colMeans(z, na.rm = TRUE)
}

log_msg("=== APM gene set coverage ===")
apm_score_list <- list()
for (nm in names(APM_SETS)) {
  full_set <- APM_SETS[[nm]]
  present  <- intersect(full_set, rownames(vst))
  missing  <- setdiff(full_set, present)
  log_msg("  %-10s %d/%d present%s", nm, length(present), length(full_set),
          if (length(missing) > 0) sprintf("  (missing: %s)", paste(missing, collapse = ", ")) else "")
  apm_score_list[[nm]] <- mean_zscore(vst, full_set)
}

apm_df <- tibble(sample_id = shared) %>%
  mutate(
    apm_mhc1 = unname(apm_score_list$apm_mhc1[sample_id]),
    apm_mhc2 = unname(apm_score_list$apm_mhc2[sample_id]),
    apm_ifn  = unname(apm_score_list$apm_ifn[sample_id])
  ) %>%
  left_join(strata %>% select(sample_id, risk_group, risk_score, OS.time, OS.event), by = "sample_id")

write_tsv(apm_df %>% select(sample_id, risk_group, risk_score, apm_mhc1, apm_mhc2, apm_ifn), scores_out)
log_msg("APM scores -> %s", scores_out)

APM_MODULES <- c("apm_mhc1", "apm_mhc2", "apm_ifn")

# ============================================================================
# 2. HIGH VS LOW RISK GROUP (Wilcoxon)
# ============================================================================
log_msg("=== Section 2: APM modules, High vs Low risk group (Wilcoxon) ===")

group_tests <- lapply(APM_MODULES, function(m) {
  hi <- apm_df[[m]][apm_df$risk_group == "High"]
  lo <- apm_df[[m]][apm_df$risk_group == "Low"]
  wt <- wilcox.test(hi, lo)
  tibble(module = m, n_High = sum(!is.na(hi)), n_Low = sum(!is.na(lo)),
         median_High = median(hi, na.rm = TRUE), median_Low = median(lo, na.rm = TRUE),
         direction = ifelse(median(hi, na.rm=TRUE) > median(lo, na.rm=TRUE), "High > Low", "High < Low"),
         pval = wt$p.value)
}) %>% bind_rows() %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  arrange(pval)

write_tsv(group_tests, group_out)
log_msg("APM High-vs-Low comparison -> %s", group_out)
for (i in seq_len(nrow(group_tests))) {
  r <- group_tests[i, ]
  star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
  log_msg("  %-10s %s  median_High=%+.3f  median_Low=%+.3f  p=%.4g  padj=%.4g %s",
          r$module, r$direction, r$median_High, r$median_Low, r$pval, r$padj, star)
}

# ============================================================================
# 3. CONTINUOUS RISK SCORE (Spearman) -- added beyond the reference's ad hoc
#    2-module scatter figure, matching this replica's binary+continuous
#    testing convention.
# ============================================================================
log_msg("=== Section 3: APM modules vs continuous risk_score (Spearman) ===")

risk_corr <- lapply(APM_MODULES, function(m) {
  ct <- suppressWarnings(cor.test(apm_df$risk_score, apm_df[[m]], method = "spearman"))
  tibble(module = m, rho = unname(ct$estimate), pval = ct$p.value, n = nrow(apm_df))
}) %>% bind_rows() %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  arrange(pval)

write_tsv(risk_corr, riskcorr_out)
log_msg("APM vs risk_score correlation -> %s", riskcorr_out)
for (i in seq_len(nrow(risk_corr))) {
  r <- risk_corr[i, ]
  star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
  log_msg("  %-10s rho=%+.3f  p=%.4g  padj=%.4g %s", r$module, r$rho, r$pval, r$padj, star)
}

# ============================================================================
# 4. IMMUNE-CELL CORRELATIONS (Spearman; BH within each module's 12-measure family)
# ============================================================================
log_msg("=== Section 4: APM modules vs 12 immune cell types (Spearman) ===")

cell_cols <- setdiff(colnames(ssgsea), c("sample_id", "risk_group", "risk_score"))
immune_df <- apm_df %>% left_join(ssgsea %>% select(sample_id, all_of(cell_cols)), by = "sample_id")

immune_corr <- expand.grid(module = APM_MODULES, cell_type = cell_cols, stringsAsFactors = FALSE) %>%
  as_tibble() %>%
  rowwise() %>%
  mutate(
    ct   = list(suppressWarnings(cor.test(immune_df[[module]], immune_df[[cell_type]], method = "spearman"))),
    rho  = unname(ct$estimate), pval = ct$p.value
  ) %>%
  ungroup() %>% select(-ct) %>%
  group_by(module) %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  ungroup() %>%
  arrange(module, pval)

write_tsv(immune_corr, immunecorr_out)
log_msg("APM vs immune-cell correlation -> %s", immunecorr_out)
for (m in APM_MODULES) {
  log_msg("  -- %s --", m)
  sub <- immune_corr %>% filter(module == m)
  for (i in seq_len(nrow(sub))) {
    r <- sub[i, ]
    star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
    log_msg("    %-16s rho=%+.3f  p=%.4g  padj=%.4g %s", r$cell_type, r$rho, r$pval, r$padj, star)
  }
}

# ============================================================================
# 5. FIGURES
# ============================================================================

## ---- Fig A: APM module scores by risk group (violin) ----
violin_long <- apm_df %>%
  select(sample_id, risk_group, all_of(APM_MODULES)) %>%
  pivot_longer(all_of(APM_MODULES), names_to = "module", values_to = "score") %>%
  left_join(group_tests %>% select(module, pval, padj), by = "module") %>%
  mutate(
    star = case_when(padj < 0.001 ~ "***", padj < 0.01 ~ "**", padj < 0.05 ~ "*", TRUE ~ "ns"),
    facet_label = sprintf("%s (%s)", APM_LABELS[module], star),
    risk_group = factor(risk_group, levels = c("High", "Low"))
  )

p_violin <- ggplot(violin_long, aes(x = risk_group, y = score, fill = risk_group)) +
  geom_violin(alpha = 0.45, trim = FALSE, color = NA) +
  geom_boxplot(width = 0.17, outlier.size = 0.6, outlier.alpha = 0.4, color = "grey25", fill = "white") +
  facet_wrap(~ facet_label, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c(High = "#D55E00", Low = "#0072B2")) +
  labs(title = "Antigen Presentation Machinery Scores by Risk Group",
       subtitle = sprintf("Mean z-score | Wilcoxon | TCGA-CESC n=%d", length(shared)),
       x = NULL, y = "APM score (mean z-score)") +
  theme_classic(base_size = 11) + theme(legend.position = "bottom", strip.text = element_text(face = "bold", size = 9))

ggsave(violin_out, p_violin, width = 10, height = 4.5)
log_msg("APM violin -> %s", violin_out)

## ---- Fig B: per-gene expression heatmap (geom_tile, ordered by risk group + risk_score) ----
ALL_APM_GENES <- unique(unlist(APM_SETS))
present_genes <- intersect(ALL_APM_GENES, rownames(vst))
vst_z_all <- t(scale(t(vst[present_genes, , drop = FALSE])))
vst_z_cap <- pmin(pmax(vst_z_all, -3), 3)

gene_module <- setNames(rep(NA_character_, length(present_genes)), present_genes)
for (m in names(APM_SETS)) gene_module[intersect(APM_SETS[[m]], present_genes)] <- APM_LABELS[m]

sample_order <- apm_df %>% arrange(risk_group, risk_score) %>% pull(sample_id)

heat_df <- as.data.frame(vst_z_cap) %>%
  rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "sample_id", values_to = "zscore") %>%
  mutate(
    module = gene_module[gene],
    sample_id = factor(sample_id, levels = sample_order),
    gene = factor(gene, levels = rev(present_genes))
  ) %>%
  left_join(apm_df %>% select(sample_id, risk_group), by = "sample_id")

p_heat <- ggplot(heat_df, aes(x = sample_id, y = gene, fill = zscore)) +
  geom_tile() +
  scale_fill_gradientn(colors = colorRampPalette(c("#0072B2", "white", "#D55E00"))(100),
                        limits = c(-3, 3), oob = scales::squish, name = "z-score\n(capped +/-3)") +
  facet_grid(module ~ risk_group, scales = "free", space = "free") +
  labs(title = "APM Gene Expression by Risk Group", subtitle = "Ordered by risk group then risk score | TCGA-CESC", x = NULL, y = NULL) +
  theme_classic(base_size = 8) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = 6.5), strip.text.y = element_text(face = "bold", size = 8, angle = 0),
        strip.text.x = element_text(face = "bold"), panel.spacing = unit(0.6, "mm"))

ggsave(heatmap_out, p_heat, width = 11, height = 7)
log_msg("APM gene heatmap -> %s", heatmap_out)

## ---- Fig C: APM module vs immune cell type bubble chart ----
plot_df <- immune_corr %>%
  mutate(
    module_lab = APM_LABELS[module],
    sig = padj < padj_cut,
    cell_type = factor(cell_type, levels = rev(sort(unique(cell_type))))
  )

p_corr <- ggplot(plot_df, aes(x = module_lab, y = cell_type, size = -log10(pmax(pval, 1e-10)),
                               color = rho, alpha = sig)) +
  geom_point() +
  scale_color_gradient2(low = "#0072B2", mid = "grey90", high = "#D55E00", midpoint = 0, name = "Spearman rho") +
  scale_size_continuous(name = "-log10(p)", range = c(2, 9)) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), guide = "none") +
  labs(x = NULL, y = NULL,
       title = "APM Modules vs Immune Cell Infiltration",
       subtitle = "TCGA-CESC | Spearman | faded = padj >= 0.05 (BH, within each module)") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(size = 9, angle = 15, hjust = 1))

ggsave(corrplot_out, p_corr, width = 6.5, height = 6)
log_msg("APM-immune correlation bubble chart -> %s", corrplot_out)

## ---- Fig D: KM survival by MHC-I score (median split) ----
apm_df <- apm_df %>%
  mutate(mhc1_group = ifelse(apm_mhc1 >= median(apm_mhc1, na.rm = TRUE), "MHC-I High", "MHC-I Low"))

surv_fit <- survfit(Surv(OS.time, OS.event) ~ mhc1_group, data = apm_df)
p_km <- ggsurvplot(
  surv_fit, data = apm_df, pval = TRUE, pval.method = TRUE, conf.int = FALSE,
  risk.table = TRUE, palette = c("#D55E00", "#0072B2"),
  legend.title = "MHC-I score", legend.labs = c("High", "Low"),
  xlab = "Time (days)", ylab = "Overall Survival",
  title = sprintf("Kaplan-Meier by MHC Class I Score (median split, n=%d)", length(shared)),
  ggtheme = theme_classic(base_size = 11), risk.table.height = 0.28
)
ggsave(survplot_out, print(p_km), width = 6.5, height = 6)
log_msg("APM survival plot -> %s", survplot_out)

log_msg("=== STAGE E.14 COMPLETE ===")
boot$finalize()
