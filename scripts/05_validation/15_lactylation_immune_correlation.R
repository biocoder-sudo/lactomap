## Stage E.15 — Lactylation-associated transcriptional score vs the
## established high-risk immune phenotype.
##
## GOAL: test whether the curated 21-gene lactylation-associated
## transcriptional program is associated with the risk score and the
## immune/TME landscape already characterized elsewhere in Stage E (ssGSEA,
## ESTIMATE, CYT, TLS, APM, checkpoint expression, hypoxia/Warburg).
##
## NAMING, DELIBERATE: the score below is called `lactylation_associated_score`,
## never "lactylation score" alone. It is mean transcriptional activity of a
## curated 21-gene writer/eraser/reader/substrate panel (VST z-scores) -- NOT
## a biochemical measurement of protein/histone lactylation (that needs
## mass-spec or pan-Kla/site-specific antibody assays this project doesn't
## have). Every output column/table/plot below keeps the "_associated_"
## qualifier for the same reason the TLS module calls its scores
## "TLS-associated transcriptional activity" rather than "TLS score".
##
## GENE SET: read from the `lactylation_genes` registry artifact (Stage A,
## 21 genes, every PMID individually verified -- see
## scripts/01_data_acquisition/06_compile_lactylation_genes.R) rather than
## hardcoded here a second time, since this is a Stage E script reading a
## Stage A artifact forward through the DAG (no circular-dependency risk,
## unlike the Stage B/Stage D situation documented in 07_preprocess_geo.R).
## One alias resolved: the curated table's PKM2 (the literature/protein-
## isoform name most lactylation papers use) is not itself an HGNC gene
## symbol -- the VST matrix carries it under PKM (pyruvate kinase, of which
## M2 is one splice isoform). Verified directly: PKM present, PKM2 absent,
## in vst_batch_corrected's rownames. Same alias-resolution pattern as
## CAVIN3/PRKCDBP in 07_preprocess_geo.R.
##
## SCORING: mean_zscore(vst, genes) -- identical recipe to hypoxia_score /
## warburg_score (09_mechanism_immune_correlation.R) and the APM/TLS module
## scores: z-score each gene across samples (VST, batch-corrected), then
## average across the panel per sample. Gene coverage (21/21 expected after
## the PKM2->PKM alias) is logged explicitly, listing any genuinely missing
## gene by name -- never silently dropped.
##
## CORRELATION FAMILY, DELIBERATE DESIGN CHOICE: unlike apm_immune_correlation
## (BH-corrected per-module, 12-measure families) or
## tls_immune_landscape_correlation/tls_mechanistic_correlation (split into a
## 10-measure and a 3-measure family), this script computes ONE score
## against ONE combined 24-measure family (continuous risk_score + 12
## ssGSEA cell types + CYT_score + ImmuneScore + 3 TLS signatures + 3 APM
## modules + CD276 + hypoxia_score + warburg_score), BH-corrected together
## as a single family -- per explicit user instruction ("BH-FDR correction
## across the complete predefined correlation family"). There being only one
## score here (not APM's 3 modules or TLS's 3 signatures) makes a single
## family the natural choice anyway.
##
## CD276/B7-H3: pulled directly from vst_batch_corrected (raw per-sample VST
## expression, not z-scored -- Spearman rho is invariant to monotonic
## rescaling so this doesn't matter for the correlation, and matches how
## checkpoint_expression.tsv reports it). NOT read from checkpoint_expression
## .tsv, which only carries High/Low group-level summary stats, not a
## per-sample vector.
##
## Reuses everything already on disk (immune_ssgsea, tme_phenotype,
## estimate_scores, tls_scores, apm_scores, hypoxia_score, warburg_score,
## patient_strata_full) -- nothing recomputed except the new lactylation
## score itself. Same soft-optional placeholder guard as tls_analysis /
## apm_analysis for estimate_scores/tme_phenotype (ESTIMATE is a soft
## dependency elsewhere in this pipeline).
##
## Inputs (registry):  vst_batch_corrected, lactylation_genes,
##                      patient_strata_full, immune_ssgsea, tme_phenotype,
##                      estimate_scores, tls_scores, apm_scores,
##                      hypoxia_score, warburg_score
## Outputs (registry):  lactylation_scores, lactylation_group_comparison,
##                       lactylation_immune_correlation, lactylation_boxplot,
##                       lactylation_correlation_plot
##
## Standalone : Rscript scripts/05_validation/15_lactylation_immune_correlation.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> lactylation_immune_correlation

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

log_msg("=== Stage E.15 — Lactylation-associated score vs immune/TME landscape ===")
log_msg("NOTE: lactylation_associated_score is a transcriptional proxy (21-gene curated panel), not a biochemical lactylation measurement.")

vst_path      <- boot$IN("vst_batch_corrected")
lactgenes_path <- boot$IN("lactylation_genes")
strata_path   <- boot$IN("patient_strata_full")
ssgsea_path   <- boot$IN("immune_ssgsea")
tme_path      <- boot$IN("tme_phenotype")
estimate_path <- boot$IN("estimate_scores")
tls_path      <- boot$IN("tls_scores")
apm_path      <- boot$IN("apm_scores")
hypoxia_path  <- boot$IN("hypoxia_score")
warburg_path  <- boot$IN("warburg_score")

scores_out    <- boot$OUT("lactylation_scores")
group_out     <- boot$OUT("lactylation_group_comparison")
corr_out      <- boot$OUT("lactylation_immune_correlation")
box_out       <- boot$OUT("lactylation_boxplot")
lolliplot_out <- boot$OUT("lactylation_correlation_plot")

padj_cut <- boot$PAR("validation", "enrichment", "pvalue_cutoff", default = 0.05)

# ============================================================================
# 0. LOAD (reuse everything possible; compute nothing already on disk)
# ============================================================================
vst      <- readRDS(vst_path)
lact_tbl <- read_tsv(lactgenes_path, show_col_types = FALSE)
strata   <- read_tsv(strata_path, show_col_types = FALSE)
ssgsea   <- read_tsv(ssgsea_path, show_col_types = FALSE)
tme      <- read_tsv(tme_path, show_col_types = FALSE)
estimate <- read_tsv(estimate_path, show_col_types = FALSE)
tls      <- read_tsv(tls_path, show_col_types = FALSE)
apm      <- read_tsv(apm_path, show_col_types = FALSE)
hypoxia  <- read_tsv(hypoxia_path, show_col_types = FALSE)
warburg  <- read_tsv(warburg_path, show_col_types = FALSE)

is_estimate_placeholder <- "note" %in% colnames(estimate) || nrow(estimate) == 0
is_tme_placeholder      <- "note" %in% colnames(tme) || nrow(tme) == 0
if (is_estimate_placeholder || is_tme_placeholder) {
  log_msg("ESTIMATE and/or tme_phenotype are placeholders (upstream soft-optional dependency not available) -- this analysis needs ImmuneScore/CYT_score, cannot proceed. Writing placeholder outputs.")
  placeholder_note <- "NOT AVAILABLE: blocked by an upstream placeholder (estimate_scores.tsv and/or tme_phenotype.tsv) -- see those files' note columns, fix the upstream gap, then rerun tme_phenotype and this rule."
  write_tsv(tibble(note = placeholder_note), scores_out)
  write_tsv(tibble(note = placeholder_note), group_out)
  write_tsv(tibble(note = placeholder_note), corr_out)
  placeholder_plot <- ggplot() + theme_void() + annotate("text", x = 0, y = 0, label = placeholder_note, size = 3.5) + xlim(-1, 1) + ylim(-1, 1)
  ggsave(box_out, placeholder_plot, width = 6, height = 4)
  ggsave(lolliplot_out, placeholder_plot, width = 6, height = 4)
  log_msg("=== STAGE E.15 COMPLETE (placeholder) ===")
  boot$finalize()
  quit(save = "no", status = 0)
}

shared <- Reduce(intersect, list(colnames(vst), strata$sample_id, ssgsea$sample_id,
                                  tme$sample_id, estimate$sample_id, tls$sample_id,
                                  apm$sample_id, hypoxia$sample_id, warburg$sample_id))
vst      <- vst[, shared, drop = FALSE]
strata   <- strata[match(shared, strata$sample_id), ]
ssgsea   <- ssgsea[match(shared, ssgsea$sample_id), ]
tme      <- tme[match(shared, tme$sample_id), ]
estimate <- estimate[match(shared, estimate$sample_id), ]
tls      <- tls[match(shared, tls$sample_id), ]
apm      <- apm[match(shared, apm$sample_id), ]
hypoxia  <- hypoxia[match(shared, hypoxia$sample_id), ]
warburg  <- warburg[match(shared, warburg$sample_id), ]
log_msg("Samples (VST ∩ strata ∩ ssGSEA ∩ tme_phenotype ∩ ESTIMATE ∩ TLS ∩ APM ∩ hypoxia ∩ warburg): %d", length(shared))

# ============================================================================
# 1. LACTYLATION-ASSOCIATED SCORE -- mean per-gene z-score over the curated
#    21-gene panel (VST, batch-corrected)
# ============================================================================
LACT_GENES_CURATED <- lact_tbl$gene
GENE_ALIASES <- c(PKM2 = "PKM")  # literature/isoform name -> HGNC symbol used in VST rownames
resolve_symbol <- function(g) if (g %in% names(GENE_ALIASES)) GENE_ALIASES[[g]] else g
LACT_GENES <- vapply(LACT_GENES_CURATED, resolve_symbol, character(1), USE.NAMES = FALSE)

present <- intersect(LACT_GENES, rownames(vst))
missing <- setdiff(LACT_GENES, rownames(vst))
log_msg("=== Lactylation-associated gene panel coverage ===")
log_msg("  %d/%d genes present in VST", length(present), length(LACT_GENES))
if (length(missing) > 0) {
  log_msg("  MISSING (%d): %s", length(missing), paste(missing, collapse = ", "))
} else {
  log_msg("  All genes present (PKM2 resolved to HGNC symbol PKM).")
}

mean_zscore <- function(mat, genes) {
  present <- intersect(genes, rownames(mat))
  sub <- mat[present, , drop = FALSE]
  z <- t(scale(t(sub)))
  colMeans(z, na.rm = TRUE)
}

lact_score <- mean_zscore(vst, LACT_GENES)

lact_df <- tibble(sample_id = shared) %>%
  mutate(lactylation_associated_score = unname(lact_score[sample_id])) %>%
  left_join(strata %>% select(sample_id, risk_group, risk_score), by = "sample_id")

write_tsv(lact_df, scores_out)
log_msg("Lactylation-associated scores -> %s", scores_out)

# ============================================================================
# 2. HIGH VS LOW RISK GROUP (Wilcoxon + rank-biserial effect size)
# ============================================================================
log_msg("=== Section 2: lactylation_associated_score, High vs Low risk group (Wilcoxon) ===")

rank_biserial <- function(hi, lo) {
  wt <- wilcox.test(hi, lo)
  ## POSITIVE = High > Low (see 12_tls_analysis.R for the sign-convention derivation).
  (2 * as.numeric(wt$statistic)) / (length(hi) * length(lo)) - 1
}

hi <- lact_df$lactylation_associated_score[lact_df$risk_group == "High"]
lo <- lact_df$lactylation_associated_score[lact_df$risk_group == "Low"]
wt <- wilcox.test(hi, lo)

group_tests <- tibble(
  measure = "lactylation_associated_score",
  n_High = sum(!is.na(hi)), n_Low = sum(!is.na(lo)),
  median_High = median(hi, na.rm = TRUE), median_Low = median(lo, na.rm = TRUE),
  IQR_High = IQR(hi, na.rm = TRUE), IQR_Low = IQR(lo, na.rm = TRUE),
  direction = ifelse(median_High > median_Low, "High > Low", "High < Low"),
  pval = wt$p.value,
  rank_biserial_r = rank_biserial(hi, lo)
) %>% mutate(padj = p.adjust(pval, method = "BH"))

write_tsv(group_tests, group_out)
log_msg("High-vs-Low comparison -> %s", group_out)
r <- group_tests[1, ]
star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
log_msg("  %s  median_High=%+.3f  median_Low=%+.3f  p=%.4g  r_rb=%+.3f %s",
        r$direction, r$median_High, r$median_Low, r$pval, r$rank_biserial_r, star)

# ============================================================================
# 3. COMPLETE CORRELATION FAMILY (Spearman; ONE BH-FDR family, 24 measures)
# ============================================================================
log_msg("=== Section 3: lactylation_associated_score vs complete correlate family (Spearman) ===")

cd276_expr <- vst["CD276", shared]

corr_input <- lact_df %>%
  select(sample_id, lactylation_associated_score, risk_score) %>%
  left_join(ssgsea %>% select(sample_id, CD8_T_cells, CD4_T_cells, Tregs, B_cells, NK_cells,
                               M1_Macrophages, M2_Macrophages, Dendritic_cells, Neutrophils,
                               Mast_cells, Monocytes, MDSC), by = "sample_id") %>%
  left_join(tme %>% select(sample_id, CYT_score), by = "sample_id") %>%
  left_join(estimate %>% select(sample_id, immune_score), by = "sample_id") %>%
  left_join(tls %>% select(sample_id, cabrita_chemokine_12, cabrita_9gene, cxcl13), by = "sample_id") %>%
  left_join(apm %>% select(sample_id, apm_mhc1, apm_mhc2, apm_ifn), by = "sample_id") %>%
  left_join(hypoxia %>% select(sample_id, hypoxia_score), by = "sample_id") %>%
  left_join(warburg %>% select(sample_id, warburg_score), by = "sample_id") %>%
  mutate(CD276 = unname(cd276_expr[sample_id]))

CATEGORY <- c(
  risk_score = "Risk score",
  CD8_T_cells = "ssGSEA immune", CD4_T_cells = "ssGSEA immune", Tregs = "ssGSEA immune",
  B_cells = "ssGSEA immune", NK_cells = "ssGSEA immune", M1_Macrophages = "ssGSEA immune",
  M2_Macrophages = "ssGSEA immune", Dendritic_cells = "ssGSEA immune", Neutrophils = "ssGSEA immune",
  Mast_cells = "ssGSEA immune", Monocytes = "ssGSEA immune", MDSC = "ssGSEA immune",
  CYT_score = "TME composite", immune_score = "TME composite",
  cabrita_chemokine_12 = "TLS", cabrita_9gene = "TLS", cxcl13 = "TLS",
  apm_mhc1 = "APM", apm_mhc2 = "APM", apm_ifn = "APM",
  CD276 = "Checkpoint", hypoxia_score = "Mechanism", warburg_score = "Mechanism"
)
CORRELATES <- setdiff(colnames(corr_input), c("sample_id", "lactylation_associated_score"))
stopifnot(all(CORRELATES %in% names(CATEGORY)))
log_msg("Correlation family size: %d measures (1 BH-FDR family)", length(CORRELATES))

corr_results <- lapply(CORRELATES, function(m) {
  ok <- complete.cases(corr_input$lactylation_associated_score, corr_input[[m]])
  ct <- suppressWarnings(cor.test(corr_input$lactylation_associated_score[ok], corr_input[[m]][ok], method = "spearman"))
  tibble(measure = m, category = CATEGORY[[m]], rho = unname(ct$estimate), pval = ct$p.value, n = sum(ok))
}) %>% bind_rows() %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  arrange(pval)

write_tsv(corr_results, corr_out)
log_msg("Correlation family -> %s", corr_out)
for (i in seq_len(nrow(corr_results))) {
  r <- corr_results[i, ]
  star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
  log_msg("  %-22s [%-14s] rho=%+.3f  p=%.4g  padj=%.4g %s", r$measure, r$category, r$rho, r$pval, r$padj, star)
}
log_msg("Significant at FDR < %.2f: %d / %d", padj_cut, sum(corr_results$padj < padj_cut), nrow(corr_results))

# ============================================================================
# 4. FIGURES
# ============================================================================

## ---- Fig A: High vs Low risk group boxplot ----
p_box <- ggplot(lact_df, aes(x = risk_group, y = lactylation_associated_score, fill = risk_group)) +
  geom_boxplot(outlier.alpha = 0.4, width = 0.5) +
  scale_fill_manual(values = c(High = "#D55E00", Low = "#0072B2")) +
  labs(x = NULL, y = "Lactylation-associated score (mean z-score)",
       title = "Lactylation-Associated Transcriptional Score by Risk Group",
       subtitle = sprintf("21-gene curated panel | TCGA-CESC n=%d | Wilcoxon p=%.3g (padj=%.3g)",
                           length(shared), group_tests$pval, group_tests$padj)) +
  theme_classic(base_size = 11) + theme(legend.position = "none")

ggsave(box_out, p_box, width = 5, height = 5.5)
log_msg("Lactylation boxplot -> %s", box_out)

## ---- Fig B: correlation lollipop plot ----
lolli_df <- corr_results %>%
  mutate(
    sig = padj < padj_cut,
    measure = factor(measure, levels = measure[order(rho)])
  )

p_lolli <- ggplot(lolli_df, aes(x = rho, y = measure)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_segment(aes(x = 0, xend = rho, yend = measure, color = category, alpha = sig), linewidth = 0.8) +
  geom_point(aes(size = -log10(pmax(pval, 1e-10)), color = category, alpha = sig)) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), guide = "none") +
  scale_size_continuous(name = "-log10(p)", range = c(2, 7)) +
  labs(x = "Spearman rho (vs lactylation-associated score)", y = NULL, color = "Category",
       title = "Lactylation-Associated Score: Correlation Landscape",
       subtitle = sprintf("TCGA-CESC n=%d | Spearman | BH-FDR across all %d measures | faded = padj >= %.2f",
                           length(shared), nrow(corr_results), padj_cut)) +
  theme_classic(base_size = 10.5) +
  theme(legend.position = "right", axis.text.y = element_text(size = 8.5))

ggsave(lolliplot_out, p_lolli, width = 8.5, height = 8)
log_msg("Lactylation correlation lollipop plot -> %s", lolliplot_out)

log_msg("=== STAGE E.15 COMPLETE ===")
boot$finalize()
