## scRNA Tier 2, step 2 — Subtype-level metabolic/lactylation/checkpoint
## profiling (GSE171894).
##
## Crosses Tier 2.1's functional subtype labels (CD8 Naive/Effector/
## Exhausted, NK CD56bright/CD56dim, Macrophage M1-like/M2-TAM) against
## Tier 1's per-cell scores (13-gene risk score, Hypoxia/Warburg/Lactylation
## UCell, checkpoint expression) to test three specific, user-posed
## hypotheses:
##   CD8:     is hypoxia/Warburg/lactylation enriched in Exhausted_CD8 vs
##            Naive_CD8/Effector_CD8?
##   NK:      does the metabolic/lactylation program differ CD56bright vs
##            CD56dim?
##   Myeloid (HIGHEST PRIORITY): is hypoxia/Warburg/lactylation concentrated
##            in M2_TAM specifically, not myeloid cells generally? If so,
##            the bulk-level hypoxia/Warburg/lactylation-vs-immune-depletion
##            correlation (09_mechanism_immune_correlation.R,
##            15_lactylation_immune_correlation.R) gets a concrete cellular
##            anchor -- a specific population, not a diffuse tissue average.
##
## ROBUSTNESS CARRIED THROUGH, NOT HIDDEN: 04_subclustering.R's argmax
## produced 3 weak/near-tied cluster calls, confirmed in that script's own
## log (winning z-score negative or margin over the runner-up near zero):
## CD8 cluster 3 (Exhausted_CD8 vs Effector_CD8 essentially tied, margin
## 0.01), NK cluster 0 (winning CD56bright z=-0.04, below population
## average), Macrophage cluster 2 (winning M2_TAM z=-0.42, also below
## average). CLUSTER_ROBUSTNESS below is hardcoded FROM those already-
## verified log values (not re-derived here -- re-running UCell/argmax
## inside this script would duplicate 04_subclustering.R's own logic for no
## benefit). Hypothesis tests run on the FULL assigned population per
## subtype (not filtered) as requested; every descriptive row is tagged
## Robust/Ambiguous by what fraction of its cells come from an ambiguous
## cluster, so a reader can judge each result's footing.
##
## Formal significance tests are scoped to EXACTLY what was asked --
## Hypoxia_UCell/Warburg_UCell/Lactylation_UCell, pairwise Wilcoxon per
## compartment, BH-corrected within each compartment's own family. The
## descriptive table additionally reports risk_score_13gene and checkpoint
## gene expression per subtype (also requested), but those are NOT put
## through significance testing here -- descriptive only, since the 3 posed
## hypotheses don't ask for them.
##
## Inputs (registry): scrna_scores_percell, scrna_subcluster_cd8,
##                     scrna_subcluster_nk, scrna_subcluster_macrophage
## Outputs (registry): scrna_subtype_metabolic_scores,
##                      scrna_subtype_metabolic_tests,
##                      scrna_subtype_metabolic_plot
##
## Standalone : Rscript scripts/07_scrna/05_subtype_metabolic_analysis.R
## Snakemake  : workflow/rules/stage_scrna.smk -> scrna_subtype_metabolic_analysis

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
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

log_msg("=== scRNA Tier 2.2 — Subtype-level metabolic/lactylation/checkpoint profiling ===")

percell_path <- boot$IN("scrna_scores_percell")
cd8_path     <- boot$IN("scrna_subcluster_cd8")
nk_path      <- boot$IN("scrna_subcluster_nk")
mac_path     <- boot$IN("scrna_subcluster_macrophage")

scores_out <- boot$OUT("scrna_subtype_metabolic_scores")
tests_out  <- boot$OUT("scrna_subtype_metabolic_tests")
plot_out   <- boot$OUT("scrna_subtype_metabolic_plot")

## Hardcoded from 04_subclustering.R's already-logged, already-verified
## per-cluster diagnostics (2026-08-14 run) -- see header for the criterion
## (winning z-score <= 0, or margin over runner-up < ~0.15 => Ambiguous).
CLUSTER_ROBUSTNESS <- tribble(
  ~compartment,           ~seurat_clusters, ~robustness,
  "CD8_T",                "0",              "Robust",
  "CD8_T",                "1",              "Robust",
  "CD8_T",                "2",              "Robust",
  "CD8_T",                "3",              "Ambiguous",
  "CD8_T",                "4",              "Robust",
  "CD8_T",                "5",              "Robust",
  "NK",                   "0",              "Ambiguous",
  "NK",                   "1",              "Robust",
  "NK",                   "2",              "Robust",
  "NK",                   "3",              "Robust",
  "Macrophage_Monocyte",  "0",              "Robust",
  "Macrophage_Monocyte",  "1",              "Robust",
  "Macrophage_Monocyte",  "2",              "Ambiguous",
  "Macrophage_Monocyte",  "3",              "Robust"
)

# ============================================================================
# 1. LOAD + COMBINE
# ============================================================================
percell <- read_tsv(percell_path, show_col_types = FALSE)
chk_cols <- grep("_expr$", colnames(percell), value = TRUE)
log_msg(sprintf("Per-cell scores loaded: %d cells. Checkpoint columns detected: %s", nrow(percell), paste(chk_cols, collapse = ", ")))

extract_subtype <- function(path, compartment) {
  seu <- readRDS(path)
  if (is.null(seu)) {
    log_msg(sprintf("  %s: NULL object (was skipped in subclustering) -- excluded.", compartment))
    return(tibble(cell_barcode = character(0), compartment = character(0),
                   seurat_clusters = character(0), subtype = character(0)))
  }
  tibble(cell_barcode = colnames(seu), compartment = compartment,
         seurat_clusters = as.character(seu$seurat_clusters), subtype = seu$subtype)
}

subtypes <- bind_rows(
  extract_subtype(cd8_path, "CD8_T"),
  extract_subtype(nk_path, "NK"),
  extract_subtype(mac_path, "Macrophage_Monocyte")
) %>% left_join(CLUSTER_ROBUSTNESS, by = c("compartment", "seurat_clusters"))
log_msg(sprintf("Subtype labels loaded: %d cells across %d compartments", nrow(subtypes), n_distinct(subtypes$compartment)))

combined <- percell %>% inner_join(subtypes, by = "cell_barcode")
log_msg(sprintf("Combined (per-cell scores x subtype): %d cells", nrow(combined)))

MEASURES <- c("risk_score_13gene", "Hypoxia_UCell", "Warburg_UCell", "Lactylation_UCell", chk_cols)
HYPOTHESIS_MEASURES <- c("Hypoxia_UCell", "Warburg_UCell", "Lactylation_UCell")

# ============================================================================
# 2. DESCRIPTIVE SCORES PER SUBTYPE (all requested measures, robustness tagged)
# ============================================================================
subtype_summary <- combined %>%
  group_by(compartment, subtype) %>%
  summarise(
    n_cells = n(),
    n_cells_ambiguous_cluster = sum(robustness == "Ambiguous"),
    pct_ambiguous = 100 * mean(robustness == "Ambiguous"),
    across(all_of(MEASURES), mean, .names = "mean_{.col}"),
    .groups = "drop"
  ) %>%
  mutate(robustness_tag = ifelse(pct_ambiguous > 50, "Ambiguous-majority", "Robust-majority")) %>%
  arrange(compartment, desc(n_cells))

write_tsv(subtype_summary, scores_out)
log_msg(sprintf("Subtype metabolic/checkpoint scores -> %s", scores_out))
for (i in seq_len(nrow(subtype_summary))) {
  r <- subtype_summary[i, ]
  log_msg(sprintf("  %-22s %-14s n=%-5d (%.0f%% ambiguous-cluster cells, %s)  risk=%.3f  Hypoxia=%.3f  Warburg=%.3f  Lactylation=%.3f",
                  r$compartment, r$subtype, r$n_cells, r$pct_ambiguous, r$robustness_tag,
                  r$mean_risk_score_13gene, r$mean_Hypoxia_UCell, r$mean_Warburg_UCell, r$mean_Lactylation_UCell))
}

# ============================================================================
# 3. HYPOTHESIS TESTS (Hypoxia/Warburg/Lactylation only, pairwise, per compartment)
# ============================================================================
## Direction is based on MEAN, not median -- consistency fix (2026-08-14,
## same root cause as 06_cd8_exhaustion_validation.R/07_cd8_checkpoint_
## signature_analysis.R): a median-based ifelse() silently defaults to
## "group_b > group_a" on any tie, which is wrong when medians are actually
## equal. No row in this script's own output happened to hit a tie, but the
## bug is in the shared logic, not the specific data -- fixed here too so
## all three Tier-2 hypothesis-testing scripts use the same, correct method.
run_wilcoxon <- function(df, group_a, group_b, measure, compartment) {
  a <- df[[measure]][df$subtype == group_a]
  b <- df[[measure]][df$subtype == group_b]
  wt <- wilcox.test(a, b)
  tibble(compartment = compartment, group_a = group_a, group_b = group_b, measure = measure,
         n_a = length(a), n_b = length(b),
         mean_a = mean(a), mean_b = mean(b), median_a = median(a), median_b = median(b),
         direction = ifelse(mean(a) > mean(b), sprintf("%s > %s", group_a, group_b), sprintf("%s > %s", group_b, group_a)),
         pval = wt$p.value)
}

test_results <- list()

## --- CD8: Exhausted vs Naive, Exhausted vs Effector ---
cd8_df <- combined %>% filter(compartment == "CD8_T")
for (m in HYPOTHESIS_MEASURES) {
  test_results[[length(test_results) + 1]] <- run_wilcoxon(cd8_df, "Exhausted_CD8", "Naive_CD8", m, "CD8_T")
  test_results[[length(test_results) + 1]] <- run_wilcoxon(cd8_df, "Exhausted_CD8", "Effector_CD8", m, "CD8_T")
}

## --- NK: CD56dim vs CD56bright ---
nk_df <- combined %>% filter(compartment == "NK")
for (m in HYPOTHESIS_MEASURES)
  test_results[[length(test_results) + 1]] <- run_wilcoxon(nk_df, "CD56dim_NK", "CD56bright_NK", m, "NK")

## --- Myeloid (HIGHEST PRIORITY): M2_TAM vs M1_like ---
mac_df <- combined %>% filter(compartment == "Macrophage_Monocyte")
for (m in HYPOTHESIS_MEASURES)
  test_results[[length(test_results) + 1]] <- run_wilcoxon(mac_df, "M2_TAM", "M1_like", m, "Macrophage_Monocyte")

test_tbl <- bind_rows(test_results) %>%
  group_by(compartment) %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  ungroup() %>%
  select(compartment, group_a, group_b, measure, n_a, n_b, mean_a, mean_b, median_a, median_b, direction, pval, padj) %>%
  arrange(compartment, padj)

write_tsv(test_tbl, tests_out)
log_msg(sprintf("Hypothesis tests -> %s", tests_out))
for (i in seq_len(nrow(test_tbl))) {
  r <- test_tbl[i, ]
  star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
  log_msg(sprintf("  [%s] %s vs %s | %-18s %s  p=%.4g  padj=%.4g %s",
                  r$compartment, r$group_a, r$group_b, r$measure, r$direction, r$pval, r$padj, star))
}

# ============================================================================
# 4. FIGURE
# ============================================================================
plot_one_compartment <- function(df, compartment_name) {
  long_df <- df %>%
    select(subtype, all_of(HYPOTHESIS_MEASURES)) %>%
    pivot_longer(all_of(HYPOTHESIS_MEASURES), names_to = "measure", values_to = "score")
  ggplot(long_df, aes(x = subtype, y = score, fill = subtype)) +
    geom_boxplot(outlier.alpha = 0.3, width = 0.6) +
    facet_wrap(~ measure, scales = "free_y", nrow = 1) +
    labs(title = compartment_name, x = NULL, y = "UCell score") +
    theme_classic(base_size = 10.5) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))
}

p_cd8 <- plot_one_compartment(cd8_df, "CD8_T (Naive / Effector / Exhausted)")
p_nk  <- plot_one_compartment(nk_df,  "NK (CD56bright / CD56dim)")
p_mac <- plot_one_compartment(mac_df, "Macrophage_Monocyte (M1-like / M2-TAM)")

p_combined <- p_cd8 / p_nk / p_mac +
  plot_annotation(title = "Hypoxia / Warburg / Lactylation by Functional Subtype",
                   subtitle = "TCGA-CESC scRNA (GSE171894) | Wilcoxon, BH within compartment | see subtype_metabolic_tests.tsv for p-values")
ggsave(plot_out, p_combined, width = 12, height = 12)
log_msg(sprintf("Subtype metabolic plot -> %s", plot_out))

log_msg("=== DONE ===")
boot$finalize()
