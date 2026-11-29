## scRNA Tier 2, step 3 — Independent marker validation of the Exhausted_CD8
## subtype call (GSE171894).
##
## User-requested checkpoint before treating the CD8 exhaustion result
## (05_subtype_metabolic_analysis.R: Exhausted_CD8 > Naive_CD8/Effector_CD8
## on all 3 metabolic scores, all 6 comparisons significant) as the key
## scRNA finding -- validates that "Exhausted_CD8" reflects a genuine
## exhaustion/dysfunction transcriptional program, using canonical markers
## OUTSIDE the 3 metabolic scores.
##
## CIRCULARITY, ADDRESSED NOT HIDDEN: of the 18 requested genes, 10 overlap
## with 04_subclustering.R's own subtype-DEFINING marker panels --
## PDCD1/LAG3/HAVCR2/TIGIT/CTLA4 (used to define Exhausted_CD8 itself),
## NKG7/GZMB/PRF1 (used to define Effector_CD8), CCR7/TCF7 (used to define
## Naive_CD8). Agreement on those is expected BY CONSTRUCTION -- it
## confirms internal consistency, not independent validation. The
## genuinely NEW genes, never used anywhere upstream in clustering or
## labeling, are the real test:
##   Exhaustion_new   = TOX, CXCL13
##   Cytotoxicity_new = GNLY, GZMH, GZMA
##   Naive_new        = LTB, IL7R, MAL
## Both the FULL panel (as literally requested) and the NEW-only subset are
## scored and tested separately throughout, so the independent signal is
## visible on its own rather than diluted behind the circular half.
##
## LST1 explicitly excluded per instruction (myeloid-associated, not a
## T-cell exhaustion/naive marker, despite superficially fitting the
## naive/memory gene-list shape).
##
## All 18 genes confirmed present on the GSE171894 panel (checked directly
## against the raw files, 2026-08-14, before writing this script -- not
## assumed).
##
## Inputs (registry): scrna_subcluster_cd8
## Outputs (registry): scrna_cd8_validation_scores, scrna_cd8_validation_tests,
##                      scrna_cd8_validation_dotplot
##
## Standalone : Rscript scripts/07_scrna/06_cd8_exhaustion_validation.R
## Snakemake  : workflow/rules/stage_scrna.smk -> scrna_cd8_exhaustion_validation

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
  library(UCell)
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

log_msg("=== scRNA Tier 2.3 — Independent marker validation of Exhausted_CD8 ===")

cd8_path <- boot$IN("scrna_subcluster_cd8")

scores_out  <- boot$OUT("scrna_cd8_validation_scores")
tests_out   <- boot$OUT("scrna_cd8_validation_tests")
dotplot_out <- boot$OUT("scrna_cd8_validation_dotplot")

VALIDATION_GENES <- list(
  Exhaustion   = c("PDCD1", "LAG3", "HAVCR2", "TIGIT", "CTLA4", "TOX", "CXCL13"),
  Cytotoxicity = c("NKG7", "GNLY", "GZMB", "GZMH", "PRF1", "GZMA"),
  Naive_Memory = c("CCR7", "LTB", "IL7R", "MAL", "TCF7")
)
## Genes already used by 04_subclustering.R to DEFINE the subtype (circular) --
## everything else in VALIDATION_GENES is genuinely new/independent.
OVERLAP_GENES <- c("PDCD1", "LAG3", "HAVCR2", "TIGIT", "CTLA4", "NKG7", "GZMB", "PRF1", "CCR7", "TCF7")

seu <- readRDS(cd8_path)
if (is.null(seu)) stop("scrna_subcluster_cd8 is NULL (CD8_T subclustering was skipped) -- cannot validate.")
log_msg(sprintf("Loaded CD8_T subcluster object: %d cells, subtypes: %s",
                ncol(seu), paste(sort(unique(seu$subtype)), collapse = ", ")))

all_genes <- unlist(VALIDATION_GENES)
present <- intersect(all_genes, rownames(seu))
missing <- setdiff(all_genes, rownames(seu))
log_msg(sprintf("Gene coverage: %d/%d present%s", length(present), length(all_genes),
                if (length(missing) > 0) sprintf(" (missing: %s)", paste(missing, collapse = ", ")) else ""))

# ============================================================================
# 1. PER-GENE EXPRESSION BY SUBTYPE
# ============================================================================
## barcode_subtype built from colnames(seu)/seu$subtype together (same order
## by construction) -- NOT `seu$subtype[cell_barcode]`, which silently
## returns NA for every cell: seu$subtype is a plain unnamed vector (a
## data.frame column), so character indexing by barcode doesn't work.
barcode_subtype <- tibble(cell_barcode = colnames(seu), subtype = seu$subtype)

expr_mat <- as.matrix(GetAssayData(seu, layer = "data")[present, , drop = FALSE])
gene_df <- as.data.frame(t(expr_mat)) %>%
  rownames_to_column("cell_barcode") %>%
  as_tibble() %>%
  left_join(barcode_subtype, by = "cell_barcode")

gene_summary <- gene_df %>%
  pivot_longer(all_of(present), names_to = "gene", values_to = "expr") %>%
  group_by(gene, subtype) %>%
  summarise(mean_expr = mean(expr), pct_expressing = 100 * mean(expr > 0), .groups = "drop") %>%
  mutate(
    category = case_when(
      gene %in% VALIDATION_GENES$Exhaustion   ~ "Exhaustion",
      gene %in% VALIDATION_GENES$Cytotoxicity ~ "Cytotoxicity",
      gene %in% VALIDATION_GENES$Naive_Memory ~ "Naive_Memory"
    ),
    marker_type = ifelse(gene %in% OVERLAP_GENES, "overlap_with_clustering", "new_independent")
  ) %>%
  arrange(category, gene, subtype)

# ============================================================================
# 2. CATEGORY-LEVEL UCell SCORES (full panel + new-only subset)
# ============================================================================
new_sets <- lapply(VALIDATION_GENES, function(g) setdiff(g, OVERLAP_GENES))
score_features <- list(
  Exhaustion_full      = intersect(VALIDATION_GENES$Exhaustion, present),
  Exhaustion_new       = intersect(new_sets$Exhaustion, present),
  Cytotoxicity_full    = intersect(VALIDATION_GENES$Cytotoxicity, present),
  Cytotoxicity_new     = intersect(new_sets$Cytotoxicity, present),
  Naive_Memory_full    = intersect(VALIDATION_GENES$Naive_Memory, present),
  Naive_Memory_new     = intersect(new_sets$Naive_Memory, present)
)
for (nm in names(score_features))
  log_msg(sprintf("  %-20s %d genes: %s", nm, length(score_features[[nm]]), paste(score_features[[nm]], collapse = ", ")))

seu <- AddModuleScore_UCell(seu, features = score_features)
score_cols <- paste0(names(score_features), "_UCell")

percell_scores <- as_tibble(seu@meta.data, rownames = "cell_barcode") %>%
  select(cell_barcode, subtype, all_of(score_cols))

category_summary <- percell_scores %>%
  group_by(subtype) %>%
  summarise(n_cells = n(), across(all_of(score_cols), mean), .groups = "drop") %>%
  arrange(subtype)

write_tsv(gene_summary, scores_out)
log_msg(sprintf("Per-gene + per-category validation scores -> %s", scores_out))
log_msg("Category scores by subtype:")
for (i in seq_len(nrow(category_summary))) {
  r <- category_summary[i, ]
  log_msg(sprintf("  %-14s n=%-5d  Exhaustion(full=%.3f,new=%.3f)  Cytotoxicity(full=%.3f,new=%.3f)  Naive(full=%.3f,new=%.3f)",
                  r$subtype, r$n_cells,
                  r$Exhaustion_full_UCell, r$Exhaustion_new_UCell,
                  r$Cytotoxicity_full_UCell, r$Cytotoxicity_new_UCell,
                  r$Naive_Memory_full_UCell, r$Naive_Memory_new_UCell))
}

# ============================================================================
# 3. HYPOTHESIS TESTS (Exhausted vs Naive, Exhausted vs Effector, all 6 scores)
# ============================================================================
## Direction is based on MEAN, not median -- see 07_cd8_checkpoint_signature_
## analysis.R's identical fix (2026-08-14) for why: 3 of this script's own
## rows (all involving Naive_Memory_new_UCell, a 3-gene aggregate that can
## still tie at the group level with a small Effector_CD8 n=68) had
## median_a == median_b, and a median-based ifelse() silently defaults to
## "group_b > group_a" on a tie -- wrong when they're actually equal, not
## b-greater. Confirmed this changed a real answer: the Effector-vs-
## Exhausted Naive_Memory rows were previously mislabeled "Effector_CD8 >
## Exhausted_CD8" when the true means run the other way (Exhausted higher).
run_wilcoxon <- function(df, group_a, group_b, measure) {
  a <- df[[measure]][df$subtype == group_a]
  b <- df[[measure]][df$subtype == group_b]
  wt <- wilcox.test(a, b)
  tibble(group_a = group_a, group_b = group_b, measure = measure,
         n_a = length(a), n_b = length(b),
         mean_a = mean(a), mean_b = mean(b), median_a = median(a), median_b = median(b),
         direction = ifelse(mean(a) > mean(b), sprintf("%s > %s", group_a, group_b), sprintf("%s > %s", group_b, group_a)),
         pval = wt$p.value)
}

test_results <- list()
for (m in score_cols) {
  test_results[[length(test_results) + 1]] <- run_wilcoxon(percell_scores, "Exhausted_CD8", "Naive_CD8", m)
  test_results[[length(test_results) + 1]] <- run_wilcoxon(percell_scores, "Exhausted_CD8", "Effector_CD8", m)
}
test_tbl <- bind_rows(test_results) %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  select(group_a, group_b, measure, n_a, n_b, mean_a, mean_b, median_a, median_b, direction, pval, padj) %>%
  arrange(padj)

write_tsv(test_tbl, tests_out)
log_msg(sprintf("Validation hypothesis tests -> %s", tests_out))
for (i in seq_len(nrow(test_tbl))) {
  r <- test_tbl[i, ]
  star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
  log_msg(sprintf("  %s vs %s | %-24s %s  p=%.4g  padj=%.4g %s",
                  r$group_a, r$group_b, r$measure, r$direction, r$pval, r$padj, star))
}

## Explicit verdict on the two NEW-only (non-circular) exhaustion/naive comparisons.
exh_new_vs_naive  <- test_tbl %>% filter(measure == "Exhaustion_new_UCell",  group_b == "Naive_CD8")
exh_new_vs_eff    <- test_tbl %>% filter(measure == "Exhaustion_new_UCell",  group_b == "Effector_CD8")
naive_new_vs_exh  <- test_tbl %>% filter(measure == "Naive_Memory_new_UCell", group_a == "Exhausted_CD8", group_b == "Naive_CD8")
log_msg("=== INDEPENDENT (non-circular) validation verdict ===")
log_msg(sprintf("  Exhaustion_new (TOX, CXCL13): Exhausted vs Naive %s (padj=%.4g); Exhausted vs Effector %s (padj=%.4g)",
                exh_new_vs_naive$direction, exh_new_vs_naive$padj, exh_new_vs_eff$direction, exh_new_vs_eff$padj))
log_msg(sprintf("  Naive_Memory_new (LTB/IL7R/MAL): Exhausted vs Naive %s (padj=%.4g)",
                naive_new_vs_exh$direction, naive_new_vs_exh$padj))

# ============================================================================
# 4. DOT PLOT (all 18 genes, ordered by category)
# ============================================================================
gene_order <- c(VALIDATION_GENES$Exhaustion, VALIDATION_GENES$Cytotoxicity, VALIDATION_GENES$Naive_Memory)
gene_order <- intersect(gene_order, present)
seu$subtype <- factor(seu$subtype, levels = c("Naive_CD8", "Effector_CD8", "Exhausted_CD8"))

p_dot <- DotPlot(seu, features = gene_order, group.by = "subtype") +
  RotatedAxis() +
  labs(title = "CD8 Subtype Validation -- Exhaustion / Cytotoxicity / Naive-Memory Markers",
       subtitle = "Gene order: Exhaustion | Cytotoxicity | Naive_Memory  (bold-independent genes noted in scores table's marker_type column)",
       x = "Gene", y = "Subtype")
ggsave(dotplot_out, p_dot, width = max(14, length(gene_order) * 0.6), height = 5)
log_msg(sprintf("Validation dot plot -> %s", dotplot_out))

log_msg("=== DONE ===")
boot$finalize()
