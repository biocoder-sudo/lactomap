## scRNA Tier 2, step 4 — Checkpoint localization + 13-gene signature across
## CD8 functional states (GSE171894).
##
## Two user-requested analyses, both against the now-validated CD8 subtype
## labels (06_cd8_exhaustion_validation.R confirmed Exhausted_CD8 is a
## genuine exhaustion program using independent markers):
##
## A. CHECKPOINT LOCALIZATION -- PDCD1, LAG3, TIGIT, HAVCR2, CTLA4, CD276,
##    TOX by CD8 subtype. Connects the bulk-level checkpoint findings
##    (08_immune_checkpoint.R: CD276 significantly up in High-risk, among
##    others) to the actual cellular compartment expressing them.
##
## B. 13-GENE SIGNATURE ACTIVITY -- is risk_score_13gene particularly high
##    in Exhausted_CD8 vs Naive_CD8/Effector_CD8? Two possible readings,
##    both informative (stated up front so the result isn't spun either
##    way): YES would link prognostic signature -> CD8 exhaustion ->
##    metabolic/lactylation state into one mechanistic chain; NO would mean
##    the signature is primarily driven by the malignant/stromal/myeloid
##    compartments (already suggested by 03_signature_scoring.R's by-
##    celltype table, where CAF/Macrophage/Epithelial outscored every
##    lymphocyte population) while the CD8 metabolic program operates on a
##    separate axis.
##
## DATA REUSE, NOT RECOMPUTED: risk_score_13gene and 6 of these 7 genes
## (all but TOX) already exist as meta.data columns on scrna_subcluster_cd8
## -- computed once in 03_signature_scoring.R, and preserved automatically
## by Seurat's subset() when 04_subclustering.R built the CD8-only object.
## Only TOX (not part of Tier 1's checkpoint panel) is pulled fresh from the
## assay here. No other Tier 1 artifact is read.
##
## Inputs (registry): scrna_subcluster_cd8
## Outputs (registry): scrna_cd8_checkpoint_signature_scores,
##                      scrna_cd8_checkpoint_signature_tests,
##                      scrna_cd8_checkpoint_dotplot, scrna_cd8_signature_boxplot
##
## Standalone : Rscript scripts/07_scrna/07_cd8_checkpoint_signature_analysis.R
## Snakemake  : workflow/rules/stage_scrna.smk -> scrna_cd8_checkpoint_signature_analysis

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
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

log_msg("=== scRNA Tier 2.4 — CD8 checkpoint localization + 13-gene signature activity ===")

cd8_path <- boot$IN("scrna_subcluster_cd8")

scores_out    <- boot$OUT("scrna_cd8_checkpoint_signature_scores")
tests_out     <- boot$OUT("scrna_cd8_checkpoint_signature_tests")
checkpoint_out <- boot$OUT("scrna_cd8_checkpoint_dotplot")
signature_out  <- boot$OUT("scrna_cd8_signature_boxplot")

CHECKPOINT_GENES_A <- c("PDCD1", "LAG3", "TIGIT", "HAVCR2", "CTLA4", "CD276", "TOX")

seu <- readRDS(cd8_path)
if (is.null(seu)) stop("scrna_subcluster_cd8 is NULL (CD8_T subclustering was skipped) -- cannot proceed.")
stopifnot("risk_score_13gene" %in% colnames(seu@meta.data))
seu$subtype <- factor(seu$subtype, levels = c("Naive_CD8", "Effector_CD8", "Exhausted_CD8"))
log_msg(sprintf("Loaded CD8_T subcluster object: %d cells, subtypes: %s",
                ncol(seu), paste(levels(seu$subtype), collapse = ", ")))

# ============================================================================
# 1. PULL TOX FRESH (not in Tier 1's checkpoint panel); reuse the other 6
#    checkpoint genes' _expr meta.data columns already computed in Tier 1.
# ============================================================================
present_a <- intersect(CHECKPOINT_GENES_A, rownames(seu))
missing_a <- setdiff(CHECKPOINT_GENES_A, rownames(seu))
log_msg(sprintf("Checkpoint/exhaustion gene coverage: %d/%d present%s", length(present_a), length(CHECKPOINT_GENES_A),
                if (length(missing_a) > 0) sprintf(" (missing: %s)", paste(missing_a, collapse = ", ")) else ""))

already_have <- intersect(paste0(present_a, "_expr"), colnames(seu@meta.data))
need_fresh   <- setdiff(present_a, sub("_expr$", "", already_have))
log_msg(sprintf("Reusing Tier 1 meta.data for: %s | Pulling fresh from assay: %s",
                paste(sub("_expr$", "", already_have), collapse = ", "), paste(need_fresh, collapse = ", ")))

if (length(need_fresh) > 0) {
  fresh_expr <- as.data.frame(t(as.matrix(GetAssayData(seu, layer = "data")[need_fresh, , drop = FALSE])))
  colnames(fresh_expr) <- paste0(need_fresh, "_expr")
  seu <- AddMetaData(seu, metadata = fresh_expr)
}
gene_cols_a <- paste0(present_a, "_expr")

# ============================================================================
# 2. DESCRIPTIVE SCORES BY SUBTYPE (7 checkpoint genes + risk_score_13gene)
# ============================================================================
meta_df <- as_tibble(seu@meta.data, rownames = "cell_barcode")

subtype_summary <- meta_df %>%
  group_by(subtype) %>%
  summarise(n_cells = n(), across(all_of(c(gene_cols_a, "risk_score_13gene")), mean, .names = "mean_{.col}"), .groups = "drop")
write_tsv(subtype_summary, scores_out)
log_msg(sprintf("Checkpoint + signature scores -> %s", scores_out))
for (i in seq_len(nrow(subtype_summary))) {
  r <- subtype_summary[i, ]
  log_msg(sprintf("  %-14s n=%-5d  risk_score_13gene=%+.3f  %s",
                  r$subtype, r$n_cells, r$mean_risk_score_13gene,
                  paste(sprintf("%s=%.3f", sub("mean_", "", sub("_expr$", "", gene_cols_a)),
                                as.numeric(r[paste0("mean_", gene_cols_a)])), collapse = "  ")))
}

# ============================================================================
# 3. HYPOTHESIS TESTS
# ============================================================================
## Direction is based on MEAN, not median. Confirmed necessary (2026-08-14):
## raw single-gene expression is sparse/zero-inflated enough that 10/14
## checkpoint-gene comparisons in this script's first run had median_a ==
## median_b == 0 in BOTH groups -- a median-based ifelse() silently defaults
## to "group_b > group_a" on any tie, which is simply wrong when the medians
## are actually equal, not b-greater. The Wilcoxon p-value itself stays
## valid either way (rank-based, not dependent on non-tied medians) -- only
## the direction label was broken. Mean is reported alongside median so
## both are visible, but mean is what decides the direction string.
run_wilcoxon <- function(df, group_a, group_b, measure, family) {
  a <- df[[measure]][df$subtype == group_a]
  b <- df[[measure]][df$subtype == group_b]
  wt <- wilcox.test(a, b)
  tibble(family = family, group_a = group_a, group_b = group_b, measure = measure,
         n_a = length(a), n_b = length(b),
         mean_a = mean(a), mean_b = mean(b), median_a = median(a), median_b = median(b),
         direction = ifelse(mean(a) > mean(b), sprintf("%s > %s", group_a, group_b), sprintf("%s > %s", group_b, group_a)),
         pval = wt$p.value)
}

## Part A: checkpoint localization -- one BH family across all 7 genes x 2 comparisons
checkpoint_tests <- list()
for (g in gene_cols_a) {
  checkpoint_tests[[length(checkpoint_tests) + 1]] <- run_wilcoxon(meta_df, "Exhausted_CD8", "Naive_CD8", g, "A_checkpoint_localization")
  checkpoint_tests[[length(checkpoint_tests) + 1]] <- run_wilcoxon(meta_df, "Exhausted_CD8", "Effector_CD8", g, "A_checkpoint_localization")
}
checkpoint_tbl <- bind_rows(checkpoint_tests) %>% mutate(padj = p.adjust(pval, method = "BH"))

## Part B: 13-gene signature activity -- separate BH family, 2 comparisons
signature_tests <- list(
  run_wilcoxon(meta_df, "Exhausted_CD8", "Naive_CD8",   "risk_score_13gene", "B_signature_activity"),
  run_wilcoxon(meta_df, "Exhausted_CD8", "Effector_CD8", "risk_score_13gene", "B_signature_activity")
)
signature_tbl <- bind_rows(signature_tests) %>% mutate(padj = p.adjust(pval, method = "BH"))

test_tbl <- bind_rows(checkpoint_tbl, signature_tbl) %>%
  select(family, group_a, group_b, measure, n_a, n_b, mean_a, mean_b, median_a, median_b, direction, pval, padj) %>%
  arrange(family, padj)

write_tsv(test_tbl, tests_out)
log_msg(sprintf("Hypothesis tests -> %s", tests_out))
log_msg("--- Part A: checkpoint localization (BH within this 14-test family) ---")
for (i in which(test_tbl$family == "A_checkpoint_localization")) {
  r <- test_tbl[i, ]
  star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
  log_msg(sprintf("  %s vs %s | %-12s %s  p=%.4g  padj=%.4g %s", r$group_a, r$group_b, sub("_expr$", "", r$measure), r$direction, r$pval, r$padj, star))
}
log_msg("--- Part B: 13-gene signature activity (BH within this 2-test family) ---")
for (i in which(test_tbl$family == "B_signature_activity")) {
  r <- test_tbl[i, ]
  star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
  log_msg(sprintf("  %s vs %s | risk_score_13gene  %s  p=%.4g  padj=%.4g %s", r$group_a, r$group_b, r$direction, r$pval, r$padj, star))
}

# ============================================================================
# 4. FIGURES
# ============================================================================
p_chk <- DotPlot(seu, features = present_a, group.by = "subtype") +
  RotatedAxis() + labs(title = "Checkpoint/Exhaustion Gene Expression by CD8 Subtype", x = "Gene", y = "Subtype")
ggsave(checkpoint_out, p_chk, width = max(9, length(present_a) * 1.1), height = 5)
log_msg(sprintf("Checkpoint dot plot -> %s", checkpoint_out))

p_sig <- ggplot(meta_df, aes(x = subtype, y = risk_score_13gene, fill = subtype)) +
  geom_boxplot(outlier.alpha = 0.3, width = 0.6) +
  labs(title = "13-Gene Risk Score by CD8 Functional State",
       subtitle = "TCGA-CESC scRNA (GSE171894) | fixed coefficients, within-dataset relative ranking",
       x = NULL, y = "risk_score_13gene") +
  theme_classic(base_size = 11) + theme(legend.position = "none")
ggsave(signature_out, p_sig, width = 6, height = 5.5)
log_msg(sprintf("Signature boxplot -> %s", signature_out))

log_msg("=== DONE ===")
boot$finalize()
