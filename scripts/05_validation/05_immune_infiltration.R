## Stage E.8 — Immune infiltration: ssGSEA cell-type scores by risk group.
##
## Reimplemented natively in R (2026-08-12) rather than delegating to a Python
## subprocess like LactoMap_rerun/scripts/05_validation/05_immune_infiltration.R
## does (that file is a one-line stub: `stop(...)`, telling you to run the .py
## version, which itself shells out to Rscript with a hardcoded
## a hardcoded local env path just to export the VST matrix
## to a /tmp CSV for gseapy). Same rejection reasoning as pathway_enrichment's
## header: an undeclared side-script outside the DAG is exactly the pattern
## this replica's data-acquisition policy already rejects for the reference's
## mutation/CNV/methylation fetch scripts (CLAUDE.md, "Why (manual acquisition
## generally)"). GSVA::gsva(..., ssgseaParam(...)) (already in
## r-enrichment.yaml, added earlier for pathway_enrichment's GSEA) computes
## the same single-sample enrichment score natively, no subprocess needed.
##
## Method coverage vs params.yaml's validation.immune.methods:
## [CIBERSORT, ssGSEA, ESTIMATE] -- updated 2026-08-12 after checking what the
## reference actually does for each:
##   ssGSEA     -- implemented (this script), matches reference.
##   ESTIMATE   -- implemented as of 2026-08-12, soft-optional (same pattern
##                 as msigdb_hallmark in pathway_enrichment.R): if the
##                 `estimate` R package (library(estimate)) is installed, runs
##                 the real StromalScore/ImmuneScore/ESTIMATEScore/TumorPurity
##                 pipeline exactly like the reference's
##                 06_estimate_immune_checkpoint.R does; if not installed,
##                 writes a placeholder + the one-line install command. This
##                 was previously (wrongly) written off as blocked -- it's a
##                 package install, not a manually-fetched raw-data file (the
##                 package bundles its own gene signature internally, no
##                 separate SI_geneset fetch needed). Not on conda/bioconda
##                 though (confirmed via `conda search`), hence soft-optional
##                 rather than a hard env dependency.
##   CIBERSORT  -- implemented as of 2026-08-12, soft-optional (same pattern as
##                 ESTIMATE/msigdb_hallmark): if data/external/CIBERSORT.R +
##                 data/external/LM22.txt are present (see paths.yaml
##                 cibersort_script/cibersort_lm22 for how to obtain them --
##                 registration at cibersortx.stanford.edu, classic source-mode
##                 download, NOT the newer Docker/API-only CIBERSORTx, which
##                 would need a different integration entirely), sources the
##                 script and runs real nu-SVR deconvolution; otherwise writes
##                 a placeholder + instructions. This is genuinely a gap vs the
##                 reference (LactoMap_rerun never runs real CIBERSORT either --
##                 grep confirms "CIBERSORT" only appears in
##                 05_immune_infiltration.py's docstring, as inspiration for
##                 the marker-gene panel below), so building it goes beyond
##                 replication, not just catching up to it.
##                 METHODOLOGICAL CAVEAT, stated plainly rather than silently
##                 assumed away: CIBERSORT's own documentation calls for a
##                 NON-LOG linear-scale mixture matrix (TPM/FPKM-like); this
##                 pipeline's canonical matrix is VST (log2-like -- see
##                 params.yaml normalization: vst), and no TPM/linear-scale
##                 artifact exists yet. 2^vst is used as an approximate
##                 linear-scale proxy (recovers something close to DESeq2
##                 size-factor-normalized counts, NOT gene-length-normalized
##                 TPM) -- a genuine approximation, not a precise substitute.
##                 QN=FALSE is used per CIBERSORT's own documented guidance
##                 for RNA-seq mixtures (quantile-normalizing RNA-seq against
##                 a microarray-derived LM22 matrix is explicitly discouraged
##                 in the CIBERSORT FAQ). If exact CIBERSORT-grade results
##                 matter, a real TPM artifact should be built in Stage B
##                 first and swapped in here.
##
## Immune cell type signatures (12 types) are simplified literature/LM22/TIMER
## marker gene panels, carried over verbatim from the reference script -- this
## is a set of gene *symbols* commonly cited across dozens of immune
## deconvolution papers, not CIBERSORT's proprietary weighted signature
## matrix, so reusing it here is not the same restricted resource as above.
##
## Inputs (registry):
##   vst_batch_corrected, patient_strata_full
##   omics_strata_tables (raw list, one per ENABLED_OMICS -- read only for a
##     light cross-reference log line, not joined into the analysis; the DAG
##     dependency itself is what CLAUDE.md/stage_e_validation.smk calls for:
##     "immune infiltration findings read alongside mutation/CNV/methylation
##     strata for the same patients, not computed in isolation")
##
## Outputs:
##   immune_ssgsea           (tables/immune_ssgsea_scores.tsv)      -- per-sample scores
##   immune_group_comparison (tables/immune_group_comparison.tsv)   -- High-vs-Low Mann-Whitney U + BH FDR
##   immune_cell_fractions   (tables/immune_cell_fractions.tsv)     -- CIBERSORT, soft-optional
##   estimate_scores         (tables/estimate_scores.tsv)           -- ESTIMATE, soft-optional
##   immune_boxplot          (figures/validation/immune_boxplot.pdf)
##
## Config: validation.immune.methods (logged, not all implemented -- see above)
##
## Standalone : Rscript scripts/05_validation/05_immune_infiltration.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> immune_infiltration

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
  library(GSVA)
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
omics_paths <- boot$IN_raw("omics_strata_tables",
                            debug_path = Sys.glob(file.path(.root, "results", "tables", "multiomics", "*_strata.tsv")))

ssgsea_out       <- boot$OUT("immune_ssgsea")
comparison_out   <- boot$OUT("immune_group_comparison")
fractions_out    <- boot$OUT("immune_cell_fractions")
estimate_out     <- boot$OUT("estimate_scores")
boxplot_out      <- boot$OUT("immune_boxplot")

methods_cfg <- boot$PAR("validation", "immune", "methods", default = list("ssGSEA"))
padj_cut    <- boot$PAR("validation", "enrichment", "pvalue_cutoff", default = 0.05)

log_msg("=== Stage E.8 — Immune infiltration (ssGSEA) ===")
log_msg(sprintf("Configured methods: %s (only ssGSEA implemented -- see script header)",
                paste(unlist(methods_cfg), collapse = ", ")))

# ============================================================================
# 1. LOAD + ALIGN
# ============================================================================
vst    <- readRDS(vst_path)
strata <- read_tsv(strata_path, show_col_types = FALSE)

shared <- intersect(colnames(vst), strata$sample_id)
vst    <- vst[, shared, drop = FALSE]
strata <- strata[match(shared, strata$sample_id), ]
stopifnot(identical(colnames(vst), strata$sample_id))
log_msg(sprintf("Samples: %d  (High=%d, Low=%d)", length(shared),
                sum(strata$risk_group == "High"), sum(strata$risk_group == "Low")))

# ============================================================================
# 2. CURATED IMMUNE CELL TYPE SIGNATURES (simplified LM22/TIMER/literature)
# ============================================================================
IMMUNE_SIGS <- list(
  CD8_T_cells = c("CD8A","CD8B","GZMB","PRF1","IFNG","TBX21","EOMES",
                  "PDCD1","LAG3","HAVCR2","GZMK","GZMA","NKG7","CCL5"),
  CD4_T_cells = c("CD4","IL7R","TCF7","LEF1","CCR7","SELL","IL2RA",
                  "FOXP3","CTLA4","ICOS","CD28","LCK"),
  Tregs = c("FOXP3","IL2RA","CTLA4","IKZF2","TNFRSF18","ENTPD1",
            "TIGIT","CCR8","LAYN","BATF"),
  B_cells = c("CD19","MS4A1","CD79A","CD79B","BANK1","PAX5",
              "BLK","FCRL1","IGHM","IGHD","CR2"),
  NK_cells = c("KLRD1","KLRB1","NCAM1","GNLY","NKG7","PRF1",
               "GZMB","FCGR3A","KLRC1","XCL1","XCL2"),
  M1_Macrophages = c("CD68","CD80","CD86","IL1B","TNF","CXCL9","CXCL10",
                      "NOS2","IDO1","HLA-DRA","HLA-DRB1","SLAMF7"),
  M2_Macrophages = c("CD163","MRC1","TGFB1","IL10","CCL22","CCL18",
                      "PDCD1LG2","VSIG4","RNASE1","MS4A4A","CD209"),
  Dendritic_cells = c("CLEC9A","BATF3","IRF8","XCR1","CD1C","FCER1A",
                       "CLEC10A","ITGAX","IL3RA","LILRA4","LAIR2"),
  Neutrophils = c("FCGR3B","CSF3R","CXCR2","S100A8","S100A9","MPO",
                  "ELANE","MMP8","ITGAM","CEACAM8"),
  Mast_cells = c("TPSAB1","TPSB2","CPA3","MS4A2","HDC",
                 "HPGDS","IL1RL1","SIGLEC6","CD117"),
  Monocytes = c("CD14","FCGR1A","ITGAM","CSF1R","CX3CR1",
                "CCR2","VCAN","S100A12","GBP1","LYZ"),
  MDSC = c("ARG1","S100A8","S100A9","PTPRC","LOC100509834",
           "CD33","ITGAM","CD14","CD15","CEBPB")
)

sig_filtered <- list()
for (cell in names(IMMUNE_SIGS)) {
  overlap <- intersect(IMMUNE_SIGS[[cell]], rownames(vst))
  if (length(overlap) >= 3) {
    sig_filtered[[cell]] <- overlap
    log_msg(sprintf("  %s: %d/%d marker genes in VST", cell, length(overlap), length(IMMUNE_SIGS[[cell]])))
  } else {
    log_msg(sprintf("  %s: only %d genes in VST -- skipping", cell, length(overlap)))
  }
}
log_msg(sprintf("Immune cell types scored: %d/%d", length(sig_filtered), length(IMMUNE_SIGS)))

# ============================================================================
# 3. ssGSEA (GSVA::gsva, ssgseaParam)
# ============================================================================
gsva_param <- ssgseaParam(exprData = as.matrix(vst), geneSets = sig_filtered, minSize = 3)
scores_mat <- gsva(gsva_param, verbose = FALSE)   # cell_types x samples
log_msg(sprintf("ssGSEA scores computed: %d cell types x %d samples", nrow(scores_mat), ncol(scores_mat)))

scores_wide <- as.data.frame(t(scores_mat)) %>%
  rownames_to_column("sample_id") %>%
  as_tibble()

scores_merged <- scores_wide %>%
  left_join(strata %>% select(sample_id, risk_group, risk_score), by = "sample_id") %>%
  relocate(risk_group, risk_score, .after = sample_id)

write_tsv(scores_merged, ssgsea_out)
log_msg(sprintf("ssGSEA scores -> %s", ssgsea_out))

# ============================================================================
# 4. HIGH vs LOW: Mann-Whitney U per cell type + BH FDR
# ============================================================================
cell_types <- names(sig_filtered)

comparison <- lapply(cell_types, function(ct) {
  hi <- scores_merged[[ct]][scores_merged$risk_group == "High"]
  lo <- scores_merged[[ct]][scores_merged$risk_group == "Low"]
  if (length(hi) < 3 || length(lo) < 3) return(NULL)
  wt <- wilcox.test(hi, lo, alternative = "two.sided")
  tibble(cell_type = ct, mean_High = mean(hi), mean_Low = mean(lo),
         mean_diff = mean(hi) - mean(lo), W_stat = unname(wt$statistic), pval = wt$p.value)
}) %>% bind_rows() %>% arrange(pval)

comparison <- comparison %>%
  mutate(padj = p.adjust(pval, method = "BH"), sig = padj < padj_cut)

write_tsv(comparison, comparison_out)
log_msg(sprintf("Group comparison -> %s (padj<%.2f cutoff)", comparison_out, padj_cut))

log_msg("=== Immune Infiltration: High vs Low risk ===")
for (i in seq_len(nrow(comparison))) {
  r <- comparison[i, ]
  star <- if (r$pval < 0.001) "***" else if (r$pval < 0.01) "**" else if (r$pval < 0.05) "*" else ""
  log_msg(sprintf("  %-18s High=%.3f  Low=%.3f  diff=%+.3f  p=%.4g padj=%.4g %s",
                  r$cell_type, r$mean_High, r$mean_Low, r$mean_diff, r$pval, r$padj, star))
}

# ============================================================================
# 5a. CIBERSORT — soft-optional as of 2026-08-12 (see script header for the
#     full rationale, the linear-scale-proxy caveat, and the QN=FALSE choice).
#     Genuinely goes beyond the reference (which never runs real CIBERSORT
#     either), not just catching up to it.
# ============================================================================
cibersort_script_path <- boot$art("cibersort_script")
cibersort_lm22_path   <- boot$art("cibersort_lm22")

if (file.exists(cibersort_script_path) && file.exists(cibersort_lm22_path)) {
  log_msg("CIBERSORT.R + LM22.txt found -- running real CIBERSORT deconvolution")

  cs_env <- new.env()
  source(cibersort_script_path, local = cs_env)

  # See header: 2^vst approximates linear-scale expression (VST has no exact
  # inverse to raw/TPM counts, but is close to log2 of size-factor-normalized
  # counts for well-expressed genes) -- a documented approximation, not a
  # precise TPM substitute.
  linear_expr <- 2 ^ vst

  tmp_mix <- tempfile(fileext = ".txt")
  write.table(as.data.frame(linear_expr), tmp_mix, sep = "\t", quote = FALSE,
              row.names = TRUE, col.names = NA)

  cs_perm <- boot$PAR("validation", "immune", "cibersort_perm", default = 0)
  log_msg(sprintf("Running CIBERSORT (perm=%d, QN=FALSE per RNA-seq guidance) -- this can take a while for %d samples...",
                  cs_perm, ncol(linear_expr)))
  cs_result <- cs_env$CIBERSORT(sig_matrix = cibersort_lm22_path, mixture_file = tmp_mix,
                                 perm = cs_perm, QN = FALSE)

  cs_df <- as.data.frame(cs_result) %>%
    rownames_to_column("sample_id") %>%
    as_tibble()

  meta_cols <- intersect(c("P-value", "Correlation", "RMSE"), colnames(cs_df))
  cell_cols <- setdiff(colnames(cs_df), c("sample_id", meta_cols))

  cs_long <- cs_df %>%
    select(sample_id, all_of(cell_cols)) %>%
    pivot_longer(cols = all_of(cell_cols), names_to = "cell_type", values_to = "fraction") %>%
    left_join(strata %>% select(sample_id, risk_group, risk_score), by = "sample_id")

  write_tsv(cs_long, fractions_out)
  log_msg(sprintf("CIBERSORT fractions (%d cell types x %d samples) -> %s",
                  length(cell_cols), nrow(cs_df), fractions_out))

  log_msg("=== CIBERSORT: High vs Low risk (cell types with p<0.05) ===")
  n_cs_sig <- 0
  for (ct in cell_cols) {
    hi <- cs_df[[ct]][cs_df$sample_id %in% strata$sample_id[strata$risk_group == "High"]]
    lo <- cs_df[[ct]][cs_df$sample_id %in% strata$sample_id[strata$risk_group == "Low"]]
    if (length(hi) >= 3 && length(lo) >= 3 && length(unique(c(hi, lo))) > 1) {
      wt <- wilcox.test(hi, lo)
      if (wt$p.value < 0.05) {
        n_cs_sig <- n_cs_sig + 1
        log_msg(sprintf("  %-28s High=%.4f  Low=%.4f  p=%.4g", ct, mean(hi), mean(lo), wt$p.value))
      }
    }
  }
  log_msg(sprintf("%d/%d CIBERSORT cell types nominally significant (uncorrected p<0.05)", n_cs_sig, length(cell_cols)))
} else {
  log_msg(sprintf(
    "CIBERSORT NOT available -- CIBERSORT.R %s, LM22.txt %s. See script header / config/paths.yaml (cibersort_script, cibersort_lm22) for how to obtain and where to place them.",
    if (file.exists(cibersort_script_path)) "found" else "MISSING",
    if (file.exists(cibersort_lm22_path)) "found" else "MISSING"
  ))
  write_tsv(
    tibble(sample_id = character(0), cell_type = character(0), fraction = numeric(0),
           note = sprintf("NOT AVAILABLE: place CIBERSORT.R + LM22.txt at %s and %s (registration required at cibersortx.stanford.edu) -- see script header.",
                          cibersort_script_path, cibersort_lm22_path)),
    fractions_out
  )
}

# ============================================================================
# 5b. ESTIMATE — soft-optional, matching the msigdb_hallmark pattern in
#     pathway_enrichment.R: real computation if the `estimate` package is
#     installed, a placeholder + install instructions if not. Unlike
#     CIBERSORT, the reference DOES run real ESTIMATE (06_estimate_immune_
#     checkpoint.R, via library(estimate)) -- it's a package install, not a
#     manually-fetched raw data file (the package bundles its own SI_geneset
#     internally), so this is genuinely buildable, just off conda/bioconda
#     (confirmed via `conda search`, 2026-08-12). One-time setup in the
#     r-enrichment conda env:
#       R -e 'install.packages("estimate", repos="http://r-forge.r-project.org", type="source")'
# ============================================================================
if (requireNamespace("estimate", quietly = TRUE)) {
  log_msg("estimate package found -- running real ESTIMATE (StromalScore/ImmuneScore/ESTIMATEScore/TumorPurity)")

  # estimate's filterCommonGenes()/estimateScore() reference `common_genes`/
  # `SI_geneset` unqualified in their function bodies, relying on the
  # package's LazyData promises -- confirmed empirically (2026-08-12) that
  # neither requireNamespace() nor library(estimate) alone is enough to bind
  # those into the namespace this package's functions actually look them up
  # in; only an explicit data() call does. Without this, filterCommonGenes()
  # fails with "object 'common_genes' not found".
  utils::data("common_genes", package = "estimate")
  utils::data("SI_geneset",   package = "estimate")

  tmp_expr     <- tempfile(fileext = ".txt")
  tmp_filtered <- tempfile(fileext = ".gct")
  tmp_out      <- tempfile(fileext = ".gct")

  write.table(as.data.frame(vst), tmp_expr, sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)
  estimate::filterCommonGenes(input.f = tmp_expr, output.f = tmp_filtered, id = "GeneSymbol")
  estimate::estimateScore(input.ds = tmp_filtered, output.ds = tmp_out, platform = "illumina")

  est_raw <- read.table(tmp_out, skip = 2, header = TRUE, sep = "\t", check.names = FALSE)
  score_names <- c("StromalScore", "ImmuneScore", "ESTIMATEScore", "TumorPurity")
  est_scores <- est_raw %>%
    filter(NAME %in% score_names) %>%
    dplyr::select(-Description) %>%
    column_to_rownames("NAME") %>%
    t() %>% as.data.frame() %>%
    rownames_to_column("sample_id") %>%
    mutate(sample_id = gsub("\\.", "-", sample_id))

  actual_cols <- intersect(score_names, colnames(est_scores))
  est_scores <- est_scores %>% mutate(across(all_of(actual_cols), as.numeric))
  if (!"TumorPurity" %in% actual_cols && "ESTIMATEScore" %in% actual_cols) {
    # Yoshihara et al. 2013 analytical formula, used when the GCT platform
    # doesn't emit TumorPurity directly (only "affymetrix" does upstream).
    est_scores <- est_scores %>% mutate(TumorPurity = cos(0.6049872018 + 0.0001467884 * ESTIMATEScore))
    actual_cols <- c(actual_cols, "TumorPurity")
  }

  est_df <- est_scores %>%
    rename(stromal_score = StromalScore, immune_score = ImmuneScore,
           estimate_score = ESTIMATEScore, tumor_purity = TumorPurity) %>%
    left_join(strata %>% select(sample_id, risk_group, risk_score), by = "sample_id")

  write_tsv(est_df, estimate_out)
  log_msg(sprintf("ESTIMATE scores (%d samples) -> %s", nrow(est_df), estimate_out))

  est_stat_cols <- intersect(c("stromal_score", "immune_score", "estimate_score", "tumor_purity"), colnames(est_df))
  for (sc in est_stat_cols) {
    hi <- est_df[[sc]][est_df$risk_group == "High"]; lo <- est_df[[sc]][est_df$risk_group == "Low"]
    wt <- wilcox.test(hi, lo)
    log_msg(sprintf("  %-15s High=%.1f  Low=%.1f  p=%.4g", sc, median(hi, na.rm=TRUE), median(lo, na.rm=TRUE), wt$p.value))
  }
} else {
  log_msg("estimate package NOT installed -- writing placeholder. To enable: R -e 'install.packages(\"estimate\", repos=\"http://r-forge.r-project.org\", type=\"source\")' (in the r-enrichment env), then rerun this rule.")
  write_tsv(
    tibble(sample_id = character(0), stromal_score = numeric(0), immune_score = numeric(0),
           estimate_score = numeric(0), tumor_purity = numeric(0),
           note = "NOT INSTALLED: run install.packages(\"estimate\", repos=\"http://r-forge.r-project.org\", type=\"source\") in the r-enrichment env, then rerun."),
    estimate_out
  )
}

# ============================================================================
# 6. CROSS-REFERENCE LOG — other omics strata (context only, per DAG comment
#    in stage_e_validation.smk: "read alongside ... not computed in isolation")
# ============================================================================
if (length(omics_paths) > 0) {
  log_msg(sprintf("Cross-referencing %d omics strata table(s) for context:", length(omics_paths)))
  for (p in omics_paths) {
    tbl <- tryCatch(read_tsv(p, show_col_types = FALSE), error = function(e) NULL)
    if (!is.null(tbl) && "omics" %in% names(tbl)) {
      log_msg(sprintf("  %s: %d rows (omics=%s)", basename(p), nrow(tbl), unique(tbl$omics)[1]))
    } else if (!is.null(tbl)) {
      log_msg(sprintf("  %s: %d rows", basename(p), nrow(tbl)))
    }
  }
} else {
  log_msg("No omics strata tables found for cross-reference (ENABLED_OMICS empty?)")
}

# ============================================================================
# 7. BOXPLOT — significant cell types (padj<cutoff) else top 8 by |mean_diff|
# ============================================================================
plot_cells <- comparison %>% filter(sig) %>% pull(cell_type)
if (length(plot_cells) == 0) {
  plot_cells <- comparison %>% slice_max(abs(mean_diff), n = min(8, nrow(comparison))) %>% pull(cell_type)
}
log_msg(sprintf("Plotting %d cell types (padj<%.2f or top-8 by |diff|)", length(plot_cells), padj_cut))

plot_df <- scores_merged %>%
  select(sample_id, risk_group, all_of(plot_cells)) %>%
  pivot_longer(cols = all_of(plot_cells), names_to = "cell_type", values_to = "score") %>%
  left_join(comparison %>% select(cell_type, pval), by = "cell_type") %>%
  mutate(
    star = case_when(pval < 0.001 ~ "***", pval < 0.01 ~ "**", pval < 0.05 ~ "*", TRUE ~ "ns"),
    cell_type_lab = sprintf("%s (%s)", gsub("_", " ", cell_type), star),
    risk_group = factor(risk_group, levels = c("High", "Low"))
  )

p_box <- ggplot(plot_df, aes(x = risk_group, y = score, fill = risk_group)) +
  geom_boxplot(outlier.alpha = 0.4, width = 0.6) +
  facet_wrap(~ cell_type_lab, scales = "free_y") +
  scale_fill_manual(values = c(High = "#D55E00", Low = "#0072B2")) +
  labs(x = NULL, y = "ssGSEA score",
       title = "Immune Infiltration by Risk Group (ssGSEA)",
       subtitle = "TCGA-CESC | full 13-gene signature risk group") +
  theme_classic(base_size = 11) +
  theme(legend.position = "none", strip.text = element_text(size = 8))

n_facets <- length(plot_cells)
ggsave(boxplot_out, p_box,
       width = max(8, 2.6 * min(4, n_facets)),
       height = max(4, 2.4 * ceiling(n_facets / 4)))
log_msg(sprintf("Immune boxplot -> %s", boxplot_out))

log_msg("=== STAGE E.8 COMPLETE ===")
boot$finalize()
