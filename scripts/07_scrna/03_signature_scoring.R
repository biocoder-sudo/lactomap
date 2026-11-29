## scRNA Tier 1, step 3 — Per-cell signature scoring (GSE171894).
##
## Scores every annotated cell against: (1) the canonical 13-gene prognostic
## signature (fixed coefficients, weighted sum, no refit), (2) UCell scores
## for the curated hypoxia/lactylation gene sets plus a Warburg/glycolysis
## panel, and (3) raw log-normalized expression of 9 immune-checkpoint genes.
##
## DELIBERATE DEPARTURE from the reference's 04_signature_scoring.R: that
## script hardcodes LactoMap_rerun's own published toy signature
## (risk_score_weighted = -0.425*CSRP2 + 0.500*ALDOC + 0.474*JUN, 3 genes).
## This replica's actual canonical model is the 13-gene full multivariate fit
## (multivariate_coefficients_full.tsv, the 2026-08-11 framework_full
## decision -- see CLAUDE.md/optimism_cv_metrics), so that's what's scored
## here instead -- reading the coefficients directly from that artifact
## rather than a second hardcoded copy, same registry-is-source-of-truth
## discipline as everywhere else in this pipeline.
##
## SCALE CAVEAT (flagged explicitly, not hidden): the 13-gene coefficients
## were fit on bulk VST-normalized expression; here they're applied to
## per-cell Seurat LogNormalize values -- a different normalization on a
## completely different data modality (bulk-averaged tissue vs. single
## cells). Exactly the same "fixed-beta, no refit" convention already used
## for CGCI/GSE44001 external validation (Arm A there), but WITHOUT a
## GSE44001-style z-score-transfer control arm here, since single-cell data
## has no natural per-gene population to z-score against the way a bulk
## external cohort does. Treat risk_score_13gene as a WITHIN-DATASET
## relative ranking (which cells/cell-types score higher or lower than
## others in this same object), NOT as a value numerically comparable to
## bulk TCGA risk scores.
##
## PKM2 -> PKM alias applied to the lactylation gene set (same as
## 15_lactylation_immune_correlation.R and 07_preprocess_geo.R) -- PKM2 is
## the literature/isoform name in lactylation_genes.tsv, not an HGNC symbol.
##
## Inputs (registry): scrna_seurat_annotated, multivariate_coefficients_full,
##                     hypoxia_genes, lactylation_genes
## Outputs (registry): scrna_seurat_scored, scrna_scores_percell,
##                      scrna_scores_by_celltype, scrna_risk_score_umap,
##                      scrna_hypoxia_score_umap, scrna_warburg_score_umap,
##                      scrna_lactylation_score_umap, scrna_checkpoint_dotplot,
##                      scrna_scores_by_celltype_violin
## Config: scrna.scoring.* (method, warburg_genes, checkpoint_genes)
##
## Standalone : Rscript scripts/07_scrna/03_signature_scoring.R
## Snakemake  : workflow/rules/stage_scrna.smk -> scrna_signature_scoring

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
  library(patchwork)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

log_msg("=== scRNA Tier 1.3 — Per-cell signature scoring (GSE171894) ===")

annotated_path <- boot$IN("scrna_seurat_annotated")
coef_path      <- boot$IN("multivariate_coefficients_full")
hypoxia_path   <- boot$IN("hypoxia_genes")
lact_path      <- boot$IN("lactylation_genes")

scored_out       <- boot$OUT("scrna_seurat_scored")
percell_out      <- boot$OUT("scrna_scores_percell")
bycelltype_out   <- boot$OUT("scrna_scores_by_celltype")
risk_umap_out    <- boot$OUT("scrna_risk_score_umap")
hypoxia_umap_out <- boot$OUT("scrna_hypoxia_score_umap")
warburg_umap_out <- boot$OUT("scrna_warburg_score_umap")
lact_umap_out    <- boot$OUT("scrna_lactylation_score_umap")
checkpoint_out   <- boot$OUT("scrna_checkpoint_dotplot")
violin_out       <- boot$OUT("scrna_scores_by_celltype_violin")

WARBURG_GENES    <- unlist(boot$PAR("scrna", "scoring", "warburg_genes", default = list(
  "ALDOC","LDHA","SLC16A3","SLC2A1","PKM","ENO1","HIF1A","LDHB","SLC16A1")))
CHECKPOINT_GENES <- unlist(boot$PAR("scrna", "scoring", "checkpoint_genes", default = list(
  "CD276","CD274","PDCD1","LAG3","TIGIT","HAVCR2","CTLA4","IDO1","VSIR")))

seu <- readRDS(annotated_path)
coef_tbl    <- read_tsv(coef_path, show_col_types = FALSE)
hypoxia_tbl <- read_tsv(hypoxia_path, show_col_types = FALSE)
lact_tbl    <- read_tsv(lact_path, show_col_types = FALSE)
log_msg(sprintf("Loaded: %d genes x %d cells, %d cell types", nrow(seu), ncol(seu), n_distinct(seu$cell_type)))

# ============================================================================
# 1. 13-GENE PROGNOSTIC RISK SCORE (fixed coefficients, no refit)
# ============================================================================
beta <- setNames(coef_tbl$coef, coef_tbl$gene)
GENES_13 <- names(beta)  # canonical (bulk TCGA VST) gene symbols

## Legacy/alias HGNC symbol resolution -- this panel (GSE171894, BD Rhapsody)
## can carry a gene under an older HGNC symbol than the bulk TCGA VST matrix
## uses. Checked directly against the raw panel files (2026-08-14), not
## assumed: CAVIN3 is genuinely ABSENT under that name but PRESENT under its
## pre-rename symbol PRKCDBP -- same situation already handled for GSE44001/
## GPL14951 (07_preprocess_geo.R). Also checked DPYSL4's known aliases
## (CRMP3, ULIP4): both absent too -- that gene is genuinely not on this
## panel under any symbol, no alias resolves it, so it stays excluded.
GENE_ALIASES_13 <- c(CAVIN3 = "PRKCDBP")
panel_symbol <- function(g) if (g %in% names(GENE_ALIASES_13)) GENE_ALIASES_13[[g]] else g
GENES_13_panel <- setNames(vapply(GENES_13, panel_symbol, character(1), USE.NAMES = FALSE), GENES_13)

present_13 <- GENES_13[GENES_13_panel %in% rownames(seu)]
missing_13 <- setdiff(GENES_13, present_13)
resolved_note <- if ("CAVIN3" %in% present_13) " (CAVIN3 resolved via legacy symbol PRKCDBP)" else ""
log_msg(sprintf("13-gene signature coverage: %d/%d present%s%s", length(present_13), length(GENES_13),
                if (length(missing_13) > 0) sprintf(" (missing: %s)", paste(missing_13, collapse = ", ")) else "", resolved_note))

expr_13 <- as.matrix(GetAssayData(seu, layer = "data")[GENES_13_panel[present_13], , drop = FALSE])
rownames(expr_13) <- present_13  # relabel rows back to canonical symbols so they align with beta's names
risk_score <- as.numeric(beta[present_13] %*% expr_13)
seu$risk_score_13gene <- risk_score
log_msg(sprintf("risk_score_13gene range: [%.3f, %.3f] (within-dataset relative ranking -- see script header re: scale)",
                min(risk_score), max(risk_score)))

# ============================================================================
# 2. UCell SCORES -- Hypoxia, Warburg, Lactylation
# ============================================================================
GENE_ALIASES <- c(PKM2 = "PKM")
resolve_symbol <- function(g) if (g %in% names(GENE_ALIASES)) GENE_ALIASES[[g]] else g
lact_genes <- vapply(lact_tbl$gene, resolve_symbol, character(1), USE.NAMES = FALSE)

feature_sets <- list(
  Hypoxia     = intersect(unique(hypoxia_tbl$gene), rownames(seu)),
  Warburg     = intersect(WARBURG_GENES, rownames(seu)),
  Lactylation = intersect(unique(lact_genes), rownames(seu))
)
log_msg("=== UCell gene-set coverage ===")
log_msg(sprintf("  Hypoxia     %d/%d present", length(feature_sets$Hypoxia), length(unique(hypoxia_tbl$gene))))
log_msg(sprintf("  Warburg     %d/%d present", length(feature_sets$Warburg), length(WARBURG_GENES)))
log_msg(sprintf("  Lactylation %d/%d present (PKM2 resolved to PKM)", length(feature_sets$Lactylation), length(unique(lact_genes))))

seu <- AddModuleScore_UCell(seu, features = feature_sets)
log_msg("UCell scores added: Hypoxia_UCell, Warburg_UCell, Lactylation_UCell")

# ============================================================================
# 3. CHECKPOINT GENE EXPRESSION (raw log-normalized, per cell)
# ============================================================================
present_chk <- intersect(CHECKPOINT_GENES, rownames(seu))
missing_chk <- setdiff(CHECKPOINT_GENES, rownames(seu))
log_msg(sprintf("Checkpoint gene coverage: %d/%d present%s", length(present_chk), length(CHECKPOINT_GENES),
                if (length(missing_chk) > 0) sprintf(" (missing: %s)", paste(missing_chk, collapse = ", ")) else ""))

## Suffixed "_expr" deliberately -- attaching these as bare gene-name meta.data
## columns (CD276, CD274, ...) created an ambiguous shadow over the SAME
## names already present as real assay features (confirmed via Seurat's own
## warning on the first run: "found in both object meta data and the
## selected assay ... Returning meta data"). Values are identical either way
## here (chk_expr is copied straight from the assay's own "data" layer), but
## the shadow is a latent footgun for any later script (e.g. queued Tier 2
## per-cell APM/TLS work) that asks Seurat for these genes by name and
## silently gets the meta.data copy instead of the assay feature.
chk_cols <- paste0(present_chk, "_expr")
chk_expr <- as.data.frame(t(as.matrix(GetAssayData(seu, layer = "data")[present_chk, , drop = FALSE])))
colnames(chk_expr) <- chk_cols
seu <- AddMetaData(seu, metadata = chk_expr)

# ============================================================================
# 4. PER-CELL + BY-CELLTYPE TABLES
# ============================================================================
percell_tbl <- as_tibble(seu@meta.data, rownames = "cell_barcode") %>%
  select(cell_barcode, sample_id, hpv_status, figo_stage, cell_type, seurat_clusters,
         risk_score_13gene, Hypoxia_UCell, Warburg_UCell, Lactylation_UCell,
         all_of(chk_cols))
write_tsv(percell_tbl, percell_out)
log_msg(sprintf("Per-cell scores -> %s (%d cells)", percell_out, nrow(percell_tbl)))

by_celltype <- percell_tbl %>%
  group_by(cell_type) %>%
  summarise(
    n_cells = n(),
    mean_risk_score = mean(risk_score_13gene), median_risk_score = median(risk_score_13gene),
    mean_Hypoxia_UCell = mean(Hypoxia_UCell), mean_Warburg_UCell = mean(Warburg_UCell),
    mean_Lactylation_UCell = mean(Lactylation_UCell),
    across(all_of(chk_cols), mean, .names = "mean_{.col}"),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_risk_score))
write_tsv(by_celltype, bycelltype_out)
log_msg(sprintf("Scores by cell type -> %s", bycelltype_out))
for (i in seq_len(nrow(by_celltype))) {
  r <- by_celltype[i, ]
  log_msg(sprintf("  %-22s n=%-5d meanRisk=%+.3f  meanHypoxia=%+.3f  meanWarburg=%+.3f  meanLactylation=%+.3f",
                  r$cell_type, r$n_cells, r$mean_risk_score, r$mean_Hypoxia_UCell, r$mean_Warburg_UCell, r$mean_Lactylation_UCell))
}

# ============================================================================
# 5. FIGURES
# ============================================================================
p_risk <- FeaturePlot(seu, features = "risk_score_13gene", reduction = "umap", order = TRUE) +
  scale_color_gradientn(colors = c("#0072B2", "grey90", "#D55E00")) +
  labs(title = "13-Gene Risk Score (fixed coefficients, per cell)")
ggsave(risk_umap_out, p_risk, width = 7, height = 6)
log_msg(sprintf("Risk score UMAP -> %s", risk_umap_out))

p_hyp <- FeaturePlot(seu, features = "Hypoxia_UCell", reduction = "umap", order = TRUE) +
  scale_color_gradientn(colors = c("grey90", "#D55E00")) + labs(title = "Hypoxia UCell Score")
ggsave(hypoxia_umap_out, p_hyp, width = 7, height = 6)
log_msg(sprintf("Hypoxia UCell UMAP -> %s", hypoxia_umap_out))

p_war <- FeaturePlot(seu, features = "Warburg_UCell", reduction = "umap", order = TRUE) +
  scale_color_gradientn(colors = c("grey90", "#D55E00")) + labs(title = "Warburg UCell Score")
ggsave(warburg_umap_out, p_war, width = 7, height = 6)
log_msg(sprintf("Warburg UCell UMAP -> %s", warburg_umap_out))

p_lact <- FeaturePlot(seu, features = "Lactylation_UCell", reduction = "umap", order = TRUE) +
  scale_color_gradientn(colors = c("grey90", "#D55E00")) + labs(title = "Lactylation-Associated UCell Score")
ggsave(lact_umap_out, p_lact, width = 7, height = 6)
log_msg(sprintf("Lactylation UCell UMAP -> %s", lact_umap_out))

p_chk <- DotPlot(seu, features = present_chk, group.by = "cell_type") +
  RotatedAxis() + labs(title = "Immune Checkpoint Expression by Cell Type", x = "Gene", y = "Cell type")
ggsave(checkpoint_out, p_chk, width = max(9, length(present_chk) * 1.1), height = 6)
log_msg(sprintf("Checkpoint dot plot -> %s", checkpoint_out))

score_cols <- c("risk_score_13gene", "Hypoxia_UCell", "Warburg_UCell", "Lactylation_UCell")
p_violin <- VlnPlot(seu, features = score_cols, group.by = "cell_type", ncol = 2, pt.size = 0)
ggsave(violin_out, p_violin, width = 14, height = 10)
log_msg(sprintf("Scores-by-celltype violin -> %s", violin_out))

# ============================================================================
# 6. SAVE
# ============================================================================
saveRDS(seu, scored_out)
log_msg(sprintf("Scored Seurat object -> %s", scored_out))

log_msg("=== DONE ===")
boot$finalize()
