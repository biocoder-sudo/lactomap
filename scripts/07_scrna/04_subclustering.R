## scRNA Tier 2, step 1 — CD8/NK/Macrophage functional subclustering (GSE171894).
##
## Re-clusters CD8_T, NK, and Macrophage_Monocyte independently, each in its
## OWN HVG/PCA/UMAP space -- global (whole-object) HVGs from Tier 1 are
## dominated by inter-cell-type variation (epithelial vs immune vs stromal),
## so functional substructure WITHIN an already-homogeneous compartment
## (e.g. exhausted vs effector CD8, M1-like vs M2-like TAM) only becomes
## visible after re-selecting HVGs on just that subset -- standard
## subclustering practice, not something the whole-object clustering in
## 01_qc_normalization_clustering.R could have revealed on its own.
##
## SUBTYPE ASSIGNMENT: cluster-level argmax of PER-CELL-Z-SCORED UCell module
## scores (each panel's score is z-scored per cell across the WHOLE
## compartment, then averaged per cluster), against canonical marker panels
## (below), NOT SingleR/celldex -- there is no broad reference database
## covering functional states like "exhausted CD8" or "M2-like TAM" the way
## HumanPrimaryCellAtlas/BlueprintEncode cover cell TYPES.
##
## Went through two worse versions first, both caught by inspecting the
## actual numbers rather than trusting the label (2026-08-14):
##   1. Raw argmax -- one panel's bigger baseline scale (more genes, or
##      more highly-expressed genes) can dominate every cluster regardless
##      of true biology. Produced a degenerate 0-count for M2_TAM and
##      Naive_CD8 across every cluster in their compartments.
##   2. Z-scoring the small set of CLUSTER-LEVEL MEANS (4-6 numbers) before
##      comparing panels. Overcorrected: with only 4-6 data points the
##      z-score is unstable and discards absolute magnitude entirely --
##      produced clusters labeled "Naive_CD8" whose raw Effector/Exhausted
##      scores were 4-8x higher than their raw Naive score, just because
##      that cluster happened to be the LEAST-elevated of the 6 for the
##      other panels, not because Naive markers were actually dominant.
##   3. (Used below) Z-score PER CELL across the full compartment (n in the
##      hundreds-to-thousands, not 4-6) before averaging to cluster level.
##      Same bias correction as #2, but computed from enough data to be
##      statistically meaningful -- a cluster only wins a panel if its cells
##      are genuinely, consistently elevated for it.
## Generalizes the same marker-score-consensus logic already validated in
## 02_celltype_annotation.R's Treg-vs-CD4 refinement (there a binary check;
## here a full argmax across all of a compartment's candidate subtypes).
##
## Marker panels are standard, widely-used tumor-immunology canonical
## markers (not a disputed/ambiguous published gene list the way the TLS
## sets were -- no citation-verification issue here):
##   CD8_T   -- Naive (TCF7/CCR7/SELL/LEF1), Effector (GZMB/GZMK/PRF1/IFNG/
##              NKG7), Exhausted (PDCD1/HAVCR2/LAG3/TIGIT/CTLA4)
##   NK      -- CD56bright/regulatory (NCAM1/XCL1/XCL2/GZMK), CD56dim/
##              cytotoxic (FCGR3A/GZMB/PRF1/KLRD1)
##   Macrophage_Monocyte -- M1-like (CD80/CD86/IL1B/TNF/CXCL9/CXCL10), M2-
##              like/TAM (CD163/MRC1/VSIG4/MS4A4A/CCL22)
##
## Inputs (registry): scrna_seurat_scored
## Outputs (registry): scrna_subcluster_cd8, scrna_subcluster_nk,
##                      scrna_subcluster_macrophage, scrna_subtype_counts,
##                      scrna_subcluster_diag_cd8, scrna_subcluster_diag_nk,
##                      scrna_subcluster_diag_macrophage
## Config: scrna.subclustering.*
##
## Standalone : Rscript scripts/07_scrna/04_subclustering.R
## Snakemake  : workflow/rules/stage_scrna.smk -> scrna_subclustering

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

log_msg("=== scRNA Tier 2.1 — CD8/NK/Macrophage functional subclustering (GSE171894) ===")

scored_path <- boot$IN("scrna_seurat_scored")

OUT_MAP <- list(
  CD8_T                = boot$OUT("scrna_subcluster_cd8"),
  NK                   = boot$OUT("scrna_subcluster_nk"),
  Macrophage_Monocyte  = boot$OUT("scrna_subcluster_macrophage")
)
DIAG_MAP <- list(
  CD8_T                = boot$OUT("scrna_subcluster_diag_cd8"),
  NK                   = boot$OUT("scrna_subcluster_diag_nk"),
  Macrophage_Monocyte  = boot$OUT("scrna_subcluster_diag_macrophage")
)
counts_out <- boot$OUT("scrna_subtype_counts")

CELL_TYPES <- unlist(boot$PAR("scrna", "subclustering", "cell_types",
                               default = list("CD8_T", "NK", "Macrophage_Monocyte")))
npcs       <- as.integer(boot$PAR("scrna", "subclustering", "npcs",       default = 20))
n_dims     <- as.integer(boot$PAR("scrna", "subclustering", "n_dims",     default = 15))
resolution <- as.numeric(boot$PAR("scrna", "subclustering", "resolution", default = 0.4))
min_cells  <- as.integer(boot$PAR("scrna", "subclustering", "min_cells",  default = 50))
stopifnot(all(CELL_TYPES %in% names(OUT_MAP)))

SUBTYPE_MARKERS <- list(
  CD8_T = list(
    Naive_CD8     = c("TCF7", "CCR7", "SELL", "LEF1"),
    Effector_CD8  = c("GZMB", "GZMK", "PRF1", "IFNG", "NKG7"),
    Exhausted_CD8 = c("PDCD1", "HAVCR2", "LAG3", "TIGIT", "CTLA4")
  ),
  NK = list(
    CD56bright_NK = c("NCAM1", "XCL1", "XCL2", "GZMK"),
    CD56dim_NK    = c("FCGR3A", "GZMB", "PRF1", "KLRD1")
  ),
  Macrophage_Monocyte = list(
    M1_like = c("CD80", "CD86", "IL1B", "TNF", "CXCL9", "CXCL10"),
    M2_TAM  = c("CD163", "MRC1", "VSIG4", "MS4A4A", "CCL22")
  )
)

seu_full <- readRDS(scored_path)
log_msg(sprintf("Loaded scored object: %d cells across %d cell types", ncol(seu_full), n_distinct(seu_full$cell_type)))

subtype_counts_all <- list()

for (ct in CELL_TYPES) {
  log_msg(sprintf("=== Subclustering: %s ===", ct))
  cells_ct <- colnames(seu_full)[seu_full$cell_type == ct]
  n_ct <- length(cells_ct)

  if (n_ct < min_cells) {
    note <- sprintf("SKIPPED: only %d cells present, below scrna.subclustering.min_cells=%d", n_ct, min_cells)
    log_msg(sprintf("  %s", note))
    saveRDS(NULL, OUT_MAP[[ct]])
    p_ph <- ggplot() + theme_void() + annotate("text", x = 0, y = 0, label = note, size = 3.5) + xlim(-1, 1) + ylim(-1, 1)
    ggsave(DIAG_MAP[[ct]], p_ph, width = 6, height = 4)
    subtype_counts_all[[ct]] <- tibble(cell_type = ct, subtype = NA_character_, n_cells = n_ct, note = note)
    next
  }

  seu_sub <- subset(seu_full, cells = cells_ct)
  seu_sub <- FindVariableFeatures(seu_sub, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  seu_sub <- ScaleData(seu_sub, verbose = FALSE)
  seu_sub <- RunPCA(seu_sub, npcs = npcs, verbose = FALSE)
  seu_sub <- FindNeighbors(seu_sub, dims = 1:n_dims, verbose = FALSE)
  seu_sub <- FindClusters(seu_sub, resolution = resolution, verbose = FALSE)
  seu_sub <- RunUMAP(seu_sub, dims = 1:n_dims, verbose = FALSE)
  n_subclusters <- n_distinct(seu_sub$seurat_clusters)
  log_msg(sprintf("  %d cells -> %d subclusters (res=%.2f)", n_ct, n_subclusters, resolution))

  markers_ct <- SUBTYPE_MARKERS[[ct]]
  markers_present <- lapply(markers_ct, function(g) intersect(g, rownames(seu_sub)))
  for (nm in names(markers_present))
    log_msg(sprintf("    %-16s %d/%d marker genes present", nm, length(markers_present[[nm]]), length(markers_ct[[nm]])))
  markers_present <- markers_present[lengths(markers_present) > 0]

  if (length(markers_present) < 2) {
    log_msg(sprintf("  WARNING: fewer than 2 subtype marker sets have any genes present for %s -- skipping subtype assignment, keeping raw cluster IDs as the label.", ct))
    seu_sub$subtype <- paste0(ct, "_cluster", seu_sub$seurat_clusters)
  } else {
    seu_sub <- AddModuleScore_UCell(seu_sub, features = markers_present)
    score_cols <- paste0(names(markers_present), "_UCell")

    ## Z-SCORE PER CELL across the whole compartment (hundreds-to-thousands
    ## of cells per panel), THEN average to cluster level -- NOT z-scoring
    ## the small set of cluster-level MEANS directly. That was tried first
    ## (2026-08-14) and over-corrected: z-scoring only 4-6 numbers is an
    ## unstable transform that discards absolute magnitude entirely -- it
    ## produced clusters labeled "Naive_CD8" whose RAW Effector/Exhausted
    ## scores were 4-8x higher than their raw Naive score, just because that
    ## cluster happened to be the least-extreme of the 6 for that panel. Raw
    ## argmax (tried before that) had the opposite problem: one panel's
    ## bigger baseline scale dominated every cluster regardless of biology
    ## (M2_TAM/Naive_CD8 got 0 cells in every cluster). Per-cell z-scoring
    ## across the full population (n in the hundreds-thousands, not 4-6) is
    ## the statistically stable middle ground: it corrects for panel-scale
    ## differences the same way, but the z-score itself is now computed from
    ## enough data to be meaningful, and a cluster only wins a panel if its
    ## CELLS are genuinely, consistently elevated for it -- not because it's
    ## merely the "least depleted" of a handful of cluster averages.
    percell_z <- as.data.frame(scale(seu_sub@meta.data[, score_cols, drop = FALSE]))
    colnames(percell_z) <- paste0("z_", score_cols)
    seu_sub <- AddMetaData(seu_sub, metadata = percell_z)

    z_cols <- colnames(percell_z)
    cluster_scores <- seu_sub@meta.data %>%
      group_by(seurat_clusters) %>%
      summarise(across(all_of(score_cols), mean), across(all_of(z_cols), mean), n_cells = n(), .groups = "drop")
    cluster_scores$subtype <- apply(as.matrix(cluster_scores[z_cols]), 1, function(row) sub("^z_", "", sub("_UCell$", "", z_cols[which.max(row)])))

    log_msg("  Cluster -> subtype assignment (argmax of per-cell-z-scored UCell score, averaged per cluster):")
    for (i in seq_len(nrow(cluster_scores))) {
      r <- cluster_scores[i, ]
      raw_str <- paste(sprintf("%s=%.3f(z=%+.2f)", sub("_UCell$", "", score_cols), as.numeric(r[score_cols]), as.numeric(r[z_cols])), collapse = "  ")
      log_msg(sprintf("    cluster %-3s n=%-5d  %s  -> %s", r$seurat_clusters, r$n_cells, raw_str, r$subtype))
    }
    seu_sub$subtype <- cluster_scores$subtype[match(seu_sub$seurat_clusters, cluster_scores$seurat_clusters)]
  }

  ct_counts <- seu_sub@meta.data %>%
    count(subtype, name = "n_cells") %>%
    mutate(cell_type = ct, note = NA_character_) %>%
    select(cell_type, subtype, n_cells, note)
  subtype_counts_all[[ct]] <- ct_counts
  log_msg(sprintf("  Subtype distribution: %s", paste(sprintf("%s=%d", ct_counts$subtype, ct_counts$n_cells), collapse = ", ")))

  ## diagnostic figure: subcluster UMAP | subtype UMAP, over a marker dotplot
  p1 <- DimPlot(seu_sub, reduction = "umap", group.by = "seurat_clusters", label = TRUE) +
    ggtitle(sprintf("%s -- subclusters (n=%d)", ct, n_ct))
  p2 <- DimPlot(seu_sub, reduction = "umap", group.by = "subtype", label = TRUE, repel = TRUE) +
    ggtitle("Functional subtype (argmax UCell)")
  p3 <- DotPlot(seu_sub, features = unique(unlist(markers_present)), group.by = "subtype") +
    RotatedAxis() + labs(title = "Subtype marker expression", x = "Gene", y = "Subtype")
  p_combined <- (p1 | p2) / p3
  ggsave(DIAG_MAP[[ct]], p_combined, width = 14, height = 10)
  log_msg(sprintf("  Diagnostics -> %s", DIAG_MAP[[ct]]))

  saveRDS(seu_sub, OUT_MAP[[ct]])
  log_msg(sprintf("  Sub-Seurat object -> %s", OUT_MAP[[ct]]))
}

subtype_counts_tbl <- bind_rows(subtype_counts_all)
write_tsv(subtype_counts_tbl, counts_out)
log_msg(sprintf("Subtype counts -> %s", counts_out))

log_msg("=== DONE ===")
boot$finalize()
