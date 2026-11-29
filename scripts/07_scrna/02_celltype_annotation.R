## scRNA Tier 1, step 2 — Cell-type annotation (GSE171894).
##
## SingleR (2 references) + canonical-marker consensus, at CLUSTER level (not
## per-cell -- per-cell SingleR calls are noisy; pooling votes within a
## cluster is the standard, more robust approach, same as the reference's
## 03_clustering_annotation.R). Adapted, not copied, to this replica's actual
## 10-category scheme (params.yaml scrna.annotation.categories:
## Malignant_Epithelial, CD8_T, CD4_T, Treg, NK, B_cell, Macrophage_Monocyte,
## DC, CAF, Endothelial) -- the reference's own GSE171894 script only reached
## 11 LUMPED types with no CAF/Treg split (T cells besides its BP-derived
## CD4/CD8 split fall back to a bare "T_cell", and stroma is just
## "Fibroblast"). Both splits matter here specifically: CAF is this study's
## actual mechanistic interest (hypoxia/lactylation-CAF crosstalk), and Treg
## is what the downstream checkpoint/TLS work needs resolved separately from
## bulk CD4 -- so this script adds an explicit marker-score-based Treg
## refinement step the reference never had (Section 4 below), rather than
## leaving Treg as an occasional lucky SingleR/BlueprintEncode hit.
##
## NETWORK NOTE (flagged, not hidden): celldex::HumanPrimaryCellAtlasData()/
## BlueprintEncodeData() fetch their reference expression data from
## ExperimentHub on first use (cached locally after) -- this is a live
## network call, same as the reference pipeline's own unmodified approach.
## Treated as in-scope-for-automatic-fetch here (unlike RNA-seq/clinical/
## mutation/CNV/methylation/GEO/gene-set RAW DATA, which this project's
## policy requires manual fetch for): celldex panels are a software/
## reference-database dependency of the SingleR annotation method itself,
## the same category as the Bioconductor annotation packages already
## resolved automatically elsewhere in this pipeline (e.g.
## IlluminaHumanMethylation450kanno for methylation_analysis), not "study
## data" in the sense the manual-fetch policy is scoped to. Needs internet
## access on the FIRST run of this rule; cached under ~/.cache/R/ExperimentHub
## afterward. If that's undesirable, say so and this can be switched to a
## pre-cached/manually-placed reference instead.
##
## Inputs (registry): scrna_seurat_qc
## Outputs (registry): scrna_seurat_annotated, scrna_celltype_counts,
##                      scrna_umap_celltypes, scrna_markers_dotplot,
##                      scrna_singler_score_heatmap
## Config: scrna.annotation.references, scrna.annotation.categories
##
## Standalone : Rscript scripts/07_scrna/02_celltype_annotation.R
## Snakemake  : workflow/rules/stage_scrna.smk -> scrna_celltype_annotation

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
  library(SingleR)
  library(celldex)
  library(SingleCellExperiment)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a)) b else a

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

log_msg("=== scRNA Tier 1.2 — Cell-type annotation (GSE171894) ===")

qc_path <- boot$IN("scrna_seurat_qc")

annotated_out <- boot$OUT("scrna_seurat_annotated")
counts_out    <- boot$OUT("scrna_celltype_counts")
umap_out      <- boot$OUT("scrna_umap_celltypes")
dotplot_out   <- boot$OUT("scrna_markers_dotplot")
heatmap_out   <- boot$OUT("scrna_singler_score_heatmap")

ref_names  <- unlist(boot$PAR("scrna", "annotation", "references",
                               default = list("HumanPrimaryCellAtlasData", "BlueprintEncodeData")))
CATEGORIES <- unlist(boot$PAR("scrna", "annotation", "categories", default = list(
  "Malignant_Epithelial", "CD8_T", "CD4_T", "Treg", "NK", "B_cell",
  "Macrophage_Monocyte", "DC", "CAF", "Endothelial")))
stopifnot("HumanPrimaryCellAtlasData" %in% ref_names, "BlueprintEncodeData" %in% ref_names)

seu <- readRDS(qc_path)
log_msg(sprintf("Loaded: %d genes x %d cells, %d clusters", nrow(seu), ncol(seu), n_distinct(seu$seurat_clusters)))

# ============================================================================
# 1. CANONICAL MARKER PANEL (this replica's 10 categories)
# ============================================================================
MARKERS <- list(
  Malignant_Epithelial = c("KRT7", "KRT8", "KRT18", "EPCAM", "CDH1", "MKI67"),
  CD8_T                = c("CD8A", "CD8B", "GZMB", "GZMK", "PRF1", "IFNG"),
  CD4_T                = c("CD4", "IL7R", "TCF7", "CCR7"),
  Treg                 = c("FOXP3", "IL2RA", "CTLA4", "TIGIT"),
  NK                   = c("GNLY", "NKG7", "KLRB1", "KLRD1", "NCAM1"),
  B_cell               = c("CD19", "MS4A1", "CD79A", "IGHM"),
  ## ITGAM (CD11b) deliberately dropped from DC vs the reference's panel --
  ## it's broadly myeloid (also expressed by macrophages/monocytes), not
  ## DC-specific, and would blur the DC/Macrophage_Monocyte split this
  ## replica actually needs. LAMP3 added instead (mature/migratory DC marker).
  Macrophage_Monocyte  = c("CD68", "CD163", "MRC1", "CSF1R", "LYZ"),
  DC                   = c("CLEC9A", "CLEC10A", "CD1C", "FCER1A", "LAMP3"),
  CAF                  = c("COL1A1", "COL1A2", "FAP", "PDPN", "ACTA2"),
  Endothelial          = c("PECAM1", "VWF", "CLDN5", "CDH5")
)
stopifnot(setequal(names(MARKERS), CATEGORIES))

markers_present <- lapply(MARKERS, function(g) intersect(g, rownames(seu)))
log_msg("=== Marker panel coverage ===")
for (nm in names(markers_present))
  log_msg(sprintf("  %-22s %d/%d present", nm, length(markers_present[[nm]]), length(MARKERS[[nm]])))
markers_present <- markers_present[lengths(markers_present) > 0]

# ============================================================================
# 2. SingleR ANNOTATION (2 references, per-cell, then pooled to cluster level)
# ============================================================================
log_msg(sprintf("Loading reference datasets: %s (ExperimentHub fetch on first use, cached after)",
                paste(ref_names, collapse = ", ")))
refs <- setNames(lapply(ref_names, function(fn) get(fn, envir = asNamespace("celldex"))()), ref_names)
ref_hpca <- refs[["HumanPrimaryCellAtlasData"]]
ref_bp   <- refs[["BlueprintEncodeData"]]

sce <- as.SingleCellExperiment(seu)

log_msg("Running SingleR — HumanPrimaryCellAtlasData (broad types)...")
pred_hpca <- SingleR(test = sce, ref = ref_hpca, labels = ref_hpca$label.main)
log_msg("Running SingleR — BlueprintEncodeData (immune-focused, finer T-cell resolution)...")
pred_bp <- SingleR(test = sce, ref = ref_bp, labels = ref_bp$label.main)

seu$singler_hpca  <- pred_hpca$labels
seu$singler_bp    <- pred_bp$labels
seu$singler_score <- apply(pred_hpca$scores, 1, max, na.rm = TRUE)

p_score <- plotScoreHeatmap(pred_hpca) + labs(title = "SingleR scores -- HumanPrimaryCellAtlasData")
ggsave(heatmap_out, p_score, width = 14, height = 8)
log_msg(sprintf("SingleR score heatmap -> %s", heatmap_out))

# ---- simplify each reference's native labels down to this replica's categories ----
simplify_hpca <- function(label) {
  label <- as.character(label)
  case_when(
    grepl("Epithelial|Keratinocyte", label, ignore.case = TRUE) ~ "Malignant_Epithelial",
    grepl("^T_cell", label, ignore.case = TRUE)                 ~ "T_cell_broad",  # HPCA can't split CD4/CD8/Treg -- resolved via BP + markers below
    grepl("NK_cell|Natural killer", label, ignore.case = TRUE)  ~ "NK",
    grepl("Macrophage|Monocyte", label, ignore.case = TRUE)     ~ "Macrophage_Monocyte",
    grepl("B_cell|Pre-B|Pro-B", label, ignore.case = TRUE)      ~ "B_cell",
    grepl("DC", label)                                          ~ "DC",
    grepl("Fibroblast|Stromal", label, ignore.case = TRUE)      ~ "CAF",
    grepl("Endothelial", label, ignore.case = TRUE)             ~ "Endothelial",
    TRUE ~ NA_character_
  )
}
simplify_bp <- function(label) {
  label <- as.character(label)
  case_when(
    grepl("^CD8", label, ignore.case = TRUE)                    ~ "CD8_T",
    grepl("Treg", label, ignore.case = TRUE)                    ~ "Treg",
    grepl("^CD4", label, ignore.case = TRUE)                    ~ "CD4_T",
    grepl("NK cell", label, ignore.case = TRUE)                 ~ "NK",
    grepl("B-cell|B cell", label, ignore.case = TRUE)            ~ "B_cell",
    grepl("Monocyte|Macrophage", label, ignore.case = TRUE)     ~ "Macrophage_Monocyte",
    grepl("DC", label)                                          ~ "DC",
    grepl("Fibroblast", label, ignore.case = TRUE)              ~ "CAF",
    grepl("Epithelial", label, ignore.case = TRUE)              ~ "Malignant_Epithelial",
    grepl("Endothelial", label, ignore.case = TRUE)             ~ "Endothelial",
    TRUE ~ NA_character_
  )
}
seu$ct_hpca_simple <- simplify_hpca(seu$singler_hpca)
seu$ct_bp_simple   <- simplify_bp(seu$singler_bp)

# ============================================================================
# 3. CLUSTER-LEVEL CONSENSUS (majority vote within each cluster, not per-cell)
# ============================================================================
log_msg("=== Section 3: cluster-level SingleR consensus ===")
mode_or_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  names(sort(table(x), decreasing = TRUE))[1]
}

cluster_labels <- seu@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(
    dominant_hpca = mode_or_na(ct_hpca_simple),
    dominant_bp   = mode_or_na(ct_bp_simple),
    n_cells       = n(),
    median_score  = median(singler_score, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    cell_type_consensus = case_when(
      dominant_hpca == "T_cell_broad" & dominant_bp %in% c("CD8_T", "CD4_T", "Treg") ~ dominant_bp,
      dominant_hpca == "T_cell_broad" & is.na(dominant_bp)                            ~ "CD4_T",  # fallback
      dominant_hpca == "T_cell_broad"                                                 ~ dominant_bp,
      !is.na(dominant_bp)                                                             ~ dominant_bp,  # trust the immune-focused ref when it has an opinion
      TRUE                                                                            ~ dominant_hpca
    )
  )
log_msg("Cluster -> cell type mapping:")
for (i in seq_len(nrow(cluster_labels))) {
  r <- cluster_labels[i, ]
  log_msg(sprintf("  cluster %-3s n=%-5d hpca=%-14s bp=%-10s -> %-20s (median SingleR score=%.3f)",
                  r$seurat_clusters, r$n_cells, r$dominant_hpca %||% "NA", r$dominant_bp %||% "NA",
                  r$cell_type_consensus %||% "Unresolved", r$median_score))
}
seu$cell_type <- cluster_labels$cell_type_consensus[match(seu$seurat_clusters, cluster_labels$seurat_clusters)]
seu$cell_type[is.na(seu$cell_type)] <- "Unresolved"

# ============================================================================
# 4. MARKER-SCORE Treg REFINEMENT (the one split the reference never resolved)
# ============================================================================
log_msg("=== Section 4: marker-score Treg refinement ===")
if (length(markers_present$Treg) > 0 && length(markers_present$CD4_T) > 0) {
  seu <- AddModuleScore(seu, features = list(markers_present$Treg),  name = "TregModuleScore",  ctrl = 20)
  seu <- AddModuleScore(seu, features = list(markers_present$CD4_T), name = "CD4ModuleScore", ctrl = 20)
  seu$Treg_module_score <- seu$TregModuleScore1; seu$TregModuleScore1 <- NULL
  seu$CD4_module_score  <- seu$CD4ModuleScore1;  seu$CD4ModuleScore1  <- NULL

  foxp3_present <- "FOXP3" %in% rownames(seu)
  cd4_clusters <- cluster_labels %>% filter(cell_type_consensus == "CD4_T") %>% pull(seurat_clusters)
  reassigned <- character(0)
  for (cl in cd4_clusters) {
    cells_in_cl <- colnames(seu)[as.character(seu$seurat_clusters) == as.character(cl)]
    mean_treg <- mean(seu$Treg_module_score[cells_in_cl])
    mean_cd4  <- mean(seu$CD4_module_score[cells_in_cl])
    foxp3_frac <- if (foxp3_present) mean(GetAssayData(seu, layer = "data")["FOXP3", cells_in_cl] > 0) else NA_real_
    reassign <- mean_treg > mean_cd4 && (!foxp3_present || foxp3_frac >= 0.20)
    log_msg(sprintf("  cluster %-3s (CD4_T by SingleR): mean Treg score=%.3f  mean CD4 score=%.3f  FOXP3+ frac=%s -> %s",
                    cl, mean_treg, mean_cd4, if (foxp3_present) sprintf("%.1f%%", 100*foxp3_frac) else "NA (FOXP3 absent)",
                    if (reassign) "RECLASSIFY -> Treg" else "keep CD4_T"))
    if (reassign) reassigned <- c(reassigned, as.character(cl))
  }
  if (length(reassigned) > 0)
    seu$cell_type[seu$seurat_clusters %in% reassigned] <- "Treg"
  log_msg(sprintf("Treg refinement: %d/%d CD4_T cluster(s) reclassified to Treg", length(reassigned), length(cd4_clusters)))
} else {
  log_msg("Treg and/or CD4_T marker panels have zero genes present in this object -- skipping refinement.")
}

# ============================================================================
# 5. MARKER-GENE VALIDATION PLOT
# ============================================================================
p_dot <- DotPlot(seu, features = unique(unlist(markers_present)), group.by = "cell_type") +
  RotatedAxis() +
  labs(title = "Canonical marker genes by assigned cell type", x = "Gene", y = "Cell type")
ggsave(dotplot_out, p_dot, width = max(14, length(unique(unlist(markers_present))) * 0.4), height = 6)
log_msg(sprintf("Marker dot plot -> %s", dotplot_out))

# ============================================================================
# 6. FINAL COUNTS + UMAP + SAVE
# ============================================================================
ct_counts <- seu@meta.data %>% count(cell_type, name = "n_cells") %>% arrange(desc(n_cells))
write_tsv(ct_counts, counts_out)
log_msg("Final cell-type distribution:")
for (i in seq_len(nrow(ct_counts))) log_msg(sprintf("  %-22s %d", ct_counts$cell_type[i], ct_counts$n_cells[i]))
log_msg(sprintf("Cell-type counts -> %s", counts_out))

palette <- setNames(
  c("#E41A1C", "#377EB8", "#4DAF4A", "#FF7F00", "#984EA3", "#A65628",
    "#F781BF", "#999999", "#66C2A5", "#FFD92F", "#D9D9D9"),
  c(CATEGORIES, "Unresolved")
)
present_types <- intersect(names(palette), unique(seu$cell_type))

p_umap_ct <- DimPlot(seu, reduction = "umap", group.by = "cell_type", label = TRUE,
                      label.size = 3.2, repel = TRUE, cols = palette[present_types]) +
  labs(title = "GSE171894 -- Cell-type annotation") + theme(legend.text = element_text(size = 8))
p_side <- (DimPlot(seu, reduction = "umap", group.by = "hpv_status") + labs(title = "HPV status")) | p_umap_ct
ggsave(umap_out, p_side, width = 16, height = 6.5)
log_msg(sprintf("Cell-type UMAP -> %s", umap_out))

saveRDS(seu, annotated_out)
log_msg(sprintf("Annotated Seurat object -> %s (%d cell types incl. Unresolved)",
                annotated_out, length(unique(seu$cell_type))))

log_msg("=== DONE ===")
boot$finalize()
