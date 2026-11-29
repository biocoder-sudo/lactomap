## scRNA Tier 1, step 1 — QC, normalization, clustering (GSE171894).
##
## GSE171894: 4 BD Rhapsody Whole-Transcriptome samples (2 HPV+, 2 HPV-),
## manually fetched 2026-08-14 into project.yaml source_data.scrna_gse171894_dir.
## Verified directly against the real files before writing this parser (not
## assumed from the reference's own 01_download/02_qc scripts):
##   - 7 leading '#'-comment lines per file, embedding REAL per-sample
##     clinical metadata: Sequencing, Sample names, Species, Cancer, HPV
##     type, FIGO stage, Histopathology. This replaces the reference's
##     separate GEOquery::getGEO() pData() metadata fetch entirely -- we
##     don't use GEOquery (live-fetch, forbidden by the data acquisition
##     policy) and don't need to, since the same information is already
##     embedded in each manually-fetched file. Parsed below and carried
##     through as real per-cell metadata (hpv_status/figo_stage/
##     histopathology), not discarded.
##   - Header row (first non-comment line) = cell barcode IDs, ONE FEWER
##     field than the data rows below it (standard R rownames-via-header-
##     shortfall convention) -- data.table::fread() handles this natively
##     when skip is given as an explicit INTEGER line count. Deliberately
##     NOT using the reference's own `skip = "#"` (string-search) form here:
##     that searches for the first line CONTAINING "#", which is line 1
##     itself (every comment line starts with "#"), not "skip past all
##     comment lines" -- ambiguous/risky for this exact multi-comment-line
##     file shape. Comment-line count is computed from the file itself
##     (contiguous leading '#' run), never hardcoded as 7.
##   - fread() reads the .gz body via `cmd = "zcat ..."` rather than passing
##     the .gz path directly -- fread's native gz support needs the R.utils
##     package, confirmed missing on the first real run (2026-08-14); zcat
##     avoids that dependency entirely rather than adding it to the env.
##   - Values are BD Rhapsody DBEC-corrected counts (non-integer, can include
##     values like 523626.2) -- NOT raw UMI counts. Consistent with what
##     08_ccl5_treg_extraction.R (reference) already documented about this
##     platform.
##
## Pipeline: per-sample parse -> gene-intersection merge -> CreateSeuratObject
## (min.cells/min.features) -> percent.mt QC -> adaptive nFeature bounds
## (median +/- mad_multiplier*MAD, scrna.qc params) -> scDblFinder doublet
## removal (per-sample) -> LogNormalize -> HVG -> scale/PCA -> cluster/UMAP.
## Full funnel (raw -> post-CreateSeuratObject -> post-QC-filter -> post-
## doublet-removal cell counts) is tracked per sample in scrna_qc_summary.tsv,
## same "never silently discard, always audit" convention as
## preprocess_tcga_cesc_complete.R's sample_audit/gene_audit tables.
##
## Inputs (registry): scrna_gse171894_dir (raw, rule-local -- project.yaml
##                     source_data.scrna_gse171894_dir)
## Outputs (registry): scrna_seurat_qc, scrna_qc_summary, scrna_qc_violin_raw,
##                      scrna_qc_violin_filtered, scrna_qc_scatter,
##                      scrna_hvg_plot, scrna_pca_elbow, scrna_umap_clusters
## Config: scrna.qc.*, scrna.normalization.*, scrna.clustering.*
##
## Standalone : Rscript scripts/07_scrna/01_qc_normalization_clustering.R
## Snakemake  : workflow/rules/stage_scrna.smk -> scrna_qc_clustering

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
  library(SingleCellExperiment)
  library(scDblFinder)
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a)) b else a

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

log_msg("=== scRNA Tier 1.1 — QC, normalization, clustering (GSE171894) ===")

raw_dir <- boot$IN_raw(
  "scrna_gse171894_dir",
  debug_path = file.path(boot$root, boot$.project$source_data$scrna_gse171894_dir)
)

seurat_out      <- boot$OUT("scrna_seurat_qc")
summary_out     <- boot$OUT("scrna_qc_summary")
violin_raw_out  <- boot$OUT("scrna_qc_violin_raw")
violin_filt_out <- boot$OUT("scrna_qc_violin_filtered")
scatter_out     <- boot$OUT("scrna_qc_scatter")
hvg_out         <- boot$OUT("scrna_hvg_plot")
elbow_out       <- boot$OUT("scrna_pca_elbow")
umap_out        <- boot$OUT("scrna_umap_clusters")

min_cells    <- as.integer(boot$PAR("scrna", "qc", "min_cells",    default = 3))
min_features <- as.integer(boot$PAR("scrna", "qc", "min_features", default = 200))
mad_mult     <- as.numeric(boot$PAR("scrna", "qc", "mad_multiplier", default = 3))
mt_pct_max   <- as.numeric(boot$PAR("scrna", "qc", "mt_pct_max",   default = 20))
doublet_on   <- isTRUE(boot$PAR("scrna", "qc", "doublet_detection", default = TRUE))

norm_method  <- boot$PAR("scrna", "normalization", "method",              default = "LogNormalize")
scale_factor <- as.numeric(boot$PAR("scrna", "normalization", "scale_factor",        default = 10000))
n_hvg        <- as.integer(boot$PAR("scrna", "normalization", "n_variable_features", default = 2000))

npcs       <- as.integer(boot$PAR("scrna", "clustering", "npcs",       default = 50))
n_dims     <- as.integer(boot$PAR("scrna", "clustering", "n_dims",     default = 20))
resolution <- as.numeric(boot$PAR("scrna", "clustering", "resolution", default = 0.5))

log_msg(sprintf("QC: min_cells=%d min_features=%d mad_multiplier=%.1f mt_pct_max=%.0f doublet_detection=%s",
                min_cells, min_features, mad_mult, mt_pct_max, doublet_on))
log_msg(sprintf("Normalization: %s (scale_factor=%.0f, n_hvg=%d)  |  Clustering: npcs=%d n_dims=%d resolution=%.2f",
                norm_method, scale_factor, n_hvg, npcs, n_dims, resolution))

# ============================================================================
# 1. LOAD RAW FILES + EMBEDDED PER-SAMPLE CLINICAL METADATA
# ============================================================================
gz_files <- sort(list.files(raw_dir, pattern = "^GSM.*\\.txt\\.gz$", full.names = TRUE))
if (length(gz_files) == 0) stop("No GSM*.txt.gz files found under ", raw_dir, " -- check the manual fetch.")
log_msg(sprintf("Found %d sample files under %s:", length(gz_files), raw_dir))
for (f in gz_files) log_msg(sprintf("  %s", basename(f)))

parse_rhapsody_file <- function(path) {
  sample_id <- sub(".*/(GSM[0-9]+)_.*", "\\1", path)

  con <- gzfile(path, "rt")
  peek <- readLines(con, n = 20)
  close(con)
  is_comment <- grepl("^#", peek)
  n_comment  <- sum(cumprod(as.integer(is_comment)))  # length of the leading '#' run
  if (n_comment == 0) stop("No leading '#' comment lines found in ", path, " -- unexpected file format, check manually.")

  meta_lines <- peek[seq_len(n_comment)]
  meta_key <- trimws(sub("^#([^:]+):.*", "\\1", meta_lines))
  meta_val <- trimws(sub("^#[^:]+:\\s*", "", meta_lines))
  meta <- setNames(as.list(meta_val), meta_key)

  ## fread() can't read .gz directly without the R.utils package (confirmed
  ## 2026-08-14: "requires 'R.utils' package" error on the first real run) --
  ## shelling out to zcat avoids adding that dependency, and is faster than a
  ## readLines()+fread(text=) round-trip for files this size.
  raw <- data.table::fread(cmd = paste("zcat", shQuote(path)), skip = n_comment,
                            sep = "\t", header = TRUE, data.table = FALSE, showProgress = FALSE)
  gene_names <- as.character(raw[[1]])
  mat <- as.matrix(raw[, -1, drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- make.unique(gene_names)
  colnames(mat) <- paste0(sample_id, "_", colnames(mat))

  list(sample_id = sample_id, mat = Matrix::Matrix(mat, sparse = TRUE), meta = meta)
}

parsed <- lapply(gz_files, parse_rhapsody_file)
names(parsed) <- vapply(parsed, function(p) p$sample_id, character(1))

sample_meta_tbl <- bind_rows(lapply(parsed, function(p) {
  tibble(
    sample_id      = p$sample_id,
    sample_name    = p$meta[["Sample names"]] %||% NA_character_,
    hpv_status     = p$meta[["HPV type"]] %||% NA_character_,
    figo_stage     = p$meta[["FIGO stage"]] %||% NA_character_,
    histopathology = p$meta[["Histopathology"]] %||% NA_character_,
    n_cells_raw    = ncol(p$mat),
    n_genes_raw    = nrow(p$mat)
  )
}))
log_msg("=== Per-sample embedded clinical metadata (parsed from file comment headers, not a separate GEO metadata fetch) ===")
for (i in seq_len(nrow(sample_meta_tbl))) {
  r <- sample_meta_tbl[i, ]
  log_msg(sprintf("  %-12s %-16s FIGO=%-7s cells=%-5d genes=%-6d  %s",
                  r$sample_id, r$hpv_status, r$figo_stage, r$n_cells_raw, r$n_genes_raw, r$histopathology))
}

common_genes <- Reduce(intersect, lapply(parsed, function(p) rownames(p$mat)))
log_msg(sprintf("Common genes across all %d samples: %d", length(parsed), length(common_genes)))

counts <- do.call(cbind, lapply(parsed, function(p) p$mat[common_genes, , drop = FALSE]))
log_msg(sprintf("Combined matrix: %d genes x %d cells", nrow(counts), ncol(counts)))

cell_meta <- tibble(cell_barcode = colnames(counts)) %>%
  mutate(sample_id = sub("^(GSM[0-9]+)_.*", "\\1", cell_barcode)) %>%
  left_join(sample_meta_tbl %>% select(sample_id, sample_name, hpv_status, figo_stage, histopathology),
            by = "sample_id") %>%
  column_to_rownames("cell_barcode")
cell_meta <- cell_meta[colnames(counts), , drop = FALSE]

# ============================================================================
# 2. CREATE SEURAT OBJECT + QC METRICS
# ============================================================================
seu <- CreateSeuratObject(counts = counts, project = "GSE171894",
                           min.cells = min_cells, min.features = min_features,
                           meta.data = cell_meta)
seu$orig.ident <- seu$sample_id  # override the single fixed project-name default with real per-cell sample_id
Idents(seu) <- seu$orig.ident

n_after_mincf <- table(seu$orig.ident)
log_msg(sprintf("After CreateSeuratObject (min.cells=%d, min.features=%d): %d cells total",
                min_cells, min_features, ncol(seu)))

seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
mt_genes_present <- sum(grepl("^MT-", rownames(seu)))
log_msg(sprintf("Mitochondrial genes (^MT-) present in panel: %d", mt_genes_present))
if (mt_genes_present == 0)
  log_msg("WARNING: no ^MT- genes in this targeted panel -- percent.mt is 0 for all cells, so mt_pct_max filtering has no effect on this axis. Not treated as an error (targeted panels can legitimately omit mito genes), but flagged rather than silently trusted.")

p_violin_raw <- VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                         group.by = "orig.ident", ncol = 3, pt.size = 0)
ggsave(violin_raw_out, p_violin_raw, width = 12, height = 5)
log_msg(sprintf("Pre-filter QC violin -> %s", violin_raw_out))

p_scatter <- FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "percent.mt", group.by = "orig.ident") +
  FeatureScatter(seu, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by = "orig.ident")
ggsave(scatter_out, p_scatter, width = 12, height = 5)
log_msg(sprintf("QC scatter -> %s", scatter_out))

# ============================================================================
# 3. ADAPTIVE nFeature FILTER + mt_pct_max
# ============================================================================
nfeat <- seu$nFeature_RNA
med_nfeat <- median(nfeat); mad_nfeat <- mad(nfeat)
lo_bound <- med_nfeat - mad_mult * mad_nfeat
hi_bound <- med_nfeat + mad_mult * mad_nfeat
log_msg(sprintf("Adaptive nFeature_RNA bounds: median=%.0f MAD=%.0f (x%.1f) -> [%.0f, %.0f]",
                med_nfeat, mad_nfeat, mad_mult, lo_bound, hi_bound))

n_before_qc <- ncol(seu)
seu <- subset(seu, subset = nFeature_RNA >= lo_bound & nFeature_RNA <= hi_bound & percent.mt < mt_pct_max)
n_after_qc <- table(seu$orig.ident)
log_msg(sprintf("QC filter (adaptive nFeature + percent.mt < %.0f): %d -> %d cells", mt_pct_max, n_before_qc, ncol(seu)))

p_violin_filt <- VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
                          group.by = "orig.ident", ncol = 3, pt.size = 0)
ggsave(violin_filt_out, p_violin_filt, width = 12, height = 5)
log_msg(sprintf("Post-filter QC violin -> %s", violin_filt_out))

# ============================================================================
# 4. DOUBLET DETECTION (scDblFinder, per-sample)
# ============================================================================
if (doublet_on) {
  sce <- as.SingleCellExperiment(seu)
  sce <- scDblFinder(sce, samples = "orig.ident")
  seu$scDblFinder.class <- sce$scDblFinder.class
  n_before_db <- ncol(seu)
  seu <- subset(seu, subset = scDblFinder.class == "singlet")
  n_after_db <- table(seu$orig.ident)
  log_msg(sprintf("Doublet removal (scDblFinder, per-sample): %d -> %d cells (%d doublets removed)",
                  n_before_db, ncol(seu), n_before_db - ncol(seu)))
} else {
  n_after_db <- table(seu$orig.ident)
  log_msg("Doublet detection disabled (scrna.qc.doublet_detection: false)")
}

# ============================================================================
# 5. NORMALIZATION, HVG, SCALE, PCA
# ============================================================================
seu <- NormalizeData(seu, normalization.method = norm_method, scale.factor = scale_factor, verbose = FALSE)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = n_hvg, verbose = FALSE)
top10 <- head(VariableFeatures(seu), 10)
p_hvg <- VariableFeaturePlot(seu)
p_hvg <- LabelPoints(plot = p_hvg, points = top10, repel = TRUE)
ggsave(hvg_out, p_hvg, width = 7, height = 6)
log_msg(sprintf("HVG plot -> %s (top: %s)", hvg_out, paste(top10, collapse = ", ")))

seu <- ScaleData(seu, verbose = FALSE)
seu <- RunPCA(seu, npcs = npcs, verbose = FALSE)
p_elbow <- ElbowPlot(seu, ndims = npcs)
ggsave(elbow_out, p_elbow, width = 7, height = 5)
log_msg(sprintf("PCA elbow plot -> %s (npcs=%d, using dims=1:%d for clustering)", elbow_out, npcs, n_dims))

# ============================================================================
# 6. CLUSTERING + UMAP
# ============================================================================
seu <- FindNeighbors(seu, dims = 1:n_dims, verbose = FALSE)
seu <- FindClusters(seu, resolution = resolution, verbose = FALSE)
seu <- RunUMAP(seu, dims = 1:n_dims, verbose = FALSE)

n_clusters <- length(unique(seu$seurat_clusters))
log_msg(sprintf("Clustering: %d clusters at resolution=%.2f", n_clusters, resolution))

p_umap <- DimPlot(seu, reduction = "umap", group.by = "seurat_clusters", label = TRUE) +
  ggtitle(sprintf("Clusters (res=%.2f, n=%d)", resolution, n_clusters)) +
  DimPlot(seu, reduction = "umap", group.by = "hpv_status") + ggtitle("HPV status")
ggsave(umap_out, p_umap, width = 13, height = 6)
log_msg(sprintf("UMAP -> %s", umap_out))

# ============================================================================
# 7. QC SUMMARY (full funnel, per sample) + SAVE
# ============================================================================
funnel <- sample_meta_tbl %>%
  mutate(
    n_cells_after_mincellsfeatures = as.integer(n_after_mincf[sample_id]),
    n_cells_after_qc_filter        = as.integer(n_after_qc[sample_id]),
    n_cells_final                  = as.integer(n_after_db[sample_id])
  ) %>%
  mutate(across(starts_with("n_cells_after"), ~ replace_na(.x, 0L)),
         n_cells_final = replace_na(n_cells_final, 0L))

per_sample_stats <- as_tibble(seu@meta.data) %>%
  group_by(sample_id = orig.ident) %>%
  summarise(median_nFeature = median(nFeature_RNA), median_nCount = median(nCount_RNA),
            median_percent_mt = median(percent.mt), n_clusters_present = n_distinct(seurat_clusters),
            .groups = "drop")

qc_summary <- funnel %>% left_join(per_sample_stats, by = "sample_id")
write_tsv(qc_summary, summary_out)
log_msg(sprintf("QC summary -> %s", summary_out))
for (i in seq_len(nrow(qc_summary))) {
  r <- qc_summary[i, ]
  log_msg(sprintf("  %-12s raw=%-5d ->mincf=%-5d ->qc=%-5d ->final=%-5d  medFeat=%.0f medCount=%.0f medMT=%.2f%%",
                  r$sample_id, r$n_cells_raw, r$n_cells_after_mincellsfeatures,
                  r$n_cells_after_qc_filter, r$n_cells_final,
                  r$median_nFeature, r$median_nCount, r$median_percent_mt))
}

saveRDS(seu, seurat_out)
log_msg(sprintf("Final Seurat object -> %s (%d genes x %d cells, %d clusters)",
                seurat_out, nrow(seu), ncol(seu), n_clusters))

log_msg("=== DONE ===")
boot$finalize()
