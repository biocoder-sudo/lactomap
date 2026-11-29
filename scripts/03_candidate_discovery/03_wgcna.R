## Stage C — WGCNA network construction + module-trait correlation.
##
## Input : batch-corrected VST matrix (Stage B) + clinical metadata.
## Steps : soft-threshold selection -> blockwiseModules -> module eigengenes
##         -> module-trait correlation (bundled in one script, matching what
##         the reference's separate module_trait/hub_genes stubs never
##         actually implemented — see stage_c_discovery.smk rule comment).
##
## DELIBERATE OPTIMIZATIONS over LactoMap_rerun's 03_wgcna.R (each independently
## justified, not a wholesale rewrite):
##
##   1. Correlation function: bicor (biweight midcorrelation) instead of the
##      implicit Pearson default, in BOTH pickSoftThreshold and
##      blockwiseModules (corOptions = list(maxPOutliers = 0.1)). Bicor
##      down-weights outlier samples/genes automatically; Pearson doesn't,
##      and VST expression data — even after QC — routinely has enough
##      residual outlier structure to distort a plain Pearson adjacency
##      matrix. Using the SAME corFnc in both steps also keeps the chosen
##      soft power consistent with the network actually built (the reference
##      picks power under Pearson but builds the network under an implicit
##      Pearson network too, so this isn't a correctness bug there — but
##      switching correlation function without re-picking power would have
##      been one, which is why both calls change together here).
##
##   2. maxBlockSize explicitly set to n_top_genes (with a safety margin).
##      With n_top_genes=5000, WGCNA's package default maxBlockSize (5000)
##      happens to fit in one block today — but that's incidental, not
##      guaranteed. If n_top_genes is later increased in params.yaml without
##      this being noticed, blockwiseModules would silently split into
##      multiple blocks, introducing block-boundary module-detection
##      artifacts with no error or warning. Setting it explicitly, tied to
##      the actual gene count, removes that failure mode.
##
##   3. replaceMissingAdjacencies = TRUE — defensive pairing with bicor: bicor
##      can produce NA adjacency entries on degenerate inputs (e.g. genes
##      with many tied values); left FALSE (the WGCNA default), those NAs
##      propagate into the TOM and can silently corrupt downstream module
##      detection. TRUE replaces them with 0 (no connection) instead.
##
##   4. Module-trait correlation switched from Pearson to Spearman. OS.time
##      is right-skewed/censored and figo_score is an ordinal ranking, not a
##      continuous linear scale — neither satisfies Pearson's linearity/
##      normality assumptions well. Spearman (rank-based) is the standard
##      appropriate choice for both trait types and doesn't require changing
##      anything else about the correlation-matrix computation.
##
## Left UNCHANGED from the reference (considered, not overlooked):
##   - networkType="signed hybrid", TOMType="signed": already the modern
##     recommended choice over "unsigned" (which discards correlation sign
##     entirely); switching hybrid->pure "signed" is a much smaller, more
##     debatable difference not clearly justified enough to change here.
##   - minModuleSize=30, mergeCutHeight=0.25, deepSplit=2,
##     pamRespectsDendro=FALSE, reassignThreshold=1e-6: standard WGCNA
##     tutorial defaults, appropriate for this sample/gene count.
##   - R² >= 0.85 auto-pick threshold for soft power: defensible either way
##     (0.80 is also common in the literature); not changed.
##
## Outputs: wgcna_network, wgcna_modules, wgcna_module_trait,
##          wgcna_soft_threshold, wgcna_dendrogram, wgcna_module_trait_heatmap
##
## Standalone : Rscript scripts/03_candidate_discovery/03_wgcna.R
## Snakemake  : workflow/rules/stage_c_discovery.smk -> wgcna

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
  library(WGCNA)
  library(dplyr)
  library(readr)
  library(ggplot2)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

options(stringsAsFactors = FALSE)
WGCNA::allowWGCNAThreads(nThreads = boot$THREADS)

vst_path  <- boot$IN("vst_batch_corrected")
meta_path <- boot$IN("vst_metadata")

out_net   <- boot$OUT("wgcna_network")
out_mod   <- boot$OUT("wgcna_modules")
out_trait <- boot$OUT("wgcna_module_trait")
out_sft   <- boot$OUT("wgcna_soft_threshold")
out_dend  <- boot$OUT("wgcna_dendrogram")
out_heat  <- boot$OUT("wgcna_module_trait_heatmap")

n_top_genes <- boot$PAR("wgcna", "n_top_genes", default = 5000L)
soft_power  <- boot$PAR("wgcna", "soft_power", default = NULL)
min_mod     <- boot$PAR("wgcna", "min_module_size", default = 30L)
merge_cut   <- boot$PAR("wgcna", "merge_cut_height", default = 0.25)

cor_options <- list(maxPOutliers = 0.1)

log_msg("=== Stage C — WGCNA network construction ===")

# ============================================================
# 1. LOAD VST MATRIX + METADATA
# ============================================================
vst_mat <- readRDS(vst_path)
log_msg(sprintf("VST matrix: %d genes x %d samples", nrow(vst_mat), ncol(vst_mat)))

meta <- readRDS(meta_path)

common_samples <- intersect(colnames(vst_mat), rownames(meta))
vst_mat <- vst_mat[, common_samples]
meta    <- meta[common_samples, ]
log_msg(sprintf("Samples after alignment: %d", ncol(vst_mat)))

for (col in c("OS.time", "OS.event", "age_years", "figo_stage")) {
  if (!col %in% colnames(meta))
    stop(sprintf("Required trait column '%s' missing from vst_metadata", col))
}

# ============================================================
# 2. SELECT TOP VARIABLE GENES
# ============================================================
log_msg(sprintf("Selecting top %d most variable genes...", n_top_genes))
gene_vars <- apply(vst_mat, 1, var)
top_idx   <- order(gene_vars, decreasing = TRUE)[seq_len(min(n_top_genes, nrow(vst_mat)))]
expr_top  <- t(vst_mat[top_idx, ])  # WGCNA needs samples x genes
log_msg(sprintf("Expression matrix for WGCNA: %d samples x %d genes",
                nrow(expr_top), ncol(expr_top)))

# ============================================================
# 3. SAMPLE/GENE QUALITY CHECK
# ============================================================
gsg <- goodSamplesGenes(expr_top, verbose = 0)
if (!gsg$allOK) {
  log_msg(sprintf("Removing %d bad genes and %d bad samples",
                  sum(!gsg$goodGenes), sum(!gsg$goodSamples)))
  expr_top <- expr_top[gsg$goodSamples, gsg$goodGenes]
  meta     <- meta[gsg$goodSamples, ]
}
log_msg(sprintf("Final WGCNA matrix: %d samples x %d genes", nrow(expr_top), ncol(expr_top)))

max_block <- max(n_top_genes, ncol(expr_top)) + 500L

# ============================================================
# 4. SOFT-THRESHOLD SELECTION (bicor)
# ============================================================
log_msg("Picking soft-thresholding power (bicor, this may take a few minutes)...")
powers <- c(1:10, seq(12, 20, 2))
sft <- pickSoftThreshold(
  expr_top,
  powerVector = powers,
  networkType = "signed hybrid",
  corFnc      = "bicor",
  corOptions  = cor_options,
  verbose     = 0
)

sft_df <- data.frame(
  power         = sft$fitIndices$Power,
  scale_free_R2 = -sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq,
  mean_k        = sft$fitIndices$mean.k.
)

if (is.null(soft_power)) {
  good_pow <- sft_df$power[sft_df$scale_free_R2 >= 0.85]
  soft_power <- if (length(good_pow) > 0) min(good_pow) else {
    log_msg("WARNING: R^2 < 0.85 for all powers -- using power with highest R^2")
    sft_df$power[which.max(sft_df$scale_free_R2)]
  }
}
log_msg(sprintf("Selected soft-thresholding power: %d (R^2=%.3f, mean k=%.1f)",
                soft_power,
                sft_df$scale_free_R2[sft_df$power == soft_power],
                sft_df$mean_k[sft_df$power == soft_power]))

p_sft <- ggplot(sft_df, aes(x = power)) +
  geom_line(aes(y = scale_free_R2), colour = "#E41A1C") +
  geom_point(aes(y = scale_free_R2), colour = "#E41A1C", size = 2) +
  geom_text(aes(y = scale_free_R2, label = power), vjust = -0.8, size = 3) +
  geom_hline(yintercept = 0.85, linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = soft_power, linetype = "dotted", colour = "steelblue") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(title = sprintf("Soft-Threshold Selection (chosen power = %d, bicor)", soft_power),
       x = "Soft-thresholding power",
       y = expression(R^2~"(scale-free topology fit)")) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))
ggsave(out_sft, p_sft, width = 7, height = 4)
log_msg(sprintf("Soft-threshold plot saved -> %s", out_sft))

# ============================================================
# 5. NETWORK CONSTRUCTION (blockwiseModules, bicor)
# ============================================================
log_msg(sprintf(
  "Building WGCNA network (power=%d, minModuleSize=%d, mergeCutHeight=%.2f, maxBlockSize=%d)...",
  soft_power, min_mod, merge_cut, max_block
))

net <- blockwiseModules(
  expr_top,
  power                    = soft_power,
  networkType              = "signed hybrid",
  TOMType                  = "signed",
  corType                  = "bicor",
  maxPOutliers             = cor_options$maxPOutliers,
  replaceMissingAdjacencies = TRUE,
  maxBlockSize             = max_block,
  minModuleSize            = min_mod,
  mergeCutHeight           = merge_cut,
  reassignThreshold        = 1e-6,
  deepSplit                = 2,
  pamRespectsDendro        = FALSE,
  numericLabels             = FALSE,
  saveTOMs                  = FALSE,
  verbose                   = 0
)

n_modules <- length(unique(net$colors)) - 1L  # exclude grey
log_msg(sprintf("Modules detected: %d (excluding grey/unassigned)", n_modules))
mod_sizes <- sort(table(net$colors), decreasing = TRUE)
for (nm in names(mod_sizes)) log_msg(sprintf("  %-20s %d genes", nm, mod_sizes[nm]))

saveRDS(net, out_net)
log_msg(sprintf("Network object saved -> %s", out_net))

# ============================================================
# 6. MODULE ASSIGNMENT TABLE
# ============================================================
module_df <- data.frame(
  gene   = colnames(expr_top),
  module = net$colors,
  stringsAsFactors = FALSE
) %>% arrange(module, gene)
write_tsv(module_df, out_mod)
log_msg(sprintf("Module table saved -> %s (%d genes)", out_mod, nrow(module_df)))

# ============================================================
# 7. MODULE EIGENGENES
# ============================================================
ME <- moduleEigengenes(expr_top, colors = net$colors)$eigengenes
ME <- orderMEs(ME)
log_msg(sprintf("Module eigengenes: %d MEs x %d samples", ncol(ME), nrow(ME)))

# ============================================================
# 8. TRAIT MATRIX
# ============================================================
figo_score <- function(stage) {
  # NOTE: the reference's map (LactoMap_rerun) is missing bare "Stage I" and
  # "Stage II" entries (unspecified sub-stage) even though the actual clinical
  # data has them: 18 + 17 = 35 patients (checked 2026-08-04, before Stage B's
  # survival/covariate filtering). Left unmapped, that's 35 samples silently
  # dropped from the figo_score trait correlation with no warning. Added here
  # at the modal/most-representative sub-stage for each (IB for bare "I" —
  # IB1/IB2/IB together are the most common sub-stages in this cohort; IIA for
  # bare "II"), which only needs to preserve rank order for the Spearman
  # correlation used below, not exact clinical precision.
  stage_map <- c(
    "Stage IA" = 1, "Stage IA1" = 1, "Stage IA2" = 1,
    "Stage IB" = 2, "Stage IB1" = 2, "Stage IB2" = 3, "Stage I" = 2,
    "Stage IIA" = 4, "Stage IIA1" = 4, "Stage IIA2" = 4, "Stage II" = 4,
    "Stage IIB" = 5,
    "Stage IIIA" = 6, "Stage IIIB" = 7, "Stage III" = 6,
    "Stage IVA" = 8, "Stage IVB" = 9, "Stage IV" = 8
  )
  as.numeric(stage_map[stage])
}

traits <- data.frame(
  OS.time    = as.numeric(meta$OS.time),
  OS.event   = as.integer(meta$OS.event),
  age_years  = as.numeric(meta$age_years),
  figo_score = figo_score(meta$figo_stage),
  row.names  = rownames(meta)
)[rownames(ME), ]

log_msg(sprintf("Trait matrix: %d samples x %d traits", nrow(traits), ncol(traits)))
log_msg(sprintf("Trait NAs: OS.time=%d | OS.event=%d | age=%d | figo=%d",
                sum(is.na(traits$OS.time)), sum(is.na(traits$OS.event)),
                sum(is.na(traits$age_years)), sum(is.na(traits$figo_score))))

# ============================================================
# 9. MODULE-TRAIT CORRELATION (Spearman)
# ============================================================
log_msg("Computing module-trait correlations (Spearman)...")
ME_cor  <- matrix(NA, ncol(ME), ncol(traits), dimnames = list(colnames(ME), colnames(traits)))
ME_pval <- ME_cor

for (tr in colnames(traits)) {
  ok <- !is.na(traits[[tr]])
  for (me in colnames(ME)) {
    # suppressWarnings: Spearman's exact p-value is undefined with ties (routine
    # for ordinal/expression data) — R warns on every call; harmless, not logged.
    res <- tryCatch(
      suppressWarnings(cor.test(ME[ok, me], traits[[tr]][ok], method = "spearman")),
      error = function(e) list(estimate = NA, p.value = NA)
    )
    ME_cor[me, tr]  <- res$estimate
    ME_pval[me, tr] <- res$p.value
  }
}

trait_result <- list(
  ME         = ME,
  cor        = ME_cor,
  pval       = ME_pval,
  traits     = traits,
  soft_power = soft_power,
  sft_table  = sft_df,
  cor_method = "spearman"
)
saveRDS(trait_result, out_trait)
log_msg(sprintf("Module-trait correlation saved -> %s", out_trait))

# ============================================================
# 10. DENDROGRAM
# ============================================================
pdf(out_dend, width = 12, height = 6)
plotDendroAndColors(
  net$dendrograms[[1]],
  net$colors[net$blockGenes[[1]]],
  "Module colours",
  dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05,
  main = "WGCNA Gene Dendrogram and Module Colours"
)
dev.off()
log_msg(sprintf("Dendrogram saved -> %s", out_dend))

# ============================================================
# 11. MODULE-TRAIT HEATMAP
# ============================================================
heat_df <- expand.grid(module = rownames(ME_cor), trait = colnames(ME_cor),
                        stringsAsFactors = FALSE)
heat_df$cor  <- as.vector(ME_cor)
heat_df$pval <- as.vector(ME_pval)
heat_df$label <- with(heat_df, sprintf("%.2f\n(%s)",
  ifelse(is.na(cor), NA, round(cor, 2)),
  ifelse(is.na(pval), "NA",
         ifelse(pval < 0.001, "<0.001",
                ifelse(pval < 0.01, "<0.01",
                       ifelse(pval < 0.05, "<0.05", sprintf("%.2f", pval)))))
))

p_heat <- ggplot(heat_df, aes(x = trait, y = module, fill = cor)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = label), size = 2.2, lineheight = 0.9) +
  scale_fill_gradient2(low = "#313695", mid = "white", high = "#A50026",
                        midpoint = 0, limits = c(-1, 1), name = "Spearman r") +
  labs(title = "WGCNA Module-Trait Correlations (TCGA-CESC)",
       subtitle = sprintf("%d modules | %d samples | power=%d | bicor network",
                          n_modules, nrow(ME), soft_power),
       x = "Clinical Trait", y = "Module Eigengene") +
  theme_bw(base_size = 10) +
  theme(axis.text.y = element_text(size = 8),
        axis.text.x = element_text(angle = 30, hjust = 1),
        plot.title = element_text(face = "bold"),
        legend.position = "right")

h_height <- max(6, n_modules * 0.35 + 2)
ggsave(out_heat, p_heat, width = 7, height = h_height, limitsize = FALSE)
log_msg(sprintf("Module-trait heatmap saved -> %s", out_heat))

# ============================================================
# 12. SUMMARY
# ============================================================
log_msg("=== WGCNA COMPLETE ===")
log_msg(sprintf("Soft power:       %d", soft_power))
log_msg(sprintf("Genes in network: %d", length(net$colors)))
log_msg(sprintf("Modules detected: %d (+ grey unassigned)", n_modules))

os_cors <- ME_cor[, "OS.time"]
os_cors <- sort(os_cors[!is.na(os_cors)], decreasing = TRUE)
log_msg("Top modules correlated with OS.time (Spearman):")
for (nm in names(head(os_cors, 5)))
  log_msg(sprintf("  %-25s r=%.3f  p=%.4f", nm, ME_cor[nm, "OS.time"], ME_pval[nm, "OS.time"]))

boot$finalize()
