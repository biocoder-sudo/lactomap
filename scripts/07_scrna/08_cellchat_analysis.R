## scRNA Tier 3, step 1 — CellChat cell-cell communication analysis (GSE171894).
##
## Tests whether the metabolically-active myeloid population (M1_like, per
## 05_subtype_metabolic_analysis.R's finding that M1_like -- NOT M2_TAM --
## carries the higher hypoxia/Warburg/lactylation signal) sends specific
## ligand-receptor signals toward Exhausted_CD8 specifically, versus toward
## Naive_CD8/Effector_CD8 -- upgrading "these cell states co-occur with
## elevated metabolic activity" into "here is a plausible direct signaling
## mechanism", or ruling that out if the data doesn't support it.
##
## TWO DELIBERATE DEPARTURES FROM THE REFERENCE (05_cellchat.R):
##
## 1. SUBTYPE-RESOLVED GROUPS, not the reference's 11 lumped cell types.
##    Uses Tier 2.1's functional subtypes (Naive_CD8/Effector_CD8/
##    Exhausted_CD8, CD56bright_NK/CD56dim_NK, M1_like/M2_TAM) wherever
##    Tier 2.1 subclustered them, falling back to the broader Tier 1
##    cell_type for everything else (Malignant_Epithelial, CD4_T, Treg,
##    B_cell, CAF -- DC and Endothelial got 0 cells in annotation, so they
##    never appear). This is the whole point of building CellChat now
##    rather than earlier -- lumping CD8_T into one group the way the
##    reference does would make it structurally impossible to ask whether
##    Exhausted_CD8 specifically receives different signals than
##    Naive/Effector, which is exactly this analysis's purpose.
##
## 2. CellChatDB restricted to Secreted Signaling + Cell-Cell Contact, NOT
##    the reference's Secreted-Signaling-only subset. Checkpoint ligand-
##    receptor pairs (CD274/PDCD1, CD80/CD86-CTLA4) are membrane-bound, not
##    secreted -- they live in CellChatDB's Cell-Cell Contact category.
##    Excluding it would silently drop the exact interaction class most
##    relevant to everything found in Tier 2 (checkpoint localization,
##    exhaustion validation).
##
## CellChat ITSELF (github.com/jinworks/CellChat) is installed by
## workflow/envs/r-scrna.post-deploy.sh, not listed in r-scrna.yaml's
## dependencies (not on conda/bioconda). Checked explicitly below --
## stops with an actionable message if that install didn't succeed, rather
## than silently producing no output (unlike estimate elsewhere in this
## pipeline, there's no meaningful placeholder for a missing communication
## analysis).
##
## Inputs (registry): scrna_seurat_scored, scrna_subcluster_cd8,
##                     scrna_subcluster_nk, scrna_subcluster_macrophage
## Outputs (registry): scrna_cellchat_obj, scrna_cellchat_network_plot,
##                      scrna_cellchat_myeloid_cd8_bubble,
##                      scrna_cellchat_myeloid_cd8_table,
##                      scrna_cellchat_signaling_role_plot
##
## Standalone : Rscript scripts/07_scrna/08_cellchat_analysis.R
## Snakemake  : workflow/rules/stage_scrna.smk -> scrna_cellchat_analysis

.root <- local({
  d <- getwd()
  while (!file.exists(file.path(d, "config", "paths.yaml")) && d != dirname(d))
    d <- dirname(d)
  d
})
source(file.path(.root, "scripts", "utils", "snakemake_bootstrap.R"))
boot <- boot_init(if (exists("snakemake", inherits = FALSE)) snakemake else NULL)
boot$set_seed()

if (!requireNamespace("CellChat", quietly = TRUE))
  stop("CellChat is not installed. workflow/envs/r-scrna.post-deploy.sh should install it ",
       "automatically after the env builds (github.com/jinworks/CellChat, not on conda/bioconda) ",
       "-- if it's still missing, the post-deploy hook likely failed (e.g. GitHub unreachable ",
       "during the env build); rerun `snakemake --conda-create-envs-only` to retry, or install ",
       "manually: Rscript -e \"remotes::install_github('jinworks/CellChat')\"")

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

log_msg("=== scRNA Tier 3.1 — CellChat cell-cell communication ===")

scored_path <- boot$IN("scrna_seurat_scored")
cd8_path    <- boot$IN("scrna_subcluster_cd8")
nk_path     <- boot$IN("scrna_subcluster_nk")
mac_path    <- boot$IN("scrna_subcluster_macrophage")

obj_out          <- boot$OUT("scrna_cellchat_obj")
network_out      <- boot$OUT("scrna_cellchat_network_plot")
bubble_out       <- boot$OUT("scrna_cellchat_myeloid_cd8_bubble")
table_out        <- boot$OUT("scrna_cellchat_myeloid_cd8_table")
signaling_out    <- boot$OUT("scrna_cellchat_signaling_role_plot")

# ============================================================================
# 1. BUILD SUBTYPE-RESOLVED COMMUNICATION GROUPS
# ============================================================================
seu <- readRDS(scored_path)
log_msg(sprintf("Loaded full scored object: %d cells, cell types: %s",
                ncol(seu), paste(sort(unique(seu$cell_type)), collapse = ", ")))

extract_subtype <- function(path) {
  s <- readRDS(path)
  if (is.null(s)) return(tibble(cell_barcode = character(0), subtype = character(0)))
  tibble(cell_barcode = colnames(s), subtype = as.character(s$subtype))
}
subtype_lookup <- bind_rows(extract_subtype(cd8_path), extract_subtype(nk_path), extract_subtype(mac_path))
log_msg(sprintf("Subtype labels available for %d cells (CD8_T/NK/Macrophage_Monocyte compartments)", nrow(subtype_lookup)))

cell_meta <- tibble(cell_barcode = colnames(seu), cell_type = as.character(seu$cell_type)) %>%
  left_join(subtype_lookup, by = "cell_barcode") %>%
  mutate(communication_group = ifelse(!is.na(subtype), subtype, cell_type))

seu$communication_group <- cell_meta$communication_group[match(colnames(seu), cell_meta$cell_barcode)]
seu <- seu[, !is.na(seu$communication_group) & seu$communication_group != "Unresolved"]

group_counts <- table(seu$communication_group)
log_msg("Communication groups (subtype-resolved where available):")
for (g in names(sort(group_counts, decreasing = TRUE)))
  log_msg(sprintf("  %-22s n=%d%s", g, group_counts[g], if (group_counts[g] < 50) "  (small group -- interpret cautiously)" else ""))

# ============================================================================
# 2. CREATE CELLCHAT OBJECT
# ============================================================================
data_input <- GetAssayData(seu, layer = "data")
meta <- data.frame(communication_group = seu$communication_group, row.names = colnames(seu))

cellchat <- createCellChat(object = data_input, meta = meta, group.by = "communication_group")

## Secreted Signaling + Cell-Cell Contact -- see header for why Cell-Cell
## Contact (checkpoint L-R pairs) can't be dropped here.
CellChatDB.use <- subsetDB(CellChatDB.human, search = c("Secreted Signaling", "Cell-Cell Contact"), key = "annotation")
cellchat@DB <- CellChatDB.use
log_msg(sprintf("CellChatDB interactions in use (Secreted Signaling + Cell-Cell Contact): %d", nrow(CellChatDB.use$interaction)))

# ============================================================================
# 3. INFERENCE
# ============================================================================
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat, do.fast = FALSE)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "triMean", nboot = 100, seed.use = boot$SEED)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

n_interactions <- sum(cellchat@net$count)
log_msg(sprintf("Total significant interactions across all group pairs: %d", n_interactions))

saveRDS(cellchat, obj_out)
log_msg(sprintf("CellChat object -> %s", obj_out))

# ============================================================================
# 4. GLOBAL NETWORK PLOT
# ============================================================================
pdf(network_out, width = 10, height = 10)
netVisual_circle(cellchat@net$weight, vertex.weight = as.numeric(group_counts[dimnames(cellchat@net$weight)[[1]]]),
                  weight.scale = TRUE, label.edge = FALSE,
                  title.name = "Interaction strength -- all communication groups")
dev.off()
log_msg(sprintf("Global network plot -> %s", network_out))

# ============================================================================
# 5. SIGNALING ROLE (overall incoming vs outgoing)
# ============================================================================
tryCatch({
  p_role <- netAnalysis_signalingRole_scatter(cellchat) + labs(title = "Signaling role -- incoming vs outgoing strength")
  ggsave(signaling_out, p_role, width = 9, height = 7)
  log_msg(sprintf("Signaling role plot -> %s", signaling_out))
}, error = function(e) {
  log_msg(sprintf("Signaling role plot failed: %s -- skipping.", conditionMessage(e)))
  ggsave(signaling_out, ggplot() + theme_void() + annotate("text", x = 0, y = 0, label = "Signaling role scatter failed -- see log.") + xlim(-1,1) + ylim(-1,1), width = 6, height = 4)
})

# ============================================================================
# 6. TARGETED: M1_like / M2_TAM (sources) -> CD8 subtypes (targets)
# ============================================================================
myeloid_groups <- intersect(c("M1_like", "M2_TAM"), names(group_counts))
cd8_groups     <- intersect(c("Naive_CD8", "Effector_CD8", "Exhausted_CD8"), names(group_counts))
log_msg(sprintf("Targeted comparison -- sources: %s | targets: %s",
                paste(myeloid_groups, collapse = ", "), paste(cd8_groups, collapse = ", ")))

if (length(myeloid_groups) == 0 || length(cd8_groups) == 0) {
  log_msg("Myeloid or CD8 subtype groups missing from this run's communication_group set -- writing placeholder outputs.")
  write_tsv(tibble(note = "NOT AVAILABLE: myeloid or CD8 subtype groups absent from this run."), table_out)
  ggsave(bubble_out, ggplot() + theme_void() + annotate("text", x = 0, y = 0, label = "Myeloid or CD8 subtype groups absent.") + xlim(-1,1) + ylim(-1,1), width = 6, height = 4)
} else {
  interaction_tbl <- subsetCommunication(cellchat, sources.use = myeloid_groups, targets.use = cd8_groups)
  if (is.null(interaction_tbl) || nrow(interaction_tbl) == 0) {
    log_msg("No significant Myeloid -> CD8 interactions survived filtering (min.cells=10, default p-value threshold).")
    write_tsv(tibble(note = "No significant interactions M1_like/M2_TAM -> CD8 subtypes at the default threshold."), table_out)
    ggsave(bubble_out, ggplot() + theme_void() + annotate("text", x = 0, y = 0, label = "No significant Myeloid -> CD8 interactions.") + xlim(-1,1) + ylim(-1,1), width = 6, height = 4)
  } else {
    write_tsv(as_tibble(interaction_tbl), table_out)
    log_msg(sprintf("Myeloid -> CD8 interactions -> %s (%d significant L-R pairs)", table_out, nrow(interaction_tbl)))
    log_msg("Top interactions by probability:")
    top_int <- interaction_tbl %>% arrange(desc(prob)) %>% head(10)
    for (i in seq_len(nrow(top_int))) {
      r <- top_int[i, ]
      log_msg(sprintf("  %s -> %s | %s -> %s (%s)  prob=%.4g  pval=%.4g", r$source, r$target, r$ligand, r$receptor, r$pathway_name, r$prob, r$pval))
    }
    ## Does the signal concentrate on Exhausted_CD8 specifically?
    if ("Exhausted_CD8" %in% cd8_groups) {
      by_target <- interaction_tbl %>% count(target, name = "n_significant_pairs")
      log_msg("Significant Myeloid -> CD8-subtype pair counts (does it concentrate on Exhausted_CD8?):")
      for (i in seq_len(nrow(by_target))) log_msg(sprintf("  -> %-16s %d significant L-R pairs", by_target$target[i], by_target$n_significant_pairs[i]))
    }

    p_bubble <- netVisual_bubble(cellchat, sources.use = myeloid_groups, targets.use = cd8_groups, remove.isolate = FALSE) +
      labs(title = "Myeloid Subtype -> CD8 Subtype Signaling", subtitle = "M1_like / M2_TAM sources | Naive/Effector/Exhausted_CD8 targets")
    ggsave(bubble_out, p_bubble, width = 10, height = max(6, length(unique(interaction_tbl$interaction_name)) * 0.25))
    log_msg(sprintf("Myeloid -> CD8 bubble plot -> %s", bubble_out))
  }
}

log_msg("=== DONE ===")
boot$finalize()
