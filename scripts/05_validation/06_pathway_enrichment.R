## Stage E.6 — Pathway enrichment: High-vs-Low risk DEG (limma) + GSEA + GO/KEGG ORA.
##
## Reimplemented natively in R (2026-08-11) rather than delegating to a Python
## subprocess like LactoMap_rerun/scripts/05_validation/06_pathway_enrichment.R
## does (that file is a one-line stub: `stop(...)`, telling you to run the .py
## version instead). Shelling out to an undeclared side-script outside the
## Snakemake DAG is exactly the pattern this replica's data-acquisition policy
## already rejected for the reference's mutation/CNV/methylation fetch scripts
## -- see CLAUDE.md's "Why (manual acquisition generally)". clusterProfiler
## (already in workflow/envs/r-enrichment.yaml) covers the same ground
## natively: limma DEG -> pre-ranked GSEA + GO/KEGG ORA.
##
## This is the analysis CLAUDE.md's Stage D decision log points to as the real
## payoff: does the risk score (derived purely from the LASSO/Cox pipeline,
## with NO gene-set information baked in) independently recover
## hypoxia/lactylation/glycolysis biology at the pathway level, genome-wide?
##
## Gene-set scope: CUSTOM_HYPOXIA (hypoxia_genes.tsv) and CUSTOM_LACTYLATION
## (lactylation_genes.tsv) always run -- both already manually fetched/built
## (Stage A, done 2026-08-04). HALLMARK_* GSEA runs only if
## data/external/msigdb_hallmark.gmt has been manually fetched (soft-optional,
## NOT a declared Snakemake input -- see paths.yaml's msigdb_hallmark
## description for why, and the manual-rerun implication).
##
## Inputs (registry):
##   vst_batch_corrected, patient_strata_full, hypoxia_genes, lactylation_genes
##   (msigdb_hallmark -- optional, resolved via boot$art(), not boot$IN())
##
## Outputs:
##   risk_deg_limma     (tables/risk_deg_limma.tsv)
##   go_enrichment      (tables/go_enrichment.tsv)
##   kegg_enrichment    (tables/kegg_enrichment.tsv)
##   gsea_results       (tables/gsea_results.tsv)
##   enrichment_dotplot (figures/validation/enrichment_dotplot.pdf)
##
## Config: validation.enrichment.{databases, pvalue_cutoff, qvalue_cutoff}
##
## Standalone : Rscript scripts/05_validation/06_pathway_enrichment.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> pathway_enrichment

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
  library(limma)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

vst_path     <- boot$IN("vst_batch_corrected")
strata_path  <- boot$IN("patient_strata_full")
hypoxia_path <- boot$IN("hypoxia_genes")
lacto_path   <- boot$IN("lactylation_genes")

deg_out      <- boot$OUT("risk_deg_limma")
go_out       <- boot$OUT("go_enrichment")
kegg_out     <- boot$OUT("kegg_enrichment")
gsea_out     <- boot$OUT("gsea_results")
dotplot_out  <- boot$OUT("enrichment_dotplot")

pval_cut <- boot$PAR("validation", "enrichment", "pvalue_cutoff", default = 0.05)
qval_cut <- boot$PAR("validation", "enrichment", "qvalue_cutoff", default = 0.2)

log_msg("=== Stage E.6 — Pathway enrichment (High-vs-Low risk DEG + GSEA + ORA) ===")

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
# 2. LIMMA DEG: High vs Low (Low = reference level)
# ============================================================================
risk_group <- factor(strata$risk_group, levels = c("Low", "High"))
design <- model.matrix(~risk_group)
colnames(design) <- c("Intercept", "HighVsLow")

fit <- lmFit(vst, design)
fit <- eBayes(fit)
tt  <- topTable(fit, coef = "HighVsLow", number = Inf, sort.by = "none")

deg_tbl <- tt %>%
  rownames_to_column("gene") %>%
  as_tibble() %>%
  mutate(direction = case_when(
    adj.P.Val < pval_cut & logFC > 0 ~ "up_in_high",
    adj.P.Val < pval_cut & logFC < 0 ~ "up_in_low",
    TRUE ~ "ns"
  )) %>%
  arrange(P.Value)

n_up   <- sum(deg_tbl$direction == "up_in_high")
n_down <- sum(deg_tbl$direction == "up_in_low")
log_msg(sprintf("limma DEG (High vs Low): %d up in High, %d up in Low (adj.P.Val<%.2f), %d genes tested",
                n_up, n_down, pval_cut, nrow(deg_tbl)))

write_tsv(deg_tbl, deg_out)
log_msg(sprintf("DEG table -> %s", deg_out))

# ============================================================================
# 3. GO_BP + KEGG ORA on significant DEGs (genome-wide universe)
# ============================================================================
sig_genes <- deg_tbl %>% filter(direction != "ns") %>% pull(gene)
universe  <- rownames(vst)
log_msg(sprintf("ORA: %d significant genes / %d universe", length(sig_genes), length(universe)))

go_res <- tryCatch({
  if (length(sig_genes) < 5) stop("fewer than 5 significant DEGs -- ORA not meaningful")
  enrichGO(gene = sig_genes, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
           universe = universe, pAdjustMethod = "BH",
           pvalueCutoff = pval_cut, qvalueCutoff = qval_cut)
}, error = function(e) {
  log_msg(sprintf("WARNING: GO_BP ORA skipped: %s", conditionMessage(e)))
  NULL
})

go_tbl <- if (!is.null(go_res) && nrow(as.data.frame(go_res)) > 0) {
  as.data.frame(go_res) %>% as_tibble()
} else {
  tibble(ID = character(0), Description = character(0), note = "no significant GO_BP terms or ORA skipped")
}
write_tsv(go_tbl, go_out)
log_msg(sprintf("GO_BP enrichment (%d terms) -> %s", nrow(go_tbl), go_out))

kegg_tbl <- tryCatch({
  if (length(sig_genes) < 5) stop("fewer than 5 significant DEGs -- ORA not meaningful")
  entrez <- suppressMessages(bitr(sig_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db))
  if (nrow(entrez) < 5) stop("fewer than 5 genes mapped to ENTREZID")
  ekegg <- enrichKEGG(gene = entrez$ENTREZID, organism = "hsa", pAdjustMethod = "BH",
                      pvalueCutoff = pval_cut, qvalueCutoff = qval_cut)
  if (is.null(ekegg) || nrow(as.data.frame(ekegg)) == 0) stop("no significant KEGG terms")
  as.data.frame(ekegg) %>% as_tibble()
}, error = function(e) {
  log_msg(sprintf("WARNING: KEGG ORA skipped (%s) -- writing empty table with note", conditionMessage(e)))
  tibble(ID = character(0), Description = character(0),
         note = sprintf("KEGG ORA skipped: %s (often a network/API issue -- enrichKEGG needs internet)",
                        conditionMessage(e)))
})
write_tsv(kegg_tbl, kegg_out)
log_msg(sprintf("KEGG enrichment (%d terms) -> %s", nrow(kegg_tbl), kegg_out))

# ============================================================================
# 4. PRE-RANKED GSEA: CUSTOM_HYPOXIA + CUSTOM_LACTYLATION (+ HALLMARK_* if fetched)
# ============================================================================
ranked <- sort(setNames(deg_tbl$t, deg_tbl$gene), decreasing = TRUE)
log_msg(sprintf("GSEA ranking: %d genes, t range [%.2f, %.2f]", length(ranked), min(ranked), max(ranked)))

hypoxia_genes <- read_tsv(hypoxia_path, show_col_types = FALSE)$gene
lacto_genes   <- read_tsv(lacto_path,   show_col_types = FALSE)$gene

term2gene <- bind_rows(
  tibble(term = "CUSTOM_HYPOXIA",     gene = hypoxia_genes),
  tibble(term = "CUSTOM_LACTYLATION", gene = lacto_genes)
)
log_msg(sprintf("Custom gene sets: CUSTOM_HYPOXIA=%d genes, CUSTOM_LACTYLATION=%d genes",
                length(hypoxia_genes), length(lacto_genes)))

hallmark_path <- boot$art("msigdb_hallmark")
if (file.exists(hallmark_path)) {
  hallmark_t2g <- read.gmt(hallmark_path)
  term2gene <- bind_rows(term2gene, hallmark_t2g)
  log_msg(sprintf("HALLMARK gene sets found -> %s (%d sets) -- included in GSEA",
                  hallmark_path, length(unique(hallmark_t2g$term))))
} else {
  log_msg(sprintf("HALLMARK gene sets NOT found at %s -- skipping HALLMARK_* GSEA (see paths.yaml msigdb_hallmark)",
                  hallmark_path))
}

gsea_res <- tryCatch(
  GSEA(geneList = ranked, TERM2GENE = term2gene, minGSSize = 5, maxGSSize = 500,
       pvalueCutoff = 1, pAdjustMethod = "BH", seed = TRUE, eps = 0),
  error = function(e) {
    log_msg(sprintf("WARNING: GSEA failed: %s", conditionMessage(e)))
    NULL
  }
)

gsea_tbl <- if (!is.null(gsea_res) && nrow(as.data.frame(gsea_res)) > 0) {
  as.data.frame(gsea_res) %>% as_tibble() %>% arrange(p.adjust)
} else {
  tibble(ID = character(0), NES = numeric(0), p.adjust = numeric(0), note = "GSEA returned no results")
}
write_tsv(gsea_tbl, gsea_out)
log_msg(sprintf("GSEA results (%d sets tested) -> %s", nrow(gsea_tbl), gsea_out))

if (nrow(gsea_tbl) > 0) {
  log_msg("GSEA summary:")
  for (i in seq_len(min(nrow(gsea_tbl), 15)))
    log_msg(sprintf("  %-28s NES=%+.2f  padj=%.3g  setSize=%d",
                    gsea_tbl$ID[i], gsea_tbl$NES[i], gsea_tbl$p.adjust[i], gsea_tbl$setSize[i]))
}

# ============================================================================
# 5. ENRICHMENT DOT PLOT — GSEA NES summary
# ============================================================================
if (nrow(gsea_tbl) > 0) {
  plot_df <- gsea_tbl %>%
    mutate(enriched_in = ifelse(NES > 0, "High risk", "Low risk"),
           ID = factor(ID, levels = rev(ID[order(NES)])))

  p_dot <- ggplot(plot_df, aes(x = NES, y = ID, color = enriched_in, size = -log10(pmax(p.adjust, 1e-10)))) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_point() +
    scale_color_manual(values = c("High risk" = "#D55E00", "Low risk" = "#0072B2")) +
    scale_size_continuous(name = "-log10(padj)", range = c(2, 7)) +
    labs(x = "Normalized Enrichment Score (NES)", y = NULL, color = "Enriched in",
         title = "GSEA: High-vs-Low Risk-Group DEG",
         subtitle = "TCGA-CESC  |  genome-wide limma DEG, pre-ranked by t-statistic") +
    theme_classic(base_size = 11) +
    theme(legend.position = "right")

  ggsave(dotplot_out, p_dot, width = 8, height = max(3, 0.35 * nrow(plot_df) + 2))
} else {
  p_placeholder <- ggplot() +
    annotate("text", x = 0, y = 0, label = "No GSEA results to plot", size = 4) +
    theme_void()
  ggsave(dotplot_out, p_placeholder, width = 8, height = 4)
}
log_msg(sprintf("Enrichment dot plot -> %s", dotplot_out))

log_msg("=== STAGE E.6 COMPLETE ===")
boot$finalize()
