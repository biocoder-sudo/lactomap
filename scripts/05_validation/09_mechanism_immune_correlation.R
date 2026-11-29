## Stage E.10 — Hypoxia / Warburg-lactate score vs immune infiltration.
##
## Added 2026-08-12 to close a second gap found while reviewing the
## reference: LactoMap_rerun has scripts/05_validation/17_hypoxia_immune_
## correlation.R and scripts/05_validation/21_lactate_immune_analysis.R,
## neither of which had an equivalent here. This is the script that actually
## TESTS the mechanistic explanation offered (informally) for
## immune_infiltration's result: High-risk tumors are lymphocyte-depleted
## (CD8/CD4/Treg/B/DC all padj<0.05 lower in High -- see immune_group_
## comparison.tsv), and pathway_enrichment already showed High-risk is more
## hypoxic/glycolytic (HALLMARK_HYPOXIA NES=+2.61, HALLMARK_GLYCOLYSIS
## NES=+2.06). The literature mechanism (Chang et al. 2015; Fischer et al.
## 2007) is that hypoxic, glycolytic tumors physically/metabolically exclude
## lymphocytes via lactate export and glucose competition -- this script
## checks whether that mechanism actually correlates with the immune data we
## have, rather than just asserting it.
##
## Two per-sample scores (mean z-score across genes present in VST, matching
## the reference's exact method in 17_hypoxia_immune_correlation.R /
## 21_lactate_immune_analysis.R's warburg_full):
##   hypoxia_score -- hypoxia_genes.tsv (260-gene Buffa/Winter/HALLMARK union,
##                    already built in Stage A, 2026-08-04)
##   warburg_score -- ALDOC, LDHA, SLC16A3 (MCT4), SLC2A1 (GLUT1), PKM, ENO1,
##                    HIF1A, LDHB, SLC16A1 (MCT1) -- 9-gene canonical
##                    glycolysis/lactate-export panel, carried over from the
##                    reference verbatim. NOT the same gene set as
##                    lactylation_genes.tsv (that's the curated lactylation-
##                    PTM writer/reader/eraser panel, individually PMID-
##                    verified in Stage A -- a biologically distinct question:
##                    "is lactate being produced/exported" (this script) vs
##                    "is the lactylation PTM machinery active" (Stage A/C/D's
##                    gene panel)).
##
## Both scores are then Spearman-correlated against each of the 12 ssGSEA
## immune cell type scores already computed by immune_infiltration -- this is
## a REAL dependency (reads immune_ssgsea_scores.tsv), not just DAG ordering.
##
## Inputs (registry):  vst_batch_corrected, patient_strata_full, hypoxia_genes,
##                      immune_ssgsea
## Outputs:             hypoxia_score, warburg_score,
##                       mechanism_immune_correlation, mechanism_immune_plot
##
## Standalone : Rscript scripts/05_validation/09_mechanism_immune_correlation.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> mechanism_immune_correlation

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

vst_path      <- boot$IN("vst_batch_corrected")
strata_path   <- boot$IN("patient_strata_full")
hypoxia_path  <- boot$IN("hypoxia_genes")
ssgsea_path   <- boot$IN("immune_ssgsea")

hypoxia_out   <- boot$OUT("hypoxia_score")
warburg_out   <- boot$OUT("warburg_score")
corr_out      <- boot$OUT("mechanism_immune_correlation")
plot_out      <- boot$OUT("mechanism_immune_plot")

padj_cut <- boot$PAR("validation", "enrichment", "pvalue_cutoff", default = 0.05)

log_msg("=== Stage E.10 — Hypoxia/Warburg score vs immune infiltration ===")

vst    <- readRDS(vst_path)
strata <- read_tsv(strata_path, show_col_types = FALSE)
ssgsea <- read_tsv(ssgsea_path, show_col_types = FALSE)

shared <- Reduce(intersect, list(colnames(vst), strata$sample_id, ssgsea$sample_id))
vst    <- vst[, shared, drop = FALSE]
strata <- strata[match(shared, strata$sample_id), ]
ssgsea <- ssgsea[match(shared, ssgsea$sample_id), ]
stopifnot(identical(colnames(vst), strata$sample_id), identical(strata$sample_id, ssgsea$sample_id))
log_msg(sprintf("Samples (VST ∩ strata ∩ immune ssGSEA): %d", length(shared)))

cell_types <- setdiff(colnames(ssgsea), c("sample_id", "risk_group", "risk_score"))
log_msg(sprintf("Immune cell types available: %d (%s)", length(cell_types), paste(cell_types, collapse=", ")))

# ============================================================================
# 1. MEAN Z-SCORE HELPER
# ============================================================================
mean_zscore <- function(vst, genes) {
  present <- intersect(genes, rownames(vst))
  sub <- vst[present, , drop = FALSE]
  z <- t(scale(t(sub)))
  colMeans(z, na.rm = TRUE)
}

# ============================================================================
# 2. HYPOXIA SCORE
# ============================================================================
hypoxia_genes <- read_tsv(hypoxia_path, show_col_types = FALSE)$gene
hyp_present <- intersect(hypoxia_genes, rownames(vst))
log_msg(sprintf("Hypoxia score: %d/%d genes present in VST", length(hyp_present), length(hypoxia_genes)))

hyp_score <- mean_zscore(vst, hypoxia_genes)
hyp_df <- tibble(sample_id = names(hyp_score), hypoxia_score = unname(hyp_score)) %>%
  left_join(strata %>% select(sample_id, risk_group, risk_score), by = "sample_id")
write_tsv(hyp_df, hypoxia_out)
log_msg(sprintf("Hypoxia scores -> %s", hypoxia_out))

wt_hyp <- wilcox.test(hyp_df$hypoxia_score[hyp_df$risk_group == "High"],
                       hyp_df$hypoxia_score[hyp_df$risk_group == "Low"])
log_msg(sprintf("Hypoxia score High vs Low: High=%.3f Low=%.3f p=%.4g",
                median(hyp_df$hypoxia_score[hyp_df$risk_group=="High"]),
                median(hyp_df$hypoxia_score[hyp_df$risk_group=="Low"]), wt_hyp$p.value))

# ============================================================================
# 3. WARBURG / LACTATE-EXPORT SCORE
# ============================================================================
WARBURG_GENES <- c("ALDOC","LDHA","SLC16A3","SLC2A1","PKM","ENO1","HIF1A","LDHB","SLC16A1")
warb_present <- intersect(WARBURG_GENES, rownames(vst))
log_msg(sprintf("Warburg score: %d/%d genes present in VST (%s)",
                length(warb_present), length(WARBURG_GENES), paste(warb_present, collapse=", ")))

warb_score <- mean_zscore(vst, WARBURG_GENES)
warb_df <- tibble(sample_id = names(warb_score), warburg_score = unname(warb_score)) %>%
  left_join(strata %>% select(sample_id, risk_group, risk_score), by = "sample_id")
write_tsv(warb_df, warburg_out)
log_msg(sprintf("Warburg scores -> %s", warburg_out))

wt_warb <- wilcox.test(warb_df$warburg_score[warb_df$risk_group == "High"],
                        warb_df$warburg_score[warb_df$risk_group == "Low"])
log_msg(sprintf("Warburg score High vs Low: High=%.3f Low=%.3f p=%.4g",
                median(warb_df$warburg_score[warb_df$risk_group=="High"]),
                median(warb_df$warburg_score[warb_df$risk_group=="Low"]), wt_warb$p.value))

# ============================================================================
# 4. SPEARMAN CORRELATION: {hypoxia_score, warburg_score} x 12 immune cell types
# ============================================================================
merged <- ssgsea %>%
  select(sample_id, all_of(cell_types)) %>%
  left_join(hyp_df %>% select(sample_id, hypoxia_score), by = "sample_id") %>%
  left_join(warb_df %>% select(sample_id, warburg_score), by = "sample_id")

corr_tbl <- expand.grid(mechanism = c("hypoxia_score", "warburg_score"),
                         cell_type = cell_types, stringsAsFactors = FALSE) %>%
  as_tibble() %>%
  rowwise() %>%
  mutate(
    ct = list(suppressWarnings(cor.test(merged[[mechanism]], merged[[cell_type]], method = "spearman"))),
    rho = ct$estimate, pval = ct$p.value
  ) %>%
  ungroup() %>%
  select(-ct) %>%
  group_by(mechanism) %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  ungroup() %>%
  arrange(mechanism, pval)

write_tsv(corr_tbl, corr_out)
log_msg(sprintf("Mechanism-immune correlation table -> %s", corr_out))

log_msg("=== Hypoxia score vs immune cell types (Spearman) ===")
for (i in which(corr_tbl$mechanism == "hypoxia_score")) {
  r <- corr_tbl[i, ]
  star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
  log_msg(sprintf("  %-18s rho=%+.3f  p=%.4g  padj=%.4g %s", r$cell_type, r$rho, r$pval, r$padj, star))
}
log_msg("=== Warburg/lactate score vs immune cell types (Spearman) ===")
for (i in which(corr_tbl$mechanism == "warburg_score")) {
  r <- corr_tbl[i, ]
  star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
  log_msg(sprintf("  %-18s rho=%+.3f  p=%.4g  padj=%.4g %s", r$cell_type, r$rho, r$pval, r$padj, star))
}

# ============================================================================
# 5. PLOT — correlation bubble chart, both mechanisms x all cell types
# ============================================================================
plot_df <- corr_tbl %>%
  mutate(
    mechanism_lab = ifelse(mechanism == "hypoxia_score", "Hypoxia score", "Warburg/lactate score"),
    sig = padj < padj_cut,
    cell_type = factor(cell_type, levels = rev(sort(unique(cell_type))))
  )

p <- ggplot(plot_df, aes(x = mechanism_lab, y = cell_type, size = -log10(pmax(pval, 1e-10)),
                          color = rho, alpha = sig)) +
  geom_point() +
  scale_color_gradient2(low = "#0072B2", mid = "grey90", high = "#D55E00", midpoint = 0, name = "Spearman rho") +
  scale_size_continuous(name = "-log10(p)", range = c(2, 9)) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.35), guide = "none") +
  labs(x = NULL, y = NULL,
       title = "Hypoxia / Warburg-Lactate Score vs Immune Cell Infiltration",
       subtitle = "TCGA-CESC | Spearman correlation | faded = padj ≥ 0.05 (BH, within mechanism)") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(size = 10))

ggsave(plot_out, p, width = 7, height = 6)
log_msg(sprintf("Mechanism-immune correlation plot -> %s", plot_out))

log_msg("=== STAGE E.10 COMPLETE ===")
boot$finalize()
