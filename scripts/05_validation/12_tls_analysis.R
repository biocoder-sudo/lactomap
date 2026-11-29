## Stage E.13 — Tertiary Lymphoid Structure (TLS) transcriptional-proxy analysis.
##
## Added 2026-08-13, user-requested. Tests whether the prognostic High-risk
## state is associated with reduced TLS-associated adaptive immune
## organization, and relates TLS activity to the B-cell/CD8/CYT, hypoxia,
## Warburg/lactate, myeloid-remodeling, CD276, and Inflamed/Desert/Excluded
## findings already established elsewhere in Stage E.
##
## ============================================================================
## CITATION CORRECTION (read before touching TLS_SETS below)
## ============================================================================
## LactoMap_rerun's scripts/05_validation/19_tls_analysis.R labels its
## 9-gene set "Meylan et al. 2022, Cancer Cell". Verified against the
## literature (multiple independent sources, 2026-08-13) that this is WRONG
## on three counts:
##   1. Meylan et al. 2022 was published in Immunity, not Cancer Cell.
##   2. That 9-gene set (CD79B, CD1D, CCR6, LAT, SKAP1, CETP, EIF1AY, RBP5,
##      PTGDS) is Cabrita et al. 2020's OWN second signature (derived from
##      CD8+CD20+ melanoma tumors) -- a comparative study scoring both
##      signatures side-by-side (Cabrita vs Meylan vs Coppola vs Ng)
##      confirms this gene list is Cabrita's, distinct from Meylan's.
##   3. Meylan et al. 2022's actual original signature (per their public
##      GitHub repo, maximemeylan/Meylan_et_al_2022,
##      02_TLS_imprint_signature.R) is an unrelated 29-gene "TLS imprint"
##      set stored in a supplementary .rds file never enumerated in the
##      paper text or repo -- not publicly reconstructable, so not
##      implementable under a verified citation.
## The reference's hardcoded lists ALSO independently: (a) silently swap
## CXCL11 for LAMP3 in the 12-chemokine set vs. the real published Coppola
## 2011 / Messina 2012 list Cabrita 2020 actually used, and (b) silently drop
## CCR6 and EIF1AY from the 9-gene set (7/9 kept), neither documented.
##
## Resolution (user-confirmed 2026-08-13, given three options -- reproduce
## reference verbatim / provide real Meylan list / use Cabrita's real 9-gene
## signature correctly attributed): went with the third. BOTH signatures
## implemented here are Cabrita et al. 2020 (Nature) signatures -- there is
## no "Meylan" signature in this script. Do not silently re-introduce the
## mislabel if reconciling against the reference later.
##
## TLS_SETS (published, unmodified from their true source):
##   cabrita_chemokine_12 -- Coppola et al. 2011 / Messina et al. 2012
##     12-chemokine metagene, adopted by Cabrita et al. 2020 (Nature) for
##     chemokine-based TLS scoring: CCL2, CCL3, CCL4, CCL5, CCL8, CCL18,
##     CCL19, CCL21, CXCL9, CXCL10, CXCL11, CXCL13.
##   cabrita_9gene -- Cabrita et al. 2020 (Nature)'s own signature, derived
##     from CD8+CD20+ melanoma tumors: CD79B, CD1D, CCR6, LAT, SKAP1, CETP,
##     EIF1AY, RBP5, PTGDS. EIF1AY is Y-chromosome-linked -- expected
##     ABSENT/unexpressed in this all-female TCGA-CESC cohort; that's a
##     biological reason for a missing gene, not a data-quality problem, and
##     is reported via the standard "genes present" log line like any other
##     signature, not silently dropped from TLS_SETS.
##   cxcl13 -- single-gene canonical TLS-nucleating chemokine anchor.
##
## ============================================================================
## METHODOLOGICAL CONSTRAINTS (all honored below)
## ============================================================================
##   - SAME VST matrix (vst_batch_corrected) and SAME cohort/risk groups
##     (patient_strata_full) already used by every other Stage E immune
##     script -- no new normalization, no new sample filtering.
##   - Does NOT redefine the prognostic signature or risk cutoff, and TLS
##     scores are NOT fed back into the risk model -- this script only reads
##     patient_strata_full, never writes to it or anything upstream of it.
##   - TLS scores are transcriptional proxies. Bulk RNA-seq cannot directly
##     demonstrate physical TLS structures (that needs IHC/spatial data this
##     project doesn't have) -- every score/table/plot here is interpreted
##     and labeled as "TLS-associated transcriptional activity", not "TLS
##     presence" or "TLS count".
##   - Reuses existing outputs rather than recomputing: CYT_score and
##     tme_phenotype from tme_phenotype.tsv, ImmuneScore/StromalScore from
##     estimate_scores.tsv, hypoxia_score/warburg_score from
##     mechanism_immune_correlation's outputs, cell-type scores from
##     immune_ssgsea_scores.tsv. Only the 3 TLS scores themselves and CD276
##     expression (not previously saved as a per-sample table) are computed
##     fresh here.
##   - Correlations are NOT evidence of causality -- stated once here, and
##     not re-derived as a causal claim anywhere in the outputs/log text.
##   - The hypoxia/Warburg -> TLS-down hypothesis is tested, not assumed;
##     section 5 reports whatever the data show, including if it's null.
##
## Inputs (registry):  vst_batch_corrected, patient_strata_full, immune_ssgsea,
##                      estimate_scores, tme_phenotype, hypoxia_score, warburg_score
## Outputs (registry):  tls_scores, tls_group_comparison,
##                       tls_risk_score_correlation, tls_immune_landscape_correlation,
##                       tls_mechanistic_correlation, tls_phenotype_comparison,
##                       tls_boxplot, tls_phenotype_plot, tls_correlation_plot
##
## Standalone : Rscript scripts/05_validation/12_tls_analysis.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> tls_analysis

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

log_msg("=== Stage E.13 — TLS transcriptional-proxy analysis ===")
log_msg("NOTE: all scores below are transcriptional proxies for TLS-associated activity. Bulk RNA-seq does not directly demonstrate physical TLS structures.")

vst_path      <- boot$IN("vst_batch_corrected")
strata_path   <- boot$IN("patient_strata_full")
ssgsea_path   <- boot$IN("immune_ssgsea")
estimate_path <- boot$IN("estimate_scores")
tme_path      <- boot$IN("tme_phenotype")
hypoxia_path  <- boot$IN("hypoxia_score")
warburg_path  <- boot$IN("warburg_score")

scores_out     <- boot$OUT("tls_scores")
group_out      <- boot$OUT("tls_group_comparison")
riskcorr_out   <- boot$OUT("tls_risk_score_correlation")
immunecorr_out <- boot$OUT("tls_immune_landscape_correlation")
mechcorr_out   <- boot$OUT("tls_mechanistic_correlation")
phenocomp_out  <- boot$OUT("tls_phenotype_comparison")
box_out        <- boot$OUT("tls_boxplot")
phenoplot_out  <- boot$OUT("tls_phenotype_plot")
corrplot_out   <- boot$OUT("tls_correlation_plot")

padj_cut <- boot$PAR("validation", "enrichment", "pvalue_cutoff", default = 0.05)

# ============================================================================
# 0. LOAD (reuse everything possible; compute nothing already on disk)
# ============================================================================
vst      <- readRDS(vst_path)
strata   <- read_tsv(strata_path, show_col_types = FALSE)
ssgsea   <- read_tsv(ssgsea_path, show_col_types = FALSE)
estimate <- read_tsv(estimate_path, show_col_types = FALSE)
tme      <- read_tsv(tme_path, show_col_types = FALSE)
hypoxia  <- read_tsv(hypoxia_path, show_col_types = FALSE)
warburg  <- read_tsv(warburg_path, show_col_types = FALSE)

is_estimate_placeholder <- "note" %in% colnames(estimate) || nrow(estimate) == 0
is_tme_placeholder      <- "note" %in% colnames(tme) || nrow(tme) == 0
if (is_estimate_placeholder || is_tme_placeholder) {
  log_msg("ESTIMATE and/or tme_phenotype are placeholders (upstream soft-optional dependency not available) -- TLS analysis needs ImmuneScore/StromalScore/CYT_score/tme_phenotype, cannot proceed. Writing placeholder outputs.")
  placeholder_note <- "NOT AVAILABLE: blocked by an upstream placeholder (estimate_scores.tsv and/or tme_phenotype.tsv) -- see those files' note columns, fix the upstream gap, then rerun tme_phenotype and this rule."
  write_tsv(tibble(note = placeholder_note), scores_out)
  write_tsv(tibble(note = placeholder_note), group_out)
  write_tsv(tibble(note = placeholder_note), riskcorr_out)
  write_tsv(tibble(note = placeholder_note), immunecorr_out)
  write_tsv(tibble(note = placeholder_note), mechcorr_out)
  write_tsv(tibble(note = placeholder_note), phenocomp_out)
  placeholder_plot <- ggplot() + theme_void() + annotate("text", x = 0, y = 0, label = placeholder_note, size = 3.5) + xlim(-1, 1) + ylim(-1, 1)
  ggsave(box_out, placeholder_plot, width = 6, height = 4)
  ggsave(phenoplot_out, placeholder_plot, width = 6, height = 4)
  ggsave(corrplot_out, placeholder_plot, width = 6, height = 4)
  log_msg("=== STAGE E.13 COMPLETE (placeholder) ===")
  boot$finalize()
  quit(save = "no", status = 0)
}

shared <- Reduce(intersect, list(colnames(vst), strata$sample_id, ssgsea$sample_id,
                                  estimate$sample_id, tme$sample_id, hypoxia$sample_id, warburg$sample_id))
vst      <- vst[, shared, drop = FALSE]
strata   <- strata[match(shared, strata$sample_id), ]
ssgsea   <- ssgsea[match(shared, ssgsea$sample_id), ]
estimate <- estimate[match(shared, estimate$sample_id), ]
tme      <- tme[match(shared, tme$sample_id), ]
hypoxia  <- hypoxia[match(shared, hypoxia$sample_id), ]
warburg  <- warburg[match(shared, warburg$sample_id), ]
log_msg("Samples (VST ∩ strata ∩ ssGSEA ∩ ESTIMATE ∩ tme_phenotype ∩ hypoxia ∩ warburg): %d", length(shared))

# ============================================================================
# 1. TLS SCORES -- published gene sets, unmodified (see header for citations)
# ============================================================================
TLS_SETS <- list(
  cabrita_chemokine_12 = c("CCL2","CCL3","CCL4","CCL5","CCL8","CCL18",
                            "CCL19","CCL21","CXCL9","CXCL10","CXCL11","CXCL13"),
  cabrita_9gene         = c("CD79B","CD1D","CCR6","LAT","SKAP1","CETP","EIF1AY","RBP5","PTGDS"),
  cxcl13                = c("CXCL13")
)

mean_zscore <- function(mat, genes) {
  present <- intersect(genes, rownames(mat))
  sub <- mat[present, , drop = FALSE]
  z <- t(scale(t(sub)))
  colMeans(z, na.rm = TRUE)
}

log_msg("=== TLS gene set coverage (restricted to genes present in VST) ===")
tls_score_list <- list()
for (nm in names(TLS_SETS)) {
  full_set <- TLS_SETS[[nm]]
  present  <- intersect(full_set, rownames(vst))
  missing  <- setdiff(full_set, present)
  log_msg("  %-22s %d/%d present%s", nm, length(present), length(full_set),
          if (length(missing) > 0) sprintf("  (missing: %s)", paste(missing, collapse = ", ")) else "")
  tls_score_list[[nm]] <- mean_zscore(vst, full_set)
}

tls_df <- tibble(sample_id = shared) %>%
  mutate(
    cabrita_chemokine_12 = unname(tls_score_list$cabrita_chemokine_12[sample_id]),
    cabrita_9gene         = unname(tls_score_list$cabrita_9gene[sample_id]),
    cxcl13                = unname(tls_score_list$cxcl13[sample_id])
  ) %>%
  left_join(strata %>% select(sample_id, risk_group, risk_score), by = "sample_id") %>%
  left_join(tme %>% select(sample_id, tme_phenotype), by = "sample_id")

write_tsv(tls_df, scores_out)
log_msg("TLS scores -> %s", scores_out)

TLS_MEASURES <- c("cabrita_chemokine_12", "cabrita_9gene", "cxcl13")

# ============================================================================
# 2. HIGH VS LOW RISK GROUP (Wilcoxon, n / median / IQR / direction / effect size)
# ============================================================================
log_msg("=== Section 2: TLS scores, High vs Low risk group (Wilcoxon) ===")

rank_biserial <- function(hi, lo) {
  wt <- wilcox.test(hi, lo)
  ## sign convention: POSITIVE = High > Low (verified empirically, see script
  ## header decision log / session record -- raw wilcox.test statistic W
  ## gives r=-1 for "first group entirely larger" under 1-2W/(n1n2), so this
  ## flips it to the intuitive direction).
  (2 * as.numeric(wt$statistic)) / (length(hi) * length(lo)) - 1
}

group_tests <- lapply(TLS_MEASURES, function(m) {
  hi <- tls_df[[m]][tls_df$risk_group == "High"]
  lo <- tls_df[[m]][tls_df$risk_group == "Low"]
  wt <- wilcox.test(hi, lo)
  tibble(
    tls_signature = m,
    n_High = sum(!is.na(hi)), n_Low = sum(!is.na(lo)),
    median_High = median(hi, na.rm = TRUE), median_Low = median(lo, na.rm = TRUE),
    IQR_High = IQR(hi, na.rm = TRUE), IQR_Low = IQR(lo, na.rm = TRUE),
    direction = ifelse(median(hi, na.rm=TRUE) > median(lo, na.rm=TRUE), "High > Low", "High < Low"),
    pval = wt$p.value,
    rank_biserial_r = rank_biserial(hi, lo)   # positive = High > Low
  )
}) %>% bind_rows() %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  arrange(pval)

write_tsv(group_tests, group_out)
log_msg("TLS High-vs-Low comparison -> %s", group_out)
for (i in seq_len(nrow(group_tests))) {
  r <- group_tests[i, ]
  star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
  log_msg("  %-22s %s  median_High=%.3f (IQR %.3f)  median_Low=%.3f (IQR %.3f)  p=%.4g  padj=%.4g  r=%+.3f %s",
          r$tls_signature, r$direction, r$median_High, r$IQR_High, r$median_Low, r$IQR_Low, r$pval, r$padj, r$rank_biserial_r, star)
}

# ============================================================================
# 3. CONTINUOUS RISK SCORE (Spearman)
# ============================================================================
log_msg("=== Section 3: TLS scores vs continuous risk_score (Spearman) ===")

risk_corr <- lapply(TLS_MEASURES, function(m) {
  ct <- suppressWarnings(cor.test(tls_df$risk_score, tls_df[[m]], method = "spearman"))
  tibble(tls_signature = m, rho = unname(ct$estimate), pval = ct$p.value, n = nrow(tls_df))
}) %>% bind_rows() %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  arrange(pval)

write_tsv(risk_corr, riskcorr_out)
log_msg("TLS vs risk_score correlation -> %s", riskcorr_out)
for (i in seq_len(nrow(risk_corr))) {
  r <- risk_corr[i, ]
  star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
  log_msg("  %-22s rho=%+.3f  p=%.4g  padj=%.4g %s", r$tls_signature, r$rho, r$pval, r$padj, star)
}

# ============================================================================
# 4. IMMUNE-LANDSCAPE CORRELATIONS (Spearman; BH within each TLS signature's
#    10-measure family, matching the per-mechanism correction convention
#    already used in mechanism_immune_correlation.R)
# ============================================================================
log_msg("=== Section 4: TLS scores vs immune landscape (Spearman) ===")

immune_landscape_df <- tls_df %>%
  left_join(ssgsea %>% select(sample_id, B_cells, CD8_T_cells, NK_cells, Dendritic_cells, M2_Macrophages, MDSC, Neutrophils), by = "sample_id") %>%
  left_join(tme %>% select(sample_id, CYT_score), by = "sample_id") %>%
  left_join(estimate %>% select(sample_id, immune_score, stromal_score), by = "sample_id")

IMMUNE_LANDSCAPE_MEASURES <- c("B_cells", "CD8_T_cells", "NK_cells", "Dendritic_cells",
                                "CYT_score", "M2_Macrophages", "MDSC", "Neutrophils",
                                "immune_score", "stromal_score")

immune_corr <- expand.grid(tls_signature = TLS_MEASURES, measure = IMMUNE_LANDSCAPE_MEASURES, stringsAsFactors = FALSE) %>%
  as_tibble() %>%
  rowwise() %>%
  mutate(
    ct   = list(suppressWarnings(cor.test(immune_landscape_df[[tls_signature]], immune_landscape_df[[measure]], method = "spearman"))),
    rho  = unname(ct$estimate), pval = ct$p.value
  ) %>%
  ungroup() %>% select(-ct) %>%
  group_by(tls_signature) %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  ungroup() %>%
  arrange(tls_signature, pval)

write_tsv(immune_corr, immunecorr_out)
log_msg("TLS vs immune-landscape correlation -> %s", immunecorr_out)
for (sig in TLS_MEASURES) {
  log_msg("  -- %s --", sig)
  sub <- immune_corr %>% filter(tls_signature == sig)
  for (i in seq_len(nrow(sub))) {
    r <- sub[i, ]
    star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
    log_msg("    %-16s rho=%+.3f  p=%.4g  padj=%.4g %s", r$measure, r$rho, r$pval, r$padj, star)
  }
}

# ============================================================================
# 5. METABOLIC/MECHANISTIC CORRELATIONS (Spearman; BH within each TLS
#    signature's 3-measure family). Hypothesis "hypoxia/Warburg up -> TLS
#    down" is TESTED, not assumed -- reported here whatever the direction,
#    including a null result.
# ============================================================================
log_msg("=== Section 5: TLS scores vs hypoxia/Warburg/CD276 (Spearman) — hypothesis tested, not assumed ===")

cd276_df <- if ("CD276" %in% rownames(vst)) {
  tibble(sample_id = colnames(vst), CD276 = as.numeric(vst["CD276", ]))
} else {
  log_msg("WARNING: CD276 not found in VST -- CD276 correlation will be all-NA.")
  tibble(sample_id = colnames(vst), CD276 = NA_real_)
}

mech_df <- tls_df %>%
  left_join(hypoxia %>% select(sample_id, hypoxia_score), by = "sample_id") %>%
  left_join(warburg %>% select(sample_id, warburg_score), by = "sample_id") %>%
  left_join(cd276_df, by = "sample_id")

MECH_MEASURES <- c("hypoxia_score", "warburg_score", "CD276")

mech_corr <- expand.grid(tls_signature = TLS_MEASURES, measure = MECH_MEASURES, stringsAsFactors = FALSE) %>%
  as_tibble() %>%
  rowwise() %>%
  mutate(
    ct   = list(suppressWarnings(cor.test(mech_df[[tls_signature]], mech_df[[measure]], method = "spearman"))),
    rho  = unname(ct$estimate), pval = ct$p.value
  ) %>%
  ungroup() %>% select(-ct) %>%
  group_by(tls_signature) %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  ungroup() %>%
  arrange(tls_signature, pval)

write_tsv(mech_corr, mechcorr_out)
log_msg("TLS vs hypoxia/Warburg/CD276 correlation -> %s", mechcorr_out)
for (sig in TLS_MEASURES) {
  log_msg("  -- %s --", sig)
  sub <- mech_corr %>% filter(tls_signature == sig)
  for (i in seq_len(nrow(sub))) {
    r <- sub[i, ]
    star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
    supported <- if (r$measure %in% c("hypoxia_score", "warburg_score")) {
      if (r$padj < padj_cut && r$rho < 0) " [consistent with hypoxia/Warburg-suppresses-TLS hypothesis]"
      else if (r$padj < padj_cut && r$rho > 0) " [OPPOSITE direction to the hypothesis]"
      else " [hypothesis NOT supported -- null]"
    } else ""
    log_msg("    %-14s rho=%+.3f  p=%.4g  padj=%.4g %s%s", r$measure, r$rho, r$pval, r$padj, star, supported)
  }
}

# ============================================================================
# 6. INFLAMED / DESERT / EXCLUDED PHENOTYPES (Kruskal-Wallis + post-hoc only
#    if significant). CYT_score/ImmuneScore are NOT tested here -- they
#    define the phenotype, so a KW test on them would be circular, not
#    independent evidence (per explicit instruction).
# ============================================================================
log_msg("=== Section 6: TLS scores across Inflamed/Excluded/Desert TME phenotype (Kruskal-Wallis) ===")

pheno_tests <- lapply(TLS_MEASURES, function(m) {
  kw <- kruskal.test(tls_df[[m]] ~ factor(tls_df$tme_phenotype))
  posthoc_str <- "not run (KW not significant)"
  if (kw$p.value < padj_cut) {
    ph <- pairwise.wilcox.test(tls_df[[m]], tls_df$tme_phenotype, p.adjust.method = "BH")
    ph_df <- as.data.frame(as.table(ph$p.value)) %>% filter(!is.na(Freq))
    posthoc_str <- paste(sprintf("%s vs %s: padj=%.4g", ph_df$Var1, ph_df$Var2, ph_df$Freq), collapse = " | ")
  }
  tibble(tls_signature = m, kw_pval = kw$p.value, posthoc = posthoc_str)
}) %>% bind_rows() %>%
  mutate(kw_padj = p.adjust(kw_pval, method = "BH")) %>%
  arrange(kw_pval)

write_tsv(pheno_tests, phenocomp_out)
log_msg("TLS vs TME phenotype (KW + post-hoc) -> %s", phenocomp_out)
for (i in seq_len(nrow(pheno_tests))) {
  r <- pheno_tests[i, ]
  star <- if (r$kw_padj < 0.001) "***" else if (r$kw_padj < 0.01) "**" else if (r$kw_padj < 0.05) "*" else ""
  log_msg("  %-22s KW p=%.4g  padj=%.4g %s", r$tls_signature, r$kw_pval, r$kw_padj, star)
  if (r$kw_padj < padj_cut) log_msg("    post-hoc: %s", r$posthoc)
}

# ============================================================================
# 7. FIGURES
# ============================================================================

## ---- Fig 1: TLS scores by risk group ----
box_long <- tls_df %>%
  pivot_longer(all_of(TLS_MEASURES), names_to = "tls_signature", values_to = "score") %>%
  left_join(group_tests %>% select(tls_signature, pval, padj), by = "tls_signature") %>%
  mutate(
    star = case_when(padj < 0.001 ~ "***", padj < 0.01 ~ "**", padj < 0.05 ~ "*", TRUE ~ "ns"),
    facet_label = sprintf("%s (%s)", tls_signature, star),
    risk_group = factor(risk_group, levels = c("High", "Low"))
  )

p_box <- ggplot(box_long, aes(x = risk_group, y = score, fill = risk_group)) +
  geom_violin(alpha = 0.5, trim = FALSE, color = NA) +
  geom_boxplot(width = 0.2, outlier.size = 0.6, outlier.alpha = 0.4, color = "grey20", fill = "white") +
  facet_wrap(~ facet_label, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c(High = "#D55E00", Low = "#0072B2")) +
  labs(title = "TLS-Associated Transcriptional Activity by Risk Group",
       subtitle = "Mean z-score per signature | TCGA-CESC | transcriptional proxy, not direct TLS evidence",
       x = NULL, y = "TLS score (mean z-score)") +
  theme_classic(base_size = 11) + theme(legend.position = "bottom")

ggsave(box_out, p_box, width = 10, height = 4.5)
log_msg("TLS boxplot -> %s", box_out)

## ---- Fig 2: TLS scores by TME phenotype ----
pheno_long <- tls_df %>%
  filter(!is.na(tme_phenotype)) %>%
  pivot_longer(all_of(TLS_MEASURES), names_to = "tls_signature", values_to = "score") %>%
  left_join(pheno_tests %>% select(tls_signature, kw_padj), by = "tls_signature") %>%
  mutate(
    star = case_when(kw_padj < 0.001 ~ "***", kw_padj < 0.01 ~ "**", kw_padj < 0.05 ~ "*", TRUE ~ "ns"),
    facet_label = sprintf("%s (KW %s)", tls_signature, star),
    tme_phenotype = factor(tme_phenotype, levels = c("Inflamed", "Excluded", "Desert"))
  )

TME_COLORS <- c(Inflamed = "#2166AC", Excluded = "#4DAC26", Desert = "#D9520E")

p_pheno <- ggplot(pheno_long, aes(x = tme_phenotype, y = score, fill = tme_phenotype)) +
  geom_violin(alpha = 0.5, trim = FALSE, color = NA) +
  geom_boxplot(width = 0.2, outlier.size = 0.6, outlier.alpha = 0.4, color = "grey20", fill = "white") +
  facet_wrap(~ facet_label, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = TME_COLORS) +
  labs(title = "TLS-Associated Transcriptional Activity by TME Phenotype",
       subtitle = "Kruskal-Wallis p shown | TCGA-CESC | transcriptional proxy, not direct TLS evidence",
       x = NULL, y = "TLS score (mean z-score)") +
  theme_classic(base_size = 11) + theme(legend.position = "bottom")

ggsave(phenoplot_out, p_pheno, width = 10, height = 4.5)
log_msg("TLS-by-phenotype plot -> %s", phenoplot_out)

## ---- Fig 3: correlation bubble chart (immune-landscape + mechanistic, combined view) ----
combined_corr <- bind_rows(
  immune_corr %>% mutate(family = "Immune landscape"),
  mech_corr   %>% mutate(family = "Metabolic / mechanistic")
) %>%
  mutate(
    sig = padj < padj_cut,
    measure = factor(measure, levels = rev(c(IMMUNE_LANDSCAPE_MEASURES, MECH_MEASURES)))
  )

p_corr <- ggplot(combined_corr, aes(x = tls_signature, y = measure, size = -log10(pmax(pval, 1e-10)),
                                     color = rho, alpha = sig)) +
  geom_point() +
  scale_color_gradient2(low = "#0072B2", mid = "grey90", high = "#D55E00", midpoint = 0, name = "Spearman rho") +
  scale_size_continuous(name = "-log10(p)", range = c(2, 8)) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.3), guide = "none") +
  facet_grid(family ~ ., scales = "free_y", space = "free_y") +
  labs(x = NULL, y = NULL,
       title = "TLS Scores vs Immune Landscape and Hypoxia/Warburg/CD276",
       subtitle = "TCGA-CESC | Spearman | faded = padj >= 0.05 (BH, within each TLS signature)") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(size = 9, angle = 20, hjust = 1),
        strip.text.y = element_text(face = "bold", size = 8))

ggsave(corrplot_out, p_corr, width = 7, height = 9)
log_msg("TLS correlation bubble chart -> %s", corrplot_out)

log_msg("=== STAGE E.13 COMPLETE ===")
log_msg("Reminder: all results above are transcriptional-proxy associations. No causality is implied by any correlation reported.")
boot$finalize()
