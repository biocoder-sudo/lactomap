## Stage E.11 — Tumor Microenvironment (TME) spatial immune phenotype
## classification (Inflamed / Excluded / Desert).
##
## Added 2026-08-13, closing a third reference gap identified while comparing
## a user-supplied methods paragraph against what's built so far:
## LactoMap_rerun's scripts/05_validation/18_tme_phenotype.R classifies each
## sample into one of three TME phenotypes (Chen & Mellman, Science 2017;
## Cabrita et al., Nature 2020) by crossing a cytolytic-activity score against
## ESTIMATE's ImmuneScore:
##   Inflamed  -- CYT >= median AND ImmuneScore >= median (hot, infiltrated
##                AND cytotoxic)
##   Desert    -- CYT <  median AND ImmuneScore <  median (cold, genuinely
##                empty TME)
##   Excluded  -- the remaining, discordant samples (immune content present
##                but not cytotoxic -- the exclusion signature the hypoxia/
##                lactylation mechanism story predicts for High-risk tumors)
##
## Cytolytic activity score (CYT): mean per-gene z-score of CD8A, CD8B, GZMA,
## GZMB, PRF1 (Rooney et al. 2015's 2-gene GZMA/PRF1 metric, extended to 5
## genes exactly as in the reference).
##
## Section 1b (added 2026-08-13): explicit CYT score High-vs-Low risk-group
## Wilcoxon test, logged only (no new artifact -- tme_phenotype.tsv already
## carries CYT_score + risk_group, so the test is fully reproducible from the
## existing table). Closes a gap: the classification above only reports how
## CYT interacts with ImmuneScore, never whether cytolytic activity itself
## differs by risk group on its own.
##
## This directly tests the immune_infiltration/mechanism_immune_correlation
## finding from a different angle: those showed High-risk tumors are
## lymphocyte-DEPLETED and hypoxia/Warburg-correlated; this asks whether that
## depletion looks like a genuinely empty TME (Desert) or an excluded one
## (immune cells present -- e.g. via StromalScore -- but not cytotoxic),
## which is the phenotype the lactate-mediated-exclusion hypothesis actually
## predicts, not simple immune desertification.
##
## Depends on real ESTIMATE output (estimate_scores.tsv) -- soft-optional
## upstream (05_immune_infiltration.R). If ESTIMATE hasn't been installed yet
## (placeholder table with a `note` column / 0 rows), this script cannot
## classify phenotypes (ImmuneScore is not optional to the method, unlike
## CIBERSORT which nothing here depends on) -- it writes a placeholder table
## + placeholder plots with instructions, matching the soft-optional
## cascading convention used elsewhere, rather than crashing the DAG.
##
## Inputs (registry):  vst_batch_corrected, patient_strata_full,
##                      estimate_scores, immune_ssgsea
## Outputs:             tme_phenotype (tables/tme_phenotype.tsv)
##                       tme_phenotype_features (figures/validation/tme_phenotype_features.pdf)
##                       tme_phenotype_survival (figures/validation/tme_phenotype_survival.pdf)
##
## Standalone : Rscript scripts/05_validation/10_tme_phenotype.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> tme_phenotype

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
  library(survival)
  library(survminer)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

vst_path     <- boot$IN("vst_batch_corrected")
strata_path  <- boot$IN("patient_strata_full")
estimate_path <- boot$IN("estimate_scores")
ssgsea_path  <- boot$IN("immune_ssgsea")
hypoxia_path <- boot$IN("hypoxia_score")
warburg_path <- boot$IN("warburg_score")

pheno_out    <- boot$OUT("tme_phenotype")
figure_8d_out <- boot$OUT("figure_8d_cytolytic_activity")
figure_8e_out <- boot$OUT("figure_8e_tme_phenotype")
cyt_corr_out  <- boot$OUT("cyt_correlations")

log_msg("=== Stage E.11 — TME spatial immune phenotype classification ===")

est <- read_tsv(estimate_path, show_col_types = FALSE)
is_placeholder <- "note" %in% colnames(est) || nrow(est) == 0

if (is_placeholder) {
  log_msg("ESTIMATE scores are a placeholder (estimate package not installed when immune_infiltration ran) -- classification needs a real ImmuneScore, cannot proceed. Writing placeholder outputs.")
  write_tsv(
    tibble(sample_id = character(0), CYT_score = numeric(0), immune_score = numeric(0),
           stromal_score = numeric(0), tumor_purity = numeric(0), risk_group = character(0),
           risk_score = numeric(0), tme_phenotype = character(0),
           note = "NOT AVAILABLE: estimate_scores.tsv is a placeholder -- install the estimate package (see 05_immune_infiltration.R header) and rerun immune_infiltration, then rerun this rule."),
    pheno_out
  )
  ## cyt_correlations doesn't actually need ImmuneScore (CYT is VST-only, and
  ## the 6 correlates -- hypoxia/warburg/risk_score/CD8/NK/CD276 -- are all
  ## independent of ESTIMATE too), but it's simplest/most consistent to keep
  ## this whole rule's placeholder behavior all-or-nothing rather than
  ## partially computing outputs -- same note-column pattern as pheno_out.
  write_tsv(
    tibble(measure = character(0), rho = numeric(0), pval = numeric(0), n = integer(0), padj = numeric(0),
           note = "NOT AVAILABLE: blocked by the same ESTIMATE placeholder as tme_phenotype.tsv -- see its note column."),
    cyt_corr_out
  )
  placeholder_plot <- ggplot() + theme_void() +
    annotate("text", x = 0, y = 0, label = "ESTIMATE not available -- see tme_phenotype.tsv note column", size = 4) +
    xlim(-1, 1) + ylim(-1, 1)
  ggsave(feat_plot_out, placeholder_plot, width = 6, height = 4)
  ggsave(surv_plot_out, placeholder_plot, width = 6, height = 4)
  log_msg("=== STAGE E.11 COMPLETE (placeholder) ===")
  boot$finalize()
  quit(save = "no", status = 0)
}

vst    <- readRDS(vst_path)
strata <- read_tsv(strata_path, show_col_types = FALSE)
ssgsea <- read_tsv(ssgsea_path, show_col_types = FALSE)

shared <- Reduce(intersect, list(colnames(vst), strata$sample_id, est$sample_id, ssgsea$sample_id))
vst    <- vst[, shared, drop = FALSE]
strata <- strata[match(shared, strata$sample_id), ]
est    <- est[match(shared, est$sample_id), ]
ssgsea <- ssgsea[match(shared, ssgsea$sample_id), ]
stopifnot(identical(colnames(vst), strata$sample_id),
          identical(strata$sample_id, est$sample_id),
          identical(strata$sample_id, ssgsea$sample_id))
log_msg(sprintf("Samples (VST ∩ strata ∩ ESTIMATE ∩ ssGSEA): %d", length(shared)))

# ============================================================================
# 1. CYTOLYTIC ACTIVITY SCORE (CYT) -- mean per-gene z-score
# ============================================================================
CYT_GENES <- c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1")
cyt_present <- intersect(CYT_GENES, rownames(vst))
log_msg(sprintf("CYT genes present in VST: %d/%d (%s)",
                length(cyt_present), length(CYT_GENES), paste(cyt_present, collapse = ", ")))

vst_z <- t(scale(t(vst[cyt_present, , drop = FALSE])))
cyt_score <- colMeans(vst_z, na.rm = TRUE)

cyt_df <- tibble(sample_id = names(cyt_score), CYT_score = as.numeric(cyt_score))

# ============================================================================
# 1b. CYTOLYTIC ACTIVITY TEST -- CYT score, High vs Low risk group (Wilcoxon)
#
# Added 2026-08-13. CYT is computed above only as an INPUT to the Inflamed/
# Excluded/Desert classification (median split against ImmuneScore) -- that
# classification never directly reports whether cytolytic activity itself
# differs by risk group, only how it interacts with ImmuneScore. This closes
# that gap with the same explicit High-vs-Low Wilcoxon test every other
# per-sample score in Stage E gets (hypoxia_score/warburg_score in
# mechanism_immune_correlation.R, all 13 genes in immune_checkpoint.R).
# ============================================================================
cyt_test_df <- cyt_df %>% left_join(strata %>% select(sample_id, risk_group), by = "sample_id")
cyt_hi <- cyt_test_df$CYT_score[cyt_test_df$risk_group == "High"]
cyt_lo <- cyt_test_df$CYT_score[cyt_test_df$risk_group == "Low"]
cyt_wt <- wilcox.test(cyt_hi, cyt_lo)
cyt_star <- if (cyt_wt$p.value < 0.001) "***" else if (cyt_wt$p.value < 0.01) "**" else if (cyt_wt$p.value < 0.05) "*" else ""
log_msg("Cytolytic activity (CYT score): High=%.3f  Low=%.3f  p=%.4g %s",
        median(cyt_hi, na.rm = TRUE), median(cyt_lo, na.rm = TRUE), cyt_wt$p.value, cyt_star)

# ============================================================================
# 1c. CYT CORRELATION TESTS (Spearman) -- user-requested 2026-08-13, follow-up
#     to 1b: Warburg/lactate score, hypoxia score, continuous risk_score,
#     CD8_T_cells (ssGSEA abundance, distinct from CYT's functional-effector
#     measure even though CD8A/CD8B are 2 of CYT's 5 input genes), NK_cells
#     (ssGSEA), and CD276/B7-H3 expression (the one checkpoint gene that goes
#     UP in High-risk while every T-cell checkpoint goes down -- tests
#     whether it tracks reduced cytotoxicity continuously).
#
# Closes the gap flagged when 1b was added: CYT was never directly
# correlated against hypoxia/Warburg continuously (only the ssGSEA cell
# types were, in mechanism_immune_correlation.R, where CD8_T_cells/NK_cells
# showed ~0 correlation with hypoxia/Warburg despite being significantly
# depleted by binary risk group -- i.e. that depletion looked like a
# threshold effect, not graded with hypoxia intensity). This tests whether
# CYT -- a different, effector-function-specific measure -- shows the same
# threshold-only pattern or something continuous.
# ============================================================================
hypoxia_score_df <- read_tsv(hypoxia_path, show_col_types = FALSE)
warburg_score_df <- read_tsv(warburg_path, show_col_types = FALSE)

cd276_df <- if ("CD276" %in% rownames(vst)) {
  tibble(sample_id = colnames(vst), CD276 = as.numeric(vst["CD276", ]))
} else {
  log_msg("WARNING: CD276 not found in VST -- CD276 correlation will be all-NA.")
  tibble(sample_id = colnames(vst), CD276 = NA_real_)
}

cyt_corr_df <- cyt_df %>%
  left_join(hypoxia_score_df %>% select(sample_id, hypoxia_score), by = "sample_id") %>%
  left_join(warburg_score_df %>% select(sample_id, warburg_score), by = "sample_id") %>%
  left_join(strata %>% select(sample_id, risk_score), by = "sample_id") %>%
  left_join(ssgsea %>% select(sample_id, CD8_T_cells, NK_cells), by = "sample_id") %>%
  left_join(cd276_df, by = "sample_id")

cyt_corr_tests <- tibble(measure = c("warburg_score", "hypoxia_score", "risk_score", "CD8_T_cells", "NK_cells", "CD276")) %>%
  rowwise() %>%
  mutate(
    ct   = list(suppressWarnings(cor.test(cyt_corr_df$CYT_score, cyt_corr_df[[measure]], method = "spearman"))),
    rho  = unname(ct$estimate),
    pval = ct$p.value,
    n    = sum(!is.na(cyt_corr_df$CYT_score) & !is.na(cyt_corr_df[[measure]]))
  ) %>%
  ungroup() %>%
  select(-ct) %>%
  mutate(padj = p.adjust(pval, method = "BH")) %>%
  arrange(pval)

write_tsv(cyt_corr_tests, cyt_corr_out)
log_msg("CYT correlation tests -> %s", cyt_corr_out)
log_msg("=== CYT score correlations (Spearman) ===")
for (i in seq_len(nrow(cyt_corr_tests))) {
  r <- cyt_corr_tests[i, ]
  star <- if (r$padj < 0.001) "***" else if (r$padj < 0.01) "**" else if (r$padj < 0.05) "*" else ""
  log_msg("  CYT vs %-14s rho=%+.3f  p=%.4g  padj=%.4g (n=%d) %s", r$measure, r$rho, r$pval, r$padj, r$n, star)
}

# ============================================================================
# 2. CLASSIFY TME PHENOTYPE
# ============================================================================
merged <- cyt_df %>%
  left_join(est %>% select(sample_id, immune_score, stromal_score, tumor_purity), by = "sample_id") %>%
  left_join(strata %>% select(sample_id, risk_group, risk_score, OS.time, OS.event), by = "sample_id") %>%
  left_join(ssgsea %>% select(sample_id, CD8_T_cells, B_cells, NK_cells, Tregs, M2_Macrophages, MDSC), by = "sample_id")

med_cyt    <- median(merged$CYT_score)
med_immune <- median(merged$immune_score)

merged <- merged %>%
  mutate(
    tme_phenotype = case_when(
      CYT_score >= med_cyt & immune_score >= med_immune ~ "Inflamed",
      CYT_score <  med_cyt & immune_score <  med_immune ~ "Desert",
      TRUE                                               ~ "Excluded"
    ),
    tme_phenotype = factor(tme_phenotype, levels = c("Inflamed", "Excluded", "Desert"))
  )

counts <- table(merged$tme_phenotype)
log_msg(sprintf("Phenotype counts -- Inflamed: %d (%.1f%%) | Excluded: %d (%.1f%%) | Desert: %d (%.1f%%)",
                counts["Inflamed"], 100 * counts["Inflamed"] / sum(counts),
                counts["Excluded"], 100 * counts["Excluded"] / sum(counts),
                counts["Desert"],   100 * counts["Desert"]   / sum(counts)))

write_tsv(
  merged %>% select(sample_id, CYT_score, immune_score, stromal_score, tumor_purity,
                    risk_group, risk_score, tme_phenotype),
  pheno_out
)
log_msg(sprintf("TME phenotype table -> %s", pheno_out))

# ============================================================================
# 3. PHENOTYPE x RISK GROUP CONTINGENCY
# ============================================================================
ct <- table(merged$tme_phenotype, merged$risk_group)
log_msg("Phenotype x risk group contingency:")
for (ph in rownames(ct)) log_msg(sprintf("  %-10s High=%d  Low=%d", ph, ct[ph, "High"], ct[ph, "Low"]))
chi2_res <- chisq.test(ct)
log_msg(sprintf("Chi-squared (phenotype vs risk group): p = %.4g", chi2_res$p.value))

# ============================================================================
# FIGURE 8D — CYTOLYTIC ACTIVITY AND PROGNOSTIC RISK
# ============================================================================

library(patchwork)

# ------------------------------------------------------------
# Statistical annotation
# ------------------------------------------------------------

cyt_p <- cyt_wt$p.value

cyt_p_label <- if (cyt_p < 0.001) {
  "P < 0.001"
} else {
  sprintf("P = %.3f", cyt_p)
}


# ------------------------------------------------------------
# Panel 1 — CYT score by risk group
# ------------------------------------------------------------

p_cyt_group <- ggplot(
  cyt_test_df,
  aes(
    x = risk_group,
    y = CYT_score,
    fill = risk_group
  )
) +
  geom_violin(
    alpha = 0.55,
    trim = FALSE,
    color = NA
  ) +
  geom_boxplot(
    width = 0.20,
    outlier.shape = NA,
    fill = "white",
    color = "black"
  ) +
  geom_jitter(
    width = 0.12,
    alpha = 0.30,
    size = 1
  ) +
  annotate(
    "text",
    x = 1.5,
    y = max(cyt_test_df$CYT_score, na.rm = TRUE) * 1.05,
    label = cyt_p_label,
    fontface = "bold",
    size = 4
  ) +
  labs(
    title = "CYT activity by prognostic risk group",
    x = NULL,
    y = "CYT score"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )


# ------------------------------------------------------------
# Panel 2 — CYT score vs continuous risk score
# ------------------------------------------------------------

cyt_risk_test <- cor.test(
  cyt_corr_df$CYT_score,
  cyt_corr_df$risk_score,
  method = "spearman"
)

rho_risk <- unname(cyt_risk_test$estimate)

risk_padj <- cyt_corr_tests %>%
  filter(measure == "risk_score") %>%
  pull(padj)

risk_label <- sprintf(
  "Spearman rho = %.3f\nBH-adjusted P = %.2e",
  rho_risk,
  risk_padj
)

p_cyt_risk <- ggplot(
  cyt_corr_df,
  aes(
    x = risk_score,
    y = CYT_score
  )
) +
  geom_point(
    alpha = 0.55,
    size = 1.8
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE
  ) +
  annotate(
    "text",
    x = min(cyt_corr_df$risk_score, na.rm = TRUE),
    y = max(cyt_corr_df$CYT_score, na.rm = TRUE),
    label = risk_label,
    hjust = 0,
    vjust = 1,
    size = 4
  ) +
  labs(
    title = "CYT activity decreases with increasing risk",
    x = "Continuous prognostic risk score",
    y = "CYT score"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    )
  )


# ------------------------------------------------------------
# Combine Figure 8D
# ------------------------------------------------------------

figure_8d <- p_cyt_group + p_cyt_risk +
  plot_annotation(
    title = "Cytolytic Activity is Reduced in the High-Risk Phenotype",
    tag_levels = "A"
  )

ggsave(
  figure_8d_out,
  figure_8d,
  width = 12,
  height = 5.5
)

log_msg(
  "Figure 8D — cytolytic activity -> %s",
  figure_8d_out
)

# ============================================================================
# FIGURE 8E — TME PHENOTYPE DISTRIBUTION BY RISK GROUP
# ============================================================================

pheno_counts <- merged %>%
  count(
    risk_group,
    tme_phenotype,
    name = "n"
  ) %>%
  group_by(risk_group) %>%
  mutate(
    total = sum(n),
    percent = 100 * n / total
  ) %>%
  ungroup()


# Ensure consistent ordering
pheno_counts <- pheno_counts %>%
  mutate(
    risk_group = factor(
      risk_group,
      levels = c("Low", "High")
    ),
    tme_phenotype = factor(
      tme_phenotype,
      levels = c(
        "Inflamed",
        "Excluded",
        "Desert"
      )
    )
  )


# Chi-square label
chi_label <- sprintf(
  "Chi-square P = %.3f",
  chi2_res$p.value
)


# ------------------------------------------------------------
# Publication-quality proportional stacked bar plot
# ------------------------------------------------------------

figure_8e <- ggplot(
  pheno_counts,
  aes(
    x = risk_group,
    y = percent,
    fill = tme_phenotype
  )
) +
  geom_col(
    width = 0.65,
    color = "white",
    linewidth = 0.7
  ) +
  geom_text(
    aes(
      label = paste0(
        n,
        "\n(",
        sprintf("%.1f", percent),
        "%)"
      )
    ),
    position = position_stack(vjust = 0.5),
    size = 3.6
  ) +
  scale_fill_manual(
    values = c(
      "Inflamed" = "#2166AC",
      "Excluded" = "#4DAC26",
      "Desert" = "#D9520E"
    )
  ) +
  annotate(
    "text",
    x = 1.5,
    y = 106,
    label = chi_label,
    fontface = "bold",
    size = 4
  ) +
  coord_cartesian(
    ylim = c(0, 112),
    clip = "off"
  ) +
  labs(
    title = "Tumour Microenvironment Phenotypes Across Prognostic Risk Groups",
    subtitle = "Classification based on combined cytolytic activity and ESTIMATE ImmuneScore",
    x = "Prognostic risk group",
    y = "Patients (%)",
    fill = "TME phenotype"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    legend.position = "right",
    plot.margin = margin(
      10,
      10,
      25,
      10
    )
  )


ggsave(
  figure_8e_out,
  figure_8e,
  width = 8.5,
  height = 6
)

log_msg(
  "Figure 8E — TME phenotype distribution -> %s",
  figure_8e_out
)




