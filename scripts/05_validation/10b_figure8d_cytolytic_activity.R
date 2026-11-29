## ============================================================
## Figure 8D
## Cytolytic activity and its relationship with prognostic risk
## and immune/metabolic features.
##
## Inputs:
##   tme_phenotype
##   cyt_correlations
##   patient_strata_full
##
## Output:
##   figure_8d_cytolytic_activity
## ============================================================

.root <- local({
  d <- getwd()

  while (
    !file.exists(file.path(d, "config", "paths.yaml")) &&
    d != dirname(d)
  ) {
    d <- dirname(d)
  }

  d
})

source(
  file.path(
    .root,
    "scripts",
    "utils",
    "snakemake_bootstrap.R"
  )
)

boot <- boot_init(
  if (exists("snakemake", inherits = FALSE)) {
    snakemake
  } else {
    NULL
  }
)

boot$set_seed()

suppressPackageStartupMessages({

  library(dplyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(scales)

})

log_msg <- function(msg, ...) {

  formatted <- if (...length() == 0) {
    msg
  } else {
    sprintf(msg, ...)
  }

  cat(
    sprintf(
      "[%s] %s\n",
      format(Sys.time(), "%H:%M:%S"),
      formatted
    )
  )

}

# ============================================================
# 1. INPUT / OUTPUT
# ============================================================

tme_path <- boot$IN("tme_phenotype")

cor_path <- boot$IN("cyt_correlations")

strata_path <- boot$IN("patient_strata_full")

out_path <- boot$OUT("figure_8d_cytolytic_activity")

log_msg("=== Figure 8D — Cytolytic activity analysis ===")

# ============================================================
# 2. LOAD DATA
# ============================================================

tme_tbl <- read_tsv(
  tme_path,
  show_col_types = FALSE
)

cor_tbl <- read_tsv(
  cor_path,
  show_col_types = FALSE
)

strata_tbl <- read_tsv(
  strata_path,
  show_col_types = FALSE
)

# ============================================================
# 3. VALIDATION
# ============================================================

required_tme <- c(
  "sample_id",
  "CYT_score"
)

if (!all(required_tme %in% names(tme_tbl))) {

  stop(
    "tme_phenotype is missing required columns: ",
    paste(
      setdiff(required_tme, names(tme_tbl)),
      collapse = ", "
    )
  )

}

required_strata <- c(
  "sample_id",
  "risk_score",
  "risk_group"
)

if (!all(required_strata %in% names(strata_tbl))) {

  stop(
    "patient_strata_full is missing required columns: ",
    paste(
      setdiff(required_strata, names(strata_tbl)),
      collapse = ", "
    )
  )

}

# ============================================================
# 4. PREPARE DATA
# ============================================================

plot_df <- tme_tbl %>%

  select(
    sample_id,
    CYT_score
  ) %>%

  inner_join(
    strata_tbl %>%
      select(
        sample_id,
        risk_score,
        risk_group
      ),
    by = "sample_id"
  ) %>%

  filter(
    !is.na(CYT_score),
    !is.na(risk_score),
    !is.na(risk_group)
  )

if (nrow(plot_df) < 10) {

  stop(
    "Too few samples available for Figure 8D."
  )

}

plot_df <- plot_df %>%

  mutate(
    risk_group = factor(
      risk_group,
      levels = c("Low", "High")
    )
  )

log_msg(
  "Samples used: %d",
  nrow(plot_df)
)

# ============================================================
# 5. PANEL A — CYT BY RISK GROUP
# ============================================================

wilcox_test <- wilcox.test(
  CYT_score ~ risk_group,
  data = plot_df
)

p_group <- ggplot(
  plot_df,
  aes(
    x = risk_group,
    y = CYT_score,
    fill = risk_group
  )
) +

  geom_boxplot(
    width = 0.60,
    outlier.shape = NA,
    alpha = 0.80
  ) +

  geom_jitter(
    width = 0.12,
    alpha = 0.45,
    size = 1.5
  ) +

  labs(
    title = "CYT activity by prognostic risk group",
    subtitle = sprintf(
      "Wilcoxon P = %.3g",
      wilcox_test$p.value
    ),
    x = NULL,
    y = "Cytolytic activity (CYT score)"
  ) +

  theme_classic(base_size = 12) +

  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold")
  )

# ============================================================
# 6. PANEL B — CYT VS CONTINUOUS RISK
# ============================================================

cor_risk <- cor.test(
  plot_df$CYT_score,
  plot_df$risk_score,
  method = "spearman",
  exact = FALSE
)

rho_risk <- unname(cor_risk$estimate)

p_risk <- ggplot(
  plot_df,
  aes(
    x = risk_score,
    y = CYT_score
  )
) +

  geom_point(
    alpha = 0.60,
    size = 1.8
  ) +

  geom_smooth(
    method = "lm",
    se = TRUE
  ) +

  annotate(
    "text",
    x = Inf,
    y = Inf,
    hjust = 1.10,
    vjust = 1.50,
    label = sprintf(
      "Spearman rho = %.3f\nP = %.3g",
      rho_risk,
      cor_risk$p.value
    ),
    size = 3.8
  ) +

  labs(
    title = "CYT activity decreases with increasing risk",
    x = "Prognostic risk score",
    y = "Cytolytic activity (CYT score)"
  ) +

  theme_classic(base_size = 12) +

  theme(
    plot.title = element_text(face = "bold")
  )

# ============================================================
# 7. PANEL C — CORRELATION SUMMARY
# ============================================================

log_msg(
  "CYT correlation table contains %d rows.",
  nrow(cor_tbl)
)

# Identify likely feature-name column.

feature_col <- intersect(
  c(
    "feature",
    "variable",
    "comparison",
    "target"
  ),
  names(cor_tbl)
)

if (length(feature_col) == 0) {

  stop(
    paste0(
      "Could not identify the feature-name column in ",
      "cyt_correlations.tsv. Available columns: ",
      paste(names(cor_tbl), collapse = ", ")
    )
  )

}

feature_col <- feature_col[1]

rho_col <- intersect(
  c(
    "rho",
    "spearman_rho",
    "estimate"
  ),
  names(cor_tbl)
)

if (length(rho_col) == 0) {

  stop(
    "Could not identify the correlation coefficient column."
  )

}

rho_col <- rho_col[1]

padj_col <- intersect(
  c(
    "padj",
    "p_adj",
    "adjusted_p",
    "p.adjust"
  ),
  names(cor_tbl)
)

cor_plot_df <- cor_tbl %>%

  transmute(
    feature = .data[[feature_col]],
    rho = as.numeric(.data[[rho_col]]),

    significance =
      if (length(padj_col) > 0) {
        as.numeric(.data[[padj_col[1]]])
      } else {
        NA_real_
      }

  ) %>%

  filter(
    !is.na(feature),
    !is.na(rho)
  )

if (nrow(cor_plot_df) == 0) {

  stop(
    "No valid correlations available for Figure 8D."
  )

}

# Clean labels for publication.

cor_plot_df <- cor_plot_df %>%

  mutate(

    feature = recode(
      feature,

      "CD8_T_cells" = "CD8+ T cells",
      "NK_cells" = "NK cells",
      "risk_score" = "Risk score",
      "CD276" = "CD276",
      "hypoxia_score" = "Hypoxia",
      "warburg_score" = "Warburg/Lactate",

      .default = feature
    )

  ) %>%

  arrange(rho) %>%

  mutate(
    feature = factor(
      feature,
      levels = feature
    )
  )

p_cor <- ggplot(
  cor_plot_df,
  aes(
    x = feature,
    y = rho
  )
) +

  geom_hline(
    yintercept = 0,
    linewidth = 0.5
  ) +

  geom_col(
    aes(fill = rho > 0),
    width = 0.70
  ) +

  coord_flip() +

  labs(
    title = "Associations between CYT activity and immune/metabolic features",
    x = NULL,
    y = "Spearman correlation (rho)"
  ) +

  theme_classic(base_size = 12) +

  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold"),
    axis.text.y = element_text(face = "bold")
  )

# ============================================================
# 8. COMBINE PANELS
# ============================================================

figure_8d <-

  (p_group | p_risk) /

  p_cor +

  plot_annotation(
    title = "Figure 8D. Cytolytic activity is associated with prognostic risk and immune state",
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 15
      )
    )
  ) +

  plot_layout(
    heights = c(1, 1.10)
  )

# ============================================================
# 9. SAVE
# ============================================================

dir.create(
  dirname(out_path),
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  filename = out_path,
  plot = figure_8d,
  width = 11,
  height = 9,
  units = "in"
)

if (!file.exists(out_path)) {

  stop(
    "Figure 8D PDF was not created."
  )

}

if (file.info(out_path)$size < 5000) {

  stop(
    "Figure 8D PDF appears unexpectedly small."
  )

}

log_msg(
  "Figure 8D written to %s",
  out_path
)

log_msg("=== FIGURE 8D COMPLETE ===")
