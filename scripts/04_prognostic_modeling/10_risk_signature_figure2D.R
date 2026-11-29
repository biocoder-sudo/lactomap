## Figure 2D — Canonical 13-gene prognostic risk distribution,
## survival status, and signature-expression heatmap.
##
## Inputs:
##   risk_scores_full
##   patient_strata_full
##   vst_batch_corrected
##   multivariate_coefficients_full
##
## Output:
##   figure_2d_risk_signature
##
## The figure consumes the already-generated canonical full-model artifacts.
## It does NOT refit the Cox model or redefine the risk groups.

.root <- local({
  d <- getwd()
  while (!file.exists(file.path(d, "config", "paths.yaml")) &&
         d != dirname(d)) {
    d <- dirname(d)
  }
  d
})

source(file.path(
  .root,
  "scripts",
  "utils",
  "snakemake_bootstrap.R"
))

boot <- boot_init(
  if (exists("snakemake", inherits = FALSE)) snakemake else NULL
)

boot$set_seed()

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(grid)
  library(tidyr)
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
# 1. RESOLVE INPUTS / OUTPUT
# ============================================================

risk_path <- boot$IN("risk_scores_full")
strata_path <- boot$IN("patient_strata_full")
vst_path <- boot$IN("vst_batch_corrected")
coef_path <- boot$IN("multivariate_coefficients_full")
out_path <- boot$OUT("figure_2d_risk_signature")

log_msg("=== Figure 2D — canonical 13-gene risk/signature plot ===")

# ============================================================
# 2. LOAD CANONICAL ARTIFACTS
# ============================================================

risk_tbl <- read_tsv(
  risk_path,
  show_col_types = FALSE
)

strata <- read_tsv(
  strata_path,
  show_col_types = FALSE
)

vst <- readRDS(vst_path)

coef_tbl <- read_tsv(
  coef_path,
  show_col_types = FALSE
)

# ============================================================
# 3. INPUT VALIDATION
# ============================================================

required_risk <- c(
  "sample_id",
  "risk_score"
)

required_strata <- c(
  "sample_id",
  "risk_score",
  "risk_group",
  "OS.time",
  "OS.event"
)

required_coef <- c(
  "gene"
)

if (!all(required_risk %in% names(risk_tbl))) {
  stop(
    "risk_scores_full is missing required columns: ",
    paste(
      setdiff(required_risk, names(risk_tbl)),
      collapse = ", "
    )
  )
}

if (!all(required_strata %in% names(strata))) {
  stop(
    "patient_strata_full is missing required columns: ",
    paste(
      setdiff(required_strata, names(strata)),
      collapse = ", "
    )
  )
}

if (!all(required_coef %in% names(coef_tbl))) {
  stop(
    "multivariate_coefficients_full is missing required columns: ",
    paste(
      setdiff(required_coef, names(coef_tbl)),
      collapse = ", "
    )
  )
}

# No duplicated patients
if (anyDuplicated(risk_tbl$sample_id) > 0L) {
  stop(
    "risk_scores_full contains duplicated sample_id values."
  )
}

if (anyDuplicated(strata$sample_id) > 0L) {
  stop(
    "patient_strata_full contains duplicated sample_id values."
  )
}

# Same patient set
if (!setequal(
  risk_tbl$sample_id,
  strata$sample_id
)) {
  stop(
    "risk_scores_full and patient_strata_full contain different patient sets."
  )
}

# Same risk scores
score_check <- risk_tbl %>%
  select(
    sample_id,
    risk_score_risk = risk_score
  ) %>%
  inner_join(
    strata %>%
      select(
        sample_id,
        risk_score_strata = risk_score
      ),
    by = "sample_id"
  )

if (nrow(score_check) != nrow(strata)) {
  stop(
    "Risk-score and patient-strata artifacts do not contain identical patients."
  )
}

if (any(
  abs(
    score_check$risk_score_risk -
      score_check$risk_score_strata
  ) > 1e-10,
  na.rm = TRUE
)) {
  stop(
    "Risk scores differ between risk_scores_full and patient_strata_full."
  )
}

# ============================================================
# 4. IDENTIFY CANONICAL 13 GENES
# ============================================================

sig_genes <- unique(coef_tbl$gene)

sig_genes <- sig_genes[
  !is.na(sig_genes) &
    nzchar(sig_genes)
]

if (length(sig_genes) != 13L) {
  stop(
    sprintf(
      "Expected exactly 13 genes in the canonical model; found %d.",
      length(sig_genes)
    )
  )
}

missing_genes <- setdiff(
  sig_genes,
  rownames(vst)
)

if (length(missing_genes) > 0L) {
  stop(
    "Canonical signature genes missing from vst_batch_corrected: ",
    paste(
      missing_genes,
      collapse = ", "
    )
  )
}

log_msg(
  "Canonical genes: %s",
  paste(sig_genes, collapse = ", ")
)

# ============================================================
# 5. PREPARE PATIENT-LEVEL DATA
# ============================================================

plot_df <- strata %>%
  select(
    sample_id,
    risk_score,
    risk_group,
    OS.time,
    OS.event
  ) %>%
  arrange(
    risk_score,
    sample_id
  ) %>%
  mutate(
    order = row_number()
  )

if (nrow(plot_df) == 0L) {
  stop(
    "No patients available for Figure 2D."
  )
}

# Standardize risk-group labels
plot_df <- plot_df %>%
  mutate(
    risk_group = case_when(
      risk_group %in% c(
        "Low",
        "Low Risk",
        "LOW"
      ) ~ "Low",
      risk_group %in% c(
        "High",
        "High Risk",
        "HIGH"
      ) ~ "High",
      TRUE ~ as.character(risk_group)
    )
  )

if (!all(
  plot_df$risk_group %in% c(
    "Low",
    "High"
  )
)) {
  stop(
    "Unexpected risk_group values: ",
    paste(
      unique(plot_df$risk_group),
      collapse = ", "
    )
  )
}

plot_df$risk_group <- factor(
  plot_df$risk_group,
  levels = c(
    "Low",
    "High"
  )
)

n_total <- nrow(plot_df)

n_low <- sum(
  plot_df$risk_group == "Low",
  na.rm = TRUE
)

n_high <- sum(
  plot_df$risk_group == "High",
  na.rm = TRUE
)

n_events <- sum(
  plot_df$OS.event == 1,
  na.rm = TRUE
)

n_events_low <- sum(
  plot_df$OS.event == 1 &
    plot_df$risk_group == "Low",
  na.rm = TRUE
)

n_events_high <- sum(
  plot_df$OS.event == 1 &
    plot_df$risk_group == "High",
  na.rm = TRUE
)

if (n_total != 252L) {
  log_msg(
    "WARNING: expected 252 patients, found %d.",
    n_total
  )
}

if (n_low != 126L || n_high != 126L) {
  log_msg(
    "WARNING: expected 126/126 split; observed Low=%d, High=%d.",
    n_low,
    n_high
  )
}

log_msg(
  "Patients=%d; Low=%d; High=%d; total events=%d; Low events=%d; High events=%d",
  n_total,
  n_low,
  n_high,
  n_events,
  n_events_low,
  n_events_high
)

# Median split boundary based on actual sorted groups
cutoff_position <- max(
  which(plot_df$risk_group == "Low")
)

# ============================================================
# 6. MATCH VST EXPRESSION TO PATIENT ORDER
# ============================================================

missing_samples <- setdiff(
  plot_df$sample_id,
  colnames(vst)
)

if (length(missing_samples) > 0L) {
  stop(
    sprintf(
      "%d Figure 2D patients are absent from vst_batch_corrected.",
      length(missing_samples)
    )
  )
}

expr <- vst[
  sig_genes,
  plot_df$sample_id,
  drop = FALSE
]

# Gene-wise scaling for visualization only
expr_z <- t(
  scale(
    t(
      as.matrix(expr)
    )
  )
)

# Protect against constant-expression genes
expr_z[!is.finite(expr_z)] <- 0

heat_df <- as.data.frame(
  expr_z,
  check.names = FALSE
) %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    cols = -gene,
    names_to = "sample_id",
    values_to = "z"
  ) %>%
  left_join(
    plot_df %>%
      select(
        sample_id,
        order
      ),
    by = "sample_id"
  ) %>%
  mutate(
    gene = factor(
      gene,
      levels = rev(sig_genes)
    ),
    sample_id = factor(
      sample_id,
      levels = plot_df$sample_id
    )
  )

# ============================================================
# 7. PANEL A — RISK SCORE
# ============================================================

risk_p <- ggplot(
  plot_df,
  aes(
    x = order,
    y = risk_score
  )
) +
  geom_line(
    linewidth = 0.45
  ) +
  geom_point(
    aes(
      shape = risk_group
    ),
    size = 1.25
  ) +
  geom_vline(
    xintercept = cutoff_position + 0.5,
    linetype = "dashed",
    linewidth = 0.45
  ) +
  labs(
    x = NULL,
    y = "Risk score",
    title = "A. Risk score distribution"
  ) +
  theme_classic(
    base_size = 10
  ) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "none",
    plot.title = element_text(
      face = "bold",
      size = 11
    ),
    plot.margin = margin(
      5,
      8,
      2,
      8
    )
  )

# ============================================================
# 8. PANEL B — SURVIVAL STATUS
# ============================================================

status_df <- plot_df %>%
  mutate(
    status = ifelse(
      OS.event == 1,
      "Death",
      "Censored"
    )
  )

surv_p <- ggplot(
  status_df,
  aes(
    x = order,
    y = OS.time
  )
) +
  geom_point(
    aes(
      shape = status
    ),
    size = 1.5
  ) +
  geom_vline(
    xintercept = cutoff_position + 0.5,
    linetype = "dashed",
    linewidth = 0.45
  ) +
  labs(
    x = NULL,
    y = "Overall survival (days)",
    title = "B. Survival status",
    subtitle = sprintf(
      "Deaths: Low-risk = %d; High-risk = %d",
      n_events_low,
      n_events_high
    )
  ) +
  theme_classic(
    base_size = 10
  ) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "bottom",
    plot.title = element_text(
      face = "bold",
      size = 11
    ),
    plot.subtitle = element_text(
      size = 8.5
    ),
    plot.margin = margin(
      2,
      8,
      2,
      8
    )
  )

# ============================================================
# 9. PANEL C — 13-GENE HEATMAP
# ============================================================

heat_p <- ggplot(
  heat_df,
  aes(
    x = sample_id,
    y = gene,
    fill = z
  )
) +
  geom_tile() +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    name = "Gene-wise\nz-score"
  ) +
  labs(
    x = "Patients ordered by increasing risk score",
    y = NULL,
    title = "C. 13-gene signature expression"
  ) +
  theme_minimal(
    base_size = 9
  ) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    axis.text.y = element_text(
      size = 8.5,
      face = "italic"
    ),
    plot.title = element_text(
      face = "bold",
      size = 11
    ),
    legend.position = "right",
    plot.margin = margin(
      2,
      8,
      5,
      8
    )
  )

# ============================================================
# 10. CONVERT TO GROBS
# ============================================================

risk_grob <- ggplotGrob(risk_p)
surv_grob <- ggplotGrob(surv_p)
heat_grob <- ggplotGrob(heat_p)

# Align left/right widths
max_widths <- unit.pmax(
  risk_grob$widths,
  surv_grob$widths,
  heat_grob$widths
)

risk_grob$widths <- max_widths
surv_grob$widths <- max_widths
heat_grob$widths <- max_widths

# ============================================================
# 11. WRITE FINAL PDF
# ============================================================

dir.create(
  dirname(out_path),
  recursive = TRUE,
  showWarnings = FALSE
)

pdf(
  out_path,
  width = 8.5,
  height = 8.5,
  useDingbats = FALSE
)

grid.newpage()

pushViewport(
  viewport(
    layout = grid.layout(
      nrow = 3,
      ncol = 1,
      heights = unit(
        c(
          2.1,
          2.0,
          3.9
        ),
        "null"
      )
    )
  )
)

# Panel A — risk score
pushViewport(
  viewport(
    layout.pos.row = 1,
    layout.pos.col = 1
  )
)

grid.draw(risk_grob)

popViewport()

# Panel B — survival status
pushViewport(
  viewport(
    layout.pos.row = 2,
    layout.pos.col = 1
  )
)

grid.draw(surv_grob)

popViewport()

# Panel C — signature-expression heatmap
pushViewport(
  viewport(
    layout.pos.row = 3,
    layout.pos.col = 1
  )
)

grid.draw(heat_grob)

popViewport()

# Leave the main 3-row layout viewport
popViewport()

dev.off()


# ============================================================
# 12. FINAL VALIDATION
# ============================================================

if (!file.exists(out_path)) {
  stop(
    "Figure 2D PDF was not created: ",
    out_path
  )
}

file_size <- file.info(out_path)$size

if (is.na(file_size) || file_size < 1000) {
  stop(
    "Figure 2D PDF was created but appears invalid/empty: ",
    out_path
  )
}

log_msg(
  "Figure 2D successfully written: %s",
  out_path
)

log_msg(
  "File size: %.1f KB",
  file_size / 1024
)

log_msg(
  "=== DONE ==="
)

boot$finalize()
