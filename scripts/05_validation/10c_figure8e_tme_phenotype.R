## ============================================================
## Figure 8E
## Tumour microenvironment phenotype distribution
## across prognostic risk groups.
##
## Input:
##   tme_phenotype
##
## Output:
##   figure_8e_tme_phenotype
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

out_path <- boot$OUT("figure_8e_tme_phenotype")

log_msg(
  "=== Figure 8E — TME phenotype distribution ==="
)

# ============================================================
# 2. LOAD DATA
# ============================================================

tme_tbl <- read_tsv(
  tme_path,
  show_col_types = FALSE
)

# ============================================================
# 3. HANDLE COLUMN-NAME ISSUE
# ============================================================

# Your currently generated table has a malformed header:
#
# risk_grouprisk_score
#
# while the actual rows contain two values:
#
# High    15.096...
#
# Therefore we robustly reconstruct the table if necessary.

if (
  "risk_group" %in% names(tme_tbl) &&
  "risk_score" %in% names(tme_tbl)
) {

  plot_source <- tme_tbl

} else {

  # Re-read manually to handle malformed TSV header.

  raw_tbl <- read.delim(
    tme_path,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  # If malformed header occurred, try recovering
  # risk group from the phenotype table.

  if ("risk_grouprisk_score" %in% names(raw_tbl)) {

    stop(
      paste0(
        "The tme_phenotype.tsv file contains the malformed column ",
        "'risk_grouprisk_score'. ",
        "Please fix the producer script first so that it writes ",
        "separate 'risk_group' and 'risk_score' columns."
      )
    )

  } else {

    stop(
      "Could not identify risk_group and risk_score columns."
    )

  }

}

# ============================================================
# 4. VALIDATION
# ============================================================

required_cols <- c(
  "sample_id",
  "risk_group",
  "tme_phenotype"
)

if (!all(required_cols %in% names(plot_source))) {

  stop(
    "Missing required columns: ",
    paste(
      setdiff(required_cols, names(plot_source)),
      collapse = ", "
    )
  )

}

plot_source <- plot_source %>%

  select(
    sample_id,
    risk_group,
    tme_phenotype
  ) %>%

  filter(
    !is.na(risk_group),
    !is.na(tme_phenotype)
  ) %>%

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

if (nrow(plot_source) == 0) {

  stop(
    "No samples available for Figure 8E."
  )

}

# ============================================================
# 5. CREATE COUNT / PROPORTION TABLE
# ============================================================

count_tbl <- plot_source %>%

  count(
    risk_group,
    tme_phenotype,
    name = "n"
  ) %>%

  group_by(risk_group) %>%

  mutate(
    proportion = n / sum(n),
    percentage = proportion * 100
  ) %>%

  ungroup()

# ============================================================
# 6. CHI-SQUARE TEST
# ============================================================

contingency <- table(
  plot_source$risk_group,
  plot_source$tme_phenotype
)

chi_test <- suppressWarnings(
  chisq.test(contingency)
)

log_msg("Phenotype × risk contingency:")

print(contingency)

log_msg(
  "Chi-square P = %.5f",
  chi_test$p.value
)

# ============================================================
# 7. FIGURE
# ============================================================

figure_8e <- ggplot(
  count_tbl,
  aes(
    x = risk_group,
    y = proportion,
    fill = tme_phenotype
  )
) +

  geom_col(
    width = 0.70
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%d\n(%.1f%%)",
        n,
        percentage
      )
    ),
    position = position_stack(vjust = 0.5),
    size = 4,
    fontface = "bold"
  ) +

  scale_y_continuous(
    labels = percent_format(
      accuracy = 1
    ),
    expand = expansion(
      mult = c(0, 0.08)
    )
  ) +

  labs(
    title = "Tumour microenvironment phenotype distribution by prognostic risk",
    subtitle = sprintf(
      "Chi-square test: P = %.3f",
      chi_test$p.value
    ),
    x = "Prognostic risk group",
    y = "Proportion of patients",
    fill = "TME phenotype"
  ) +

  theme_classic(
    base_size = 13
  ) +

  theme(

    plot.title = element_text(
      face = "bold",
      size = 15
    ),

    plot.subtitle = element_text(
      size = 11
    ),

    axis.title = element_text(
      face = "bold"
    ),

    legend.title = element_text(
      face = "bold"
    )

  )

# ============================================================
# 8. SAVE
# ============================================================

dir.create(
  dirname(out_path),
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  filename = out_path,
  plot = figure_8e,
  width = 8,
  height = 7,
  units = "in"
)

if (!file.exists(out_path)) {

  stop(
    "Figure 8E PDF was not created."
  )

}

if (file.info(out_path)$size < 5000) {

  stop(
    "Figure 8E PDF appears unexpectedly small."
  )

}

log_msg(
  "Figure 8E written to %s",
  out_path
)

log_msg("=== FIGURE 8E COMPLETE ===")

