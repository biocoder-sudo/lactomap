## Stage E.2 — Time-dependent ROC/AUC at 1, 3, 5 years.
##
## Cumulative/dynamic AUC (Heagerty & Zheng 2005), IPCW-corrected, via the
## timeROC package -- properly reweights subjects censored before t0 instead
## of dropping them. Adapted from LactoMap_rerun/scripts/05_validation/
## 02_time_roc.R, retargeted at the CANONICAL full-model signature
## (risk_scores_full, not the reference's reduced 3-gene risk score) -- see
## 2026-08-11 decision in config/paths.yaml / CLAUDE.md.
##
## Inputs (registry):
##   risk_scores_full (sample_id, risk_score)
##   survival_table (.rds) -- OS.time, OS.event
##
## Outputs:
##   time_roc_auc  (tables/time_roc_auc.tsv  -- year, time_days, AUC)
##   time_roc_plot (figures/validation/time_roc.pdf)
##
## Config: validation.time_roc_points
##
## Standalone : Rscript scripts/05_validation/02_time_roc.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> time_roc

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
  library(survival)
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(scales)
  library(timeROC)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

scores_path <- boot$IN("risk_scores_full")
surv_path   <- boot$IN("survival_table")

auc_out  <- boot$OUT("time_roc_auc")
plot_out <- boot$OUT("time_roc_plot")

time_pts <- boot$PAR("validation", "time_roc_points", default = list(1, 3, 5))
times_yr <- as.numeric(unlist(time_pts))

log_msg("=== Stage E.2 — Time-dependent ROC/AUC (canonical full-model signature) ===")
log_msg(sprintf("Time points: %s years", paste(times_yr, collapse = ", ")))

# ============================================================================
# 1. LOAD + ALIGN
# ============================================================================
scores <- read_tsv(scores_path, show_col_types = FALSE)
surv   <- as.data.frame(readRDS(surv_path))

merged <- inner_join(scores, surv %>% select(sample_id, OS.time, OS.event), by = "sample_id")
log_msg(sprintf("Samples: %d  Events: %d", nrow(merged), sum(merged$OS.event)))

times_day <- times_yr * 365.25

# ============================================================================
# 2. CUMULATIVE/DYNAMIC AUC (IPCW-corrected, timeROC)
# ============================================================================
troc <- timeROC(
  T      = merged$OS.time,
  delta  = merged$OS.event,
  marker = merged$risk_score,
  cause  = 1,
  times  = times_day,
  iid    = FALSE
)

auc_vals <- as.numeric(round(troc$AUC, 3))
log_msg("Time-dependent AUC (IPCW cumulative/dynamic, timeROC):")
for (i in seq_along(times_yr)) log_msg(sprintf("  %d-year AUC: %.3f", times_yr[i], auc_vals[i]))

auc_tbl <- tibble(year = times_yr, time_days = times_day, AUC = auc_vals)
write_tsv(auc_tbl, auc_out)
log_msg(sprintf("AUC table -> %s", auc_out))

# ============================================================================
# 3. ROC CURVES
# ============================================================================
roc_df <- bind_rows(lapply(seq_along(times_day), function(i)
  tibble(FPR = troc$FP[, i], TPR = troc$TP[, i],
         year = times_yr[i], label = sprintf("%d-yr AUC=%.3f", times_yr[i], auc_vals[i]))
))
roc_df$label <- factor(roc_df$label, levels = unique(roc_df$label))

pal_roc <- c("#E66100", "#5D3A9B", "#009E73")

p_roc <- ggplot(roc_df, aes(x = FPR, y = TPR, color = label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.5) +
  geom_line(linewidth = 1.0) +
  scale_color_manual(values = setNames(pal_roc[seq_along(levels(roc_df$label))], levels(roc_df$label))) +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(x = "1 - Specificity (FPR)", y = "Sensitivity (TPR)", color = NULL,
       title = "Time-Dependent ROC -- Canonical Full-Model Signature (13 genes)",
       subtitle = "TCGA-CESC internal validation  (IPCW cumulative/dynamic AUC, timeROC)") +
  theme_classic(base_size = 12) +
  theme(legend.position = c(0.66, 0.18),
        legend.background = element_rect(fill = "white", color = "grey80"),
        legend.text = element_text(size = 10))

ggsave(plot_out, p_roc, width = 5.5, height = 5)
log_msg(sprintf("ROC plot -> %s", plot_out))

log_msg("=== STAGE E.2 COMPLETE ===")
boot$finalize()
