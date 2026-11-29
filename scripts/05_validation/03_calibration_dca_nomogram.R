## Stage E.3 — Calibration curves + Decision Curve Analysis + Nomogram.
##
## Adapted from LactoMap_rerun/scripts/05_validation/03_calibration_dca_nomogram.R
## (calibration + DCA) and 14_nomogram.R (nomogram construction), retargeted
## at the CANONICAL full-model signature (risk_scores_full) -- see 2026-08-11
## decision in config/paths.yaml / CLAUDE.md.
##
## Scope note (see paths.yaml's nomogram_plot description): the reference
## splits calibration/DCA (E.3) from the nomogram (E.8, much later, and adds
## a 200-repeat bootstrap self-calibration of the nomogram model + a
## per-patient score table). Neither the bootstrap calibration nor the score
## table is a declared artifact in this registry, so this script builds the
## nomogram figure only -- fast (single cph fit), no bootstrapping.
##
## Section 1 (Calibration): quintile risk-score groups, KM-observed vs
##   Cox-predicted survival at each validation.calibration_times horizon.
## Section 2 (DCA): net benefit of the model vs treat-all/treat-none at the
##   3-year horizon.
## Section 3 (Nomogram): rms::cph on risk_score + age_years + stage_group
##   (Early I / Locally Advanced II / Late III-IV), points-based nomogram for
##   1/3/5-year OS.
##
## Inputs (registry):
##   multivariate_model_full (.rds -- read for context/logging only; the
##     calibration/DCA sections re-fit a risk_score-only Cox on risk_scores_full
##     directly, matching the reference's own practice of avoiding model.frame
##     issues when loading a coxph fit from a different R session)
##   risk_scores_full (sample_id, risk_score)
##   survival_table (.rds) -- OS.time, OS.event, age_years, figo_stage
##
## Outputs:
##   calibration_plot  (figures/validation/calibration.pdf)
##   calibration_stats (tables/calibration_stats.tsv)
##   dca_plot          (figures/validation/dca.pdf)
##   nomogram_plot     (figures/validation/nomogram.pdf)
##
## Config: validation.calibration_times
##
## Standalone : Rscript scripts/05_validation/03_calibration_dca_nomogram.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> calibration_dca_nomogram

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
  library(rms)
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(scales)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

model_path  <- boot$IN("multivariate_model_full")
scores_path <- boot$IN("risk_scores_full")
surv_path   <- boot$IN("survival_table")

cal_plot_out  <- boot$OUT("calibration_plot")
cal_stats_out <- boot$OUT("calibration_stats")
dca_out       <- boot$OUT("dca_plot")
nomo_out      <- boot$OUT("nomogram_plot")

cal_times <- as.numeric(unlist(boot$PAR("validation", "calibration_times", default = list(1, 3, 5))))

log_msg("=== Stage E.3 — Calibration + DCA + Nomogram (canonical full-model signature) ===")

# ============================================================================
# 1. LOAD + ALIGN
# ============================================================================
full_fit <- readRDS(model_path)
log_msg(sprintf("Loaded multivariate_model_full for context: C-index=%.3f (not refit -- see script header)",
                summary(full_fit)$concordance["C"]))

scores <- read_tsv(scores_path, show_col_types = FALSE)
surv   <- as.data.frame(readRDS(surv_path))

merged <- inner_join(scores, surv %>% select(sample_id, OS.time, OS.event, any_of(c("age_years", "figo_stage"))),
                     by = "sample_id") %>%
  arrange(sample_id)
log_msg(sprintf("Samples: %d  Events: %d", nrow(merged), sum(merged$OS.event)))

# Re-fit Cox on risk_score alone: self-contained model with data attached,
# avoids model.frame issues from a coxph fit loaded out of session.
cox_fit <- coxph(Surv(OS.time, OS.event) ~ risk_score, data = merged, ties = "efron", x = TRUE, y = TRUE)
log_msg(sprintf("Re-fitted Cox on risk_score: C-index=%.3f", summary(cox_fit)$concordance["C"]))

times_yr  <- cal_times
times_day <- times_yr * 365.25

predict_surv <- function(fit, newdata, t) {
  sf  <- survfit(fit, newdata = newdata)
  idx <- suppressWarnings(max(which(sf$time <= t)))
  if (!is.finite(idx) || idx < 1) return(rep(1, ncol(sf$surv)))
  as.numeric(sf$surv[idx, ])
}

# ============================================================================
# SECTION 1 — Calibration curves (quintile risk-score groups)
# ============================================================================
n_groups <- 5

cal_list <- lapply(seq_along(times_day), function(i) {
  t0 <- times_day[i]; yr <- times_yr[i]
  pred_surv <- predict_surv(cox_fit, merged, t0)

  merged2 <- merged %>%
    mutate(pred_surv = pred_surv, score_group = ntile(risk_score, n_groups))

  obs_df <- merged2 %>% group_by(score_group) %>%
    summarise(n = n(), events = sum(OS.event), mean_pred = mean(pred_surv), .groups = "drop")

  km_obs_df <- bind_rows(lapply(seq_len(n_groups), function(g) {
    d <- merged2 %>% filter(score_group == g)
    if (nrow(d) < 3) return(tibble(group = g, obs_surv = NA_real_))
    km <- survfit(Surv(OS.time, OS.event) ~ 1, data = d)
    ts <- summary(km, times = t0)
    tibble(group = g, obs_surv = if (length(ts$surv) > 0) ts$surv[1] else NA_real_)
  }))

  obs_df %>% left_join(km_obs_df, by = c("score_group" = "group")) %>%
    mutate(year = yr, time_days = t0)
})
cal_df <- bind_rows(cal_list)

cal_stats <- cal_df %>% group_by(year) %>%
  summarise(mean_cal_error = mean(abs(obs_surv - mean_pred), na.rm = TRUE),
            mean_obs = mean(obs_surv, na.rm = TRUE),
            mean_pred = mean(mean_pred, na.rm = TRUE), .groups = "drop")
log_msg("Calibration stats (observed vs predicted survival):")
for (i in seq_len(nrow(cal_stats)))
  log_msg(sprintf("  %d-yr: obs=%.3f  pred=%.3f  abs_error=%.3f",
                  cal_stats$year[i], cal_stats$mean_obs[i], cal_stats$mean_pred[i], cal_stats$mean_cal_error[i]))

write_tsv(cal_df, cal_stats_out)
log_msg(sprintf("Calibration stats -> %s", cal_stats_out))

p_cal <- ggplot(cal_df %>% filter(!is.na(obs_surv)), aes(x = mean_pred, y = obs_surv)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.6) +
  geom_point(aes(size = n), color = "#0072B2", alpha = 0.8) +
  geom_smooth(method = "loess", se = FALSE, color = "#D55E00", linewidth = 0.8, span = 1) +
  facet_wrap(~paste0(year, "-year"), nrow = 1) +
  scale_size_continuous(range = c(3, 8), name = "n patients") +
  scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  labs(x = "Predicted Survival (Cox model)", y = "Observed Survival (Kaplan-Meier)",
       title = "Calibration Curves -- Canonical Full-Model Risk Score",
       subtitle = "Points = risk score quintiles; dashed line = perfect calibration") +
  theme_classic(base_size = 11) + theme(legend.position = "bottom")

ggsave(cal_plot_out, p_cal, width = 10, height = 4.5)
log_msg(sprintf("Calibration plot -> %s", cal_plot_out))

# ============================================================================
# SECTION 2 — Decision Curve Analysis (3-year horizon)
# ============================================================================
dca_t    <- 3 * 365.25
pred_3yr <- predict_surv(cox_fit, merged, dca_t)
merged <- merged %>% mutate(pred_risk_3yr = 1 - pred_3yr,
                            outcome_3yr = as.integer(OS.event == 1 & OS.time <= dca_t))

km_3yr  <- survfit(Surv(OS.time, OS.event) ~ 1, data = merged)
p_event <- 1 - summary(km_3yr, times = dca_t)$surv
log_msg(sprintf("3-year event probability (KM): %.3f", p_event))

net_benefit <- function(pred_risk, outcome, thresh) {
  n  <- length(outcome)
  tp <- sum(pred_risk >= thresh & outcome == 1)
  fp <- sum(pred_risk >= thresh & outcome == 0)
  tp / n - fp / n * thresh / (1 - thresh)
}

thresholds <- seq(0.01, 0.60, by = 0.01)
nb_model <- sapply(thresholds, function(th) net_benefit(merged$pred_risk_3yr, merged$outcome_3yr, th))
nb_all   <- sapply(thresholds, function(th) p_event - (1 - p_event) * th / (1 - th))
nb_none  <- rep(0, length(thresholds))

dca_df <- tibble(threshold = rep(thresholds, 3), net_benefit = c(nb_model, nb_all, nb_none),
                 strategy = rep(c("Full-Model Risk Score", "Treat All", "Treat None"), each = length(thresholds)))

log_msg("DCA net benefit at key thresholds:")
for (th in c(0.10, 0.20, 0.30)) {
  idx <- which.min(abs(thresholds - th))
  log_msg(sprintf("  threshold=%.2f: model=%.3f  treat-all=%.3f", th, nb_model[idx], nb_all[idx]))
}

p_dca <- ggplot(dca_df, aes(x = threshold, y = net_benefit, color = strategy)) +
  geom_line(linewidth = 0.9) +
  scale_color_manual(values = c("Full-Model Risk Score" = "#D55E00", "Treat All" = "grey40", "Treat None" = "grey70")) +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  coord_cartesian(ylim = c(-0.05, max(nb_all, na.rm = TRUE) * 1.3)) +
  labs(x = "Threshold Probability", y = "Net Benefit", color = NULL,
       title = "Decision Curve Analysis -- Canonical Full-Model Risk Score",
       subtitle = "3-year overall survival horizon  |  TCGA-CESC") +
  theme_classic(base_size = 12) +
  theme(legend.position = c(0.70, 0.82), legend.background = element_rect(fill = "white", color = "grey80"))

ggsave(dca_out, p_dca, width = 6, height = 5)
log_msg(sprintf("DCA plot -> %s", dca_out))

# ============================================================================
# SECTION 3 — Nomogram (risk_score + age_years + stage_group)
# ============================================================================
has_age   <- "age_years" %in% colnames(merged) && sum(!is.na(merged$age_years)) > 10
has_stage <- "figo_stage" %in% colnames(merged) && sum(!is.na(merged$figo_stage) & !grepl("^'?--$", merged$figo_stage)) > 10

if (has_age && has_stage) {
  df_nomo <- merged %>%
    mutate(figo_stage = ifelse(grepl("^'?--$", figo_stage), NA, figo_stage)) %>%
    mutate(stage_group = case_when(
      grepl("^Stage III|^Stage IV", figo_stage) ~ "Late (III-IV)",
      grepl("^Stage II", figo_stage)             ~ "Locally Advanced (II)",
      grepl("^Stage I", figo_stage)              ~ "Early (I)",
      TRUE ~ NA_character_
    )) %>%
    mutate(stage_group = factor(stage_group, levels = c("Early (I)", "Locally Advanced (II)", "Late (III-IV)"))) %>%
    filter(!is.na(stage_group), !is.na(age_years))

  log_msg(sprintf("Nomogram samples after stage/age filtering: %d / %d", nrow(df_nomo), nrow(merged)))
  log_msg(sprintf("Stage distribution: %s",
                  paste(names(table(df_nomo$stage_group)), table(df_nomo$stage_group), sep = "=", collapse = ", ")))

  dd <- datadist(df_nomo %>% select(risk_score, age_years, stage_group))
  old_dd <- getOption("datadist")
  options(datadist = "dd")

  surv_obj_nomo <- Surv(time = df_nomo$OS.time, event = df_nomo$OS.event)
  fit_nomo <- cph(surv_obj_nomo ~ risk_score + age_years + stage_group, data = df_nomo,
                  x = TRUE, y = TRUE, surv = TRUE, time.inc = 365.25)
  log_msg(sprintf("Nomogram C-index (rms): %.3f", fit_nomo$stats["C"]))

  surv_fns <- Survival(fit_nomo)
  surv_1yr <- function(x) surv_fns(365.25 * 1, lp = x)
  surv_3yr <- function(x) surv_fns(365.25 * 3, lp = x)
  surv_5yr <- function(x) surv_fns(365.25 * 5, lp = x)

  nomo <- nomogram(
    fit_nomo,
    fun      = list(surv_1yr, surv_3yr, surv_5yr),
    funlabel = c("1-Year OS", "3-Year OS", "5-Year OS"),
    fun.at   = list(seq(0.10, 0.99, by = 0.10), seq(0.10, 0.99, by = 0.10), seq(0.10, 0.99, by = 0.10)),
    lp       = FALSE, maxscale = 100, conf.int = FALSE
  )

  pdf(nomo_out, width = 12, height = 7)
  par(mar = c(2, 2, 3, 2))
  plot(nomo, xfrac = 0.35, cex.axis = 0.82, cex.var = 0.92, label.every = 1,
       col.grid = grey(0.85), lmgp = 0.35,
       main = sprintf("Nomogram: Full-Model Risk Score + Age + FIGO Stage\n(TCGA-CESC, n = %d)", nrow(df_nomo)))
  dev.off()
  log_msg(sprintf("Nomogram -> %s", nomo_out))

  options(datadist = old_dd)
} else {
  log_msg("WARNING: insufficient age_years/figo_stage data -- writing placeholder nomogram plot")
  pdf(nomo_out, width = 12, height = 7)
  plot.new()
  text(0.5, 0.5, "Insufficient age_years/figo_stage data for nomogram")
  dev.off()
}

log_msg("=== STAGE E.3 COMPLETE ===")
boot$finalize()
