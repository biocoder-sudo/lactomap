## Stage E.1 — Kaplan-Meier analysis: overall + FIGO-stage subgroup + adjusted Cox.
##
## Adapted from LactoMap_rerun/scripts/05_validation/01_km_analysis.R, retargeted
## at this replica's CANONICAL full-model signature (patient_strata_full, not
## the reference's reduced 3-gene strata) -- see 2026-08-11 decision in
## config/paths.yaml / CLAUDE.md.
##
## Inputs (registry):
##   patient_strata_full (sample_id, risk_score, risk_group, OS.time, OS.event)
##   survival_table (.rds) -- for age_years / figo_stage covariates
##
## Outputs:
##   km_internal      (tables/km_internal.tsv     -- overall High-vs-Low summary)
##   km_internal_plot (figures/validation/km_internal.pdf -- overall KM curve)
##   km_by_stage      (figures/validation/km_by_stage.pdf -- KM by broad FIGO stage)
##   cox_adjusted     (tables/cox_adjusted.tsv     -- risk_score adjusted for age+stage)
##
## Standalone : Rscript scripts/05_validation/01_km_analysis.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> km_analysis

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
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

strata_path <- boot$IN("patient_strata_full")
surv_path   <- boot$IN("survival_table")

km_tbl_out    <- boot$OUT("km_internal")
km_plot_out   <- boot$OUT("km_internal_plot")
km_stage_out  <- boot$OUT("km_by_stage")
cox_adj_out   <- boot$OUT("cox_adjusted")

log_msg("=== Stage E.1 — Kaplan-Meier analysis (canonical full-model signature) ===")

# ============================================================================
# 1. LOAD + MERGE CLINICAL COVARIATES
# ============================================================================
strata <- read_tsv(strata_path, show_col_types = FALSE)
surv   <- as.data.frame(readRDS(surv_path))

merged <- strata %>%
  left_join(surv %>% select(sample_id, any_of(c("age_years", "figo_stage", "ajcc_stage"))),
            by = "sample_id")

n_high  <- sum(merged$risk_group == "High")
n_low   <- sum(merged$risk_group == "Low")
ev_high <- sum(merged$OS.event[merged$risk_group == "High"])
ev_low  <- sum(merged$OS.event[merged$risk_group == "Low"])
log_msg(sprintf("High: n=%d events=%d  |  Low: n=%d events=%d", n_high, ev_high, n_low, ev_low))

# ============================================================================
# 2. OVERALL KM
# ============================================================================
surv_obj <- Surv(time = merged$OS.time, event = merged$OS.event)
km_fit   <- survfit(surv_obj ~ risk_group, data = merged)
lr_test  <- survdiff(surv_obj ~ risk_group, data = merged)
lr_p     <- pchisq(lr_test$chisq, df = 1, lower.tail = FALSE)

cox_grp <- coxph(surv_obj ~ risk_group, data = merged)
hr_lh   <- exp(coef(cox_grp))
ci_lh   <- exp(confint(cox_grp))
hr_grp  <- 1 / hr_lh
ci_grp  <- rev(1 / ci_lh)
wald_p  <- summary(cox_grp)$coefficients[1, "Pr(>|z|)"]

log_msg(sprintf("Log-rank: chi2=%.2f  p=%.4g", lr_test$chisq, lr_p))
log_msg(sprintf("HR (High/Low): %.2f [%.2f, %.2f]  p=%.4g", hr_grp, ci_grp[1], ci_grp[2], wald_p))

med_surv <- summary(km_fit)$table[, "median"]

km_summary <- tibble(
  term        = "risk_group (High vs Low)",
  n_high      = n_high, events_high = ev_high, median_os_high = unname(med_surv["risk_group=High"]),
  n_low       = n_low,  events_low  = ev_low,  median_os_low  = unname(med_surv["risk_group=Low"]),
  HR          = hr_grp, HR_lo = ci_grp[1], HR_hi = ci_grp[2], wald_p = wald_p,
  logrank_chisq = lr_test$chisq, logrank_p = lr_p
)
write_tsv(km_summary, km_tbl_out)
log_msg(sprintf("KM summary table -> %s", km_tbl_out))

km_tidy <- function(fit) {
  s <- summary(fit)
  tibble(time = s$time, surv = s$surv, lower = s$lower, upper = s$upper,
         strata = sub("risk_group=", "", as.character(s$strata)))
}
km_df <- km_tidy(km_fit)
t0 <- km_df %>% group_by(strata) %>% slice(1) %>%
  mutate(time = 0, surv = 1, lower = 1, upper = 1)
km_df <- bind_rows(t0, km_df) %>% arrange(strata, time)

pval_label <- if (lr_p < 0.001) "p < 0.001" else sprintf("p = %.4f", lr_p)
hr_label   <- sprintf("HR = %.2f [%.2f, %.2f]", hr_grp, ci_grp[1], ci_grp[2])

p_km <- ggplot(km_df, aes(x = time, y = surv, color = strata, fill = strata)) +
  geom_step(linewidth = 1.0) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.10, color = NA) +
  scale_color_manual(
    values = c(High = "#D55E00", Low = "#0072B2"),
    labels = c(High = sprintf("High risk  (n=%d, events=%d)", n_high, ev_high),
               Low  = sprintf("Low risk   (n=%d, events=%d)", n_low,  ev_low))
  ) +
  scale_fill_manual(values = c(High = "#D55E00", Low = "#0072B2"), guide = "none") +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  annotate("text", x = max(km_df$time) * 0.50, y = 0.88,
           label = paste("Log-rank\n", pval_label), hjust = 0, size = 3.8, fontface = "italic") +
  annotate("text", x = max(km_df$time) * 0.50, y = 0.76,
           label = hr_label, hjust = 0, size = 3.8) +
  labs(x = "Time (days)", y = "Overall Survival Probability", color = NULL,
       title = "Kaplan-Meier: Canonical Full-Model Signature (13 genes)",
       subtitle = sprintf("TCGA-CESC  n=%d  events=%d  Median OS: High=%.0f d, Low=%.0f d",
                          nrow(merged), ev_high + ev_low, med_surv["risk_group=High"], med_surv["risk_group=Low"])) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", legend.text = element_text(size = 9.5))

ggsave(km_plot_out, p_km, width = 7, height = 5.5)
log_msg(sprintf("KM overall plot -> %s", km_plot_out))

# ============================================================================
# 3. SUBGROUP KM BY BROAD FIGO STAGE
# ============================================================================
has_stage <- "figo_stage" %in% colnames(merged) &&
  sum(!is.na(merged$figo_stage) & !grepl("^'?--$", merged$figo_stage)) > 10

if (has_stage) {
  m2 <- merged %>%
    mutate(figo_stage = ifelse(grepl("^'?--$", figo_stage), NA, figo_stage)) %>%
    mutate(stage_broad = case_when(
      grepl("^Stage I[AB]?[12]?$|^Stage IIA", figo_stage) ~ "Early (I-IIA)",
      grepl("IIB|III|IV", figo_stage)                     ~ "Late (IIB-IV)",
      TRUE ~ NA_character_
    )) %>%
    filter(!is.na(stage_broad))

  log_msg(sprintf("Subgroup KM by FIGO stage: %d / %d patients bucketed", nrow(m2), nrow(merged)))

  for (sg in unique(m2$stage_broad)) {
    m_sg  <- m2 %>% filter(stage_broad == sg)
    lr_sg <- tryCatch(survdiff(Surv(OS.time, OS.event) ~ risk_group, data = m_sg), error = function(e) NULL)
    if (!is.null(lr_sg)) {
      p_sg <- pchisq(lr_sg$chisq, df = 1, lower.tail = FALSE)
      log_msg(sprintf("  %s: log-rank p=%.4g (n=%d)", sg, p_sg, nrow(m_sg)))
    }
  }

  km_s <- survfit(Surv(OS.time, OS.event) ~ risk_group + stage_broad, data = m2)
  s_s  <- summary(km_s)
  km_s_df <- tibble(time = s_s$time, surv = s_s$surv, lower = s_s$lower, upper = s_s$upper,
                     strata = as.character(s_s$strata)) %>%
    mutate(risk_group  = ifelse(grepl("High", strata), "High", "Low"),
           stage_broad = ifelse(grepl("Early", strata), "Early (I-IIA)", "Late (IIB-IV)"))
  t0_s <- km_s_df %>% group_by(strata) %>% slice(1) %>%
    mutate(time = 0, surv = 1, lower = 1, upper = 1)
  km_s_df <- bind_rows(t0_s, km_s_df) %>% arrange(strata, time)

  p_stage <- ggplot(km_s_df, aes(x = time, y = surv, color = risk_group)) +
    geom_step(linewidth = 0.9) +
    geom_ribbon(aes(ymin = lower, ymax = upper, fill = risk_group), alpha = 0.10, color = NA) +
    scale_color_manual(values = c(High = "#D55E00", Low = "#0072B2")) +
    scale_fill_manual(values = c(High = "#D55E00", Low = "#0072B2"), guide = "none") +
    scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
    facet_wrap(~stage_broad, nrow = 1) +
    labs(x = "Time (days)", y = "Overall Survival Probability", color = "Risk group",
         title = "KM by FIGO Stage Subgroup -- Canonical Full-Model Signature",
         subtitle = "TCGA-CESC internal validation") +
    theme_classic(base_size = 11) + theme(legend.position = "bottom")

  ggsave(km_stage_out, p_stage, width = 9, height = 5)
  log_msg(sprintf("KM by stage -> %s", km_stage_out))
} else {
  log_msg("WARNING: insufficient figo_stage data -- writing placeholder km_by_stage plot")
  p_placeholder <- ggplot() +
    annotate("text", x = 0, y = 0, label = "Insufficient figo_stage data for subgroup KM", size = 4) +
    theme_void()
  ggsave(km_stage_out, p_placeholder, width = 9, height = 5)
}

# ============================================================================
# 4. ADJUSTED COX (risk_score continuous, + age_years + figo_stage if available)
# ============================================================================
has_age <- "age_years" %in% colnames(merged) && sum(!is.na(merged$age_years)) > 10

covs <- "risk_score"
if (has_age)   covs <- paste(covs, "+ age_years")
if (has_stage) covs <- paste(covs, "+ figo_stage")

log_msg(sprintf("Adjusted Cox formula: Surv ~ %s", covs))
merged_adj <- merged
if (has_stage) merged_adj <- merged %>% mutate(figo_stage = ifelse(grepl("^'?--$", figo_stage), NA, figo_stage))

fit_adj <- tryCatch(
  coxph(as.formula(paste("surv_obj ~", covs)), data = merged_adj, ties = "efron"),
  error = function(e) {
    log_msg(sprintf("WARNING: adjusted Cox failed (%s) -- falling back to unadjusted", conditionMessage(e)))
    coxph(surv_obj ~ risk_score, data = merged_adj)
  }
)

s_adj <- summary(fit_adj)
adj_tbl <- as.data.frame(s_adj$conf.int) %>%
  rownames_to_column("term") %>%
  rename(HR = `exp(coef)`, HR_lo = `lower .95`, HR_hi = `upper .95`) %>%
  left_join(
    as.data.frame(s_adj$coefficients) %>% rownames_to_column("term") %>% select(term, p = `Pr(>|z|)`),
    by = "term"
  ) %>%
  mutate(cindex = round(s_adj$concordance["C"], 4))

log_msg(sprintf("Adjusted C-index: %.3f", s_adj$concordance["C"]))
for (i in seq_len(nrow(adj_tbl)))
  log_msg(sprintf("  %-20s HR=%.3f [%.3f, %.3f]  p=%.4g",
                  adj_tbl$term[i], adj_tbl$HR[i], adj_tbl$HR_lo[i], adj_tbl$HR_hi[i], adj_tbl$p[i]))

write_tsv(adj_tbl, cox_adj_out)
log_msg(sprintf("Adjusted Cox table -> %s", cox_adj_out))

log_msg("=== STAGE E.1 COMPLETE ===")
boot$finalize()
