## Stage E.4c — TRUE external validation on CGCI-HTMCP-CC (RNA-seq, OS).
##
## Independent HIV+ Ugandan cervical cancer cohort (GDC CGCI program). Unlike
## a GEO microarray/PFS-only cohort, this is BOTH platform-matched (bulk
## RNA-seq STAR-Counts, same family as TCGA training) and endpoint-matched
## (overall survival) -- the genuine external test this replica's GEO
## validation slot (04_geo_external_validation.R) still can't provide.
##
## Mirrors LactoMap_rerun's 22_fetch_cgci_htmcp.py + 23_cgci_external_
## validation.R, adapted:
##   - Applies THIS replica's canonical FULL 13-gene multivariate model's
##     OWN fitted coefficients (multivariate_coefficients_full.tsv$coef,
##     weighted sum against CGCI VST) instead of the reference's hand-copied
##     3-gene TCGA_BETA <- c(CSRP2=..., ALDOC=..., JUN=...) constants -- same
##     "reuse the already-fit coefficients directly, no predict()/refit"
##     pattern this replica's own 07b_full_model_signature.R already
##     established for applying multivariate_model_full to a matrix (chosen
##     over predict(fit, newdata=...) to sidestep coxph's backtick-quoted
##     term-name matching entirely -- 07b already solved this the same way).
##   - RNA-seq raw STAR files were manually fetched (gdc-client + GDC
##     manifest, 195 files / 122 cases / 38 cases with >1 aliquot) into
##     project.yaml source_data.cgci_htmcp_dir -- read directly here, no
##     fetch script (data acquisition policy). File UUID -> case
##     submitter_id is resolved live via the GDC REST API (metadata lookup
##     only, cached), same pattern as 11_methylation_analysis.R's barcode
##     resolution.
##   - Clinical/OS was manually fetched (GDC Portal clinical TSV export
##     bundle, same shape/flow as the primary TCGA cohort's own export) +
##     cleaned by the standalone scripts/00_clean_cgci_clinical_export.R --
##     read here as the cgci_clinical_os registry artifact (producer: external).
##
## Pipeline mirrors TCGA preprocessing so the signature scale is comparable:
##   counts -> filter (preprocessing.min_count/min_samples_with_count, same
##   values as TCGA) -> DESeq2 vst(blind=TRUE) -> apply FIXED TCGA model
##   (no refit) == genuine external validation.
##
## Arms (transparency, same structure as the reference):
##   A) fixed-beta (VST)   : FIXED TCGA model (predict()) on CGCI VST [PRIMARY]
##   B) zscore-transfer    : z-score genes, fixed TCGA directions (scale-robust)
##   C) refit + 10-fold CV : recalibration upper bound (optimistic) + honest CV
##
## Limitations (discussed with the user before building this, not restated
## in full here): HIV+ population is a major immune-related confound; small
## n (~118-122); short follow-up (~2.4yr max OS); cross-cohort VST
## normalization is an approximation, not solved -- hence 3 arms, not 1.
##
## Inputs (registry):    multivariate_coefficients_full, cgci_clinical_os
## Raw input (rule-local, not registry): project.yaml source_data.cgci_htmcp_dir
## Outputs (registry):   cgci_val_metrics, cgci_val_coefficients,
##                        cgci_val_km, cgci_val_roc
##
## Standalone : Rscript scripts/05_validation/14_cgci_external_validation.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> cgci_external_validation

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
  library(DESeq2)
  library(survival)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(scales)
  library(httr)
  library(jsonlite)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

log_msg("=== Stage E.4c -- CGCI-HTMCP-CC External Validation (RNA-seq, OS) ===")

coef_path  <- boot$IN("multivariate_coefficients_full")
clin_path  <- boot$IN("cgci_clinical_os")

cgci_dir <- boot$IN_raw(
  "cgci_htmcp_dir",
  debug_path = file.path(boot$root, boot$.project$source_data$cgci_htmcp_dir)
)

metrics_out <- boot$OUT("cgci_val_metrics")
coef_out    <- boot$OUT("cgci_val_coefficients")
km_out      <- boot$OUT("cgci_val_km")
roc_out     <- boot$OUT("cgci_val_roc")

MIN_COUNT <- boot$PAR("preprocessing", "min_count",              default = 10)
MIN_FRAC  <- boot$PAR("preprocessing", "min_samples_with_count", default = 0.2)
ROC_YR    <- unlist(boot$PAR("validation", "external_validation", "roc_years", default = c(1, 2)))

log_msg("Filter: counts>=%d in >=%.0f%% samples | VST blind | FIXED TCGA full-model", MIN_COUNT, MIN_FRAC * 100)

# ============================================================================
# 1. LOAD TCGA MODEL COEFFICIENTS + CLINICAL
# ============================================================================
tcga_coef <- read_tsv(coef_path, show_col_types = FALSE)
GENES <- tcga_coef$gene
TCGA_BETA <- setNames(tcga_coef$coef, tcga_coef$gene)
log_msg("TCGA full model: %d genes: %s", length(GENES), paste(GENES, collapse = ", "))

clin <- read_tsv(clin_path, show_col_types = FALSE) %>%
  filter(!is.na(OS.time), OS.time > 0, !is.na(OS.event))
log_msg("Clinical with usable OS: %d cases (events=%d)", nrow(clin), sum(clin$OS.event))

# ============================================================================
# 2. LOCATE RAW STAR FILES + RESOLVE FILE UUID -> CASE SUBMITTER ID (GDC API, cached)
# ============================================================================
star_files <- list.files(cgci_dir, pattern = "\\.rna_seq\\.augmented_star_gene_counts\\.tsv$",
                          full.names = TRUE, recursive = TRUE)
if (length(star_files) == 0)
  stop("No STAR gene-count files found under ", cgci_dir,
       " -- raw data is fetched manually via gdc-client, verify the download completed.")
log_msg("Found %d STAR gene-count files", length(star_files))

## GDC download structure: <file_uuid>/<filename>.tsv (dir name = file UUID).
file_uuids <- basename(dirname(star_files))

barcode_cache <- file.path(cgci_dir, "cgci_barcode_map.rds")
if (file.exists(barcode_cache)) {
  log_msg("Using cached CGCI barcode map: %s", barcode_cache)
  barcode_df <- readRDS(barcode_cache)
} else {
  log_msg("Querying GDC API for %d CGCI file UUIDs (batch size 300)...", length(file_uuids))
  batch_size <- 300L
  batches    <- split(file_uuids, ceiling(seq_along(file_uuids) / batch_size))

  barcode_lst <- lapply(seq_along(batches), function(i) {
    batch <- batches[[i]]
    log_msg("  GDC API batch %d / %d (%d UUIDs)", i, length(batches), length(batch))
    body <- list(
      filters = list(op = "in", content = list(field = "file_id", value = as.list(batch))),
      fields  = "file_id,cases.submitter_id,cases.samples.sample_type",
      size    = length(batch)
    )
    resp <- httr::POST(
      "https://api.gdc.cancer.gov/files",
      body = jsonlite::toJSON(body, auto_unbox = TRUE),
      httr::content_type_json(), httr::accept_json(), httr::timeout(120)
    )
    if (httr::http_error(resp)) stop("GDC API returned HTTP ", httr::status_code(resp))
    hits <- httr::content(resp, as = "parsed", encoding = "UTF-8")$data$hits
    if (length(hits) == 0) return(NULL)
    do.call(rbind, lapply(hits, function(h) {
      cas  <- h$cases[[1]]
      samp <- cas$samples[[1]]
      data.frame(
        file_uuid   = h$file_id,
        case        = cas$submitter_id,
        sample_type = samp$sample_type %||% NA_character_,
        stringsAsFactors = FALSE
      )
    }))
  })

  barcode_df <- do.call(rbind, Filter(Negate(is.null), barcode_lst))
  saveRDS(barcode_df, barcode_cache)
  log_msg("CGCI barcode map cached (%d records): %s", nrow(barcode_df), barcode_cache)
}

file_df <- tibble(path = star_files, file_uuid = file_uuids) %>%
  left_join(barcode_df, by = "file_uuid") %>%
  filter(!is.na(case), sample_type == "Primary Tumor")
log_msg("STAR files resolved to Primary Tumor cases: %d (%d unique cases)",
        nrow(file_df), n_distinct(file_df$case))
if (nrow(file_df) == 0)
  stop("No STAR files resolved to a case -- check barcode resolution / sample_type filter.")

dup_cases <- file_df %>% count(case) %>% filter(n > 1)
if (nrow(dup_cases) > 0)
  log_msg("NOTE: %d cases have >1 RNA-seq aliquot -- averaging counts across aliquots per case.", nrow(dup_cases))

# ============================================================================
# 3. BUILD RAW COUNTS MATRIX (gene_id x file), then per-case mean
# ============================================================================
log_msg("Reading %d STAR gene-count files...", nrow(file_df))

read_star <- function(fpath) {
  df <- read_tsv(fpath, comment = "#", show_col_types = FALSE)
  df <- df %>% filter(!startsWith(gene_id, "N_"))
  df
}

first_df <- read_star(file_df$path[1])
gene_map <- first_df %>% select(gene_id, gene_name) %>% distinct(gene_id, .keep_all = TRUE)

per_file <- lapply(file_df$path, function(p) {
  df <- read_star(p)
  setNames(as.integer(round(df$unstranded)), df$gene_id)
})
names(per_file) <- file_df$file_uuid
log_msg("Parsed %d expression files (%d genes each)", length(per_file), length(per_file[[1]]))

counts_wide <- as.matrix(as.data.frame(per_file, check.names = FALSE))
rownames(counts_wide) <- names(per_file[[1]])
colnames(counts_wide) <- file_df$case[match(colnames(counts_wide), file_df$file_uuid)]

## Average technical replicate aliquots within a case (matches reference).
case_ids <- unique(colnames(counts_wide))
counts <- sapply(case_ids, function(cs) {
  cols <- which(colnames(counts_wide) == cs)
  if (length(cols) == 1) counts_wide[, cols] else round(rowMeans(counts_wide[, cols, drop = FALSE]))
})
storage.mode(counts) <- "integer"
rownames(counts) <- rownames(counts_wide)
log_msg("Counts matrix: %d genes x %d cases (post-averaging)", nrow(counts), ncol(counts))

sig_ids <- gene_map$gene_id[match(GENES, gene_map$gene_name)]
names(sig_ids) <- GENES
if (any(is.na(sig_ids)))
  stop("Signature gene(s) not found in CGCI gene map: ", paste(GENES[is.na(sig_ids)], collapse = ", "))
log_msg("Signature gene_ids resolved: %d/%d", sum(!is.na(sig_ids)), length(GENES))

# ============================================================================
# 4. FILTER LOW-COUNT GENES, DESeq2 VST (match TCGA preprocessing)
# ============================================================================
n_before <- nrow(counts)
keep <- rowSums(counts >= MIN_COUNT) >= ceiling(ncol(counts) * MIN_FRAC)
keep[sig_ids] <- TRUE   # never drop signature genes
counts_f <- counts[keep, , drop = FALSE]
log_msg("Low-count filter: %d -> %d genes (%d removed)", n_before, nrow(counts_f), n_before - nrow(counts_f))

dds <- DESeqDataSetFromMatrix(countData = counts_f,
                               colData = DataFrame(row.names = colnames(counts_f)),
                               design = ~1)
dds <- estimateSizeFactors(dds)
log_msg("Size factors: median=%.3f range=[%.3f, %.3f]",
        median(sizeFactors(dds)), min(sizeFactors(dds)), max(sizeFactors(dds)))
vsd <- vst(dds, blind = TRUE)
vmat <- assay(vsd)
log_msg("VST matrix: %d genes x %d cases | range [%.2f, %.2f]",
        nrow(vmat), ncol(vmat), min(vmat), max(vmat))

sig_vst <- vmat[sig_ids, , drop = FALSE]
rownames(sig_vst) <- GENES
log_msg("Signature VST ranges (compare to TCGA VST):")
for (g in GENES)
  log_msg("  %-10s [%.2f, %.2f] mean=%.2f", g, min(sig_vst[g, ]), max(sig_vst[g, ]), mean(sig_vst[g, ]))

# ============================================================================
# 5. JOIN SURVIVAL, TRACK SAMPLE COUNTS
# ============================================================================
shared <- intersect(colnames(sig_vst), clin$case)
log_msg("RNA-seq (post-average) intersect usable-OS clinical: %d cases", length(shared))
if (length(shared) < 10)
  stop("Too few cases with both RNA-seq and usable OS (n=", length(shared), ") to evaluate.")

z_expr <- t(scale(t(sig_vst[, shared, drop = FALSE])))
clin_s <- clin[match(shared, clin$case), ]

vst_df <- as.data.frame(t(sig_vst[, shared, drop = FALSE]))
names(vst_df) <- GENES
z_df <- as.data.frame(t(z_expr))
names(z_df) <- paste0("z", GENES)

dat <- bind_cols(tibble(case = shared), vst_df, z_df,
                  tibble(OS.time = clin_s$OS.time, OS.event = clin_s$OS.event))
surv_obj <- Surv(dat$OS.time, dat$OS.event)
log_msg("Analysable: n=%d events=%d (%.1f%%) | OS.time range [%.0f, %.0f] days",
        nrow(dat), sum(dat$OS.event), 100 * mean(dat$OS.event), min(dat$OS.time), max(dat$OS.time))

# ============================================================================
# 6. EVALUATION HELPER (median-split HR, C-index, time-dependent AUC)
# ============================================================================
td_auc <- function(time, event, marker, t0) {
  cases <- which(event == 1 & time <= t0); controls <- which(time > t0)
  if (length(cases) < 2 || length(controls) < 2) return(NA_real_)
  (sum(outer(marker[cases], marker[controls], ">")) +
     0.5 * sum(outer(marker[cases], marker[controls], "=="))) /
    (length(cases) * length(controls))
}
eval_score <- function(score, label) {
  cutoff <- median(score, na.rm = TRUE)
  grp <- factor(ifelse(score >= cutoff, "High", "Low"), levels = c("Low", "High"))
  sg <- summary(coxph(surv_obj ~ grp))
  hr <- sg$conf.int["grpHigh", "exp(coef)"]
  ci_lo <- sg$conf.int["grpHigh", "lower .95"]; ci_hi <- sg$conf.int["grpHigh", "upper .95"]
  p <- sg$coefficients["grpHigh", "Pr(>|z|)"]
  lr <- survdiff(surv_obj ~ grp); lr_p <- pchisq(lr$chisq, 1, lower.tail = FALSE)
  cidx <- summary(coxph(surv_obj ~ score))$concordance["C"]
  auc <- sapply(ROC_YR * 365.25, function(t) td_auc(dat$OS.time, dat$OS.event, score, t))
  names(auc) <- paste0("AUC_", ROC_YR, "yr")
  log_msg("  [%s] HR=%.2f [%.2f,%.2f] p=%.4g | logrank p=%.4g | C=%.3f | AUC %s",
          label, hr, ci_lo, ci_hi, p, lr_p, cidx, paste(sprintf("%.3f", auc), collapse = "/"))
  list(label = label, cutoff = cutoff, grp = grp, score = score, HR = hr,
       HR_lo = ci_lo, HR_hi = ci_hi, p = p, logrank_p = lr_p, cindex = cidx, AUC = auc,
       n_high = sum(grp == "High"), n_low = sum(grp == "Low"),
       ev_high = sum(dat$OS.event[grp == "High"]), ev_low = sum(dat$OS.event[grp == "Low"]))
}

log_msg("--- Arm evaluations ---")
# Arm A: PRIMARY external test -- FIXED TCGA coefficients (weighted sum,
# same reuse pattern as 07b_full_model_signature.R) on CGCI VST.
score_A <- as.numeric(as.matrix(vst_df) %*% TCGA_BETA[GENES])
armA <- eval_score(score_A, "A fixed-beta VST (PRIMARY)")

# Arm B: z-score transfer (scale-robust), fixed TCGA directions/magnitudes.
score_B <- as.numeric(as.matrix(z_df) %*% TCGA_BETA[GENES])
armB <- eval_score(score_B, "B zscore-transfer")

# Arm C: refit on CGCI (recalibration upper bound) + 10-fold CV.
# LHS built from Surv(OS.time, OS.event) column names, NOT the pre-built
# global surv_obj -- surv_obj is fixed at nrow(dat) (n=115), so referencing
# it directly here would silently mismatch length against `tr` (a ~103-row
# CV training fold) below, since coxph() evaluates a formula's LHS in the
# CALLING environment, not against `data=`. That mismatch doesn't error
# immediately; it silently breaks every CV fold's model.frame alignment,
# so cv_lp ends up entirely NA and the downstream summary(coxph(...~cv_lp))
# fails with "No (non-missing) observations". Using Surv(OS.time, OS.event)
# makes the LHS re-evaluate against whatever `data=` is passed (dat here,
# tr in the CV loop below) -- matches the reference's own working pattern.
z_formula <- as.formula(paste("Surv(OS.time, OS.event) ~", paste(paste0("`", paste0("z", GENES), "`"), collapse = " + ")))
fit_refit <- coxph(z_formula, data = dat, ties = "efron")
s_refit <- summary(fit_refit)
refit_beta <- coef(fit_refit); names(refit_beta) <- GENES
log_msg("Refit betas (z-scored): %s",
        paste(sprintf("%s=%+.3f(TCGA%+.3f,%s)", GENES, refit_beta, TCGA_BETA[GENES],
                       ifelse(sign(refit_beta) == sign(TCGA_BETA[GENES]), "ok", "FLIP")),
              collapse = " "))
score_C <- as.numeric(predict(fit_refit, type = "lp"))
armC <- eval_score(score_C, "C refit (apparent)")

set.seed(42)
folds <- sample(rep(seq_len(10), length.out = nrow(dat)))
cv_lp <- rep(NA_real_, nrow(dat))
for (k in 1:10) {
  tr <- dat[folds != k, ]; idx <- which(folds == k)
  f <- tryCatch(coxph(z_formula, data = tr), error = function(e) NULL)
  if (!is.null(f)) cv_lp[idx] <- as.numeric(predict(f, newdata = dat[idx, ], type = "lp"))
}
ok <- !is.na(cv_lp)
cv_cindex <- summary(coxph(Surv(dat$OS.time[ok], dat$OS.event[ok]) ~ cv_lp[ok]))$concordance["C"]
cv_auc <- sapply(ROC_YR * 365.25, function(t) td_auc(dat$OS.time[ok], dat$OS.event[ok], cv_lp[ok], t))
log_msg("Refit 10-fold CV: C=%.3f (apparent %.3f, %d/%d folds completed) | CV AUC %s",
        cv_cindex, armC$cindex, sum(ok), nrow(dat), paste(sprintf("%.3f", cv_auc), collapse = "/"))

# ============================================================================
# 7. SAVE COEFFICIENTS + METRICS
# ============================================================================
# NOT backtick-wrapped: even though z_formula's RHS terms were built with
# backtick-quoted strings, coxph's fitted coefficient/conf.int rownames are
# the plain deparsed variable names (backticks are formula-parsing syntax,
# not part of the name) -- confirmed empirically (a backtick-wrapped ZN here
# throws "subscript out of bounds" against the real s_refit$conf.int
# rownames). All 13 gene symbols here are syntactically valid R identifiers
# anyway, so backticks were never load-bearing in the formula either.
ZN <- paste0("z", GENES)
coef_tbl <- tibble(
  gene = GENES, tcga_beta_vst = TCGA_BETA[GENES], refit_beta_zscore = refit_beta[GENES],
  refit_HR    = s_refit$conf.int[ZN, "exp(coef)"],
  refit_HR_lo = s_refit$conf.int[ZN, "lower .95"],
  refit_HR_hi = s_refit$conf.int[ZN, "upper .95"],
  refit_p     = s_refit$coefficients[ZN, "Pr(>|z|)"],
  direction_concordant = sign(refit_beta[GENES]) == sign(TCGA_BETA[GENES]))
write_tsv(coef_tbl, coef_out)
log_msg("Coefficients -> %s", coef_out)
log_msg("Direction concordance: %d/%d genes", sum(coef_tbl$direction_concordant), nrow(coef_tbl))

arm_row <- function(a, note) tibble(
  arm = a$label, n = nrow(dat), events = sum(dat$OS.event), cutoff = a$cutoff,
  n_high = a$n_high, n_low = a$n_low, ev_high = a$ev_high, ev_low = a$ev_low,
  HR_High_vs_Low = a$HR, HR_lo = a$HR_lo, HR_hi = a$HR_hi, wald_p = a$p,
  logrank_p = a$logrank_p, cindex = a$cindex,
  AUC_1yr = a$AUC[1], AUC_2yr = a$AUC[2], note = note)
metrics_tbl <- bind_rows(
  arm_row(armA, "FIXED TCGA full model (predict) on CGCI VST -- genuine external validation"),
  arm_row(armB, "z-score transfer, fixed TCGA directions (scale-robust)"),
  arm_row(armC, "Cox refit on CGCI OS (apparent; optimistic)"),
  tibble(arm = "C refit (10-fold CV)", n = nrow(dat), events = sum(dat$OS.event),
         cutoff = NA, n_high = NA, n_low = NA, ev_high = NA, ev_low = NA,
         HR_High_vs_Low = NA, HR_lo = NA, HR_hi = NA, wald_p = NA, logrank_p = NA,
         cindex = cv_cindex, AUC_1yr = cv_auc[1], AUC_2yr = cv_auc[2],
         note = sprintf("leakage-corrected refit discrimination (10-fold CV, %d/%d folds)", sum(ok), nrow(dat))))
write_tsv(metrics_tbl, metrics_out)
log_msg("Metrics -> %s", metrics_out)

# ============================================================================
# 8. KM + ROC PLOTS (primary fixed-beta arm)
# ============================================================================
dat$risk_group <- armA$grp
km_fit <- survfit(Surv(OS.time, OS.event) ~ risk_group, data = dat)
s_km <- summary(km_fit)
km_df <- tibble(time = s_km$time / 365.25, surv = s_km$surv, lower = s_km$lower,
                 upper = s_km$upper, strata = sub("risk_group=", "", as.character(s_km$strata)))
t0 <- km_df %>% group_by(strata) %>% slice(1) %>% mutate(time = 0, surv = 1, lower = 1, upper = 1)
km_df <- bind_rows(t0, km_df) %>% arrange(strata, time)
pval_label <- if (armA$logrank_p < 0.001) "p < 0.001" else sprintf("p = %.4f", armA$logrank_p)
hr_label <- sprintf("HR = %.2f [%.2f, %.2f]", armA$HR, armA$HR_lo, armA$HR_hi)

p_km <- ggplot(km_df, aes(time, surv, color = strata, fill = strata)) +
  geom_step(linewidth = 1) + geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.1, color = NA) +
  scale_color_manual(values = c(High = "#D55E00", Low = "#0072B2"),
    labels = c(High = sprintf("High risk (n=%d, events=%d)", armA$n_high, armA$ev_high),
               Low  = sprintf("Low risk  (n=%d, events=%d)", armA$n_low,  armA$ev_low))) +
  scale_fill_manual(values = c(High = "#D55E00", Low = "#0072B2"), guide = "none") +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
  annotate("text", x = max(km_df$time) * 0.55, y = 0.92,
           label = paste("Log-rank", pval_label), hjust = 0, size = 3.8, fontface = "italic") +
  annotate("text", x = max(km_df$time) * 0.55, y = 0.84, label = hr_label, hjust = 0, size = 3.8) +
  labs(x = "Time (years)", y = "Overall Survival Probability", color = NULL,
       title = "External Validation: 13-Gene Full Model -- CGCI-HTMCP-CC",
       subtitle = sprintf("Fixed TCGA model (predict) on RNA-seq VST | OS endpoint | n=%d | C=%.3f",
                           nrow(dat), armA$cindex)) +
  theme_classic(base_size = 12) +
  theme(legend.position = "bottom", legend.text = element_text(size = 9))
ggsave(km_out, p_km, width = 7, height = 5.5)
log_msg("KM -> %s", km_out)

roc_df <- bind_rows(lapply(seq_along(ROC_YR), function(i) {
  t0v <- ROC_YR[i] * 365.25
  cases <- which(dat$OS.event == 1 & dat$OS.time <= t0v); controls <- which(dat$OS.time > t0v)
  if (length(cases) < 2 || length(controls) < 2) return(NULL)
  thr <- sort(unique(score_A), decreasing = TRUE)
  tibble(FPR = sapply(thr, function(t) mean(score_A[controls] >= t)),
         TPR = sapply(thr, function(t) mean(score_A[cases] >= t)),
         label = sprintf("%d-yr AUC=%.3f", ROC_YR[i], armA$AUC[i])) %>%
    bind_rows(tibble(FPR = 0, TPR = 0), ., tibble(FPR = 1, TPR = 1))
}))
if (is.null(roc_df) || nrow(roc_df) == 0) {
  log_msg("WARNING: not enough cases/controls at any ROC_YR horizon -- writing placeholder ROC plot.")
  p_roc <- ggplot() + labs(title = "CGCI-HTMCP-CC time-dependent ROC -- insufficient cases/controls") + theme_void()
} else {
  roc_df$label <- factor(roc_df$label, levels = unique(roc_df$label))
  p_roc <- ggplot(roc_df, aes(FPR, TPR, color = label)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
    geom_line(linewidth = 1) +
    scale_color_manual(values = c("#E66100", "#5D3A9B", "#009E73")[seq_along(levels(roc_df$label))]) +
    scale_x_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
    scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1)) +
    labs(x = "1 - Specificity", y = "Sensitivity", color = NULL,
         title = "Time-Dependent ROC -- CGCI-HTMCP-CC", subtitle = "Fixed TCGA full model, OS endpoint") +
    theme_classic(base_size = 12) +
    theme(legend.position = c(0.66, 0.18), legend.background = element_rect(fill = "white", color = "grey80"))
}
ggsave(roc_out, p_roc, width = 5.5, height = 5)
log_msg("ROC -> %s", roc_out)

# ============================================================================
# 9. SUMMARY
# ============================================================================
log_msg("=== SUMMARY: CGCI-HTMCP-CC external validation (RNA-seq, OS) ===")
log_msg("n=%d events=%d", nrow(dat), sum(dat$OS.event))
log_msg("Arm A fixed-beta (PRIMARY): HR=%.2f [%.2f,%.2f] p=%.4g  C=%.3f",
        armA$HR, armA$HR_lo, armA$HR_hi, armA$p, armA$cindex)
log_msg("Arm B zscore-transfer:      HR=%.2f p=%.4g  C=%.3f", armB$HR, armB$p, armB$cindex)
log_msg("Arm C refit apparent:       HR=%.2f p=%.4g  C=%.3f", armC$HR, armC$p, armC$cindex)
log_msg("Arm C refit 10-fold CV:                      C=%.3f", cv_cindex)
log_msg("Direction concordance vs TCGA: %d/%d genes", sum(coef_tbl$direction_concordant), nrow(coef_tbl))
log_msg("=== STAGE E.4c COMPLETE ===")
boot$finalize()
