## Stage D — Optimism-corrected internal validation (repeated k-fold nested CV).
##
## Dual-mode (config survival.optimism.mode), self-contained (only reads
## vst_batch_corrected/survival_table/biology_pool -- never the already-saved
## univariate_cox/lasso_signature/multivariate_*/signature_genes artifacts,
## so evaluating a candidate here never depends on that same candidate's own
## in-sample fit):
##
##   legacy    -- reproduces the REFERENCE pipeline's fixed, published 3-gene
##                signature (survival.optimism.legacy_signature) via
##                coefficient-only refitting per fold (no gene reselection).
##                Preserves the reference's reported optimism-corrected C, for
##                comparison against survival.optimism.external_reference.
##   framework -- statistically consistent: repeats THIS replica's own
##                selection pipeline (univariate screen -> LASSO -> full
##                multivariate) inside every training fold, with no leakage,
##                and evaluates THREE competing candidates built from that
##                fold's fit:
##                  framework_full    -- all fold-selected LASSO genes (no
##                                        p-filter), mirrors 07b_full_model_
##                                        signature.R
##                  framework_reduced -- p<reduced_model_p_threshold subset of
##                                        the fold's full fit, mirrors
##                                        07_reduced_model.R
##                  framework_rsf     -- random survival forest (added
##                                        2026-08-12), trained on the SAME
##                                        per-fold univariate-screened gene set
##                                        LASSO receives (survival.optimism.rsf
##                                        config) -- tests whether non-linear/
##                                        interaction structure beats the
##                                        linear LASSO+Cox selection, under
##                                        identical candidate genes so the
##                                        comparison isolates "does the model
##                                        class matter" from "does skipping
##                                        univariate pre-filtering matter".
##                Comparing these rows' corrected_c is how "build both, let
##                optimism-CV decide" (2026-08-11) actually gets decided --
##                see CLAUDE.md and paths.yaml's COMPETING candidate comment.
##
## Inputs (registry): vst_batch_corrected, survival_table (.rds), biology_pool
## Outputs (registry):
##   optimism_cv_metrics       -- one row per model arm, summary metrics
##   optimism_cv_evaluations   -- fold-level train/test C-index values
##   optimism_cv_plot          -- Figure 4A: held-out C-index distribution
##
## Figure 4A:
##   A single publication-ready violin + boxplot + jitter visualization of the
##   canonical framework_full arm (13-gene full model in framework mode), with
##   horizontal reference lines for mean held-out, optimism-corrected, and
##   apparent C-index.
##
## Standalone : Rscript scripts/04_prognostic_modeling/08_optimism_cv.R
## Snakemake  : workflow/rules/stage_d_modeling.smk -> optimism_cv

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
  library(glmnet)
  library(randomForestSRC)
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

vst_path  <- boot$IN("vst_batch_corrected")
surv_path <- boot$IN("survival_table")
pool_path <- boot$IN("biology_pool")

metrics_out     <- boot$OUT("optimism_cv_metrics")
evaluations_out <- boot$OUT("optimism_cv_evaluations")
figure_out      <- boot$OUT("optimism_cv_plot")

mode               <- boot$PAR("survival", "optimism", "mode",                default = "legacy")
n_repeats          <- as.integer(boot$PAR("survival", "optimism", "n_repeats", default = 50))
k_folds            <- as.integer(boot$PAR("survival", "optimism", "k_folds",   default = 10))
legacy_lambda_rule <- boot$PAR("survival", "optimism", "legacy_lambda_rule",  default = "lambda.1se")
legacy_signature   <- unlist(boot$PAR("survival", "optimism", "legacy_signature", default = list()))
external_ref       <- unlist(boot$PAR("survival", "optimism", "external_reference", default = list()))

uni_p_thr     <- boot$PAR("survival", "univariate_p_threshold",       default = 0.05)
lasso_nfolds  <- as.integer(boot$PAR("survival", "lasso", "nfolds", default = 10))
lasso_meas    <- boot$PAR("survival", "lasso", "type_measure",       default = "deviance")
lasso_rule    <- boot$PAR("survival", "lasso", "lambda_rule",         default = "lambda.min")
reduced_p_thr <- boot$PAR("survival", "reduced_model_p_threshold",   default = 0.05)

rsf_enabled  <- isTRUE(boot$PAR("survival", "optimism", "rsf", "enabled", default = TRUE))
rsf_ntree    <- as.integer(boot$PAR("survival", "optimism", "rsf", "ntree",    default = 500))
rsf_nodesize <- as.integer(boot$PAR("survival", "optimism", "rsf", "nodesize", default = 15))

log_msg("=== Stage D — Optimism-corrected internal validation ===")
log_msg(sprintf("Mode: %s   n_repeats=%d  k_folds=%d  seed=%d", mode, n_repeats, k_folds, boot$SEED))
log_msg(sprintf("Figure output: %s", figure_out))

# ============================================================================
# 1. LOAD + ALIGN
# ============================================================================
vst  <- readRDS(vst_path)
surv <- as.data.frame(readRDS(surv_path))
pool <- read_tsv(pool_path, show_col_types = FALSE)

shared <- intersect(colnames(vst), surv$sample_id)
vst  <- vst[, shared, drop = FALSE]
surv <- surv[match(shared, surv$sample_id), ]
stopifnot(identical(colnames(vst), surv$sample_id))

n_samples <- ncol(vst)
n_events  <- sum(surv$OS.event, na.rm = TRUE)
log_msg(sprintf("Samples=%d  Events=%d  (event rate %.1f%%)", n_samples, n_events, 100 * n_events / n_samples))

pool_genes <- intersect(pool$gene, rownames(vst))
log_msg(sprintf("Biology pool genes present in VST: %d / %d", length(pool_genes), nrow(pool)))

# ============================================================================
# 2. HELPERS (shared by legacy + framework arms)
# ============================================================================
fit_cox_genes <- function(vst_sub, surv_df, genes) {
  df <- as.data.frame(t(vst_sub[genes, , drop = FALSE]))
  colnames(df) <- genes
  df$.time  <- surv_df$OS.time
  df$.event <- surv_df$OS.event
  form <- as.formula(paste("Surv(.time, .event) ~", paste(paste0("`", genes, "`"), collapse = " + ")))
  tryCatch(coxph(form, data = df, ties = "efron"),
           error = function(e) NULL, warning = function(w) NULL)
}

predict_lp_genes <- function(fit, vst_sub, genes) {
  newdf <- as.data.frame(t(vst_sub[genes, , drop = FALSE]))
  colnames(newdf) <- genes
  tryCatch(as.numeric(predict(fit, newdata = newdf, type = "lp")),
           error = function(e) rep(NA_real_, ncol(vst_sub)))
}

## lp is a Cox linear predictor / risk score: larger lp = higher hazard =
## SHORTER survival. concordance()'s bare-formula interface defaults to the
## opposite convention (larger predictor = longer survival), unlike
## concordance(coxph_fit) which reads the sign off the fitted coefficients --
## reverse=TRUE corrects for that mismatch (2026-08-11 fix; without it this
## returned 1-C, i.e. discordance, not concordance).
safe_cindex <- function(time, event, lp) {
  if (length(lp) < 3 || length(unique(lp)) < 2 || any(!is.finite(lp))) return(NA_real_)
  tryCatch(survival::concordance(Surv(time, event) ~ lp, reverse = TRUE)$concordance,
           error = function(e) NA_real_)
}

make_fold_assignment <- function(n, k, seed) {
  set.seed(seed)
  sample(rep(seq_len(k), length.out = n))
}

## RSF counterparts to fit_cox_genes/predict_lp_genes/safe_cindex. Returns a
## rfsrc object or NULL (same failure-as-skip contract as fit_cox_genes).
fit_rsf_genes <- function(vst_sub, surv_df, genes, ntree, nodesize) {
  df <- as.data.frame(t(vst_sub[genes, , drop = FALSE]))
  colnames(df) <- genes
  df$.time  <- surv_df$OS.time
  df$.event <- surv_df$OS.event
  form <- as.formula(paste("Surv(.time, .event) ~", paste(paste0("`", genes, "`"), collapse = " + ")))
  tryCatch(
    rfsrc(form, data = df, ntree = ntree, nodesize = nodesize,
          importance = "none", save.memory = TRUE),
    error = function(e) NULL, warning = function(w) NULL
  )
}

predict_rsf_genes <- function(fit, vst_sub, genes) {
  newdf <- as.data.frame(t(vst_sub[genes, , drop = FALSE]))
  colnames(newdf) <- genes
  tryCatch(as.numeric(predict(fit, newdata = newdf)$predicted),
           error = function(e) rep(NA_real_, ncol(vst_sub)))
}

## rfsrc's $predicted is an ensemble mortality score: higher = more expected
## events = shorter survival, the SAME direction convention as a Cox lp, so
## it uses the identical reverse=TRUE correction as safe_cindex() above --
## but routed through randomForestSRC::get.cindex(), the package's own
## purpose-built concordance helper, rather than re-deriving the sign
## manually a second time.
safe_cindex_rsf <- function(time, event, predicted) {
  if (length(predicted) < 3 || length(unique(predicted)) < 2 || any(!is.finite(predicted)))
    return(NA_real_)
  tryCatch(1 - randomForestSRC::get.cindex(time, event, predicted),
           error = function(e) NA_real_)
}

## One univariate -> LASSO -> full-multivariate fit, on whatever sample subset
## is passed in. Returns list(full_genes, full_fit, reduced_genes, reduced_fit)
## or NULL if the procedure couldn't complete.
run_selection_pipeline <- function(vst_sub, surv_sub, pool_genes, seed) {
  surv_obj <- Surv(surv_sub$OS.time, surv_sub$OS.event)

  uni_p <- vapply(pool_genes, function(g) {
    x <- as.numeric(vst_sub[g, ])
    if (sd(x, na.rm = TRUE) < 1e-8) return(NA_real_)
    f <- tryCatch(coxph(surv_obj ~ x), error = function(e) NULL, warning = function(w) NULL)
    if (is.null(f)) return(NA_real_)
    summary(f)$coefficients[1, "Pr(>|z|)"]
  }, numeric(1))
  uni_genes <- pool_genes[!is.na(uni_p) & uni_p < uni_p_thr]
  if (length(uni_genes) < 2) return(NULL)

  x <- t(vst_sub[uni_genes, , drop = FALSE])
  ctr <- colMeans(x)
  scl <- apply(x, 2, sd)
  scl[scl == 0 | !is.finite(scl)] <- 1
  x_s <- scale(x, center = ctr, scale = scl)
  y   <- Surv(surv_sub$OS.time, surv_sub$OS.event)

  set.seed(seed)
  cvfit <- tryCatch(
    cv.glmnet(x_s, y, family = "cox", alpha = 1,
              nfolds = lasso_nfolds, type.measure = lasso_meas, standardize = FALSE),
    error = function(e) NULL
  )
  if (is.null(cvfit)) return(NULL)

  lam <- cvfit[[lasso_rule]]
  cf  <- as.numeric(coef(cvfit, s = lam))
  names(cf) <- colnames(x_s)
  lasso_genes <- names(cf)[cf != 0]
  if (length(lasso_genes) < 2) return(NULL)

  fit_full <- fit_cox_genes(vst_sub, surv_sub, lasso_genes)
  if (is.null(fit_full)) return(NULL)

  p_full <- summary(fit_full)$coefficients[, "Pr(>|z|)"]
  names(p_full) <- gsub("`", "", names(p_full))

  reduced_genes <- names(p_full)[!is.na(p_full) & p_full < reduced_p_thr]

  fit_reduced <- if (length(reduced_genes) >= 2)
    fit_cox_genes(vst_sub, surv_sub, reduced_genes)
  else
    NULL

  if (!is.null(fit_reduced) && is.null(fit_reduced$coefficients))
    fit_reduced <- NULL

  list(
    uni_genes      = uni_genes,
    full_genes     = lasso_genes,
    full_fit       = fit_full,
    reduced_genes  = if (is.null(fit_reduced)) character(0) else reduced_genes,
    reduced_fit    = fit_reduced
  )
}

## Aggregates a list of per-fold list(apparent=, test=) records into the
## standard optimism-corrected summary against a single full-data apparent_c.
summarize_arm <- function(fold_records, apparent_c_full, n_genes_full) {
  fold_records <- Filter(Negate(is.null), fold_records)
  n_used <- length(fold_records)

  if (n_used == 0) {
    return(
      tibble(
        n_genes       = n_genes_full,
        apparent_c    = apparent_c_full,
        mean_train_c  = NA_real_,
        mean_test_c   = NA_real_,
        optimism      = NA_real_,
        corrected_c   = NA_real_,
        n_folds_used  = 0L
      )
    )
  }

  train_c <- vapply(fold_records, function(r) r$apparent, numeric(1))
  test_c  <- vapply(fold_records, function(r) r$test,     numeric(1))

  mean_train <- mean(train_c, na.rm = TRUE)
  mean_test  <- mean(test_c,  na.rm = TRUE)
  optimism   <- mean_train - mean_test

  tibble(
    n_genes       = n_genes_full,
    apparent_c    = apparent_c_full,
    mean_train_c  = mean_train,
    mean_test_c   = mean_test,
    optimism      = optimism,
    corrected_c   = apparent_c_full - optimism,
    n_folds_used  = n_used
  )
}

## Converts fold-level records to a reproducible evaluation table.
## Only non-NULL records are retained; failed/skipped folds are therefore
## represented by n_folds_used rather than fabricated C-index values.
records_to_tbl <- function(records, arm_name) {
  valid_records <- Filter(Negate(is.null), records)

  if (length(valid_records) == 0) {
    return(
      tibble(
        arm = character(),
        repeat_id = integer(),
        fold = integer(),
        train_cindex = numeric(),
        heldout_cindex = numeric()
      )
    )
  }

  bind_rows(
    lapply(valid_records, function(x) {
      tibble(
        arm            = arm_name,
        repeat_id      = as.integer(x[["repeat_id"]]),
        fold           = as.integer(x$fold),
        train_cindex   = as.numeric(x$apparent),
        heldout_cindex = as.numeric(x$test)
      )
    })
  )
}

# ============================================================================
# 3. RUN
# ============================================================================
results <- list()

if (identical(mode, "legacy")) {

  log_msg(sprintf("Legacy signature: %s", paste(legacy_signature, collapse = ", ")))

  genes <- intersect(legacy_signature, rownames(vst))

  if (length(genes) < length(legacy_signature))
    log_msg(sprintf(
      "WARNING: %d/%d legacy genes missing from VST: %s",
      length(legacy_signature) - length(genes),
      length(legacy_signature),
      paste(setdiff(legacy_signature, genes), collapse = ", ")
    ))

  if (length(genes) < 2)
    stop("Fewer than 2 legacy signature genes present in VST -- cannot proceed")

  fit_all <- fit_cox_genes(vst, surv, genes)

  if (is.null(fit_all))
    stop("Legacy signature failed to fit on full data")

  apparent_c <- safe_cindex(
    surv$OS.time,
    surv$OS.event,
    predict(fit_all, type = "lp")
  )

  log_msg(sprintf("Full-data (apparent) C-index: %.4f", apparent_c))

  fold_records <- list()

  for (r in seq_len(n_repeats)) {

    fold_assign <- make_fold_assignment(
      n_samples,
      k_folds,
      seed = boot$SEED + r
    )

    for (k in seq_len(k_folds)) {

      test_idx  <- which(fold_assign == k)
      train_idx <- setdiff(seq_len(n_samples), test_idx)

      fit_k <- fit_cox_genes(
        vst[, train_idx, drop = FALSE],
        surv[train_idx, ],
        genes
      )

      if (is.null(fit_k)) {
        fold_records <- c(fold_records, list(NULL))
        next
      }

      lp_tr <- predict(fit_k, type = "lp")

      lp_te <- predict_lp_genes(
        fit_k,
        vst[, test_idx, drop = FALSE],
        genes
      )

      fold_records <- c(
        fold_records,
        list(
          list(
            repeat_id = r,
            fold     = k,
            apparent = safe_cindex(
              surv$OS.time[train_idx],
              surv$OS.event[train_idx],
              lp_tr
            ),
            test = safe_cindex(
              surv$OS.time[test_idx],
              surv$OS.event[test_idx],
              lp_te
            )
          )
        )
      )
    }

    if (r %% 10 == 0)
      log_msg(sprintf(
        "  legacy: repeat %d/%d done",
        r,
        n_repeats
      ))
  }

  summ <- summarize_arm(
    fold_records,
    apparent_c,
    length(genes)
  )

  results$legacy_fixed <- summ %>%
    mutate(
      arm = "legacy_fixed",
      genes = paste(genes, collapse = ","),
      note = sprintf(
        "reference published external C-index: %s",
        paste(
          sprintf("%s=%s", names(external_ref), external_ref),
          collapse = ", "
        )
      )
    )

  evaluations_tbl <- records_to_tbl(
    fold_records,
    "legacy_fixed"
  )

} else if (identical(mode, "framework")) {

  log_msg("Full-data (apparent) selection pipeline...")

  full_data_sel <- run_selection_pipeline(
    vst,
    surv,
    pool_genes,
    seed = boot$SEED
  )

  if (is.null(full_data_sel))
    stop(
      "Selection pipeline failed on the full dataset -- ",
      "check biology_pool / univariate_p_threshold"
    )

  apparent_c_full <- safe_cindex(
    surv$OS.time,
    surv$OS.event,
    predict(full_data_sel$full_fit, type = "lp")
  )

  log_msg(sprintf(
    "framework_full   apparent C (full data, %d genes): %.4f",
    length(full_data_sel$full_genes),
    apparent_c_full
  ))

  has_reduced_full <-
    length(full_data_sel$reduced_genes) >= 2 &&
    !is.null(full_data_sel$reduced_fit)

  apparent_c_reduced <- if (has_reduced_full) {
    safe_cindex(
      surv$OS.time,
      surv$OS.event,
      predict(full_data_sel$reduced_fit, type = "lp")
    )
  } else {
    NA_real_
  }

  log_msg(sprintf(
    "framework_reduced apparent C (full data, %d genes): %s",
    length(full_data_sel$reduced_genes),
    if (has_reduced_full)
      sprintf("%.4f", apparent_c_reduced)
    else
      "NA (fewer than 2 genes passed p-filter)"
  ))

  if (rsf_enabled) {

    log_msg(sprintf(
      "Full-data (apparent) RSF fit (%d genes, ntree=%d)...",
      length(full_data_sel$uni_genes),
      rsf_ntree
    ))

    rsf_fit_full <- fit_rsf_genes(
      vst,
      surv,
      full_data_sel$uni_genes,
      rsf_ntree,
      rsf_nodesize
    )

    apparent_c_rsf <- if (!is.null(rsf_fit_full)) {
      safe_cindex_rsf(
        surv$OS.time,
        surv$OS.event,
        predict_rsf_genes(
          rsf_fit_full,
          vst,
          full_data_sel$uni_genes
        )
      )
    } else {
      NA_real_
    }

    log_msg(sprintf(
      "framework_rsf    apparent C (full data, %d genes): %s",
      length(full_data_sel$uni_genes),
      if (is.finite(apparent_c_rsf))
        sprintf("%.4f", apparent_c_rsf)
      else
        "NA (RSF fit failed)"
    ))
  }

  fold_records_full    <- list()
  fold_records_reduced <- list()
  fold_records_rsf     <- list()

  for (r in seq_len(n_repeats)) {

    fold_assign <- make_fold_assignment(
      n_samples,
      k_folds,
      seed = boot$SEED + r
    )

    for (k in seq_len(k_folds)) {

      test_idx  <- which(fold_assign == k)
      train_idx <- setdiff(seq_len(n_samples), test_idx)

      vst_tr  <- vst[, train_idx, drop = FALSE]
      surv_tr <- surv[train_idx, ]

      vst_te  <- vst[, test_idx, drop = FALSE]
      surv_te <- surv[test_idx, ]

      sel <- run_selection_pipeline(
        vst_tr,
        surv_tr,
        pool_genes,
        seed = boot$SEED + r * 100L + k
      )

      if (is.null(sel)) {

        fold_records_full <- c(
          fold_records_full,
          list(NULL)
        )

        fold_records_reduced <- c(
          fold_records_reduced,
          list(NULL)
        )

        fold_records_rsf <- c(
          fold_records_rsf,
          list(NULL)
        )

        next
      }

      # ---------------------------------------------------------------------
      # Full LASSO-selected multivariate Cox arm
      # ---------------------------------------------------------------------

      lp_tr_full <- predict(
        sel$full_fit,
        type = "lp"
      )

      lp_te_full <- predict_lp_genes(
        sel$full_fit,
        vst_te,
        sel$full_genes
      )

      fold_records_full <- c(
        fold_records_full,
        list(
          list(
            repeat_id = r,
            fold = k,
            apparent = safe_cindex(
              surv_tr$OS.time,
              surv_tr$OS.event,
              lp_tr_full
            ),
            test = safe_cindex(
              surv_te$OS.time,
              surv_te$OS.event,
              lp_te_full
            )
          )
        )
      )

      # ---------------------------------------------------------------------
      # Reduced multivariate Cox arm
      # ---------------------------------------------------------------------

      if (
        length(sel$reduced_genes) >= 2 &&
        !is.null(sel$reduced_fit)
      ) {

        lp_tr_red <- predict(
          sel$reduced_fit,
          type = "lp"
        )

        lp_te_red <- predict_lp_genes(
          sel$reduced_fit,
          vst_te,
          sel$reduced_genes
        )

        fold_records_reduced <- c(
          fold_records_reduced,
          list(
            list(
              repeat_id = r,
              fold = k,
              apparent = safe_cindex(
                surv_tr$OS.time,
                surv_tr$OS.event,
                lp_tr_red
              ),
              test = safe_cindex(
                surv_te$OS.time,
                surv_te$OS.event,
                lp_te_red
              )
            )
          )
        )

      } else {

        fold_records_reduced <- c(
          fold_records_reduced,
          list(NULL)
        )
      }

      # ---------------------------------------------------------------------
      # Random survival forest arm
      # ---------------------------------------------------------------------

      if (
        rsf_enabled &&
        length(sel$uni_genes) >= 2
      ) {

        fit_rsf_k <- fit_rsf_genes(
          vst_tr,
          surv_tr,
          sel$uni_genes,
          rsf_ntree,
          rsf_nodesize
        )

        if (!is.null(fit_rsf_k)) {

          pred_tr_rsf <- predict_rsf_genes(
            fit_rsf_k,
            vst_tr,
            sel$uni_genes
          )

          pred_te_rsf <- predict_rsf_genes(
            fit_rsf_k,
            vst_te,
            sel$uni_genes
          )

          fold_records_rsf <- c(
            fold_records_rsf,
            list(
              list(
                repeat_id = r,
                fold = k,
                apparent = safe_cindex_rsf(
                  surv_tr$OS.time,
                  surv_tr$OS.event,
                  pred_tr_rsf
                ),
                test = safe_cindex_rsf(
                  surv_te$OS.time,
                  surv_te$OS.event,
                  pred_te_rsf
                )
              )
            )
          )

        } else {

          fold_records_rsf <- c(
            fold_records_rsf,
            list(NULL)
          )
        }

      } else {

        fold_records_rsf <- c(
          fold_records_rsf,
          list(NULL)
        )
      }
    }

    if (r %% 5 == 0)
      log_msg(sprintf(
        "  framework: repeat %d/%d done",
        r,
        n_repeats
      ))
  }

  summ_full <- summarize_arm(
    fold_records_full,
    apparent_c_full,
    length(full_data_sel$full_genes)
  )

  summ_reduced <- summarize_arm(
    fold_records_reduced,
    apparent_c_reduced,
    length(full_data_sel$reduced_genes)
  )

  results$framework_full <- summ_full %>%
    mutate(
      arm = "framework_full",
      genes = paste(
        full_data_sel$full_genes,
        collapse = ","
      ),
      note = ""
    )

  results$framework_reduced <- summ_reduced %>%
    mutate(
      arm = "framework_reduced",
      genes = paste(
        full_data_sel$reduced_genes,
        collapse = ","
      ),
      note = ""
    )

  if (rsf_enabled) {

    summ_rsf <- summarize_arm(
      fold_records_rsf,
      apparent_c_rsf,
      length(full_data_sel$uni_genes)
    )

    results$framework_rsf <- summ_rsf %>%
      mutate(
        arm = "framework_rsf",
        genes = paste(
          full_data_sel$uni_genes,
          collapse = ","
        ),
        note = sprintf(
          paste0(
            "random survival forest (ntree=%d, nodesize=%d), ",
            "same univariate-screened genes as LASSO"
          ),
          rsf_ntree,
          rsf_nodesize
        )
      )
  }

  evaluations_tbl <- bind_rows(
    records_to_tbl(
      fold_records_full,
      "framework_full"
    ),
    records_to_tbl(
      fold_records_reduced,
      "framework_reduced"
    ),
    records_to_tbl(
      fold_records_rsf,
      "framework_rsf"
    )
  )

} else {

  stop(sprintf(
    "Unknown survival.optimism.mode '%s' -- expected 'legacy' or 'framework'",
    mode
  ))
}

# ============================================================================
# 4. SAVE + SUMMARY
# ============================================================================
metrics_tbl <- bind_rows(results) %>%
  mutate(
    mode = mode,
    n_repeats = n_repeats,
    k_folds = k_folds
  ) %>%
  select(
    arm,
    mode,
    n_genes,
    genes,
    apparent_c,
    mean_train_c,
    mean_test_c,
    optimism,
    corrected_c,
    n_folds_used,
    n_repeats,
    k_folds,
    note
  )

write_tsv(
  metrics_tbl,
  metrics_out
)

log_msg(sprintf(
  "Optimism CV metrics -> %s",
  metrics_out
))

# Save the complete fold-level evaluation table used to generate Figure 4A.
write_tsv(
  evaluations_tbl %>%
    arrange(arm, repeat_id, fold),
  evaluations_out
)

log_msg(sprintf(
  "Optimism CV fold-level evaluations -> %s (%d rows)",
  evaluations_out,
  nrow(evaluations_tbl)
))

log_msg("=== OPTIMISM-CORRECTED C-INDEX SUMMARY ===")

for (i in seq_len(nrow(metrics_tbl))) {

  row <- metrics_tbl[i, ]

  log_msg(sprintf(
    "  %-18s  genes=%-3d  apparent=%.4f  optimism=%.4f  corrected=%.4f  (folds used: %d/%d)",
    row$arm,
    row$n_genes,
    row$apparent_c,
    row$optimism,
    row$corrected_c,
    row$n_folds_used,
    n_repeats * k_folds
  ))
}

# ============================================================================
# 5. FIGURE 4A — REPEATED INTERNAL VALIDATION PERFORMANCE
# ============================================================================

## Figure 4A is tied to the canonical 13-gene full model.
## In framework mode, this is framework_full (all fold-selected LASSO genes,
## with the full-data solution being the canonical 13-gene signature).
## In legacy mode, the only available arm is legacy_fixed.

plot_arm <- if (identical(mode, "framework")) {
  "framework_full"
} else {
  "legacy_fixed"
}

plot_metrics <- metrics_tbl %>%
  filter(arm == plot_arm)

plot_eval <- evaluations_tbl %>%
  filter(
    arm == plot_arm,
    is.finite(heldout_cindex)
  )

if (nrow(plot_metrics) != 1L)
  stop(sprintf(
    "Expected exactly one metrics row for Figure 4A arm '%s'; found %d.",
    plot_arm,
    nrow(plot_metrics)
  ))

if (nrow(plot_eval) == 0L)
  stop(sprintf(
    "No valid held-out C-index evaluations available for Figure 4A arm '%s'.",
    plot_arm
  ))

plot_summary <- plot_metrics[1, ]

apparent_c <- as.numeric(plot_summary$apparent_c)
optimism_corrected_c <- as.numeric(plot_summary$corrected_c)
mean_heldout_c <- mean(plot_eval$heldout_cindex, na.rm = TRUE)

expected_evaluations <- n_repeats * k_folds
actual_evaluations <- nrow(plot_eval)

log_msg(sprintf(
  "Figure 4A arm: %s",
  plot_arm
))

log_msg(sprintf(
  "Figure 4A evaluations: %d / %d",
  actual_evaluations,
  expected_evaluations
))

log_msg(sprintf(
  "Figure 4A mean held-out C-index: %.4f",
  mean_heldout_c
))

log_msg(sprintf(
  "Figure 4A optimism-corrected C-index: %.4f",
  optimism_corrected_c
))

log_msg(sprintf(
  "Figure 4A apparent C-index: %.4f",
  apparent_c
))

plot_df <- plot_eval %>%
  mutate(
    validation = "Repeated\n10-fold CV"
  )

all_c <- c(
  plot_df$heldout_cindex,
  mean_heldout_c,
  optimism_corrected_c,
  apparent_c
)

c_range <- range(
  all_c,
  finite = TRUE,
  na.rm = TRUE
)

if (
  length(c_range) != 2L ||
  !all(is.finite(c_range))
) {
  stop("Unable to determine finite C-index limits for Figure 4A.")
}

y_lower <- max(
  0,
  floor((c_range[1] - 0.04) * 100) / 100
)

y_upper <- min(
  1,
  ceiling((c_range[2] + 0.06) * 100) / 100
)

if (y_upper <= y_lower) {
  y_lower <- max(0, c_range[1] - 0.05)
  y_upper <- min(1, c_range[2] + 0.05)
}

# Text positions are deliberately separated from the violin to keep labels
# readable in a manuscript-width figure.
label_x <- 1.30

p_figure4a <- ggplot(
  plot_df,
  aes(
    x = validation,
    y = heldout_cindex
  )
) +

  geom_violin(
    trim = FALSE,
    width = 0.75,
    fill = "#D9E6F2",
    colour = "#4D4D4D",
    linewidth = 0.55,
    alpha = 0.85
  ) +

  geom_boxplot(
    width = 0.16,
    outlier.shape = NA,
    fill = "white",
    colour = "#222222",
    linewidth = 0.55
  ) +

  geom_jitter(
    width = 0.07,
    height = 0,
    size = 1.35,
    alpha = 0.22,
    colour = "#333333"
  ) +

  geom_hline(
    yintercept = mean_heldout_c,
    linetype = "solid",
    linewidth = 0.85,
    colour = "#2166AC"
  ) +

  geom_hline(
    yintercept = optimism_corrected_c,
    linetype = "dashed",
    linewidth = 0.85,
    colour = "#B2182B"
  ) +

  geom_hline(
    yintercept = apparent_c,
    linetype = "dotted",
    linewidth = 0.95,
    colour = "#333333"
  ) +

  annotate(
    "text",
    x = label_x,
    y = mean_heldout_c,
    label = sprintf(
      "Mean held-out C = %.3f",
      mean_heldout_c
    ),
    hjust = 0,
    vjust = -0.35,
    size = 3.6,
    colour = "#2166AC"
  ) +

  annotate(
    "text",
    x = label_x,
    y = optimism_corrected_c,
    label = sprintf(
      "Optimism-corrected C = %.3f",
      optimism_corrected_c
    ),
    hjust = 0,
    vjust = -0.35,
    size = 3.6,
    colour = "#B2182B"
  ) +

  annotate(
    "text",
    x = label_x,
    y = apparent_c,
    label = sprintf(
      "Apparent C = %.3f",
      apparent_c
    ),
    hjust = 0,
    vjust = -0.35,
    size = 3.6,
    colour = "#333333"
  ) +

  labs(
    title = "Repeated Internal Validation of the 13-Gene Prognostic Signature",

    subtitle = sprintf(
      "50 × 10-fold nested cross-validation | %d/%d successful held-out evaluations",
      actual_evaluations,
      expected_evaluations
    ),

    x = NULL,

    y = "Held-out Concordance Index (C-index)",

    caption = "Each point represents one held-out validation fold."
  ) +

  coord_cartesian(
    ylim = c(y_lower, y_upper),
    xlim = c(0.50, 1.82),
    clip = "off"
  ) +

  scale_y_continuous(
    breaks = pretty(
      c(y_lower, y_upper),
      n = 6
    )
  ) +

  theme_classic(
    base_size = 12
  ) +

  theme(
    plot.title = element_text(
      face = "bold",
      size = 13
    ),

    plot.subtitle = element_text(
      size = 10,
      colour = "#444444"
    ),

    axis.text.x = element_text(
      size = 10.5
    ),

    axis.title.y = element_text(
      size = 11
    ),

    plot.caption = element_text(
      size = 8.5,
      hjust = 0
    ),

    plot.margin = margin(
      t = 8,
      r = 120,
      b = 8,
      l = 8
    )
  )

ggsave(
  filename = figure_out,
  plot = p_figure4a,
  width = 7.8,
  height = 5.8,
  units = "in",
  dpi = 300,
  useDingbats = FALSE
)

log_msg(sprintf(
  "Figure 4A -> %s",
  figure_out
))

# ============================================================================
# 6. FRAMEWORK COMPARISON SUMMARY
# ============================================================================

if (identical(mode, "framework") && nrow(metrics_tbl) >= 2) {

  finite_tbl <- metrics_tbl %>%
    filter(is.finite(corrected_c))

  if (nrow(finite_tbl) >= 2) {

    ranked <- finite_tbl %>%
      arrange(desc(corrected_c))

    winner <- ranked$arm[1]
    runner_up <- ranked$arm[2]

    log_msg(sprintf(
      "RECOMMENDATION: %s has the highest corrected C-index (%.4f), ahead of %s (%.4f, diff=%.4f).",
      winner,
      ranked$corrected_c[1],
      runner_up,
      ranked$corrected_c[2],
      ranked$corrected_c[1] - ranked$corrected_c[2]
    ))

    if (nrow(ranked) > 2) {

      log_msg(sprintf(
        "  Full ranking: %s",
        paste(
          sprintf(
            "%s=%.4f",
            ranked$arm,
            ranked$corrected_c
          ),
          collapse = "  >  "
        )
      ))
    }

    log_msg(
      "This is evidence, not an automatic promotion -- review the margin AND folds-used"
    )

    log_msg(
      "count (a high corrected_c from few completed folds is less trustworthy than a"
    )

    log_msg(
      "lower one from nearly all folds) before treating any candidate as canonical."
    )

  } else {

    log_msg(
      "RECOMMENDATION: skipped -- fewer than 2 arms produced a finite corrected_c."
    )
  }
}

log_msg("=== DONE ===")
boot$finalize()
