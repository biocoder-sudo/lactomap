# Stage D — prognostic modeling.
#
# Three explicit modeling levels (all preserved — see docs/artifact_registry.md):
#   INTERMEDIATE : univariate screen -> LASSO -> FULL multivariate Cox
#                  (multivariate_model_full / multivariate_coefficients_full)
#   CANONICAL    : full_model_signature reuses all 13 LASSO genes from the
#                  intermediate model directly (no refit) — risk_scores_full /
#                  patient_strata_full feed all of Stage E.
#   ALTERNATIVE  : reduced_model refits the p<0.05 subset (currently 2/13) as
#                  a parsimonious, high-EPV signature. Kept and still
#                  computed/validated, but not consumed downstream.
# RESOLVED 2026-08-11 by optimism_cv (framework mode, 50x10 nested CV):
# full-model corrected C=0.636 (497/500 folds) beat reduced's 0.593 (333/500
# folds) — see optimism_cv_metrics in paths.yaml for the full readout. Nothing
# hardcodes a gene list; both signatures remain generated artifacts.

rule univariate_cox:
    input:
        vst_batch_corrected = A("vst_batch_corrected"),
        survival_table      = A("survival_table"),
        biology_pool        = A("biology_pool"),
    output:
        univariate_cox = A("univariate_cox"),
        uni_cox_forest = A("uni_cox_forest"),
    log:    log_path("stage_d/univariate_cox")
    conda:  "../envs/r-survival.yaml"
    script: "../../scripts/04_prognostic_modeling/01_univariate_cox.R"

rule lasso_selection:
    input:
        vst_batch_corrected = A("vst_batch_corrected"),
        survival_table      = A("survival_table"),
        univariate_cox      = A("univariate_cox"),
    output:
        lasso_model     = A("lasso_model"),
        lasso_signature = A("lasso_signature"),
        lasso_cv_curve  = A("lasso_cv_curve"),
    log:     log_path("stage_d/lasso_selection")
    conda:   "../envs/r-survival.yaml"
    threads: 4
    script:  "../../scripts/04_prognostic_modeling/02_lasso_selection.R"

# INTERMEDIATE: full multivariate Cox on all LASSO-selected genes.
rule multivariate_full:
    input:
        vst_batch_corrected = A("vst_batch_corrected"),
        survival_table      = A("survival_table"),
        lasso_signature     = A("lasso_signature"),
    output:
        multivariate_model_full        = A("multivariate_model_full"),
        multivariate_coefficients_full = A("multivariate_coefficients_full"),
        multivariate_forest_full       = A("multivariate_forest_full"),
    log:    log_path("stage_d/multivariate_full")
    conda:  "../envs/r-survival.yaml"
    script: "../../scripts/04_prognostic_modeling/03_multivariate_cox.R"

# ALTERNATIVE (not canonical, see header): reduced signature + risk score +
# stratification + plots. Still computed for comparison/documentation.
rule reduced_model:
    input:
        vst_batch_corrected            = A("vst_batch_corrected"),
        survival_table                 = A("survival_table"),
        multivariate_coefficients_full = A("multivariate_coefficients_full"),
    output:
        final_model     = A("final_model"),
        signature_genes = A("signature_genes"),
        risk_scores     = A("risk_scores"),
        risk_scores_rds = A("risk_scores_rds"),
        patient_strata  = A("patient_strata"),
        signature_forest = A("signature_forest"),
        km_risk_groups  = A("km_risk_groups"),
        signature_roc   = A("signature_roc"),
    log:    log_path("stage_d/reduced_model")
    conda:  "../envs/r-survival.yaml"
    script: "../../scripts/04_prognostic_modeling/07_reduced_model.R"

# CANONICAL (resolved 2026-08-11, see header): full-model signature (all 13
# LASSO genes, no p-filter). Reuses multivariate_full's already-fit model
# directly -- no refit. Won optimism_cv's framework-mode comparison against
# reduced_model on both accuracy and fold-completion stability.
rule full_model_signature:
    input:
        vst_batch_corrected            = A("vst_batch_corrected"),
        survival_table                 = A("survival_table"),
        multivariate_model_full        = A("multivariate_model_full"),
        multivariate_coefficients_full = A("multivariate_coefficients_full"),
    output:
        risk_scores_full     = A("risk_scores_full"),
        risk_scores_full_rds = A("risk_scores_full_rds"),
        patient_strata_full  = A("patient_strata_full"),
        km_risk_groups_full  = A("km_risk_groups_full"),
        signature_roc_full   = A("signature_roc_full"),
    log:    log_path("stage_d/full_model_signature")
    conda:  "../envs/r-survival.yaml"
    script: "../../scripts/04_prognostic_modeling/07b_full_model_signature.R"

# REPORTING FIGURE: canonical risk-score distribution + survival status +
# 13-gene expression heatmap. Consumes existing canonical artifacts only; it
# does not refit or alter the prognostic model.
rule figure_2d_risk_signature:
    input:
        risk_scores_full              = A("risk_scores_full"),
        patient_strata_full           = A("patient_strata_full"),
        vst_batch_corrected           = A("vst_batch_corrected"),
        multivariate_coefficients_full = A("multivariate_coefficients_full"),
    output:
        figure_2d_risk_signature = A("figure_2d_risk_signature"),
    log:    log_path("stage_d/figure_2d_risk_signature")
    conda:  "../envs/r-survival.yaml"
    script: "../../scripts/04_prognostic_modeling/10_risk_signature_figure2D.R"

# Optimism-corrected internal validation. Dual-mode (config survival.optimism.mode):
#   legacy    — exact publication reproduction (lambda.1se, fixed signature)
#   framework — statistically-consistent (config lambda_rule, full in-fold
#               selection), evaluating BOTH the reduced and full candidates
#               (framework_reduced / framework_full rows in the output) so
#               their corrected C-index can be compared directly.
#
# Outputs:
#   optimism_cv_metrics      — summary performance metrics for each model arm
#   optimism_cv_evaluations  — fold-level train/test C-index values
#   optimism_cv_plot         — Figure 4A, held-out C-index distribution
rule optimism_cv:
    input:
        vst_batch_corrected = A("vst_batch_corrected"),
        survival_table      = A("survival_table"),
        biology_pool        = A("biology_pool"),
    output:
        optimism_cv_metrics     = A("optimism_cv_metrics"),
        optimism_cv_evaluations = A("optimism_cv_evaluations"),
        optimism_cv_plot        = A("optimism_cv_plot"),
    log:     log_path("stage_d/optimism_cv")
    conda:   "../envs/r-survival.yaml"
    # Bumped 2026-08-12: framework_rsf arm adds up to n_repeats*k_folds (500
    # by default) randomForestSRC fits on top of the existing LASSO/Cox arms
    # -- meaningfully longer wall-clock and higher peak memory than the
    # glmnet/coxph-only version. Set survival.optimism.rsf.enabled: false in
    # params.yaml to skip it and fall back to the previous runtime profile.
    threads: 4
    resources: mem_mb=8000
    script:  "../../scripts/04_prognostic_modeling/08_optimism_cv.R"

# Added 2026-08-14, user-requested: a SEPARATE, lighter 10x10 (100-fold)
# nested-CV diagnostic on the framework_full arm only -- does NOT replace or
# alter rule optimism_cv above, which stays canonical (50x10/500 folds, the
# documented basis for the framework_full-vs-reduced-vs-rsf decision). Same
# inputs as optimism_cv; independent repeats/folds via
# survival.optimism_diagnostic (separate from survival.optimism).
rule optimism_cv_10x10_full:
    input:
        vst_batch_corrected = A("vst_batch_corrected"),
        survival_table      = A("survival_table"),
        biology_pool        = A("biology_pool"),
    output:
        optimism_cv_10x10_full           = A("optimism_cv_10x10_full"),
        optimism_cv_10x10_auc            = A("optimism_cv_10x10_auc"),
        optimism_cv_10x10_gene_frequency = A("optimism_cv_10x10_gene_frequency"),
    log:     log_path("stage_d/optimism_cv_10x10_full")
    conda:   "../envs/r-survival.yaml"
    threads: 4
    resources: mem_mb=8000
    script:  "../../scripts/04_prognostic_modeling/09_optimism_cv_10x10_full.R"

rule modeling_done:
    input:
        rules.reduced_model.output,
        rules.full_model_signature.output,
        rules.figure_2d_risk_signature.output,
        rules.optimism_cv.output,
        rules.optimism_cv_10x10_full.output,
    output: touch(checkpoint_flag("stage_d"))
