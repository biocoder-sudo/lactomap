# Stage F — publication figures, table compilation, final Rmd report, run metadata.

rule publication_figures:
    input:
        km_internal_plot   = A("km_internal_plot"),
        time_roc_plot      = A("time_roc_plot"),
        calibration_plot   = A("calibration_plot"),
        enrichment_dotplot = A("enrichment_dotplot"),
    output:
        figure_overview = A("figure_overview"),
    log:    log_path("stage_f/publication_figures")
    conda:  "../envs/r-enrichment.yaml"
    script: "../../scripts/06_reporting/01_publication_figures.R"

# Repointed 2026-08-11: signature_genes/risk_scores (reduced, ALTERNATIVE) ->
# multivariate_coefficients_full/risk_scores_full (CANONICAL) — see
# config/paths.yaml's optimism_cv_metrics decision.
rule compile_tables:
    input:
        biology_pool                    = A("biology_pool"),
        multivariate_coefficients_full  = A("multivariate_coefficients_full"),
        risk_scores_full                = A("risk_scores_full"),
        time_roc_auc                    = A("time_roc_auc"),
    output:
        final_tables_bundle = A("final_tables_bundle"),
    log:    log_path("stage_f/compile_tables")
    conda:  "../envs/python.yaml"
    script: "../../scripts/06_reporting/02_compile_tables.py"

rule final_report:
    input:
        figure_overview     = A("figure_overview"),
        final_tables_bundle = A("final_tables_bundle"),
        stage_e_done        = checkpoint_flag("stage_e"),
    output:
        final_report = A("final_report"),
    params:
        rmd = "scripts/06_reporting/03_final_report.Rmd",
    log:    log_path("stage_f/final_report")
    conda:  "../envs/r-enrichment.yaml"
    shell:
        r"""
        Rscript -e "rmarkdown::render('{params.rmd}', \
            output_file = normalizePath('{output.final_report}', mustWork = FALSE), \
            knit_root_dir = getwd())" > {log} 2>&1
        """

rule reporting_done:
    input:
        rules.publication_figures.output,
        rules.compile_tables.output,
        rules.final_report.output,
    output: touch(checkpoint_flag("stage_f"))
