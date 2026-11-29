# Stage B — preprocessing.
#
# CANONICAL implementation = the monolithic preprocess_tcga_cesc_complete.R,
# which reproduces the published results: assembles the count matrix from STAR
# TSVs, cleans gene ids, QCs samples, filters genes, detects outliers, VST-
# normalises, and builds the survival table — emitting the analysis-ready SE,
# VST matrix, survival table and audit logs in one step.
#
# The modular chain (clean/match/filter/normalize/build_survival) lives in
# scripts/legacy/preprocessing/ and is NOT wired here; it is retained for a
# future modular re-decomposition that must first be validated bitwise against
# these canonical outputs. See docs/artifact_registry.md.

rule preprocess_tcga:
    input:
        expression_dir = ancient(project_get("source_data", "expression_dir")),
        clinical_csv   = ancient(project_get("source_data", "clinical_csv")),
    output:
        counts_analysis_ready = A("counts_analysis_ready"),
        vst_matrix            = A("vst_matrix"),
        vst_matrix_tsv        = A("vst_matrix_tsv"),
        vst_metadata          = A("vst_metadata"),
        survival_table        = A("survival_table"),
        sample_audit          = A("sample_audit"),
        gene_audit            = A("gene_audit"),
        gdc_barcode_map       = A("gdc_barcode_map"),
    log:       log_path("stage_b/preprocess_tcga")
    benchmark: bench_path("stage_b/preprocess_tcga")
    conda:     "../envs/r-deseq.yaml"
    threads:   4
    resources: mem_mb=24000, runtime=180
    script:    "../../scripts/02_preprocessing/preprocess_tcga_cesc_complete.R"

rule batch_correct:
    input:
        vst_matrix   = A("vst_matrix"),
        vst_metadata = A("vst_metadata"),
    output: vst_batch_corrected = A("vst_batch_corrected")
    log:    log_path("stage_b/batch_correct")
    conda:  "../envs/r-deseq.yaml"
    script: "../../scripts/02_preprocessing/05_batch_correct.R"

# Optional external cohort (GEO), only instantiated when validation_cohorts
# is populated. Built 2026-08-13 for GSE44001: reads the two manually-fetched
# raw files directly (ancient(), same treatment as cnv_dir/methylation_dir/
# cgci_htmcp_dir -- no download rule, per the data acquisition policy) rather
# than a pre-parsed geo_expr/geo_pdata .rds pair (that producer,
# download_geo_cohort, never existed and never will). Wildcard {geo_acc} is
# accepted for future multi-cohort reuse, but both raw-file paths currently
# resolve to fixed GSE44001 locations in project.yaml -- if a second GEO
# cohort is ever added, source_data needs a per-{geo_acc} lookup here, not
# just appending to validation_cohorts.
rule preprocess_geo:
    input:
        geo_series_matrix = ancient(project_get("source_data", "geo_gse44001_matrix")),
        geo_platform_annot = ancient(project_get("source_data", "geo_gpl14951_annotation")),
    output:
        geo_counts   = A("geo_counts",   geo_acc="{geo_acc}"),
        geo_survival = A("geo_survival", geo_acc="{geo_acc}"),
    log:    log_path("stage_b/preprocess_geo_{geo_acc}")
    conda:  "../envs/r-deseq.yaml"
    script: "../../scripts/02_preprocessing/07_preprocess_geo.R"

rule preprocessing_done:
    input:
        rules.preprocess_tcga.output,
        rules.batch_correct.output,
        (A_many("geo_counts", GEO_COHORTS, "geo_acc") if module_enabled("external_validation") else []),
    output: touch(checkpoint_flag("stage_b"))
