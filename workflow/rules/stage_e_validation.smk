# Stage E — internal + external validation, functional enrichment, multi-omics,
# immune. Optional analyses (external validation, immune, multi-omics) are
# gated by project.yaml module flags via the aggregator target — no rule edits
# to toggle.
#
# Repointed 2026-08-11: every rule below now reads the CANONICAL full-model
# signature (patient_strata_full / risk_scores_full / multivariate_model_full)
# instead of the reduced signature's patient_strata / risk_scores / final_model
# — see config/paths.yaml's optimism_cv_metrics decision (framework_full
# corrected C=0.636 on 497/500 folds vs framework_reduced's 0.593 on 333/500).
#
# Sequenced 2026-08-11 (user request): limma DEG + functional enrichment ->
# multi-omics -> immune -> scRNA (separate stage, not yet scaffolded in this
# replica). This is a REAL DAG dependency, not just file order — Snakemake
# schedules independent rules by data dependency, so pathway_enrichment's
# outputs are now genuine `input:`s of multi_omics_validation, and
# multi_omics_validation's outputs are genuine `input:`s of
# immune_infiltration. Rule declaration order below now matches execution
# order for readability too, but the enforcement is the input: wiring, not
# the text position.

# Omics layers requested for multi-omics validation (driven by module flags).
# mirna/cnv are deliberately NOT in _OMICS_RAW: mutation still resolves to a
# single pre-assembled RDS artifact (unbuilt -- no download rule exists for
# it per this replica's data-acquisition policy, and none should), but
# mirna's and cnv's raw data are per-file GDC TSVs the user fetched by hand
# into their own subdirectories -- so their raw input is the raw directory
# itself (see _omics_raw_input below), not a registry artifact.
# cnv moved out of _OMICS_RAW 2026-08-12 once its raw data actually landed
# (data/raw/CNV_data/, 898 usable *.gene_level_copy_number*.tsv files across
# 279 cases) -- cnv_segments (config/paths.yaml) is now vestigial, same
# unbuilt-producer category mutation_maf is still in.
# methylation removed from _OMICS_RAW 2026-08-13 (not just "moved out" like
# cnv was): its raw data landed AND it now runs through a wholly separate
# dedicated rule (methylation_analysis, below) rather than this wildcard --
# see config/paths.yaml's `methylation` group comment for why. Gated
# directly by module_enabled("methylation") in validation_done instead of
# via ENABLED_OMICS/multi_omics_validation.
_OMICS_RAW = {"mutation": "mutation_maf"}
ENABLED_OMICS = [o for o in _OMICS_RAW if module_enabled(o)]
if module_enabled("mirna"):
    ENABLED_OMICS.append("mirna")
if module_enabled("cnv"):
    ENABLED_OMICS.append("cnv")


def _omics_raw_input(wc):
    if wc.omics in ("mirna", "cnv"):
        # Raw mirna/cnv files are manually-fetched per-file GDC TSVs under
        # their own project.yaml source_data subdirectory; ancient() matches
        # preprocess_tcga's treatment of the same kind of directory --
        # manually-managed raw data shouldn't retrigger the rule on mtime
        # changes alone.
        key = "expression_dir" if wc.omics == "mirna" else "cnv_dir"
        return ancient(project_get("source_data", key))
    return A(_OMICS_RAW[wc.omics])

rule km_analysis:
    input:
        patient_strata_full = A("patient_strata_full"),
        survival_table       = A("survival_table"),
    output:
        km_internal      = A("km_internal"),
        km_internal_plot = A("km_internal_plot"),
        km_by_stage      = A("km_by_stage"),
        cox_adjusted     = A("cox_adjusted"),
    log:    log_path("stage_e/km_analysis")
    conda:  "../envs/r-survival.yaml"
    script: "../../scripts/05_validation/01_km_analysis.R"

rule time_roc:
    input:
        risk_scores_full = A("risk_scores_full"),
        survival_table   = A("survival_table"),
    output:
        time_roc_auc  = A("time_roc_auc"),
        time_roc_plot = A("time_roc_plot"),
    log:    log_path("stage_e/time_roc")
    conda:  "../envs/r-survival.yaml"
    script: "../../scripts/05_validation/02_time_roc.R"

rule calibration_dca_nomogram:
    input:
        multivariate_model_full = A("multivariate_model_full"),
        risk_scores_full        = A("risk_scores_full"),
        survival_table           = A("survival_table"),
    output:
        calibration_plot = A("calibration_plot"),
        calibration_stats = A("calibration_stats"),
        dca_plot          = A("dca_plot"),
        nomogram_plot     = A("nomogram_plot"),
    log:    log_path("stage_e/calibration_dca_nomogram")
    conda:  "../envs/r-survival.yaml"
    script: "../../scripts/05_validation/03_calibration_dca_nomogram.R"

# Built out 2026-08-13 for GSE44001 (previously a stop()-placeholder blocked
# on validation_cohorts being empty). Mirrors cgci_external_validation's
# 3-arm structure (fixed-beta weighted sum from multivariate_coefficients_
# full, PRIMARY; z-score-transfer; refit + 10-fold CV) -- same coefficient-
# reuse pattern, not predict(). Endpoint mismatch (OS train -> DFS here) and
# platform mismatch (RNA-seq VST train -> Illumina DASL log2 intensity here)
# are both real and reported in the script's output, not hidden.
rule geo_external_validation:
    input:
        multivariate_coefficients_full = A("multivariate_coefficients_full"),
        geo_counts               = A("geo_counts",   geo_acc="{geo_acc}"),
        geo_survival             = A("geo_survival", geo_acc="{geo_acc}"),
    output:
        geo_val_metrics      = A("geo_val_metrics",      geo_acc="{geo_acc}"),
        geo_val_coefficients = A("geo_val_coefficients", geo_acc="{geo_acc}"),
        geo_val_km           = A("geo_val_km",           geo_acc="{geo_acc}"),
        geo_val_roc          = A("geo_val_roc",          geo_acc="{geo_acc}"),
    log:    log_path("stage_e/geo_validation_{geo_acc}")
    conda:  "../envs/r-survival.yaml"
    script: "../../scripts/05_validation/04_geo_external_validation.R"

# Added 2026-08-13: TRUE external validation on CGCI-HTMCP-CC -- platform-
# AND endpoint-matched (bulk RNA-seq STAR-Counts, overall survival), unlike
# the GEO slot above which is still blocked on a microarray/PFS-only cohort
# being chosen. Applies multivariate_coefficients_full's own fitted betas
# (weighted sum, same reuse pattern as 07b_full_model_signature.R) to a
# freshly VST'd CGCI counts matrix built from manually-fetched raw STAR
# files (cgci_htmcp_dir) -- no refit for the primary arm. Clinical/OS
# (cgci_clinical_os) is a separate manually-fetched-then-cleaned artifact
# (scripts/00_clean_cgci_clinical_export.R, standalone, not a Snakemake
# rule) -- see config/paths.yaml's external_cgci group header for the full
# rationale and this cohort's limitations (HIV+ population, small n, short
# follow-up).
rule cgci_external_validation:
    input:
        multivariate_coefficients_full = A("multivariate_coefficients_full"),
        cgci_clinical_os                = A("cgci_clinical_os"),
        cgci_htmcp_dir                   = ancient(project_get("source_data", "cgci_htmcp_dir")),
    output:
        cgci_val_metrics      = A("cgci_val_metrics"),
        cgci_val_coefficients = A("cgci_val_coefficients"),
        cgci_val_km           = A("cgci_val_km"),
        cgci_val_roc          = A("cgci_val_roc"),
    log:       log_path("stage_e/cgci_external_validation")
    conda:     "../envs/r-deseq.yaml"
    resources: mem_mb=16000
    script:    "../../scripts/05_validation/14_cgci_external_validation.R"

# Repointed 2026-08-04: this rule previously read deg_results_sig +
# candidate_genes (the dropped pre-WGCNA DEG artifacts — see stage_c_discovery
# .smk / CLAUDE.md). It now depends on what actually exists: a High-vs-Low-
# risk limma DEG + GSEA (matching LactoMap_rerun's 06_pathway_enrichment.py,
# reimplemented natively in R rather than delegating to a Python subprocess —
# the reference's own .R file is a stub that shells out, exactly the kind of
# "outside the DAG" pattern this replica's data-acquisition policy already
# rejects for mutation/CNV/methylation), run on the batch-corrected VST matrix
# against patient_strata_full's risk_group labels (repointed 2026-08-11 to the
# canonical full-model strata). Built 2026-08-11. HALLMARK_* GSEA is soft-
# optional (msigdb_hallmark.gmt not yet manually fetched — see paths.yaml);
# CUSTOM_HYPOXIA/CUSTOM_LACTYLATION GSEA + GO/KEGG ORA run regardless.
#
# Moved ahead of multi_omics_validation/immune_infiltration 2026-08-11 (user
# request): limma DEG + functional enrichment now run first, and the other
# two genuinely depend on its output (see below), not just declared earlier.
rule pathway_enrichment:
    input:
        vst_batch_corrected = A("vst_batch_corrected"),
        patient_strata_full = A("patient_strata_full"),
        hypoxia_genes       = A("hypoxia_genes"),
        lactylation_genes   = A("lactylation_genes"),
    output:
        risk_deg_limma     = A("risk_deg_limma"),
        go_enrichment      = A("go_enrichment"),
        kegg_enrichment    = A("kegg_enrichment"),
        gsea_results       = A("gsea_results"),
        enrichment_dotplot = A("enrichment_dotplot"),
    log:    log_path("stage_e/pathway_enrichment")
    conda:  "../envs/r-enrichment.yaml"
    script: "../../scripts/05_validation/06_pathway_enrichment.R"

# Publication-oriented visualization of the transcriptome-wide
# High-vs-Low risk comparison. This rule consumes the already-generated
# pathway_enrichment artifacts and does not perform additional DEG/GSEA/ORA
# inference.
rule figure_3_transcriptome:
    input:
        risk_deg_limma = A("risk_deg_limma"),
        go_enrichment  = A("go_enrichment"),
        kegg_enrichment = A("kegg_enrichment"),
        gsea_results   = A("gsea_results"),
        vst_batch_corrected = A("vst_batch_corrected"),
        patient_strata_full = A("patient_strata_full"),
    output:
        figure_3_transcriptome = A("figure_3_transcriptome"),
    log:
        log_path("stage_e/figure_3_transcriptome")
    conda:
        "../envs/r-enrichment.yaml"
    resources:
        mem_mb=8000
    script:
        "../../scripts/05_validation/06b_figure3_transcriptome.R"

# Sequenced 2026-08-11: now runs AFTER pathway_enrichment and genuinely
# depends on it (risk_deg_limma + gsea_results are real inputs, not just
# ordering hints) -- the per-omics strata analysis is meant to check whether
# the risk-group DEG/enrichment genes themselves show mutation/CNV/methylation
# differences, mirroring the reference's later 08_cnv_analysis.R /
# 11_mutation_analysis.R / 13_methylation_analysis.R pattern of examining
# specific signature/DEG genes against each omics layer.
rule multi_omics_validation:
    input:
        patient_strata_full = A("patient_strata_full"),
        risk_scores_full    = A("risk_scores_full"),  # mirna branch: continuous risk-score correlation
        lasso_signature     = A("lasso_signature"),   # mirna branch: actual 13-gene signature (not hardcoded)
        omics_raw           = _omics_raw_input,
        risk_deg_limma      = A("risk_deg_limma"),
        gsea_results        = A("gsea_results"),
    output:
        omics_strata_table = A("omics_strata_table", omics="{omics}"),
        omics_strata_plot  = A("omics_strata_plot",  omics="{omics}"),
    log:       log_path("stage_e/multi_omics_{omics}")
    wildcard_constraints: omics="mutation|cnv|mirna"
    conda:     "../envs/r-tcga.yaml"
    resources: mem_mb=24000
    script:    "../../scripts/05_validation/07_multi_omics_validation.R"

# Added 2026-08-13: DEDICATED methylation rule, deliberately NOT part of the
# multi_omics_validation {omics} wildcard above -- see config/paths.yaml's
# `methylation` group and 11_methylation_analysis.R's header for why (its
# promoter-CpG DMP/signature-methylation/methylation-expression-correlation
# analysis doesn't fit that wildcard's single burden/DE-test contract).
# Reads project.yaml source_data.methylation_dir directly (ancient(), same
# manually-managed-raw-data treatment as cnv_dir/expression_dir) rather than
# a registry artifact -- no download rule exists or should for raw
# methylation data per this replica's data acquisition policy.
rule methylation_analysis:
    input:
        patient_strata_full = A("patient_strata_full"),
        vst_batch_corrected  = A("vst_batch_corrected"),
        lasso_signature      = A("lasso_signature"),
        methylation_dir      = ancient(project_get("source_data", "methylation_dir")),
    output:
        methylation_global         = A("methylation_global"),
        methylation_dmp             = A("methylation_dmp"),
        methylation_sig_genes       = A("methylation_sig_genes"),
        methylation_volcano         = A("methylation_volcano"),
        methylation_heatmap         = A("methylation_heatmap"),
        methylation_sig_genes_plot  = A("methylation_sig_genes_plot"),
        methylation_expression_corr = A("methylation_expression_corr"),
    log:       log_path("stage_e/methylation_analysis")
    conda:     "../envs/r-tcga.yaml"
    resources: mem_mb=24000
    script:    "../../scripts/05_validation/11_methylation_analysis.R"

# Added 2026-08-14, user-requested. READ-ONLY with respect to the canonical
# 13-gene risk model -- genomic validation layer only (TMB, spectrum,
# recurrent drivers + oncoplot, 13-gene mutation status, differential
# mutation, mutation-vs-risk-score, immune/APM genomic validation, focused
# metabolic/hypoxia/epigenetic mutation analysis). See the script header for
# the full 8-part plan. maftools already in r-tcga.yaml -- no env changes.
rule mutation_analysis:
    input:
        patient_strata_full            = A("patient_strata_full"),
        multivariate_coefficients_full = A("multivariate_coefficients_full"),
        apm_scores                       = A("apm_scores"),
        hypoxia_genes                      = A("hypoxia_genes"),
        lactylation_genes                    = A("lactylation_genes"),
        maf_dir                                = ancient(project_get("source_data", "maf_dir")),
    output:
        mutation_tmb                    = A("mutation_tmb"),
        mutation_tmb_test                 = A("mutation_tmb_test"),
        mutation_tmb_plot                   = A("mutation_tmb_plot"),
        mutation_spectrum                     = A("mutation_spectrum"),
        mutation_spectrum_plot                  = A("mutation_spectrum_plot"),
        mutation_recurrent_genes                  = A("mutation_recurrent_genes"),
        mutation_oncoplot                           = A("mutation_oncoplot"),
        mutation_signature13                          = A("mutation_signature13"),
        mutation_differential                           = A("mutation_differential"),
        mutation_riskscore_corr                           = A("mutation_riskscore_corr"),
        mutation_immune_apm                                 = A("mutation_immune_apm"),
        mutation_metabolic_epigenetic                         = A("mutation_metabolic_epigenetic"),
        mutation_validation_report                              = A("mutation_validation_report"),
    log:       log_path("stage_e/mutation_analysis")
    benchmark: bench_path("stage_e/mutation_analysis")
    conda:     "../envs/r-tcga.yaml"
    threads:   2
    resources: mem_mb=16000
    script:    "../../scripts/05_validation/12_mutation_analysis.R"

# Sequenced 2026-08-11: now runs AFTER multi_omics_validation and genuinely
# depends on it (all ENABLED_OMICS strata tables are real inputs) -- lets
# immune infiltration findings be read alongside mutation/CNV/mirna
# strata for the same patients, not computed in isolation.
# CAVEAT: if every omics module in project.yaml were ever disabled,
# ENABLED_OMICS would be empty and this dependency would vanish silently
# (expand() over an empty list) -- the ordering is only as real as at least
# one omics module staying enabled.
rule immune_infiltration:
    input:
        vst_batch_corrected  = A("vst_batch_corrected"),
        patient_strata_full  = A("patient_strata_full"),
        omics_strata_tables  = expand(A("omics_strata_table", omics="{omics}"), omics=ENABLED_OMICS),
    output:
        immune_cell_fractions   = A("immune_cell_fractions"),
        immune_ssgsea           = A("immune_ssgsea"),
        immune_group_comparison = A("immune_group_comparison"),
        estimate_scores         = A("estimate_scores"),
        immune_boxplot          = A("immune_boxplot"),
    log:       log_path("stage_e/immune_infiltration")
    conda:     "../envs/r-enrichment.yaml"
    threads:   4
    resources: mem_mb=16000
    script:    "../../scripts/05_validation/05_immune_infiltration.R"

# Added 2026-08-12 to close a reference gap: LactoMap_rerun's
# 06_estimate_immune_checkpoint.R (sections 6-10) tests 13 immune checkpoint
# genes against risk group -- pure VST expression, no acquisition blocker, so
# built as its own rule alongside immune_infiltration rather than left
# undone. Independent of ENABLED_OMICS/omics_strata_tables (doesn't need
# per-omics context the way immune_infiltration's cross-reference log does).
rule immune_checkpoint:
    input:
        vst_batch_corrected = A("vst_batch_corrected"),
        patient_strata_full = A("patient_strata_full"),
    output:
        checkpoint_expression = A("checkpoint_expression"),
        checkpoint_boxplot    = A("checkpoint_boxplot"),
    log:    log_path("stage_e/immune_checkpoint")
    conda:  "../envs/r-enrichment.yaml"
    script: "../../scripts/05_validation/08_immune_checkpoint.R"

# Added 2026-08-12 to close a second reference gap: LactoMap_rerun's
# 17_hypoxia_immune_correlation.R + 21_lactate_immune_analysis.R test whether
# the hypoxia/Warburg-lactate programme correlates with immune infiltration --
# the actual mechanistic test behind the "why is High-risk lymphocyte-
# depleted" question immune_infiltration's result raised. Genuinely depends
# on immune_infiltration's output (reads immune_ssgsea_scores.tsv directly,
# not just DAG ordering), so sequenced after it.
rule mechanism_immune_correlation:
    input:
        vst_batch_corrected = A("vst_batch_corrected"),
        patient_strata_full = A("patient_strata_full"),
        hypoxia_genes        = A("hypoxia_genes"),
        immune_ssgsea         = A("immune_ssgsea"),
    output:
        hypoxia_score                = A("hypoxia_score"),
        warburg_score                = A("warburg_score"),
        mechanism_immune_correlation = A("mechanism_immune_correlation"),
        mechanism_immune_plot        = A("mechanism_immune_plot"),
    log:    log_path("stage_e/mechanism_immune_correlation")
    conda:  "../envs/r-enrichment.yaml"
    script: "../../scripts/05_validation/09_mechanism_immune_correlation.R"

# Added 2026-08-13 to close a third reference gap: LactoMap_rerun's
# 18_tme_phenotype.R classifies samples into Inflamed/Excluded/Desert spatial
# immune phenotypes (CYT score x ESTIMATE ImmuneScore). Genuinely depends on
# immune_infiltration's estimate_scores/immune_ssgsea outputs, so sequenced
# after it. Uses r-survival (not r-enrichment): the only new capability this
# script needs beyond dplyr/tidyr/readr/ggplot2 (already in r-enrichment) is
# survival/survminer for the KM-by-phenotype figure -- none of r-enrichment's
# GSVA/clusterProfiler/msigdbr/stringdb packages are used, so running it under
# r-survival avoids bloating r-enrichment for one figure.
rule tme_phenotype:
    input:
        vst_batch_corrected = A("vst_batch_corrected"),
        patient_strata_full = A("patient_strata_full"),
        estimate_scores      = A("estimate_scores"),
        immune_ssgsea         = A("immune_ssgsea"),
        # Added 2026-08-13 for section 1c (CYT vs hypoxia/warburg correlation
        # tests) -- genuine new DAG edge from mechanism_immune_correlation.
        hypoxia_score          = A("hypoxia_score"),
        warburg_score          = A("warburg_score"),
    output:
        tme_phenotype          = A("tme_phenotype"),
        figure_8d_cytolytic_activity = A("figure_8d_cytolytic_activity"),
        figure_8e_tme_phenotype = A("figure_8e_tme_phenotype"),
        cyt_correlations       = A("cyt_correlations"),
    log:    log_path("stage_e/tme_phenotype")
    conda:  "../envs/r-survival.yaml"
    script: "../../scripts/05_validation/10_tme_phenotype.R"

# Added 2026-08-13, user-requested: TLS transcriptional-proxy analysis.
# Genuinely depends on tme_phenotype (CYT_score, tme_phenotype categories),
# estimate_scores (ImmuneScore/StromalScore), immune_ssgsea (cell types), and
# mechanism_immune_correlation's hypoxia_score/warburg_score -- all reused,
# nothing recomputed. Runs under r-enrichment (not r-survival): no
# Surv()/survfit() calls here, just dplyr/tidyr/readr/ggplot2 correlation
# work, same toolchain shape as mechanism_immune_correlation.
rule tls_analysis:
    input:
        vst_batch_corrected = A("vst_batch_corrected"),
        patient_strata_full = A("patient_strata_full"),
        immune_ssgsea         = A("immune_ssgsea"),
        estimate_scores       = A("estimate_scores"),
        tme_phenotype          = A("tme_phenotype"),
        hypoxia_score          = A("hypoxia_score"),
        warburg_score          = A("warburg_score"),
    output:
        tls_scores                       = A("tls_scores"),
        tls_group_comparison              = A("tls_group_comparison"),
        tls_risk_score_correlation        = A("tls_risk_score_correlation"),
        tls_immune_landscape_correlation  = A("tls_immune_landscape_correlation"),
        tls_mechanistic_correlation       = A("tls_mechanistic_correlation"),
        tls_phenotype_comparison          = A("tls_phenotype_comparison"),
        tls_boxplot                       = A("tls_boxplot"),
        tls_phenotype_plot                = A("tls_phenotype_plot"),
        tls_correlation_plot              = A("tls_correlation_plot"),
    log:    log_path("stage_e/tls_analysis")
    conda:  "../envs/r-enrichment.yaml"
    script: "../../scripts/05_validation/12_tls_analysis.R"

# Added 2026-08-13, closing a reference gap (20_apm_analysis.R): antigen
# presentation machinery (MHC-I/MHC-II/IFN-gamma) scores vs risk group,
# immune infiltration, and survival. Reuses patient_strata_full/
# immune_ssgsea entirely. Runs under r-survival (not r-enrichment): needs
# survival/survminer for the KM figure; the gene-expression and immune-
# correlation heatmaps use plain ggplot2 (geom_tile / bubble chart, same
# pattern as 11_methylation_analysis.R / 09_mechanism_immune_correlation.R)
# instead of the reference's ComplexHeatmap, so no env changes needed at all.
rule apm_analysis:
    input:
        vst_batch_corrected = A("vst_batch_corrected"),
        patient_strata_full = A("patient_strata_full"),
        immune_ssgsea         = A("immune_ssgsea"),
    output:
        apm_scores                = A("apm_scores"),
        apm_group_comparison       = A("apm_group_comparison"),
        apm_risk_score_correlation = A("apm_risk_score_correlation"),
        apm_immune_correlation     = A("apm_immune_correlation"),
        apm_violin                 = A("apm_violin"),
        apm_gene_heatmap           = A("apm_gene_heatmap"),
        apm_immune_corr_plot       = A("apm_immune_corr_plot"),
        apm_survival_plot          = A("apm_survival_plot"),
    log:    log_path("stage_e/apm_analysis")
    conda:  "../envs/r-survival.yaml"
    script: "../../scripts/05_validation/13_apm_analysis.R"

# Added 2026-08-13, user-requested: lactylation_associated_score (curated
# 21-gene panel, mean z-score) vs the complete established immune/TME
# correlate family. Pure dplyr/ggplot2 correlation work, same toolchain
# shape as tme_phenotype/apm_analysis -- no env changes needed.
rule lactylation_immune_correlation:
    input:
        vst_batch_corrected = A("vst_batch_corrected"),
        lactylation_genes    = A("lactylation_genes"),
        patient_strata_full  = A("patient_strata_full"),
        immune_ssgsea         = A("immune_ssgsea"),
        tme_phenotype          = A("tme_phenotype"),
        estimate_scores         = A("estimate_scores"),
        tls_scores               = A("tls_scores"),
        apm_scores                = A("apm_scores"),
        hypoxia_score              = A("hypoxia_score"),
        warburg_score               = A("warburg_score"),
    output:
        lactylation_scores               = A("lactylation_scores"),
        lactylation_group_comparison      = A("lactylation_group_comparison"),
        lactylation_immune_correlation    = A("lactylation_immune_correlation"),
        lactylation_boxplot                = A("lactylation_boxplot"),
        lactylation_correlation_plot        = A("lactylation_correlation_plot"),
    log:    log_path("stage_e/lactylation_immune_correlation")
    conda:  "../envs/r-survival.yaml"
    script: "../../scripts/05_validation/15_lactylation_immune_correlation.R"

rule validation_done:
    input:
        rules.km_analysis.output,
        rules.time_roc.output,
        rules.calibration_dca_nomogram.output,
        rules.pathway_enrichment.output,
        rules.figure_3_transcriptome.output,
        (rules.immune_infiltration.output if module_enabled("immune") else []),
        (rules.immune_checkpoint.output if module_enabled("immune") else []),
        (rules.mechanism_immune_correlation.output if module_enabled("immune") else []),
        (rules.tme_phenotype.output if module_enabled("immune") else []),
        (rules.tls_analysis.output if module_enabled("immune") else []),
        (rules.apm_analysis.output if module_enabled("immune") else []),
        (rules.lactylation_immune_correlation.output if module_enabled("immune") else []),
        (rules.methylation_analysis.output if module_enabled("methylation") else []),
        (rules.mutation_analysis.output if module_enabled("mutation") else []),
        (A_many("geo_val_metrics", GEO_COHORTS, "geo_acc")
         if module_enabled("external_validation") else []),
        (rules.cgci_external_validation.output if module_enabled("external_validation") else []),
        expand(A("omics_strata_table", omics="{omics}"), omics=ENABLED_OMICS),
    output: touch(checkpoint_flag("stage_e"))
