# Stage A — data acquisition (TCGA multi-omics, GEO, gene sets).
# Source-data locations are read from project.yaml:source_data (soft-coded).
# Optional omics/GEO rules are gated by module flags via the aggregator target.
#
# NOTE: RNA-seq count assembly + barcode resolution is done inside the canonical
# Stage B rule (preprocess_tcga), which reads the STAR TSVs directly. The old
# download_tcga_cesc_rnaseq rule (scripts/01_data_acquisition/01_download_tcga_cesc.R)
# is therefore subsumed and retired to scripts/legacy/.
#
# Removed 2026-08-12: download_tcga_mutation, download_tcga_cnv,
# download_tcga_methylation, download_geo_cohort. All four pointed at scripts
# (02_download_mutation.R, 03_download_cnv.R, 04_download_methylation.R,
# 05_download_geo.R) that never existed and, per the data-acquisition policy,
# never should -- these were leftover skeleton rules from before that policy
# was locked in. They weren't harmless placeholders: the moment anything in
# the DAG actually needed mutation_maf/methylation_450k (immune_infiltration's
# omics_strata_tables, via ENABLED_OMICS), Snakemake tried to build the job
# and crashed on a missing script file. cnv already migrated off
# download_tcga_cnv/cnv_segments to the real source_data-dir pattern (see
# stage_e_validation.smk's _omics_raw_input); mutation/methylation stay
# unbuilt (project.yaml modules.mutation/methylation flipped back to false)
# until raw data is manually fetched and a real rule is built the same way.
# GEO is the same story (validation_cohorts is currently empty so this was
# dormant, not yet crashing) -- when GEO validation is picked up, its rule
# should read pre-fetched files from a source_data dir too, not "download".
# mutation_maf/cnv_segments/methylation_450k/geo_expr/geo_pdata stay defined
# in config/paths.yaml as documented-but-unbuilt artifacts (see their
# `description:` fields there) so the intended shape is still visible.

# lactylation_genes is purely literature-curated (hardcoded gene lists with
# PMIDs) — no raw-file input needed.
rule compile_lactylation_genes:
    output: lactylation_genes = A("lactylation_genes")
    log:    log_path("stage_a/compile_lactylation_genes")
    conda:  "../envs/r-enrichment.yaml"
    script: "../../scripts/01_data_acquisition/06_compile_lactylation_genes.R"

# hypoxia_genes combines three manually-fetched raw sources (see
# config/project.yaml source_data) — CLAUDE.md "Gene-set format nuance".
# msigdb_hallmark (the full 50-set Hallmark GMT, distinct from the
# hypoxia-only GMT consumed here) is still unfetched and not yet a rule.
rule compile_hypoxia_genes:
    input:
        buffa_gmt    = project_get("source_data", "hypoxia_buffa_gmt"),
        hallmark_gmt = project_get("source_data", "hypoxia_hallmark_gmt"),
        winter_ods   = project_get("source_data", "hypoxia_winter_ods"),
    output: hypoxia_genes = A("hypoxia_genes")
    log:    log_path("stage_a/compile_hypoxia_genes")
    conda:  "../envs/r-enrichment.yaml"
    script: "../../scripts/01_data_acquisition/06_compile_hypoxia_genes.R"

# mutation/cnv/methylation/GEO acquisition no longer appear here: all four
# are manually-fetched raw data with no download rule (see the removal note
# above) -- cnv's presence is instead enforced by multi_omics_validation
# reading data/raw/CNV_data directly, and mutation/methylation/GEO stay
# unbuilt until the same treatment.
rule acquisition_done:
    input:
        rules.compile_lactylation_genes.output,
        rules.compile_hypoxia_genes.output,
    output: touch(checkpoint_flag("stage_a"))
