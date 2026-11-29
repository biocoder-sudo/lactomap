# Stage C — candidate discovery (curated filter, WGCNA, hub genes).
#
# NOTE: the reference's pre-WGCNA DEG step (deg_analysis) is deliberately
# dropped — decided 2026-08-04, see config/paths.yaml "discovery" group header
# and CLAUDE.md. WGCNA and the actual modeling pool (biology_pool) never
# depended on it. A High-vs-Low-risk DEG is planned for Stage E instead.

# WGCNA computes the network, module table, soft-threshold + dendrogram plots,
# AND the module-trait correlation + heatmap (all in one script — the separate
# module_trait / hub_genes scripts were unimplemented stubs, now in legacy/).
rule wgcna:
    input:
        vst_batch_corrected = A("vst_batch_corrected"),
        vst_metadata        = A("vst_metadata"),
    output:
        wgcna_network              = A("wgcna_network"),
        wgcna_modules              = A("wgcna_modules"),
        wgcna_module_trait         = A("wgcna_module_trait"),
        wgcna_soft_threshold       = A("wgcna_soft_threshold"),
        wgcna_dendrogram           = A("wgcna_dendrogram"),
        wgcna_module_trait_heatmap = A("wgcna_module_trait_heatmap"),
    log:       log_path("stage_c/wgcna")
    conda:     "../envs/r-wgcna.yaml"
    threads:   8
    resources: mem_mb=32000, runtime=240
    script:    "../../scripts/03_candidate_discovery/03_wgcna.R"

rule curated_gene_filter:
    input:
        hypoxia_genes     = A("hypoxia_genes"),
        lactylation_genes = A("lactylation_genes"),
        wgcna_modules     = A("wgcna_modules"),
    output:
        biology_pool              = A("biology_pool"),
        curated_overlap_venn      = A("curated_overlap_venn"),
        candidate_summary_barplot = A("candidate_summary_barplot"),
    log:    log_path("stage_c/curated_gene_filter")
    conda:  "../envs/r-enrichment.yaml"
    script: "../../scripts/03_candidate_discovery/02_curated_gene_filter.R"

rule discovery_done:
    input:
        rules.wgcna.output,
        rules.curated_gene_filter.output,
    output: touch(checkpoint_flag("stage_c"))
