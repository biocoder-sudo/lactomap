# scRNA validation (GSE171894), layered on top of Stages A-F — see CLAUDE.md
# and config/paths.yaml's `scrna` artifact group header for the full
# rationale. Tier 1 (QC/norm/clustering -> annotation -> per-cell scoring),
# Tier 2 (subclustering, subtype metabolic/checkpoint profiling), and Tier 3
# (CellChat + its exhaustion-comparison follow-up, within-cell-type
# hypoxia/Warburg/lactylation coupling) are all built below. BayesPrism bulk
# deconvolution -- floated earlier as a possible Tier 3 addition -- was
# deliberately DROPPED (user decision, 2026-08-14), not deferred: this
# replica already has two independent bulk-level immune-composition readouts
# (ssGSEA in immune_infiltration, CIBERSORT alongside it) plus this stage's
# own single-cell-resolution results, so a third deconvolution method wasn't
# judged worth its cost (GitHub-only install, 30-90min runtime per the
# reference's own estimate). Not expected to resurface unless reopened.
# Gated behind module_enabled("scrna"), same precedent as
# mirna/methylation: the module toggle only flips true once raw data is
# manually fetched and confirmed on disk (data landed 2026-08-14, see
# project.yaml source_data.scrna_gse171894_dir).
#
# Unlike the reference (which runs all 8 07_scrna/*.R scripts standalone,
# outside Snakemake entirely), this replica wires the pipeline into the DAG
# properly, per this project's reproducibility-first mandate.

rule scrna_qc_clustering:
    input:
        scrna_gse171894_dir = ancient(project_get("source_data", "scrna_gse171894_dir")),
    output:
        scrna_seurat_qc      = A("scrna_seurat_qc"),
        scrna_qc_summary      = A("scrna_qc_summary"),
        scrna_qc_violin_raw    = A("scrna_qc_violin_raw"),
        scrna_qc_violin_filtered = A("scrna_qc_violin_filtered"),
        scrna_qc_scatter          = A("scrna_qc_scatter"),
        scrna_hvg_plot             = A("scrna_hvg_plot"),
        scrna_pca_elbow             = A("scrna_pca_elbow"),
        scrna_umap_clusters          = A("scrna_umap_clusters"),
    log:       log_path("stage_scrna/qc_clustering")
    benchmark: bench_path("stage_scrna/qc_clustering")
    conda:     "../envs/r-scrna.yaml"
    threads:   4
    resources: mem_mb=16000
    script:    "../../scripts/07_scrna/01_qc_normalization_clustering.R"

# SingleR (HumanPrimaryCellAtlasData + BlueprintEncodeData) fetches its
# reference panels from ExperimentHub on first use (network access needed
# once, cached after) -- see the script's header for why this is treated as
# a software/reference-database dependency, not "raw data" under this
# project's manual-fetch policy.
rule scrna_celltype_annotation:
    input:
        scrna_seurat_qc = A("scrna_seurat_qc"),
    output:
        scrna_seurat_annotated     = A("scrna_seurat_annotated"),
        scrna_celltype_counts       = A("scrna_celltype_counts"),
        scrna_umap_celltypes         = A("scrna_umap_celltypes"),
        scrna_markers_dotplot          = A("scrna_markers_dotplot"),
        scrna_singler_score_heatmap      = A("scrna_singler_score_heatmap"),
    log:       log_path("stage_scrna/celltype_annotation")
    benchmark: bench_path("stage_scrna/celltype_annotation")
    conda:     "../envs/r-scrna.yaml"
    threads:   4
    resources: mem_mb=16000
    script:    "../../scripts/07_scrna/02_celltype_annotation.R"

# Scores every annotated cell against the CANONICAL 13-gene signature
# (multivariate_coefficients_full, fixed coefficients, no refit) and the
# curated hypoxia/lactylation/Warburg/checkpoint panels -- see the script's
# header for the deliberate departure from the reference's hardcoded 3-gene
# toy signature, and the bulk-VST-vs-single-cell-LogNormalize scale caveat.
rule scrna_signature_scoring:
    input:
        scrna_seurat_annotated         = A("scrna_seurat_annotated"),
        multivariate_coefficients_full = A("multivariate_coefficients_full"),
        hypoxia_genes                    = A("hypoxia_genes"),
        lactylation_genes                  = A("lactylation_genes"),
    output:
        scrna_seurat_scored              = A("scrna_seurat_scored"),
        scrna_scores_percell               = A("scrna_scores_percell"),
        scrna_scores_by_celltype             = A("scrna_scores_by_celltype"),
        scrna_risk_score_umap                  = A("scrna_risk_score_umap"),
        scrna_hypoxia_score_umap                 = A("scrna_hypoxia_score_umap"),
        scrna_warburg_score_umap                   = A("scrna_warburg_score_umap"),
        scrna_lactylation_score_umap                 = A("scrna_lactylation_score_umap"),
        scrna_checkpoint_dotplot                       = A("scrna_checkpoint_dotplot"),
        scrna_scores_by_celltype_violin                  = A("scrna_scores_by_celltype_violin"),
    log:       log_path("stage_scrna/signature_scoring")
    benchmark: bench_path("stage_scrna/signature_scoring")
    conda:     "../envs/r-scrna.yaml"
    threads:   4
    resources: mem_mb=16000
    script:    "../../scripts/07_scrna/03_signature_scoring.R"

# Tier 2.1 -- re-clusters CD8_T/NK/Macrophage_Monocyte independently in their
# own HVG/PCA space, assigns functional subtypes via argmax UCell module
# score (no external reference database covers states like "exhausted CD8").
# See config/params.yaml scrna.subclustering and the script header.
rule scrna_subclustering:
    input:
        scrna_seurat_scored = A("scrna_seurat_scored"),
    output:
        scrna_subcluster_cd8         = A("scrna_subcluster_cd8"),
        scrna_subcluster_nk            = A("scrna_subcluster_nk"),
        scrna_subcluster_macrophage      = A("scrna_subcluster_macrophage"),
        scrna_subtype_counts               = A("scrna_subtype_counts"),
        scrna_subcluster_diag_cd8            = A("scrna_subcluster_diag_cd8"),
        scrna_subcluster_diag_nk               = A("scrna_subcluster_diag_nk"),
        scrna_subcluster_diag_macrophage         = A("scrna_subcluster_diag_macrophage"),
    log:       log_path("stage_scrna/subclustering")
    benchmark: bench_path("stage_scrna/subclustering")
    conda:     "../envs/r-scrna.yaml"
    threads:   4
    resources: mem_mb=16000
    script:    "../../scripts/07_scrna/04_subclustering.R"

# Tier 2.2 -- crosses Tier 2.1's functional subtype labels against Tier 1's
# per-cell scores to test 3 specific hypotheses (CD8 exhaustion, NK CD56
# state, myeloid M2-TAM), user-requested. See the script header for the
# hardcoded per-cluster robustness lookup (sourced from 04_subclustering.R's
# already-logged diagnostics, not re-derived).
rule scrna_subtype_metabolic_analysis:
    input:
        scrna_scores_percell        = A("scrna_scores_percell"),
        scrna_subcluster_cd8          = A("scrna_subcluster_cd8"),
        scrna_subcluster_nk             = A("scrna_subcluster_nk"),
        scrna_subcluster_macrophage       = A("scrna_subcluster_macrophage"),
    output:
        scrna_subtype_metabolic_scores = A("scrna_subtype_metabolic_scores"),
        scrna_subtype_metabolic_tests     = A("scrna_subtype_metabolic_tests"),
        scrna_subtype_metabolic_plot         = A("scrna_subtype_metabolic_plot"),
    log:       log_path("stage_scrna/subtype_metabolic_analysis")
    benchmark: bench_path("stage_scrna/subtype_metabolic_analysis")
    conda:     "../envs/r-scrna.yaml"
    threads:   2
    resources: mem_mb=8000
    script:    "../../scripts/07_scrna/05_subtype_metabolic_analysis.R"

# Tier 2.3 -- independent marker validation of the Exhausted_CD8 call,
# user-requested checkpoint before treating it as the key scRNA finding.
# 10/18 genes overlap with 04_subclustering.R's own subtype-defining panels
# (circular); the 8 genuinely new genes (TOX, CXCL13, GNLY, GZMH, GZMA,
# LTB, IL7R, MAL) are scored/tested separately. See the script header.
rule scrna_cd8_exhaustion_validation:
    input:
        scrna_subcluster_cd8 = A("scrna_subcluster_cd8"),
    output:
        scrna_cd8_validation_scores  = A("scrna_cd8_validation_scores"),
        scrna_cd8_validation_tests     = A("scrna_cd8_validation_tests"),
        scrna_cd8_validation_dotplot     = A("scrna_cd8_validation_dotplot"),
    log:       log_path("stage_scrna/cd8_exhaustion_validation")
    benchmark: bench_path("stage_scrna/cd8_exhaustion_validation")
    conda:     "../envs/r-scrna.yaml"
    threads:   2
    resources: mem_mb=8000
    script:    "../../scripts/07_scrna/06_cd8_exhaustion_validation.R"

# Tier 2.4 -- checkpoint localization (7 genes) + 13-gene signature activity
# across the now-validated CD8 subtypes, user-requested. Reuses meta.data
# already on scrna_subcluster_cd8 (risk_score_13gene + 6/7 checkpoint genes
# survive from Tier 1's subset()); only TOX is pulled fresh. See the script
# header for the "either answer is informative" framing on Part B.
rule scrna_cd8_checkpoint_signature_analysis:
    input:
        scrna_subcluster_cd8 = A("scrna_subcluster_cd8"),
    output:
        scrna_cd8_checkpoint_signature_scores = A("scrna_cd8_checkpoint_signature_scores"),
        scrna_cd8_checkpoint_signature_tests     = A("scrna_cd8_checkpoint_signature_tests"),
        scrna_cd8_checkpoint_dotplot                = A("scrna_cd8_checkpoint_dotplot"),
        scrna_cd8_signature_boxplot                    = A("scrna_cd8_signature_boxplot"),
    log:       log_path("stage_scrna/cd8_checkpoint_signature_analysis")
    benchmark: bench_path("stage_scrna/cd8_checkpoint_signature_analysis")
    conda:     "../envs/r-scrna.yaml"
    threads:   2
    resources: mem_mb=8000
    script:    "../../scripts/07_scrna/07_cd8_checkpoint_signature_analysis.R"

# Tier 3.1 -- CellChat, user-requested. Subtype-resolved communication
# groups (Naive/Effector/Exhausted_CD8, CD56bright/dim_NK, M1_like/M2_TAM
# where Tier 2.1 subclustered them; broader cell_type otherwise), NOT the
# reference's 11 lumped types -- see the script header for why, and for the
# Secreted-Signaling-only vs +Cell-Cell-Contact CellChatDB deviation.
# CellChat package itself installed via r-scrna.post-deploy.sh (GitHub-only,
# not on conda/bioconda) -- best-effort at the env level, but the script
# itself stops with an explicit error (not a placeholder) if that install
# didn't succeed, since there's no meaningful degraded output here.
rule scrna_cellchat_analysis:
    input:
        scrna_seurat_scored          = A("scrna_seurat_scored"),
        scrna_subcluster_cd8           = A("scrna_subcluster_cd8"),
        scrna_subcluster_nk              = A("scrna_subcluster_nk"),
        scrna_subcluster_macrophage        = A("scrna_subcluster_macrophage"),
    output:
        scrna_cellchat_obj                 = A("scrna_cellchat_obj"),
        scrna_cellchat_network_plot           = A("scrna_cellchat_network_plot"),
        scrna_cellchat_myeloid_cd8_bubble        = A("scrna_cellchat_myeloid_cd8_bubble"),
        scrna_cellchat_myeloid_cd8_table            = A("scrna_cellchat_myeloid_cd8_table"),
        scrna_cellchat_signaling_role_plot             = A("scrna_cellchat_signaling_role_plot"),
    log:       log_path("stage_scrna/cellchat_analysis")
    benchmark: bench_path("stage_scrna/cellchat_analysis")
    conda:     "../envs/r-scrna.yaml"
    threads:   4
    resources: mem_mb=24000, runtime=90
    script:    "../../scripts/07_scrna/08_cellchat_analysis.R"

# User-requested follow-up (2026-08-14): the significant-only interactions
# table above can't distinguish "significant only in Exhausted_CD8" from
# "significant everywhere but stronger toward Exhausted_CD8" -- reads
# cellchat@net$prob/$pval directly for 5 key L-R pairs across every
# sender/target combo, not just the significance-filtered subset. Reuses the
# already-computed cellchat_obj.rds -- no CellChat recomputation.
rule scrna_cellchat_exhaustion_comparison:
    input:
        scrna_cellchat_obj = rules.scrna_cellchat_analysis.output.scrna_cellchat_obj,
    output:
        scrna_cellchat_exhaustion_comparison      = A("scrna_cellchat_exhaustion_comparison"),
        scrna_cellchat_exhaustion_comparison_plot = A("scrna_cellchat_exhaustion_comparison_plot"),
    log:       log_path("stage_scrna/cellchat_exhaustion_comparison")
    conda:     "../envs/r-scrna.yaml"
    threads:   1
    resources: mem_mb=8000
    script:    "../../scripts/07_scrna/08b_cellchat_exhaustion_comparison.R"

# User-requested (2026-08-14): within-cell-type coupling of hypoxia/Warburg/
# lactylation UCell scores -- distinct from scrna_subtype_metabolic_analysis
# (between-population comparison). Reads scrna_scores_percell directly, no
# upstream recomputation -- see 09_metabolic_correlation.R header for the
# cell-level-vs-patient-level independence caveat.
rule scrna_metabolic_correlation:
    input:
        scrna_scores_percell        = A("scrna_scores_percell"),
        scrna_subcluster_cd8        = A("scrna_subcluster_cd8"),
        scrna_subcluster_nk         = A("scrna_subcluster_nk"),
        scrna_subcluster_macrophage = A("scrna_subcluster_macrophage"),
    output:
        scrna_metabolic_correlations               = A("scrna_metabolic_correlations"),
        scrna_metabolic_correlations_patient_aware  = A("scrna_metabolic_correlations_patient_aware"),
        scrna_metabolic_correlations_scatter        = A("scrna_metabolic_correlations_scatter"),
    log:       log_path("stage_scrna/metabolic_correlation")
    conda:     "../envs/r-scrna.yaml"
    threads:   1
    resources: mem_mb=8000
    script:    "../../scripts/07_scrna/09_metabolic_correlation.R"

rule scrna_done:
    input:
        rules.scrna_qc_clustering.output,
        rules.scrna_celltype_annotation.output,
        rules.scrna_signature_scoring.output,
        rules.scrna_subclustering.output,
        rules.scrna_subtype_metabolic_analysis.output,
        rules.scrna_cd8_exhaustion_validation.output,
        rules.scrna_cd8_checkpoint_signature_analysis.output,
        rules.scrna_cellchat_analysis.output,
        rules.scrna_cellchat_exhaustion_comparison.output,
        rules.scrna_metabolic_correlation.output,
    output: touch(checkpoint_flag("scrna"))
