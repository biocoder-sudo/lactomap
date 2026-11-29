## Stage E.7 — Multi-omics validation (mutation / CNV / methylation / miRNA).
##
## One parametrized script backs all four omics layers via the {omics}
## wildcard (see workflow/rules/stage_e_validation.smk's multi_omics_validation
## rule) -- a deliberate consolidation of LactoMap_rerun's four separate
## scripts (08_cnv_analysis.R / 11_mutation_analysis.R / 13_methylation_
## analysis.R / 09_mirna_analysis.R). Each branch checks whether that omics
## layer corroborates the risk-group split (patient_strata_full) using data
## the LASSO/Cox pipeline never saw.
##
## ---- mirna branch: IMPLEMENTED 2026-08-11, target list completed 2026-08-12 -
## Raw data landed as 307 *.mirbase21.mirnas.quantification.txt files under
## data/raw/miRNA_Profiling_Data/<file_uuid>/ (a dedicated subdirectory, not
## actually interspersed with the RNA-seq STAR TSVs as originally assumed
## when this branch was first written -- corrected 2026-08-12. Functionally
## harmless: list.files(..., recursive = TRUE) below finds them either way).
## What it does, mirroring LactoMap_rerun's 09_mirna_analysis.R but
## retargeted at this replica's actual signature:
##   1. Assemble a miRNA x sample RPM matrix; resolve file UUID -> TCGA sample
##      barcode via the GDC REST API (cached). Deliberately NOT shared code
##      with preprocess_tcga_cesc_complete.R's identical-looking resolution
##      step -- that script is a completed, checkpointed Stage B artifact,
##      and this replica avoids touching already-validated scripts without
##      cause. Also fixes a bug the reference had here: it derived the file
##      UUID from the filename (tools::file_path_sans_ext, wrong -- GDC
##      filenames aren't the UUID), where this uses the enclosing directory
##      name instead (basename(dirname(...))), the same approach
##      preprocess_tcga already uses correctly for RNA-seq.
##   2. Differential expression: High vs Low risk group (limma), against the
##      CANONICAL full-model strata (patient_strata_full / risk_scores_full),
##      not the reference's reduced 3-gene signature.
##   3. Known miRNA-target overlap for the signature genes. Originally scoped
##      to JUN/ALDOC only (the two LactoMap_rerun genes of its old 3-gene
##      CSRP2/ALDOC/JUN toy signature that carry over here) with the other 11
##      genes deliberately left uncurated rather than inventing evidence.
##      2026-08-12: researched all 11 remaining genes properly (miRTarBase /
##      TargetScan / PubMed, experimentally-validated interactions only, see
##      KNOWN_TARGETS below for citations) -- SCARB1, PFKFB3, and PVR got a
##      validated hit and were added; ISG20 got one validated hit but in a
##      non-cancer (influenza) context, added with that caveat; STC1's only
##      candidate was prediction-only (excluded); CAVIN3, IER3, CA12, PGM2,
##      DPYSL4, PAM had no findings of either kind (left out). Same verified-
##      citation standard as the lactylation gene set's per-PMID audit and the
##      Reader category's UNVERIFIED flag -- no fabricated evidence added.
##      Also fixed 2026-08-12: KNOWN_TARGETS previously used mature arm-
##      specific miRNA IDs (e.g. "hsa-miR-34a-5p") which never matched
##      anything, since GDC's mirnas.quantification.txt is precursor-level
##      ("hsa-mir-34a", lowercase, no arm suffix) -- this overlap check had
##      silently returned zero every run since it was written. Renamed to
##      precursor IDs, confirmed against a real downloaded file.
##   4. Spearman correlation of top DE miRNAs against the continuous risk
##      score.
## Also fixes a latent bug in the rule itself: boot$IN("omics_raw") would
## have hard-errored (self$meta() looks up "omics_raw" in the artifact
## registry, which it never was) -- switched to boot$IN_raw(), the same
## helper preprocess_tcga uses for its raw expression_dir/clinical_csv inputs.
##
## ---- cnv branch: IMPLEMENTED 2026-08-12 -------------------------------------
## Raw data: 898 usable *gene_level_copy_number*.tsv files (GDC ASCAT3 /
## ABSOLUTE-liftover / unsuffixed callers) under data/raw/CNV_data/<file_uuid>/,
## alongside ~1750 segment-level/legacy-SNP6/WGS files this branch ignores by
## filename pattern (only *.tsv files literally containing
## "gene_level_copy_number" are read -- also naturally excludes gdc-client's
## own *.tsv.parcel resume-metadata files, which don't end in .tsv).
## Mirrors LactoMap_rerun's 08_cnv_analysis.R, retargeted the same way the
## mirna branch was:
##   1. Resolve file UUID -> TCGA sample barcode via the GDC REST API
##      (cached separately from mirna's/RNA-seq's caches). Filter to Primary
##      Tumor samples in the cohort.
##   2. Caller-priority dedup per sample (ascat3 > absolute_liftover >
##      unsuffixed), identical priority order to the reference.
##   3. Global CNV burden (fraction of genome amplified/deleted/altered from
##      the diploid baseline) compared High-vs-Low risk (Wilcoxon) -- same
##      orthogonal-validation logic as the mirna DE test: does an independent
##      (DNA-level) layer also structure the risk groups.
##   4. Copy number of all 13 lasso_signature genes (not the reference's
##      3-gene CSRP2/ALDOC/JUN), per-gene Wilcoxon High-vs-Low + CN category
##      breakdown (deep deletion/deletion/neutral/gain/amplification).
## Output shape differs from the reference (which wrote 2 tables + 2 figures):
## consolidated into ONE long-format table (metric_type = "burden" or
## "signature_gene") and ONE headline figure (burden boxplot), matching the
## registry's one-table-one-plot-per-omics contract already established by
## the mirna branch.
##
## ---- mutation branch: STILL BLOCKED ------------------------------------------
## project.yaml.modules.mutation is false; mutation_maf raw data has not been
## manually fetched yet. Per this replica's data acquisition policy the user
## fetches and places that raw data by hand; this branch stays stubbed until
## it exists (cnv was in this same category until its raw data landed
## 2026-08-12 -- see cnv branch above).
##
## ---- methylation: MOVED OUT 2026-08-13 ---------------------------------------
## Raw data landed (data/raw/DNA_Methylation_data/, 303 HM450 beta-value
## files) and project.yaml.modules.methylation is now true, but methylation
## does NOT get a branch in this script -- it's handled by a wholly separate
## dedicated rule/script (scripts/05_validation/11_methylation_analysis.R),
## not this {omics} wildcard. Reason: the reference's methylation methodology
## (promoter-CpG DMP analysis via limma, signature-gene promoter methylation,
## methylation-expression correlation, 3 figures) is a genuinely different
## shape of analysis than the single burden/DE-test + one-plot contract this
## wildcard enforces for mirna/cnv -- forcing it into omics_strata_table/
## omics_strata_plot would lose most of what the reference's
## 13_methylation_analysis.R actually does. See config/paths.yaml's
## `methylation` artifact group and stage_e_validation.smk's
## methylation_analysis rule.
##
## Config: validation.mirna.{min_rpm, min_samples_with_rpm, padj_cutoff,
##         top_n_correlate}, validation.cnv.{amp_threshold, del_threshold,
##         neutral_cn, min_group_n} (config/params.yaml)
##
## Standalone : Rscript scripts/05_validation/07_multi_omics_validation.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> multi_omics_validation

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
  library(dplyr)
  library(readr)
  library(tibble)
  library(tidyr)
  library(limma)
  library(ggplot2)
  library(httr)
  library(jsonlite)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

omics <- if (!is.null(boot$sm)) boot$sm@wildcards$omics else "mirna"
log_msg("=== Stage E.7 — Multi-omics validation (omics = %s) ===", omics)

if (omics == "mutation") {
  stop(paste(
    "[stage_e/multi_omics_validation:mutation] Blocked: raw data not yet",
    "fetched. Fetch it manually per CLAUDE.md's data acquisition policy,",
    "then ask to build this branch.",
    sep = "\n"
  ))
} else if (!omics %in% c("mirna", "cnv")) {
  stop(sprintf(paste(
    "[stage_e/multi_omics_validation] Unexpected omics wildcard: '%s'.",
    "methylation should never reach this script -- it's handled by the",
    "dedicated methylation_analysis rule (11_methylation_analysis.R), not",
    "this {omics} wildcard. Check ENABLED_OMICS/_OMICS_RAW in",
    "stage_e_validation.smk if this fires."
  ), omics))
}

# ============================================================================
# Shared setup (both mirna and cnv branches need the cohort/signature and the
# same registry output pair)
# ============================================================================
strata_path <- boot$IN("patient_strata_full")
scores_path <- boot$IN("risk_scores_full")
lasso_path  <- boot$IN("lasso_signature")

debug_path <- if (omics == "mirna") {
  file.path(boot$root, boot$.project$source_data$expression_dir)
} else {
  file.path(boot$root, boot$.project$source_data$cnv_dir)
}
raw_dir <- boot$IN_raw("omics_raw", debug_path = debug_path)

strata_tbl_out  <- boot$OUT("omics_strata_table")
strata_plot_out <- boot$OUT("omics_strata_plot")

strata    <- read_tsv(strata_path, show_col_types = FALSE)
scores    <- read_tsv(scores_path, show_col_types = FALSE)
sig_genes <- read_tsv(lasso_path, show_col_types = FALSE)$gene
log_msg("Cohort: %d samples | signature: %d genes (%s)",
        nrow(strata), length(sig_genes), paste(sig_genes, collapse = ", "))

if (omics == "mirna") {

# ============================================================================
# mirna branch
# ============================================================================
min_rpm     <- boot$PAR("validation", "mirna", "min_rpm",              default = 1)
min_samples <- boot$PAR("validation", "mirna", "min_samples_with_rpm", default = 10)
padj_cut    <- boot$PAR("validation", "mirna", "padj_cutoff",          default = 0.05)
top_n_corr  <- boot$PAR("validation", "mirna", "top_n_correlate",      default = 20)

# ----------------------------------------------------------------------------
# 1. Assemble miRNA x sample RPM matrix
# ----------------------------------------------------------------------------
mirna_files <- list.files(
  raw_dir,
  pattern    = "\\.mirbase21\\.mirnas\\.quantification\\.txt$",
  full.names = TRUE, recursive = TRUE
)
if (length(mirna_files) == 0)
  stop("No miRNA quantification files found under ", raw_dir,
       " -- raw data is fetched manually, verify the GDC download is complete and placed there.")
log_msg("Found %d miRNA quantification files", length(mirna_files))

## GDC download structure: <file_uuid>/<filename>.txt (dir name = file UUID,
## same convention preprocess_tcga relies on for RNA-seq -- NOT the filename
## itself, which is a separate GDC-assigned string).
file_uuids <- basename(dirname(mirna_files))

## ---- 1a. Map file UUID -> TCGA sample barcode (GDC REST API, cached) ------
barcode_cache <- file.path(boot$root, "data", "raw", "omics", "mirna_barcode_map.rds")
dir.create(dirname(barcode_cache), recursive = TRUE, showWarnings = FALSE)

if (file.exists(barcode_cache)) {
  log_msg("Using cached miRNA barcode map: %s", barcode_cache)
  barcode_df <- readRDS(barcode_cache)
} else {
  log_msg("Querying GDC API for %d miRNA file UUIDs (batch size 300)...", length(file_uuids))
  batch_size <- 300L
  batches    <- split(file_uuids, ceiling(seq_along(file_uuids) / batch_size))

  barcode_lst <- lapply(seq_along(batches), function(i) {
    batch <- batches[[i]]
    log_msg("  GDC API batch %d / %d (%d UUIDs)", i, length(batches), length(batch))
    body <- list(
      filters = list(op      = "in",
                     content = list(field = "file_id", value = as.list(batch))),
      fields  = "file_id,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type",
      size    = length(batch)
    )
    resp <- httr::POST(
      "https://api.gdc.cancer.gov/files",
      body    = jsonlite::toJSON(body, auto_unbox = TRUE),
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
        patient_id  = cas$submitter_id,
        sample_id   = samp$submitter_id,
        sample_type = samp$sample_type %||% NA_character_,
        stringsAsFactors = FALSE
      )
    }))
  })

  barcode_df <- do.call(rbind, Filter(Negate(is.null), barcode_lst))
  saveRDS(barcode_df, barcode_cache)
  log_msg("miRNA barcode map cached (%d records): %s", nrow(barcode_df), barcode_cache)
}

file_id_map <- setNames(barcode_df$sample_id, barcode_df$file_uuid)

read_mirna_file <- function(fpath, fid) {
  sample_id <- file_id_map[[fid]]
  if (is.null(sample_id) || is.na(sample_id)) return(NULL)
  df <- tryCatch(read_tsv(fpath, show_col_types = FALSE, progress = FALSE), error = function(e) NULL)
  if (is.null(df) || !all(c("miRNA_ID", "reads_per_million_miRNA_mapped") %in% colnames(df))) return(NULL)
  df %>%
    select(miRNA_ID, rpm = reads_per_million_miRNA_mapped) %>%
    mutate(sample_id = sample_id)
}

mirna_list <- Map(read_mirna_file, mirna_files, file_uuids)
mirna_long <- bind_rows(mirna_list[!sapply(mirna_list, is.null)])
mirna_long <- mirna_long %>% filter(sample_id %in% strata$sample_id)
log_msg("Samples with resolved miRNA + cohort membership: %d", n_distinct(mirna_long$sample_id))
if (n_distinct(mirna_long$sample_id) == 0)
  stop("No miRNA samples overlap the cohort (patient_strata_full) -- check barcode resolution.")

mirna_wide <- mirna_long %>%
  pivot_wider(names_from = sample_id, values_from = rpm, values_fill = 0)
mirna_mat  <- as.matrix(mirna_wide[, -1])
rownames(mirna_mat) <- mirna_wide$miRNA_ID
log_msg("miRNA matrix: %d miRNAs x %d samples", nrow(mirna_mat), ncol(mirna_mat))

# ----------------------------------------------------------------------------
# 2. Filter low-expression miRNAs, log2 transform
# ----------------------------------------------------------------------------
keep      <- rowSums(mirna_mat > min_rpm) >= min_samples
mirna_mat <- mirna_mat[keep, , drop = FALSE]
log_msg("After expression filter (RPM>%s in >=%d samples): %d miRNAs",
        min_rpm, min_samples, nrow(mirna_mat))
if (nrow(mirna_mat) == 0)
  stop("No miRNAs survived the expression filter -- check min_rpm/min_samples_with_rpm.")
mirna_log <- log2(mirna_mat + 0.1)

# ----------------------------------------------------------------------------
# 3. Differential expression: High vs Low risk (limma)
# ----------------------------------------------------------------------------
common     <- intersect(colnames(mirna_log), strata$sample_id)
mirna_use  <- mirna_log[, common, drop = FALSE]
strata_use <- strata %>% filter(sample_id %in% common) %>% arrange(match(sample_id, common))
log_msg("Samples with both miRNA and risk-group label: %d", length(common))

group  <- factor(strata_use$risk_group, levels = c("Low", "High"))
design <- model.matrix(~ group)
fit    <- eBayes(lmFit(mirna_use, design), trend = TRUE)

tt <- topTable(fit, coef = "groupHigh", number = Inf, sort.by = "P") %>%
  rownames_to_column("miRNA_ID") %>%
  rename(pval = P.Value, padj = adj.P.Val)

n_sig <- sum(tt$padj < padj_cut, na.rm = TRUE)
log_msg("DE miRNAs (padj<%.2f): %d", padj_cut, n_sig)
for (i in seq_len(min(10, n_sig))) {
  r   <- (tt %>% filter(padj < padj_cut) %>% arrange(padj))[i, ]
  dir <- ifelse(r$logFC > 0, "up in High-risk", "up in Low-risk")
  log_msg("  %s  log2FC=%+.2f  padj=%.4g  (%s)", r$miRNA_ID, r$logFC, r$padj, dir)
}

# ----------------------------------------------------------------------------
# 4. Known-target overlap -- ONLY for signature genes with a verified list
# ----------------------------------------------------------------------------
## Researched 2026-08-12 for every gene in the 13-gene lasso_signature (not
## just ALDOC/JUN): searched miRTarBase/TargetScan/PubMed for experimentally-
## validated (reporter assay / western blot / knockdown, NOT prediction-only)
## miRNA regulators of CAVIN3, ISG20, STC1, SCARB1, IER3, CA12, PGM2, PVR,
## DPYSL4, PFKFB3, PAM. Result: 4 more genes got a validated hit (SCARB1,
## PFKFB3, PVR, ISG20, added below with PMIDs); CAVIN3, IER3, CA12, PGM2,
## DPYSL4, PAM had zero validated (or even strong predicted) hits after
## multiple search angles each -- left OUT of this list entirely rather than
## filled with anything, same standard as before. STC1's only candidate
## (miR-146b-5p, PMID 32037949) is TargetScan-prediction + expression-
## correlation only, no luciferase validation on full-text check -- also
## excluded on the same "validated only" rule.
##
## ID FORMAT FIX (2026-08-12): the previous ALDOC/JUN entries used mature
## arm-specific names (e.g. "hsa-miR-34a-5p"), but GDC's own
## mirbase21.mirnas.quantification.txt (what mirna_mat's rownames actually
## are) is quantified at the PRECURSOR/hairpin level -- lowercase "mir", no
## -5p/-3p suffix (e.g. "hsa-mir-34a"), confirmed directly against a
## downloaded file. The old names never matched anything in intersect() below
## (case AND suffix both wrong), so this overlap check silently returned zero
## every run since it was written. Renamed to precursor IDs here; multi-locus
## families (>1 genomic hairpin producing the same mature miRNA) are expanded
## to every locus actually present in the GDC files (e.g. hsa-mir-7-1/-2/-3
## for miR-7-5p, hsa-mir-16-1/-2 for miR-16-5p) -- also confirmed against a
## downloaded file, not assumed. This does lose arm-level resolution (a
## precursor's -5p and -3p arms can't be told apart at this quantification
## level), which is a real limitation of GDC's mirnas.quantification.txt,
## not something fixable in this script.
KNOWN_TARGETS <- list(
  JUN    = c("hsa-mir-34a", "hsa-mir-34c", "hsa-mir-222", "hsa-mir-221",
             "hsa-mir-155", "hsa-mir-200a", "hsa-mir-146a",
             "hsa-mir-7-1", "hsa-mir-7-2", "hsa-mir-7-3"),
  ALDOC  = c("hsa-mir-16-1", "hsa-mir-16-2", "hsa-mir-103a-1", "hsa-mir-103a-2",
             "hsa-mir-107", "hsa-mir-122", "hsa-mir-155",
             "hsa-mir-26a-1", "hsa-mir-26a-2"),
  # PMID 23572553 (rat/human hepatocytes + macrophages; represses SR-BI-
  # mediated HDL-cholesterol uptake) + PMID 23045399 (steroidogenic cells;
  # represses SR-BI-mediated lipoprotein-supported steroidogenesis) -- both
  # 3'UTR luciferase (WT/mut), both PMIDs confirmed directly against PubMed.
  SCARB1 = c("hsa-mir-96", "hsa-mir-185", "hsa-mir-223",
             "hsa-mir-125a", "hsa-mir-455"),
  # PMID 31410981 (prostate cancer, PC3/DU145) + PMID 32990355 (colorectal
  # cancer, chemoresistance/glycolysis) -- independently replicated in two
  # cancer types, both 3'UTR luciferase WT/mut. Directly hypoxia/Warburg-
  # relevant given PFKFB3's own role as a glycolysis regulator.
  PFKFB3 = c("hsa-mir-488"),
  # PMID 37565582 (lung adenocarcinoma), pmirGLO dual-luciferase, full-length
  # 3'UTR.
  PVR    = c("hsa-mir-326"),
  # PMID 29899085, 3'UTR luciferase (short + mutant reporter) -- but studied
  # in influenza A infection, not cancer. Kept because the direct interaction
  # itself is experimentally real, but the biological context doesn't
  # transfer cleanly to this cohort -- flag this caveat wherever this result
  # is reported, don't imply a cancer-specific mechanism.
  ISG20  = c("hsa-mir-326")
)
curated   <- intersect(sig_genes, names(KNOWN_TARGETS))
uncurated <- setdiff(sig_genes, names(KNOWN_TARGETS))
log_msg("Known-target overlap checked for: %s", paste(curated, collapse = ", "))
log_msg("NOT curated (no verified miRNA-target list in this replica -- needs manual curation, not invented): %s",
        paste(uncurated, collapse = ", "))

de_mirnas   <- tt$miRNA_ID[!is.na(tt$padj) & tt$padj < padj_cut]
target_hits <- bind_rows(lapply(curated, function(g) {
  hits <- intersect(KNOWN_TARGETS[[g]], de_mirnas)
  log_msg("  %s: %d/%d known regulator miRNAs are DE (%s)", g, length(hits),
          length(KNOWN_TARGETS[[g]]), if (length(hits) > 0) paste(hits, collapse = ", ") else "none")
  tibble(gene = g, n_known_targets = length(KNOWN_TARGETS[[g]]),
         n_de_targets = length(hits), de_target_mirnas = paste(hits, collapse = ";"))
}))

# ----------------------------------------------------------------------------
# 5. Correlate top DE miRNAs with the continuous risk score
# ----------------------------------------------------------------------------
scores_use <- scores %>% filter(sample_id %in% common) %>% arrange(match(sample_id, common))
top_mirnas <- head(tt$miRNA_ID, top_n_corr)

corr_df <- bind_rows(lapply(top_mirnas, function(m) {
  r <- suppressWarnings(cor.test(as.numeric(mirna_use[m, scores_use$sample_id]),
                                  scores_use$risk_score, method = "spearman"))
  tibble(miRNA_ID = m, rho_risk_score = unname(r$estimate), p_risk_score = r$p.value)
}))
log_msg("Top-%d DE miRNAs correlated against continuous risk score (Spearman)", length(top_mirnas))

tt <- tt %>% left_join(corr_df, by = "miRNA_ID")

# ----------------------------------------------------------------------------
# 6. Write outputs (registry's two-artifact-per-omics contract: one strata
#    table, one overview plot -- the DE table itself IS the mirna "strata"
#    table, since strata membership is exactly what it's tested against)
# ----------------------------------------------------------------------------
write_tsv(tt, strata_tbl_out)
log_msg("miRNA DE / risk-score strata table -> %s", strata_tbl_out)

tt_plot <- tt %>%
  mutate(
    sig       = !is.na(padj) & padj < padj_cut,
    direction = case_when(
      sig & logFC > 0 ~ "Up (High-risk)",
      sig & logFC < 0 ~ "Down (High-risk)",
      TRUE             ~ "NS"
    )
  )

p_vol <- ggplot(tt_plot, aes(x = logFC, y = -log10(pval), color = direction)) +
  geom_point(alpha = 0.6, size = 1.8) +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c(
    "Up (High-risk)"   = "#D55E00",
    "Down (High-risk)" = "#0072B2",
    "NS"               = "grey60"
  )) +
  labs(
    title    = "Differential miRNA Expression: High vs Low Risk",
    subtitle = sprintf("%d-gene signature (full model) | TCGA-CESC", length(sig_genes)),
    x        = expression(log[2]~"Fold Change (High/Low)"),
    y        = expression(-log[10]~"(p-value)"),
    color    = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(legend.position = "top")

ggsave(strata_plot_out, p_vol, width = 7, height = 5.5)
log_msg("miRNA volcano plot -> %s", strata_plot_out)

} else if (omics == "cnv") {

# ============================================================================
# cnv branch
# ============================================================================
amp_thr     <- boot$PAR("validation", "cnv", "amp_threshold", default = 3)
del_thr     <- boot$PAR("validation", "cnv", "del_threshold", default = 1.5)
neutral_cn  <- boot$PAR("validation", "cnv", "neutral_cn",    default = 2)
min_group_n <- as.integer(boot$PAR("validation", "cnv", "min_group_n", default = 3))

# ----------------------------------------------------------------------------
# 1. Locate gene-level copy number files
# ----------------------------------------------------------------------------
## Matches only *.tsv files whose name contains "gene_level_copy_number" --
## excludes the ~1750 segment-level/legacy-SNP6/WGS files that share
## data/raw/CNV_data/ (this manifest deliberately wasn't filtered before
## download, see workflow history) AND excludes gdc-client's own
## *.tsv.parcel resume-metadata files (they don't end in .tsv).
cnv_files <- list.files(
  raw_dir,
  pattern    = "gene_level_copy_number.*\\.tsv$",
  full.names = TRUE, recursive = TRUE
)
if (length(cnv_files) == 0)
  stop("No gene-level copy number files found under ", raw_dir,
       " -- raw data is fetched manually, verify the GDC download is complete and placed there.")
log_msg("Found %d gene-level copy number files (all callers, before dedup)", length(cnv_files))

## GDC download structure: <file_uuid>/<filename>.tsv (dir name = file UUID).
file_uuids <- basename(dirname(cnv_files))

# ----------------------------------------------------------------------------
# 1a. Map file UUID -> TCGA sample barcode (GDC REST API, cached)
# ----------------------------------------------------------------------------
barcode_cache <- file.path(boot$root, "data", "raw", "omics", "cnv_barcode_map.rds")
dir.create(dirname(barcode_cache), recursive = TRUE, showWarnings = FALSE)

if (file.exists(barcode_cache)) {
  log_msg("Using cached CNV barcode map: %s", barcode_cache)
  barcode_df <- readRDS(barcode_cache)
} else {
  log_msg("Querying GDC API for %d CNV file UUIDs (batch size 300)...", length(file_uuids))
  batch_size <- 300L
  batches    <- split(file_uuids, ceiling(seq_along(file_uuids) / batch_size))

  barcode_lst <- lapply(seq_along(batches), function(i) {
    batch <- batches[[i]]
    log_msg("  GDC API batch %d / %d (%d UUIDs)", i, length(batches), length(batch))
    body <- list(
      filters = list(op      = "in",
                     content = list(field = "file_id", value = as.list(batch))),
      fields  = "file_id,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type",
      size    = length(batch)
    )
    resp <- httr::POST(
      "https://api.gdc.cancer.gov/files",
      body    = jsonlite::toJSON(body, auto_unbox = TRUE),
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
        patient_id  = cas$submitter_id,
        sample_id   = samp$submitter_id,
        sample_type = samp$sample_type %||% NA_character_,
        stringsAsFactors = FALSE
      )
    }))
  })

  barcode_df <- do.call(rbind, Filter(Negate(is.null), barcode_lst))
  saveRDS(barcode_df, barcode_cache)
  log_msg("CNV barcode map cached (%d records): %s", nrow(barcode_df), barcode_cache)
}

# ----------------------------------------------------------------------------
# 1b. Caller-priority dedup: ascat3 > absolute_liftover > unsuffixed
#     (identical priority order to LactoMap_rerun's 08_cnv_analysis.R)
# ----------------------------------------------------------------------------
file_df <- tibble(path = cnv_files, file_uuid = file_uuids) %>%
  mutate(caller_priority = case_when(
    grepl("ascat3",   basename(path)) ~ 1L,
    grepl("absolute", basename(path)) ~ 2L,
    TRUE                              ~ 3L
  )) %>%
  left_join(barcode_df, by = "file_uuid") %>%
  filter(!is.na(sample_id), sample_type == "Primary Tumor",
         sample_id %in% strata$sample_id) %>%
  group_by(sample_id) %>%
  slice_min(caller_priority, n = 1, with_ties = FALSE) %>%
  ungroup()
log_msg("CNV files resolved to cohort samples (one per sample, caller-priority dedup): %d", nrow(file_df))
if (nrow(file_df) == 0)
  stop("No CNV files resolved to cohort samples -- check barcode resolution / sample_type filter.")

# ----------------------------------------------------------------------------
# 1c. Read selected files, assemble long table
# ----------------------------------------------------------------------------
read_cnv_file <- function(fpath, sample_id) {
  df <- tryCatch(read_tsv(fpath, show_col_types = FALSE, progress = FALSE), error = function(e) NULL)
  if (is.null(df) || !all(c("gene_name", "copy_number") %in% colnames(df))) return(NULL)
  df %>%
    filter(!is.na(copy_number), gene_name != "") %>%
    select(gene_name, copy_number) %>%
    mutate(sample_id = sample_id)
}

cnv_list <- Map(read_cnv_file, file_df$path, file_df$sample_id)
cnv_long <- bind_rows(cnv_list[!sapply(cnv_list, is.null)])
log_msg("CNV long table: %d rows (%d genes x %d samples)",
        nrow(cnv_long), n_distinct(cnv_long$gene_name), n_distinct(cnv_long$sample_id))
if (n_distinct(cnv_long$sample_id) == 0)
  stop("No CNV samples overlap the cohort after file reads -- check file parsing.")

# ----------------------------------------------------------------------------
# 2. Global CNV burden per sample, tested High vs Low risk (Wilcoxon)
# ----------------------------------------------------------------------------
burden <- cnv_long %>%
  group_by(sample_id) %>%
  summarise(
    n_genes      = n(),
    n_altered    = sum(copy_number != neutral_cn, na.rm = TRUE),
    n_amp        = sum(copy_number > amp_thr,      na.rm = TRUE),
    n_del        = sum(copy_number < del_thr,       na.rm = TRUE),
    frac_altered = n_altered / n_genes,
    frac_amp     = n_amp     / n_genes,
    frac_del     = n_del     / n_genes,
    .groups = "drop"
  ) %>%
  left_join(strata %>% select(sample_id, risk_group), by = "sample_id")
log_msg("CNV burden table: %d samples (High=%d, Low=%d)", nrow(burden),
        sum(burden$risk_group == "High", na.rm = TRUE), sum(burden$risk_group == "Low", na.rm = TRUE))

test_burden <- function(x, group, label) {
  hi <- x[group == "High" & !is.na(group)]
  lo <- x[group == "Low"  & !is.na(group)]
  if (length(hi) < min_group_n || length(lo) < min_group_n) return(NULL)
  wt <- wilcox.test(hi, lo, exact = FALSE)
  log_msg("  %s: High=%.4f  Low=%.4f  W=%.0f  p=%.4g", label,
          mean(hi, na.rm = TRUE), mean(lo, na.rm = TRUE), wt$statistic, wt$p.value)
  tibble(metric_type = "burden", metric = label,
         n_High = length(hi), n_Low = length(lo),
         mean_High = mean(hi, na.rm = TRUE), mean_Low = mean(lo, na.rm = TRUE),
         wilcoxon_W = unname(wt$statistic), pval = wt$p.value,
         pct_deep_deletion = NA_real_, pct_deletion = NA_real_,
         pct_neutral = NA_real_, pct_gain = NA_real_, pct_amplification = NA_real_)
}

log_msg("=== CNV Burden Tests (High vs Low risk) ===")
burden_results <- bind_rows(
  test_burden(burden$frac_altered, burden$risk_group, "frac_altered"),
  test_burden(burden$frac_amp,     burden$risk_group, "frac_amp"),
  test_burden(burden$frac_del,     burden$risk_group, "frac_del")
)

# ----------------------------------------------------------------------------
# 3. Copy number of all 13 signature genes, tested High vs Low risk
# ----------------------------------------------------------------------------
log_msg("Extracting copy numbers for %d signature genes: %s",
        length(sig_genes), paste(sig_genes, collapse = ", "))

sig_cn <- cnv_long %>%
  filter(gene_name %in% sig_genes) %>%
  left_join(strata %>% select(sample_id, risk_group), by = "sample_id") %>%
  mutate(cn_category = case_when(
    copy_number < 1       ~ "Deep deletion",
    copy_number < del_thr ~ "Deletion",
    copy_number < 2.5     ~ "Neutral",
    copy_number < 4       ~ "Gain",
    TRUE                  ~ "Amplification"
  ))

gene_results <- bind_rows(lapply(sig_genes, function(g) {
  df <- sig_cn %>% filter(gene_name == g)
  hi <- df$copy_number[df$risk_group == "High"]
  lo <- df$copy_number[df$risk_group == "Low"]
  if (length(hi) < min_group_n || length(lo) < min_group_n) {
    log_msg("  %s: insufficient samples (High=%d, Low=%d) -- skipped", g, length(hi), length(lo))
    return(tibble(
      metric_type = "signature_gene", metric = g,
      n_High = length(hi), n_Low = length(lo),
      mean_High = if (length(hi) > 0) mean(hi, na.rm = TRUE) else NA_real_,
      mean_Low  = if (length(lo) > 0) mean(lo, na.rm = TRUE) else NA_real_,
      wilcoxon_W = NA_real_, pval = NA_real_,
      pct_deep_deletion = NA_real_, pct_deletion = NA_real_,
      pct_neutral = NA_real_, pct_gain = NA_real_, pct_amplification = NA_real_
    ))
  }
  wt <- wilcox.test(hi, lo, exact = FALSE)
  log_msg("  %s: High=%.2f (n=%d)  Low=%.2f (n=%d)  p=%.4g",
          g, mean(hi, na.rm = TRUE), length(hi), mean(lo, na.rm = TRUE), length(lo), wt$p.value)
  cats <- df %>% filter(!is.na(risk_group)) %>% count(cn_category) %>%
    mutate(pct = 100 * n / sum(n))
  pct_of <- function(cat) { v <- cats$pct[cats$cn_category == cat]; if (length(v)) v else 0 }
  tibble(
    metric_type = "signature_gene", metric = g,
    n_High = length(hi), n_Low = length(lo),
    mean_High = mean(hi, na.rm = TRUE), mean_Low = mean(lo, na.rm = TRUE),
    wilcoxon_W = unname(wt$statistic), pval = wt$p.value,
    pct_deep_deletion = pct_of("Deep deletion"), pct_deletion = pct_of("Deletion"),
    pct_neutral = pct_of("Neutral"), pct_gain = pct_of("Gain"),
    pct_amplification = pct_of("Amplification")
  )
}))

# ----------------------------------------------------------------------------
# 4. Write outputs (registry's two-artifact-per-omics contract: one long-
#    format table combining burden + per-gene rows, one headline burden plot
#    -- consolidated from the reference's 2 tables/2 figures, same
#    consolidation the mirna branch already applied)
# ----------------------------------------------------------------------------
cnv_tbl <- bind_rows(burden_results, gene_results)
write_tsv(cnv_tbl, strata_tbl_out)
log_msg("CNV burden + signature-gene table -> %s", strata_tbl_out)

burden_long <- burden %>%
  filter(!is.na(risk_group)) %>%
  select(sample_id, risk_group, frac_altered, frac_amp, frac_del) %>%
  pivot_longer(c(frac_altered, frac_amp, frac_del), names_to = "metric", values_to = "value") %>%
  mutate(metric = recode(metric,
    frac_altered = "Fraction Altered", frac_amp = "Fraction Amplified", frac_del = "Fraction Deleted"))

p_burden <- ggplot(burden_long, aes(x = risk_group, y = value, fill = risk_group)) +
  geom_boxplot(alpha = 0.7, outlier.size = 1, outlier.alpha = 0.4) +
  facet_wrap(~metric, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("High" = "#D55E00", "Low" = "#0072B2")) +
  labs(
    title    = "Global CNV Burden by Risk Group",
    subtitle = sprintf("%d-gene signature (full model) | TCGA-CESC", length(sig_genes)),
    x = "Risk Group", y = "Fraction of Genome", fill = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(face = "bold"))

ggsave(strata_plot_out, p_burden, width = 9, height = 4.5)
log_msg("CNV burden boxplot -> %s", strata_plot_out)

}

log_msg("=== Stage E.7 (%s) COMPLETE ===", omics)
boot$finalize()
