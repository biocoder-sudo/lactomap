## =============================================================================
## LactoMap — Stage B: Complete TCGA-CESC Preprocessing (canonical, single script)
## =============================================================================
##
## Cohort  : TCGA-CESC (Cervical Squamous Cell Carcinoma and Endocervical
##           Adenocarcinoma)
## Data    : STAR-aligned RNA-seq unstranded counts (GDC) + GDC clinical export
## Endpoint: Overall survival (OS)
##
## This is the SOLE Stage B transcriptome-preprocessing script — it performs
## every step end to end (no separate normalize_counts pass). Adapted from
## LactoMap_rerun's scripts/02_preprocessing/preprocess_tcga_cesc_complete.R,
## merged with the vst_metadata step that reference project only produced via
## a second, separately-run script (04_normalize_counts.R). See CLAUDE.md
## ("Build & execution workflow") for why this consolidation happened.
##
## Pipeline steps:
##   1. Assemble count matrix from per-sample STAR TSVs; map file UUIDs to
##      TCGA barcodes (GDC REST API, cached)
##   2. Gene ID cleaning: protein-coding only, symbol mapping, duplicate collapse
##   3. Sample QC: primary tumor, clinical intersection, one-per-patient,
##      survival validity, minimum follow-up, essential covariate completeness
##   4. Gene expression filter: count >= min_count in >= min_samples_with_count
##   5. Outlier detection: PCA on top-N variable genes, Mahalanobis distance
##      with chi-squared threshold
##   6. Attach clinical covariates to colData
##   7. VST/rlog normalization (DESeq2, intercept-only design) + sample metadata
##   8. Survival table construction
##   9. Save all outputs + audit logs
##
## All thresholds come from config/params.yaml (`preprocessing:` block) — never
## hardcoded here. All paths come from the artifact registry (config/paths.yaml)
## via scripts/utils/snakemake_bootstrap.R — never hardcoded here either.
##
## Standalone : Rscript scripts/02_preprocessing/preprocess_tcga_cesc_complete.R
## Via Snakemake: workflow/rules/stage_b_preprocessing.smk -> preprocess_tcga
## =============================================================================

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
  library(SummarizedExperiment)
  library(DESeq2)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(httr)
  library(jsonlite)
  library(dplyr)
  library(readr)
  library(tibble)
  library(yaml)
})

## NOTE: the reference script's inline logger used `missing(...)` (also seen
## as `missing(..)`), which is invalid R and errors on any zero-arg call —
## consistent with our finding that this exact script was likely never
## actually executed. Fixed here via `...length()`.
log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

## ----------------------------------------------------------------------------
## 0. Parameters — resolved from config/params.yaml (never hardcoded)
## ----------------------------------------------------------------------------
min_count      <- boot$PAR("preprocessing", "min_count",              default = 10L)
min_frac       <- boot$PAR("preprocessing", "min_samples_with_count", default = 0.20)
min_followup   <- boot$PAR("preprocessing", "min_followup_days",      default = 30)
norm_method    <- boot$PAR("preprocessing", "normalization",          default = "vst")
vst_blind      <- boot$PAR("preprocessing", "vst_blind",              default = TRUE)
n_pca_genes    <- boot$PAR("preprocessing", "outlier", "n_pca_genes", default = 5000L)
n_pca_pcs      <- boot$PAR("preprocessing", "outlier", "n_pca_pcs",   default = 10L)
outlier_alpha  <- boot$PAR("preprocessing", "outlier", "alpha",       default = 0.001)

log_msg("=== TCGA-CESC Preprocessing (canonical, config-driven) ===")
log_msg("  min_count=%s min_samples_with_count=%s min_followup_days=%s",
        min_count, min_frac, min_followup)
log_msg("  normalization=%s vst_blind=%s", norm_method, vst_blind)
log_msg("  outlier: n_pca_genes=%s n_pca_pcs=%s alpha=%s",
        n_pca_genes, n_pca_pcs, outlier_alpha)

## ---- Inputs (registry-resolved rule inputs; project.yaml source_data as the
##      debug-mode fallback, since these aren't registry artifacts) -----------
tsv_dir <- boot$IN_raw(
  "expression_dir",
  debug_path = file.path(boot$root, boot$.project$source_data$expression_dir)
)
clinical_csv <- boot$IN_raw(
  "clinical_csv",
  debug_path = file.path(boot$root, boot$.project$source_data$clinical_csv)
)

## ---- Outputs (resolved up front; OUT() also creates parent dirs) -----------
out_se_path        <- boot$OUT("counts_analysis_ready")
out_vst_rds_path    <- boot$OUT("vst_matrix")
out_vst_tsv_path    <- boot$OUT("vst_matrix_tsv")
out_vst_meta_path   <- boot$OUT("vst_metadata")
out_survival_path   <- boot$OUT("survival_table")
out_sample_aud_path <- boot$OUT("sample_audit")
out_gene_aud_path   <- boot$OUT("gene_audit")
barcode_cache       <- boot$OUT("gdc_barcode_map")

## Audit trackers
SAMPLE_AUDIT <- list()
GENE_AUDIT   <- list()
record_samples <- function(step, n) {
  SAMPLE_AUDIT[[step]] <<- n
  log_msg("  [samples] %-42s %d", step, n)
}
record_genes <- function(step, n) {
  GENE_AUDIT[[step]] <<- n
  log_msg("  [genes]   %-42s %d", step, n)
}

## Constant: STAR alignment summary rows embedded in each TSV
STAR_SUMMARY_ROWS <- c("N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous")

## =============================================================================
## PHASE 1 — Assemble count matrix from STAR TSVs
## =============================================================================
log_msg("=== PHASE 1: Assemble count matrix from STAR TSVs (%s) ===", tsv_dir)

tsv_files <- list.files(
  path       = tsv_dir,
  pattern    = "\\.rna_seq\\.augmented_star_gene_counts\\.tsv$",
  full.names = TRUE,
  recursive  = TRUE
)
if (length(tsv_files) == 0)
  stop("No RNA-seq TSV files found in: ", tsv_dir,
       "\nRaw data is fetched manually — verify the GDC download is complete and placed there.")
log_msg("Found %d STAR TSV files", length(tsv_files))

## GDC download structure: <file_uuid>/<filename>.tsv (flat layout: tsv_dir itself)
file_uuids <- basename(dirname(tsv_files))

## ---- 1a. Map file UUID -> TCGA sample barcode (GDC REST API, cached) --------
if (file.exists(barcode_cache)) {
  log_msg("Using cached barcode map: %s", barcode_cache)
  barcode_df <- readRDS(barcode_cache)
  log_msg("Barcode map: %d records", nrow(barcode_df))
} else {
  log_msg("Querying GDC API for %d file UUIDs (batch size 300)...", length(file_uuids))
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
      httr::content_type_json(),
      httr::accept_json(),
      httr::timeout(120)
    )
    if (httr::http_error(resp))
      stop("GDC API returned HTTP ", httr::status_code(resp))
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
  log_msg("Barcode map cached (%d records): %s", nrow(barcode_df), barcode_cache)
}

## ---- 1b. Read gene annotation from the first file ---------------------------
log_msg("Reading gene annotation from reference file...")
ref_raw  <- read_tsv(tsv_files[1], skip = 1,
                     col_types = cols(.default = "c"), show_col_types = FALSE)
ref      <- ref_raw[, c("gene_id", "gene_name", "gene_type")]
ref      <- ref[!ref$gene_id %in% STAR_SUMMARY_ROWS, ]
gene_ids <- ref$gene_id
record_genes("1_all_genes_in_tsv", length(gene_ids))

## ---- 1c. Build count matrix --------------------------------------------------
keep_mask  <- file_uuids %in% barcode_df$file_uuid
kept_uuids <- file_uuids[keep_mask]
kept_paths <- tsv_files[keep_mask]
n_files    <- length(kept_uuids)

log_msg("Building count matrix: %d genes x %d files", length(gene_ids), n_files)
count_mat <- matrix(0L, nrow = length(gene_ids), ncol = n_files,
                    dimnames = list(gene_ids, kept_uuids))

for (j in seq_len(n_files)) {
  dt <- read_tsv(kept_paths[j], skip = 1,
                 col_types = cols(gene_id = "c", unstranded = "i", .default = "-"),
                 show_col_types = FALSE)
  dt <- dt[!dt$gene_id %in% STAR_SUMMARY_ROWS, ]
  if (!identical(dt$gene_id, gene_ids))
    stop("Gene ID order mismatch: ", kept_paths[j])
  count_mat[, j] <- dt$unstranded
  if (j %% 50 == 0 || j == n_files)
    log_msg("  Loaded %d / %d files", j, n_files)
}

## Rename columns: file UUID -> TCGA sample barcode
uuid_to_sample <- setNames(barcode_df$sample_id, barcode_df$file_uuid)
colnames(count_mat) <- as.character(uuid_to_sample[colnames(count_mat)])

## Resolve any duplicate barcodes produced at assembly (keep first)
if (any(duplicated(colnames(count_mat)))) {
  n_dup <- sum(duplicated(colnames(count_mat)))
  log_msg("WARNING: %d duplicate barcode(s) at assembly — keeping first", n_dup)
  count_mat <- count_mat[, !duplicated(colnames(count_mat)), drop = FALSE]
}
record_samples("1_assembled_from_tsv", ncol(count_mat))

## ---- 1d. Build SummarizedExperiment -----------------------------------------
col_idx <- match(colnames(count_mat), barcode_df$sample_id)
se <- SummarizedExperiment(
  assays  = list(counts = count_mat),
  rowData = DataFrame(gene_id   = ref$gene_id,
                      gene_name = ref$gene_name,
                      gene_type = ref$gene_type,
                      row.names = ref$gene_id),
  colData = DataFrame(sample_id   = barcode_df$sample_id[col_idx],
                      patient_id  = barcode_df$patient_id[col_idx],
                      sample_type = barcode_df$sample_type[col_idx],
                      row.names   = colnames(count_mat))
)
log_msg("Initial SE: %d genes x %d samples", nrow(se), ncol(se))

## =============================================================================
## PHASE 2 — Gene ID cleaning
## =============================================================================
log_msg("=== PHASE 2: Gene ID cleaning ===")

## 2a. Protein-coding only
n_all <- nrow(se)
se    <- se[rowData(se)$gene_type == "protein_coding", ]
log_msg("Protein-coding filter: %d -> %d genes (removed %d)",
        n_all, nrow(se), n_all - nrow(se))
record_genes("2_protein_coding_only", nrow(se))

## 2b. Strip ENSEMBL version suffix (e.g., ENSG00000000003.15 -> ENSG00000000003)
ensembl_versioned      <- rowData(se)$gene_id
ensembl_clean          <- sub("\\.[0-9]+$", "", ensembl_versioned)
rowData(se)$ensembl_id <- ensembl_clean

## 2c. ENSEMBL -> gene symbol via org.Hs.eg.db (Bioconductor annotation)
log_msg("Mapping ENSEMBL IDs to HGNC gene symbols (org.Hs.eg.db)...")
sym_map <- suppressMessages(
  AnnotationDbi::select(org.Hs.eg.db,
                        keys    = ensembl_clean,
                        columns = c("ENSEMBL", "SYMBOL"),
                        keytype = "ENSEMBL")
)
sym_map <- sym_map[!duplicated(sym_map$ENSEMBL), ]
rownames(sym_map) <- sym_map$ENSEMBL
mapped_symbols     <- sym_map[ensembl_clean, "SYMBOL"]

n_unmapped <- sum(is.na(mapped_symbols))
log_msg("Symbol mapping: %d mapped | %d unmapped (%.1f%%)",
        sum(!is.na(mapped_symbols)), n_unmapped,
        100 * n_unmapped / length(mapped_symbols))

se      <- se[!is.na(mapped_symbols), ]
symbols <- mapped_symbols[!is.na(mapped_symbols)]
record_genes("3_symbol_mapped", nrow(se))

## 2d. Collapse duplicate symbols: keep the row with the highest mean count
mat      <- assay(se, "counts")
dup_syms <- symbols[duplicated(symbols)]

if (length(dup_syms) > 0) {
  log_msg("Collapsing %d duplicate gene symbols (keep max-mean row)...",
          length(unique(dup_syms)))
  row_means <- rowMeans(mat)
  best_idx  <- as.integer(tapply(
    seq_len(nrow(mat)),
    factor(symbols, levels = unique(symbols)),
    function(idx) idx[which.max(row_means[idx])]
  ))
  syms_dedup <- unique(symbols)[order(match(unique(symbols), symbols))]
  mat_dedup  <- mat[best_idx, , drop = FALSE]
  rownames(mat_dedup) <- syms_dedup

  se <- SummarizedExperiment(
    assays  = list(counts = mat_dedup),
    rowData = DataFrame(gene_id    = rowData(se)$gene_id[best_idx],
                        gene_name  = syms_dedup,
                        gene_type  = rowData(se)$gene_type[best_idx],
                        ensembl_id = rowData(se)$ensembl_id[best_idx],
                        row.names  = syms_dedup),
    colData = colData(se)
  )
} else {
  rownames(se)          <- symbols
  rowData(se)$gene_name <- symbols
}
record_genes("4_after_symbol_dedup", nrow(se))

## =============================================================================
## PHASE 3 — Sample QC and filtering
## =============================================================================
log_msg("=== PHASE 3: Sample QC and filtering ===")

## 3a. Primary tumor only: TCGA sample type code -01 (positions 14-15 of barcode)
type_code <- substr(colnames(se), 14, 15)
is_tumor  <- type_code == "01"
log_msg("Non-primary-tumor samples removed: %d (kept %d)", sum(!is_tumor), sum(is_tumor))
se <- se[, is_tumor]
record_samples("2_primary_tumor_only", ncol(se))

## 3b. Load clinical metadata
log_msg("Loading clinical metadata: %s", clinical_csv)
clinical <- read_csv(clinical_csv, show_col_types = FALSE)
log_msg("Clinical: %d patients, %d columns", nrow(clinical), ncol(clinical))

## 3c. Patient barcode (first 12 characters of TCGA barcode)
colData(se)$patient_id_12 <- substr(colnames(se), 1, 12)

## 3d. Intersect RNA-seq samples and clinical patients
common_ids <- intersect(colData(se)$patient_id_12, clinical$patient_id)
log_msg("Patient intersection: %d matched | %d RNA-seq only | %d clinical only",
        length(common_ids),
        sum(!colData(se)$patient_id_12 %in% clinical$patient_id),
        sum(!clinical$patient_id %in% colData(se)$patient_id_12))
se       <- se[, colData(se)$patient_id_12 %in% common_ids]
clinical <- clinical[clinical$patient_id %in% common_ids, ]
record_samples("3_matched_clinical", ncol(se))

## 3e. One sample per patient — keep first aliquot (lowest alphanumeric barcode)
is_dup <- duplicated(colData(se)$patient_id_12)
if (any(is_dup)) {
  log_msg("Removing %d duplicate aliquots (one per patient, keeping first)", sum(is_dup))
  se <- se[, !is_dup]
}
record_samples("4_one_per_patient", ncol(se))

## 3f. Derive OS.time and OS.event from clinical data, if not already present
##     Days to death (deceased) or days to last follow-up (alive)
log_msg("Deriving OS.time and OS.event...")
if (!"OS.time" %in% colnames(clinical) || !"OS.event" %in% colnames(clinical)) {
  clinical <- clinical %>%
    mutate(
      OS.time = case_when(
        vital_status == "Dead"  & !is.na(days_to_death)          ~ as.numeric(days_to_death),
        vital_status == "Alive" & !is.na(days_to_last_follow_up) ~ as.numeric(days_to_last_follow_up),
        TRUE ~ NA_real_
      ),
      OS.event = case_when(
        vital_status == "Dead"  ~ 1L,
        vital_status == "Alive" ~ 0L,
        TRUE ~ NA_integer_
      )
    )
}

n_before <- nrow(clinical)
clinical <- clinical %>% filter(!is.na(OS.time), !is.na(OS.event), OS.time > 0)
log_msg("Removed %d patients with missing/invalid OS (%d remaining)",
        n_before - nrow(clinical), nrow(clinical))

## 3g. Minimum follow-up
n_before <- nrow(clinical)
clinical <- clinical %>% filter(OS.time >= min_followup)
log_msg("Removed %d patients with OS.time < %s days (%d remaining)",
        n_before - nrow(clinical), min_followup, nrow(clinical))

se <- se[, colData(se)$patient_id_12 %in% clinical$patient_id]
record_samples("5_valid_OS_and_followup", ncol(se))

## 3h. Essential covariate completeness: age, gender, at least one stage variable
essential_vars <- c("age_at_diagnosis", "gender")
clinical$has_stage <- !is.na(clinical$ajcc_stage) | !is.na(clinical$figo_stage)
complete_mask <- complete.cases(clinical[, essential_vars]) &
                 clinical$has_stage &
                 !is.na(clinical$primary_diagnosis)

n_incomplete <- sum(!complete_mask)
if (n_incomplete > 0) {
  log_msg("Removing %d patients with incomplete essential covariates:", n_incomplete)
  log_msg("  Missing age: %d | gender: %d | stage: %d | diagnosis: %d",
          sum(is.na(clinical$age_at_diagnosis)),
          sum(is.na(clinical$gender)),
          sum(!clinical$has_stage),
          sum(is.na(clinical$primary_diagnosis)))
  clinical <- clinical[complete_mask, ]
}
se <- se[, colData(se)$patient_id_12 %in% clinical$patient_id]
record_samples("6_complete_covariates", ncol(se))

## =============================================================================
## PHASE 4 — Gene expression filter (count >= min_count in >= min_frac samples)
## =============================================================================
log_msg("=== PHASE 4: Low-expression gene filter ===")

mat    <- assay(se, "counts")
min_n  <- ceiling(ncol(se) * min_frac)
n_pass <- rowSums(mat >= min_count)
keep_g <- n_pass >= min_n

log_msg("Threshold: count >= %s in at least %d of %d samples (%.0f%%)",
        min_count, min_n, ncol(se), min_frac * 100)
log_msg("Genes passing: %d / %d (removed %d)", sum(keep_g), nrow(se), sum(!keep_g))
se <- se[keep_g, ]

## Remove any residual all-zero genes (edge case)
allzero <- rowSums(assay(se, "counts")) == 0
if (any(allzero)) {
  log_msg("Removing %d all-zero genes", sum(allzero))
  se <- se[!allzero, ]
}
record_genes("5_after_low_count_filter", nrow(se))

## =============================================================================
## PHASE 5 — Outlier detection (PCA-based Mahalanobis distance)
## =============================================================================
log_msg("=== PHASE 5: Outlier detection (Mahalanobis on PCA scores) ===")

## log1p-transform counts for PCA
log_mat   <- log1p(assay(se, "counts"))
gene_vars <- apply(log_mat, 1, var)
n_top     <- min(n_pca_genes, nrow(se))
top_g     <- order(gene_vars, decreasing = TRUE)[seq_len(n_top)]
log_msg("PCA on top %d most-variable genes (log1p counts)...", n_top)

pca_res   <- prcomp(t(log_mat[top_g, ]), center = TRUE, scale. = FALSE)
n_pcs     <- min(n_pca_pcs, ncol(pca_res$x))
pc_scores <- pca_res$x[, seq_len(n_pcs), drop = FALSE]
log_msg("Using top %d PCs (cumulative var explained: %.1f%%)",
        n_pcs,
        100 * sum(pca_res$sdev[seq_len(n_pcs)]^2) / sum(pca_res$sdev^2))

## Mahalanobis distance; chi-squared threshold with df = n_pcs
cov_mat <- tryCatch(cov(pc_scores), error = function(e) NULL)

if (!is.null(cov_mat) && det(cov_mat) > 0) {
  maha      <- mahalanobis(pc_scores, colMeans(pc_scores), cov_mat)
  threshold <- qchisq(1 - outlier_alpha, df = n_pcs)
  is_out    <- maha > threshold

  if (any(is_out)) {
    log_msg("Outlier samples (Mahalanobis, p < %.3f): %d removed",
            outlier_alpha, sum(is_out))
    log_msg("  IDs: %s", paste(colnames(se)[is_out], collapse = ", "))
    se <- se[, !is_out]
  } else {
    log_msg("No outlier samples detected")
  }
} else {
  log_msg("WARNING: Singular covariance matrix — outlier step skipped")
}
record_samples("7_after_outlier_removal", ncol(se))

## Sync clinical to final sample set
clinical <- clinical[clinical$patient_id %in% colData(se)$patient_id_12, ]

## =============================================================================
## PHASE 6 — Integrate clinical covariates into SE colData
## =============================================================================
log_msg("=== PHASE 6: Attach clinical metadata to SE colData ===")

clin_ord <- clinical[match(colData(se)$patient_id_12, clinical$patient_id), ]

colData(se) <- cbind(
  colData(se),
  DataFrame(
    age_at_diagnosis  = clin_ord$age_at_diagnosis,
    age_years         = round(as.numeric(clin_ord$age_at_diagnosis) / 365.25, 1),
    gender            = clin_ord$gender,
    ajcc_stage        = clin_ord$ajcc_stage,
    figo_stage        = clin_ord$figo_stage,
    primary_diagnosis = clin_ord$primary_diagnosis,
    vital_status      = clin_ord$vital_status,
    OS.time           = as.numeric(clin_ord$OS.time),
    OS.event          = as.integer(clin_ord$OS.event),
    OS.time_years     = as.numeric(clin_ord$OS.time) / 365.25,
    smoking_status    = clin_ord$smoking_status
  )
)
log_msg("Final SE: %d genes x %d samples", nrow(se), ncol(se))

## =============================================================================
## PHASE 7 — Normalization (DESeq2) + sample metadata
## =============================================================================
log_msg("=== PHASE 7: %s normalization (DESeq2, blind = %s) ===", norm_method, vst_blind)

dds <- DESeqDataSetFromMatrix(
  countData = assay(se, "counts"),
  colData   = colData(se),
  design    = ~1                 # intercept-only: no contrast at this stage
)
dds <- estimateSizeFactors(dds)
log_msg("DESeq2 size factors: median = %.3f, range = [%.3f, %.3f]",
        median(sizeFactors(dds)), min(sizeFactors(dds)), max(sizeFactors(dds)))

if (norm_method == "vst") {
  log_msg("Running VST (variance-stabilizing transformation)...")
  vsd     <- vst(dds, blind = vst_blind)
  vst_mat <- assay(vsd)
} else if (norm_method == "rlog") {
  log_msg("Running rlog (regularized log)...")
  rld     <- rlog(dds, blind = vst_blind)
  vst_mat <- assay(rld)
} else {
  stop("normalization must be 'vst' or 'rlog' in this script; got: ", norm_method,
       " (tpm/logcpm are not implemented here — see config/params.yaml)")
}
log_msg("Normalized matrix: %d genes x %d samples, range [%.2f, %.2f]",
        nrow(vst_mat), ncol(vst_mat), min(vst_mat), max(vst_mat))

## Sample metadata companion to the VST matrix (merged in from the reference's
## separate 04_normalize_counts.R — kept as one script here, see header note).
vst_metadata_df <- as.data.frame(colData(se))

## =============================================================================
## PHASE 8 — Build survival table
## =============================================================================
log_msg("=== PHASE 8: Build survival table ===")

cd         <- as.data.frame(colData(se))
surv_table <- data.frame(
  patient_id        = cd$patient_id_12,
  sample_id         = cd$sample_id,
  OS.time           = cd$OS.time,
  OS.event          = cd$OS.event,
  OS.time_years     = cd$OS.time_years,
  age_at_diagnosis  = cd$age_at_diagnosis,
  age_years         = cd$age_years,
  gender            = cd$gender,
  ajcc_stage        = cd$ajcc_stage,
  figo_stage        = cd$figo_stage,
  primary_diagnosis = cd$primary_diagnosis,
  vital_status      = cd$vital_status,
  smoking_status    = cd$smoking_status,
  stringsAsFactors  = FALSE
)

n_ev <- sum(surv_table$OS.event == 1)
log_msg("Survival table: %d patients | Events: %d (%.1f%%) | Median OS: %.0f days",
        nrow(surv_table), n_ev, 100 * n_ev / nrow(surv_table),
        median(surv_table$OS.time))

## =============================================================================
## PHASE 9 — Save all outputs (registry-resolved paths from boot$OUT(), above)
## =============================================================================
log_msg("=== PHASE 9: Saving outputs ===")

saveRDS(se, out_se_path)
log_msg("SE (raw counts + colData)     -> %s", out_se_path)

saveRDS(vst_mat, out_vst_rds_path)
write_tsv(as.data.frame(vst_mat) %>% rownames_to_column("gene"), out_vst_tsv_path)
log_msg("VST matrix (RDS)              -> %s", out_vst_rds_path)
log_msg("VST matrix (TSV)              -> %s", out_vst_tsv_path)

saveRDS(vst_metadata_df, out_vst_meta_path)
log_msg("VST sample metadata           -> %s", out_vst_meta_path)

saveRDS(surv_table, out_survival_path)
## Convenience CSV companion, not itself a registered artifact (mirrors how
## vst_matrix_tsv is a registered companion of vst_matrix, but this one isn't
## — nothing downstream consumes the CSV through the registry).
write_csv(surv_table, sub("\\.rds$", ".csv", out_survival_path))
log_msg("Survival table (RDS + CSV)    -> %s", out_survival_path)

sample_aud <- data.frame(step = names(SAMPLE_AUDIT), n_samples = unlist(SAMPLE_AUDIT))
write_tsv(sample_aud, out_sample_aud_path)
log_msg("Sample audit                  -> %s", out_sample_aud_path)

gene_aud <- data.frame(step = names(GENE_AUDIT), n_genes = unlist(GENE_AUDIT))
write_tsv(gene_aud, out_gene_aud_path)
log_msg("Gene audit                    -> %s", out_gene_aud_path)

## =============================================================================
## Summary
## =============================================================================
log_msg("=== PREPROCESSING COMPLETE ===")
log_msg("Final analysis matrix:  %d genes x %d samples", nrow(se), ncol(se))
log_msg("Events / censored:      %d / %d", n_ev, nrow(surv_table) - n_ev)
log_msg("Median OS.time:         %.0f days (%.2f years)",
        median(surv_table$OS.time), median(surv_table$OS.time_years))
log_msg("")
log_msg("--- Sample attrition ---")
for (i in seq_len(nrow(sample_aud)))
  log_msg("  %-44s %d", sample_aud$step[i], sample_aud$n_samples[i])
log_msg("")
log_msg("--- Gene attrition ---")
for (i in seq_len(nrow(gene_aud)))
  log_msg("  %-44s %d", gene_aud$step[i], gene_aud$n_genes[i])

boot$finalize()
