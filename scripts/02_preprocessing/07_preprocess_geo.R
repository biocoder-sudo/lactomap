## Stage B — Parse a manually-fetched GEO series matrix into this pipeline's
## geo_counts / geo_survival artifacts.
##
## Built 2026-08-13 for GSE44001 (Mao et al. 2013, PMID 24145113): 300 Stage-IB
## cervical cancer patients, Illumina HumanHT-12 WG-DASL V4.0 R2 (GPL14951).
## Both raw inputs are plain manually-fetched files (no login/API key needed):
##   - GSE44001_series_matrix.txt.gz : NCBI FTP series matrix (expression +
##     sample characteristics for all 300 samples)
##   - GPL14951_annotation.txt       : the platform's own probe-ID -> gene-
##     symbol table, fetched via GEO's acc.cgi?...&form=text&view=data text
##     endpoint (NOT the 2.3GB family SOFT file, which bundles every sample
##     ever run on this platform, not just the platform definition)
## Neither is downloaded by this script -- per this replica's data
## acquisition policy, the user fetches raw data manually; this script only
## parses already-placed local files.
##
## GPL14951 is a DASL TARGETED panel (29,377 probes), not a whole-genome
## array -- coverage of the 13-gene multivariate_coefficients_full signature
## was verified directly against the real annotation file, not assumed:
## 13/13 genes present. CAVIN3 required special handling -- this platform's
## annotation predates the CAVIN3 gene-symbol rename, so it only appears
## under its legacy HGNC symbol PRKCDBP (ILMN_1793476).
##
## Endpoint: this cohort provides DISEASE-FREE SURVIVAL (DFS, months), not
## overall survival -- verified against GEO's own sample characteristic
## fields ("disease_free_survival_(dfs)_(months)" / "status_of_dfs"), not
## assumed from the reference pipeline's comments alone.
##
## Output shape: geo_counts is INTENTIONALLY restricted to the 13 signature
## genes (probe values collapsed to gene-symbol level via mean across
## multi-probe genes), not a genome-wide matrix -- nothing downstream needs
## more than the fixed model's own inputs (same minimal-scope choice as the
## CGCI-HTMCP-CC STAR-file ingestion in 14_cgci_external_validation.R).
##
## Standalone : Rscript scripts/02_preprocessing/07_preprocess_geo.R
## Snakemake  : workflow/rules/stage_b_preprocessing.smk -> preprocess_geo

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
  library(tidyr)
  library(tibble)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

log_msg("=== Stage B — Preprocess GEO cohort (GSE44001) ===")

matrix_path <- boot$IN_raw(
  "geo_series_matrix",
  debug_path = file.path(boot$root, boot$.project$source_data$geo_gse44001_matrix)
)
annot_path <- boot$IN_raw(
  "geo_platform_annot",
  debug_path = file.path(boot$root, boot$.project$source_data$geo_gpl14951_annotation)
)

counts_out   <- boot$OUT("geo_counts")
survival_out <- boot$OUT("geo_survival")

## Signature genes hardcoded here rather than read from
## multivariate_coefficients_full.tsv on purpose: this is a Stage B script,
## which must stay upstream of Stage D (modeling) in the DAG -- reading a
## Stage D output from here would be a backward/circular dependency. Same
## pattern the reference pipeline itself uses (each consuming script
## hardcodes its own signature gene list). MUST be kept in sync by hand with
## multivariate_coefficients_full's actual gene set if that ever changes.
GENES <- c("CAVIN3", "ALDOC", "ISG20", "STC1", "SCARB1", "IER3", "JUN",
           "CA12", "PGM2", "PVR", "DPYSL4", "PFKFB3", "PAM")
## GPL14951's annotation predates the CAVIN3 rename -- resolved under its
## legacy HGNC symbol.
GENE_ALIASES <- c(CAVIN3 = "PRKCDBP")
log_msg("Signature genes (%d): %s", length(GENES), paste(GENES, collapse = ", "))

# ============================================================================
# 1. PLATFORM ANNOTATION -- probe ID -> gene symbol, restricted to our genes
# ============================================================================
log_msg("Reading platform annotation <- %s", annot_path)
annot_raw <- readLines(annot_path, warn = FALSE)
tbl_start <- which(grepl("^!platform_table_begin", annot_raw))
tbl_end   <- which(grepl("^!platform_table_end",   annot_raw))
if (length(tbl_start) == 0 || length(tbl_end) == 0)
  stop("Platform annotation file missing !platform_table_begin/end markers -- check the download completed (see script header for the fetch command).")

annot_lines <- annot_raw[(tbl_start + 1):(tbl_end - 1)]
annot_header <- strsplit(gsub("\r$", "", annot_lines[1]), "\t")[[1]]
id_col     <- which(annot_header == "ID")
symbol_col <- which(annot_header == "Symbol")
if (length(id_col) == 0 || length(symbol_col) == 0)
  stop("Platform annotation header missing ID/Symbol columns -- header was: ", paste(annot_header, collapse = ", "))

annot_data <- annot_lines[-1]
probe_symbol <- vapply(annot_data, function(l) {
  f <- strsplit(gsub("\r$", "", l), "\t")[[1]]
  if (length(f) < max(id_col, symbol_col)) return(NA_character_)
  f[symbol_col]
}, character(1), USE.NAMES = FALSE)
probe_id <- vapply(annot_data, function(l) strsplit(gsub("\r$", "", l), "\t")[[1]][id_col],
                    character(1), USE.NAMES = FALSE)
annot_df <- tibble(probe_id = probe_id, symbol = probe_symbol) %>% filter(!is.na(symbol), symbol != "")
log_msg("Platform annotation: %d probes with a gene symbol", nrow(annot_df))

lookup_symbol <- function(g) if (g %in% names(GENE_ALIASES)) GENE_ALIASES[[g]] else g
sig_probes <- annot_df %>%
  mutate(gene = NA_character_)
for (g in GENES) {
  sig_probes$gene[annot_df$symbol == lookup_symbol(g)] <- g
}
sig_probes <- sig_probes %>% filter(!is.na(gene))
log_msg("Signature probes resolved: %d probes across %d/%d genes",
        nrow(sig_probes), n_distinct(sig_probes$gene), length(GENES))
missing_genes <- setdiff(GENES, sig_probes$gene)
if (length(missing_genes) > 0)
  log_msg("WARNING: %d genes have no probe on GPL14951: %s", length(missing_genes), paste(missing_genes, collapse = ", "))
dup_genes <- sig_probes %>% count(gene) %>% filter(n > 1)
if (nrow(dup_genes) > 0)
  log_msg("NOTE: %d genes have >1 probe -- collapsing via mean: %s",
          nrow(dup_genes), paste(dup_genes$gene, collapse = ", "))

# ============================================================================
# 2. SERIES MATRIX -- sample characteristics (DFS) + expression for signature probes
# ============================================================================
log_msg("Reading series matrix <- %s", matrix_path)
mat_raw <- readLines(gzfile(matrix_path), warn = FALSE)

parse_quoted_row <- function(line) {
  vals <- strsplit(line, "\t")[[1]][-1]
  gsub('^"(.*)"$', "\\1", vals)
}

gsm_line <- mat_raw[grepl("^!Sample_geo_accession", mat_raw)][1]
sample_ids <- parse_quoted_row(gsm_line)
log_msg("Samples: %d", length(sample_ids))

char_lines <- mat_raw[grepl("^!Sample_characteristics_ch1", mat_raw)]
log_msg("Characteristic rows: %d", length(char_lines))

dfs_time_row  <- which(grepl("disease_free_survival", char_lines, ignore.case = TRUE))
dfs_event_row <- which(grepl("status_of_dfs",         char_lines, ignore.case = TRUE))
stage_row     <- which(grepl("^\"Stage:",             char_lines))
if (length(dfs_time_row) == 0 || length(dfs_event_row) == 0)
  stop("Could not find DFS time/event rows in !Sample_characteristics_ch1 -- GEO field names may have changed.")

extract_num <- function(vals) as.numeric(sub(".*:\\s*", "", vals))
extract_chr <- function(vals) trimws(sub(".*:\\s*", "", vals))

dfs_months <- extract_num(parse_quoted_row(char_lines[dfs_time_row[1]]))
dfs_event  <- as.integer(extract_num(parse_quoted_row(char_lines[dfs_event_row[1]])))
stage_val  <- if (length(stage_row) > 0) extract_chr(parse_quoted_row(char_lines[stage_row[1]])) else NA_character_

log_msg("DFS time: range [%.1f, %.1f] months | events: %d/%d",
        min(dfs_months, na.rm = TRUE), max(dfs_months, na.rm = TRUE),
        sum(dfs_event == 1, na.rm = TRUE), length(dfs_event))

surv_tbl <- tibble(
  sample_id = sample_ids,
  DFS.time  = dfs_months * 30.44,  # months -> days, matches this replica's day-scale convention
  DFS.event = dfs_event,
  figo_stage = if (length(stage_row) > 0) extract_chr(parse_quoted_row(char_lines[stage_row])) else NA_character_
)

# --- expression table: only the rows for our signature probes ---
tbl_start_m <- which(grepl("^!series_matrix_table_begin", mat_raw))
tbl_end_m   <- which(grepl("^!series_matrix_table_end",   mat_raw))
if (length(tbl_start_m) == 0 || length(tbl_end_m) == 0)
  stop("Series matrix missing !series_matrix_table_begin/end markers.")

expr_header <- gsub('"', "", strsplit(mat_raw[tbl_start_m + 1], "\t")[[1]])
stopifnot(identical(expr_header[-1], sample_ids))

expr_lines <- mat_raw[(tbl_start_m + 2):(tbl_end_m - 1)]
probe_ids_line <- gsub('"', "", vapply(expr_lines, function(l) strsplit(l, "\t")[[1]][1], character(1), USE.NAMES = FALSE))
keep_idx <- which(probe_ids_line %in% sig_probes$probe_id)
log_msg("Signature probe rows found in expression table: %d / %d expected", length(keep_idx), nrow(sig_probes))
if (length(keep_idx) == 0)
  stop("None of the resolved signature probes were found in the expression table.")

expr_mat <- do.call(rbind, lapply(expr_lines[keep_idx], function(l) {
  vals <- gsub('"', "", strsplit(l, "\t")[[1]])
  as.numeric(vals[-1])
}))
rownames(expr_mat) <- probe_ids_line[keep_idx]
colnames(expr_mat) <- sample_ids
log_msg("Expression matrix (probe-level): %d probes x %d samples", nrow(expr_mat), ncol(expr_mat))

# --- collapse probes -> gene symbol (mean across multi-probe genes) ---
gene_of_probe <- setNames(sig_probes$gene, sig_probes$probe_id)
gene_expr <- expr_mat %>%
  as.data.frame() %>%
  rownames_to_column("probe_id") %>%
  mutate(gene = gene_of_probe[probe_id]) %>%
  select(-probe_id) %>%
  group_by(gene) %>%
  summarise(across(everything(), mean), .groups = "drop") %>%
  column_to_rownames("gene") %>%
  as.matrix()
log_msg("Gene-level expression matrix: %d genes x %d samples", nrow(gene_expr), ncol(gene_expr))
for (g in rownames(gene_expr))
  log_msg("  %-10s [%.2f, %.2f] mean=%.2f", g, min(gene_expr[g, ]), max(gene_expr[g, ]), mean(gene_expr[g, ]))

# ============================================================================
# 3. SAVE
# ============================================================================
saveRDS(gene_expr, counts_out)
log_msg("geo_counts -> %s", counts_out)

saveRDS(surv_tbl, survival_out)
log_msg("geo_survival -> %s", survival_out)

log_msg("=== DONE ===")
boot$finalize()
