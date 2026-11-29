## Stage E — Convert a raw GDC Portal "Clinical" export (CGCI-HTMCP-CC, one
## row per case x diagnosis x treatment, same shape as the primary TCGA
## cohort's clinical.tsv export) into the case, vital_status, OS.event,
## OS.time, ... schema cgci_external_validation
## (scripts/05_validation/14_cgci_external_validation.R) expects
## (config/paths.yaml artifact: cgci_clinical_os).
##
## This is a standalone, manually-run utility -- not a Snakemake rule. Per
## this project's data-acquisition policy (CLAUDE.md), CGCI-HTMCP-CC clinical
## data is fetched manually (GDC Portal: Repository > filter project_id =
## CGCI-HTMCP-CC > add cases to cart > Clinical > TSV, downloaded as a
## clinical.project-cgci-htmcp-cc.<date>.tar.gz bundle); cleaning it into the
## pipeline's expected schema is a one-off step you run and review by hand --
## same pattern as scripts/00_clean_gdc_clinical_export.R for the primary
## TCGA cohort (whose export has the identical cases.*/demographic.*/
## diagnoses.* column shape this script reuses the de-duplication logic from).
##
## Usage:
##   Rscript scripts/00_clean_cgci_clinical_export.R \
##     <path/to/clinical.project-*.tar.gz OR clinical.tsv> <path/to/output.tsv>
##
## Defaults if no args given (matches this replica's actual layout):
##   input  = first data/external/CGCI-HTMCP/clinical.project-*.tar.gz found
##   output = data/external/CGCI-HTMCP/clinical_os.tsv
##            (== config/paths.yaml's cgci_clinical_os artifact path)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
})

args <- commandArgs(trailingOnly = TRUE)

default_input <- function() {
  cands <- Sys.glob("data/external/CGCI-HTMCP/clinical.project-*.tar.gz")
  if (length(cands) == 0) stop(
    "No data/external/CGCI-HTMCP/clinical.project-*.tar.gz found -- ",
    "fetch it from the GDC Portal first (Repository > project_id=CGCI-HTMCP-CC ",
    "> add to cart > Clinical > TSV) and place it there, or pass an explicit path."
  )
  cands[[1]]
}

input_path  <- if (length(args) >= 1) args[[1]] else default_input()
output_path <- if (length(args) >= 2) args[[2]] else "data/external/CGCI-HTMCP/clinical_os.tsv"

log_msg <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

stopifnot("Input file not found" = file.exists(input_path))

# ---- 1. Read raw export (extract clinical.tsv from the tarball if needed) ----
if (grepl("\\.tar\\.gz$|\\.tgz$", input_path)) {
  tmp_dir <- tempfile("cgci_clinical_")
  dir.create(tmp_dir)
  untar(input_path, files = "clinical.tsv", exdir = tmp_dir)
  clinical_tsv <- file.path(tmp_dir, "clinical.tsv")
  if (!file.exists(clinical_tsv))
    stop("clinical.tsv not found inside ", input_path, " -- check the bundle contents with tar -tzf.")
  log_msg("Extracted clinical.tsv from %s", input_path)
} else {
  clinical_tsv <- input_path
}

# GDC represents missing values as the literal string '--' (with quotes, as
# rendered in the TSV). Everything else (e.g. "not reported") is a real
# category and must be preserved, not coerced to NA. (Same convention as
# 00_clean_gdc_clinical_export.R.)
#
# This CGCI export additionally contains a malformed variant, a bare leading
# quote with no closer ('--, not '--') -- confirmed via direct inspection to
# be the DOMINANT missing-value token in several columns (586/1189 rows for
# demographic.days_to_death, 562/1189 for diagnoses.age_at_diagnosis /
# demographic.days_to_birth), not just a rare typo. readr's na= doesn't catch
# it because it isn't a properly closed quoted field, so it survives as a
# literal string -- caught here because it leaked into diagnoses.figo_stage
# (a column this script does NOT run as.numeric() on, so it wouldn't have
# been silently coerced to NA the way the numeric columns accidentally were).
# Normalized explicitly across every CHARACTER column (na_if() errors on
# type mismatch, e.g. demographic.age_is_obfuscated parses as logical) --
# not just the four used below.
raw <- read_tsv(clinical_tsv, na = c("'--'", "--"), guess_max = 100000, show_col_types = FALSE) %>%
  mutate(across(where(is.character), ~ na_if(.x, "'--")))

n_rows_raw <- nrow(raw)
n_cases_raw <- n_distinct(raw$cases.submitter_id)
log_msg("Raw export: %d rows, %d distinct cases (%.1f rows/case average)",
        n_rows_raw, n_cases_raw, n_rows_raw / n_cases_raw)

required_cols <- c(
  "cases.submitter_id", "demographic.vital_status", "demographic.days_to_death",
  "demographic.days_to_birth", "diagnoses.age_at_diagnosis", "diagnoses.primary_diagnosis",
  "diagnoses.ajcc_pathologic_stage", "diagnoses.ajcc_clinical_stage", "diagnoses.figo_stage",
  "diagnoses.days_to_last_follow_up", "diagnoses.diagnosis_is_primary_disease",
  "diagnoses.diagnosis_id"
)
missing_cols <- setdiff(required_cols, names(raw))
if (length(missing_cols) > 0) {
  stop(sprintf(
    "Raw export is missing expected GDC columns: %s\nCheck the export includes the 'diagnoses' and 'demographic' entities.",
    paste(missing_cols, collapse = ", ")
  ))
}

# ---- 2. Collapse to one row per diagnosis (drops pure treatment-row duplication) ----
diag_level <- raw %>%
  select(all_of(required_cols)) %>%
  distinct()

n_diag_rows <- nrow(diag_level)
log_msg("After dropping treatment-row duplication: %d rows (%d distinct cases)",
        n_diag_rows, n_distinct(diag_level$cases.submitter_id))

# ---- 3. Resolve cases with >1 diagnosis: prefer the primary diagnosis ----
dup_case_ids <- diag_level %>%
  count(cases.submitter_id) %>%
  filter(n > 1) %>%
  pull(cases.submitter_id)

if (length(dup_case_ids) > 0) {
  log_msg("NOTE: %d cases have >1 distinct diagnosis row -- resolving by preferring diagnosis_is_primary_disease == 'Yes', then earliest diagnosis_id.",
          length(dup_case_ids))
}

clinical_diag <- diag_level %>%
  group_by(cases.submitter_id) %>%
  arrange(desc(diagnoses.diagnosis_is_primary_disease == "Yes"), diagnoses.diagnosis_id) %>%
  slice(1) %>%
  ungroup()

n_after_dedup <- nrow(clinical_diag)
if (n_after_dedup != n_distinct(raw$cases.submitter_id)) {
  warning(sprintf(
    "Case count changed during de-duplication: raw had %d distinct cases, output has %d.",
    n_distinct(raw$cases.submitter_id), n_after_dedup
  ))
}
log_msg("Final: %d rows == %d distinct cases (1 row/patient confirmed: %s)",
        n_after_dedup, n_distinct(clinical_diag$cases.submitter_id),
        n_after_dedup == n_distinct(clinical_diag$cases.submitter_id))

# ---- 4. Map onto the cgci_clinical_os schema (config/paths.yaml) ----
clinical_clean <- clinical_diag %>%
  mutate(
    case         = cases.submitter_id,
    vital_status = str_to_lower(demographic.vital_status),
    days_to_death = as.numeric(demographic.days_to_death),
    days_to_last_follow_up = as.numeric(diagnoses.days_to_last_follow_up),
    # diagnoses.age_at_diagnosis is frequently blank in GDC exports; fall
    # back to -days_to_birth (also in days) when missing.
    age_days = coalesce(
      as.numeric(diagnoses.age_at_diagnosis),
      -as.numeric(demographic.days_to_birth)
    ),
    figo_stage        = diagnoses.figo_stage,
    primary_diagnosis = diagnoses.primary_diagnosis,
    OS.event = if_else(vital_status == "dead", 1L, 0L),
    OS.time  = if_else(vital_status == "dead", days_to_death, days_to_last_follow_up)
  ) %>%
  select(case, vital_status, OS.event, OS.time, age_days, figo_stage, primary_diagnosis)

# ---- 5. QC: survival data integrity ----
n_missing_os_time <- sum(is.na(clinical_clean$OS.time))
n_dead_no_death_days <- sum(clinical_clean$vital_status == "dead" & is.na(clinical_clean$OS.time))
log_msg("QC: %d / %d cases missing OS.time", n_missing_os_time, nrow(clinical_clean))
log_msg("QC: %d 'dead' cases missing days_to_death", n_dead_no_death_days)
log_msg("Cases: %d | with usable OS.time: %d | events (dead): %d",
        nrow(clinical_clean), sum(!is.na(clinical_clean$OS.time)), sum(clinical_clean$OS.event))
if (n_missing_os_time > 0)
  warning(sprintf("%d cases have no usable survival time (kept, not dropped) -- review before validation.", n_missing_os_time))

# ---- 6. Write ----
dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
write_tsv(clinical_clean, output_path)
log_msg("Wrote %d cases x %d columns -> %s", nrow(clinical_clean), ncol(clinical_clean), output_path)
log_msg("This IS the cgci_clinical_os artifact path (config/paths.yaml) -- no rename/copy needed.")
