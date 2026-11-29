## Stage B — Convert a raw GDC "Clinical" TSV export (one row per
## case x diagnosis x treatment) into the one-row-per-patient clinical
## schema used by the rest of this pipeline (see data/raw/clinical_raw.csv,
## the path config/project.yaml's source_data.clinical_csv expects).
##
## GDC clinical.tsv exports repeat every demographic/diagnosis field once per
## treatment row, so a patient with 3 treatment lines shows up 3 times with
## identical demographic/diagnosis values. This script de-duplicates on
## cases.submitter_id and keeps only the columns needed downstream.
##
## This is a standalone, manually-run utility — not a Snakemake rule. Per this
## project's data-acquisition policy (CLAUDE.md), the raw GDC export itself is
## fetched manually; cleaning it into the pipeline's canonical clinical schema
## is a one-off step you run and review by hand before Stage B's `preprocess_tcga`
## rule (which expects data/raw/clinical_raw.csv to already exist) can run.
##
## Usage:
##   Rscript scripts/00_clean_gdc_clinical_export.R \
##     <path/to/raw_clinical.tsv> <path/to/output_clean.csv>
##
## Defaults if no args given (matches this replica's actual layout):
##   input  = data/clinical data/clinical.tsv
##   output = data/raw/clinical_clean_v2.csv   (review, then copy/rename to
##            data/raw/clinical_raw.csv once satisfied — kept as a separate
##            review file rather than overwriting clinical_raw.csv directly)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(tidyr)
})

args        <- commandArgs(trailingOnly = TRUE)
input_path  <- if (length(args) >= 1) args[[1]] else "data/clinical data/clinical.tsv"
output_path <- if (length(args) >= 2) args[[2]] else "data/raw/clinical_clean_v2.csv"

log_msg <- function(...) cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

stopifnot("Input file not found" = file.exists(input_path))

# ---- 1. Read raw export ----
# GDC represents missing values as the literal string '--' (with quotes, as
# rendered in the TSV). Everything else (e.g. "not reported") is a real
# category and must be preserved, not coerced to NA.
raw <- read_tsv(
  input_path,
  na            = c("'--'", "--"),
  guess_max     = 100000,
  show_col_types = FALSE
)

n_rows_raw <- nrow(raw)
n_cases_raw <- n_distinct(raw$cases.submitter_id)
log_msg("Raw export: %d rows, %d distinct cases (%.1f rows/case average)",
        n_rows_raw, n_cases_raw, n_rows_raw / n_cases_raw)

required_cols <- c(
  "cases.submitter_id", "demographic.sex_at_birth", "demographic.race",
  "demographic.ethnicity", "demographic.vital_status", "demographic.days_to_death",
  "demographic.days_to_birth", "diagnoses.age_at_diagnosis", "diagnoses.primary_diagnosis",
  "diagnoses.ajcc_pathologic_stage", "diagnoses.ajcc_clinical_stage", "diagnoses.figo_stage",
  "diagnoses.classification_of_tumor", "diagnoses.days_to_last_follow_up",
  "diagnoses.days_to_recurrence", "diagnoses.progression_or_recurrence",
  "diagnoses.diagnosis_is_primary_disease", "diagnoses.diagnosis_id"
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
  log_msg("WARNING: %d cases have >1 distinct diagnosis row: %s",
          length(dup_case_ids), paste(dup_case_ids, collapse = ", "))
  log_msg("Resolving by preferring diagnosis_is_primary_disease == 'Yes', then earliest diagnosis_id.")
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

# ---- 4. Map onto downstream schema (matches data/raw/clinical_raw.csv) ----
clinical_clean <- clinical_diag %>%
  mutate(
    patient_id            = cases.submitter_id,
    gender                = str_to_lower(demographic.sex_at_birth),
    race                  = demographic.race,
    ethnicity             = demographic.ethnicity,
    vital_status          = str_to_title(demographic.vital_status),
    days_to_death         = as.numeric(demographic.days_to_death),
    # diagnoses.age_at_diagnosis is frequently blank in GDC exports;
    # fall back to -days_to_birth (also in days) when missing.
    age_at_diagnosis      = coalesce(
      as.numeric(diagnoses.age_at_diagnosis),
      -as.numeric(demographic.days_to_birth)
    ),
    primary_diagnosis     = diagnoses.primary_diagnosis,
    ajcc_stage            = coalesce(diagnoses.ajcc_pathologic_stage, diagnoses.ajcc_clinical_stage),
    figo_stage            = diagnoses.figo_stage,
    tumor_classification  = str_to_lower(diagnoses.classification_of_tumor),
    days_to_last_follow_up  = as.numeric(diagnoses.days_to_last_follow_up),
    # This export has no separate GDC "follow_ups" entity, so there is no
    # independent second follow-up timestamp; mirror the diagnosis-level
    # value as clinical_raw.csv does (days_to_follow_up_record ==
    # days_to_last_follow_up in every existing record).
    days_to_follow_up_record = days_to_last_follow_up,
    # Not available from this export (would require the GDC "follow_ups" entity).
    days_to_progression   = NA_real_,
    days_to_recurrence    = as.numeric(diagnoses.days_to_recurrence),
    progression_or_recurrence = diagnoses.progression_or_recurrence,
    # Not available from this export (requires the GDC "exposures" entity).
    smoking_status        = NA_character_,
    pack_years_smoked     = NA_real_,
    OS.time = if_else(
      vital_status == "Dead",
      days_to_death,
      coalesce(days_to_last_follow_up, days_to_follow_up_record)
    ),
    OS.event = if_else(vital_status == "Dead", 1L, 0L)
  ) %>%
  select(
    patient_id, gender, race, ethnicity, vital_status, days_to_death,
    age_at_diagnosis, primary_diagnosis, ajcc_stage, figo_stage,
    tumor_classification, days_to_last_follow_up, days_to_follow_up_record,
    days_to_progression, days_to_recurrence, progression_or_recurrence,
    smoking_status, pack_years_smoked, OS.time, OS.event
  )

# ---- 5. QC: survival data integrity ----
n_missing_os_time <- sum(is.na(clinical_clean$OS.time))
n_dead_no_death_days <- sum(clinical_clean$vital_status == "Dead" & is.na(clinical_clean$days_to_death))
log_msg("QC: %d / %d patients missing OS.time", n_missing_os_time, nrow(clinical_clean))
log_msg("QC: %d 'Dead' patients missing days_to_death", n_dead_no_death_days)
if (n_missing_os_time > 0) {
  warning(sprintf("%d patients have no usable survival time (kept, not dropped) — review before modeling.", n_missing_os_time))
}

log_msg("NOTE: smoking_status / pack_years_smoked are NOT in this GDC export (requires the 'exposures' entity) — all NA.")
log_msg("NOTE: days_to_progression is NOT in this GDC export (requires the 'follow_ups' entity) — all NA.")

# ---- 6. Write output (separate file for review, per user request) ----
dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
write_csv(clinical_clean, output_path, na = "")
log_msg("Wrote %d patients x %d columns -> %s", nrow(clinical_clean), ncol(clinical_clean), output_path)
log_msg("Review, then copy/rename to data/raw/clinical_raw.csv (the path Stage B's preprocess_tcga rule expects) once satisfied.")
