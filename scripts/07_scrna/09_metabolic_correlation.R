## scRNA Tier 3, step 2 — within-cell-type coupling of hypoxia/Warburg/
## lactylation programs (GSE171894).
##
## Distinct question from 05_subtype_metabolic_analysis.R (Tier 2.2), which
## tested whether these scores are ELEVATED in one population vs another
## (e.g. M2_TAM vs other myeloid). This script asks whether the programs are
## COUPLED at single-cell resolution WITHIN a single population -- do cells
## that are individually more hypoxic also individually score higher on
## lactylation, controlling for cell-type/subtype identity (so the
## correlation can't just be "both happen to be elevated in the same
## subtype"). Reads ONLY scrna_scores_percell (+ the 3 subclustering RDS
## files for subtype labels) -- no preprocessing, annotation, UCell scoring,
## or clustering is recomputed here.
##
## Population = subtype (Naive/Effector/Exhausted_CD8, CD56bright/dim_NK,
## M1_like/M2_TAM) where 04_subclustering.R assigned one, else the broader
## Tier 1 cell_type (Malignant_Epithelial, CAF, CD4_T, Treg, B_cell, DC,
## Endothelial) -- same coalesce pattern as 08_cellchat_analysis.R's
## communication_group.
##
## STATISTICAL CAVEAT (user-specified, load-bearing -- read before citing
## any p-value from scrna_metabolic_correlations.tsv): cells from the same
## patient are NOT independent biological replicates. The cell-level
## correlations below are EXPLORATORY/DESCRIPTIVE only -- n_cells is the
## number of cells, not the effective sample size, and cell-level p-values
## must never be read as patient-level evidence. The separate patient-aware
## table (scrna_metabolic_correlations_patient_aware.tsv) is the one with
## any claim to inferential validity, and even that is capped by this
## cohort's total of 4 patients -- most/all rows there are expected to
## report "insufficient_patients" rather than a fabricated correlation.
##
## Inputs (registry):  scrna_scores_percell, scrna_subcluster_cd8,
##                      scrna_subcluster_nk, scrna_subcluster_macrophage
## Outputs (registry): scrna_metabolic_correlations,
##                      scrna_metabolic_correlations_patient_aware,
##                      scrna_metabolic_correlations_scatter
##
## Standalone : Rscript scripts/07_scrna/09_metabolic_correlation.R
## Snakemake  : workflow/rules/stage_scrna.smk -> scrna_metabolic_correlation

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
  library(readr)
  library(tibble)
  library(ggplot2)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

log_msg("=== scRNA Tier 3.2 -- within-cell-type hypoxia/Warburg/lactylation coupling ===")
log_msg("CAVEAT: cell-level results below are exploratory/descriptive -- cells from the same patient are not independent replicates. See patient-aware table for anything approaching inference.")

percell_path <- boot$IN("scrna_scores_percell")
cd8_path     <- boot$IN("scrna_subcluster_cd8")
nk_path      <- boot$IN("scrna_subcluster_nk")
mac_path     <- boot$IN("scrna_subcluster_macrophage")

cell_out    <- boot$OUT("scrna_metabolic_correlations")
patient_out <- boot$OUT("scrna_metabolic_correlations_patient_aware")
plot_out    <- boot$OUT("scrna_metabolic_correlations_scatter")

PRIORITY <- boot$PAR("scrna", "metabolic_correlation", "priority_populations",
                      default = c("Exhausted_CD8","Naive_CD8","Effector_CD8","M1_like","M2_TAM","Malignant_Epithelial","CAF"))
MIN_CELLS_GROUP   <- boot$PAR("scrna", "metabolic_correlation", "min_cells_per_group", default = 10)
SMALL_GROUP_NOTE  <- boot$PAR("scrna", "metabolic_correlation", "small_group_note_threshold", default = 50)
MIN_CELLS_PATIENT <- boot$PAR("scrna", "metabolic_correlation", "min_cells_per_patient_group", default = 5)
MIN_PATIENTS_CORR <- boot$PAR("scrna", "metabolic_correlation", "min_patients_for_correlation", default = 4)
MIN_PATIENTS_MEAN <- boot$PAR("scrna", "metabolic_correlation", "min_patients_meaningful", default = 6)

# ============================================================================
# 1. LOAD + BUILD POPULATION COLUMN
# ============================================================================
percell <- read_tsv(percell_path, show_col_types = FALSE)
log_msg("Per-cell scores loaded: %d cells", nrow(percell))

extract_subtype <- function(path) {
  s <- readRDS(path)
  if (is.null(s)) return(tibble(cell_barcode = character(0), subtype = character(0)))
  tibble(cell_barcode = colnames(s), subtype = as.character(s$subtype))
}
subtype_lookup <- bind_rows(extract_subtype(cd8_path), extract_subtype(nk_path), extract_subtype(mac_path))
log_msg("Subtype labels available for %d cells", nrow(subtype_lookup))

data_full <- percell %>%
  left_join(subtype_lookup, by = "cell_barcode") %>%
  mutate(population = ifelse(!is.na(subtype) & subtype != "Unresolved", subtype, cell_type)) %>%
  filter(!is.na(population),
         !is.na(Hypoxia_UCell), !is.na(Warburg_UCell), !is.na(Lactylation_UCell))
log_msg("Cells with a resolved population + complete scores: %d", nrow(data_full))

pop_counts <- sort(table(data_full$population), decreasing = TRUE)
log_msg("Population sizes: %s", paste(sprintf("%s=%d", names(pop_counts), pop_counts), collapse = ", "))

PAIRS <- list(
  Lactylation_vs_Hypoxia = c("Lactylation_UCell", "Hypoxia_UCell"),
  Lactylation_vs_Warburg = c("Lactylation_UCell", "Warburg_UCell"),
  Hypoxia_vs_Warburg     = c("Hypoxia_UCell", "Warburg_UCell")
)

spearman_row <- function(df, x, y) {
  ok <- complete.cases(df[[x]], df[[y]])
  n <- sum(ok)
  if (n < 3) return(tibble(n_cells = n, rho = NA_real_, p_value = NA_real_))
  ct <- suppressWarnings(cor.test(df[[x]][ok], df[[y]][ok], method = "spearman"))
  tibble(n_cells = n, rho = unname(ct$estimate), p_value = ct$p.value)
}

# ============================================================================
# 2. PER-POPULATION (complete set) + ALL-CELLS-POOLED DESCRIPTIVE REFERENCE
# ============================================================================
populations <- names(pop_counts)[pop_counts >= MIN_CELLS_GROUP]
skipped <- setdiff(names(pop_counts), populations)
if (length(skipped) > 0)
  log_msg("Populations skipped (n < min_cells_per_group=%d): %s", MIN_CELLS_GROUP,
          paste(sprintf("%s(n=%d)", skipped, pop_counts[skipped]), collapse = ", "))

per_pop_rows <- lapply(populations, function(pop) {
  sub <- data_full %>% filter(population == pop)
  lapply(names(PAIRS), function(pname) {
    v <- PAIRS[[pname]]
    r <- spearman_row(sub, v[1], v[2])
    tibble(scope = "per_population", population = pop, pair = pname, var1 = v[1], var2 = v[2]) %>% bind_cols(r)
  }) %>% bind_rows()
}) %>% bind_rows()

pooled_rows <- lapply(names(PAIRS), function(pname) {
  v <- PAIRS[[pname]]
  r <- spearman_row(data_full, v[1], v[2])
  tibble(scope = "all_cells_pooled", population = "ALL_CELLS", pair = pname, var1 = v[1], var2 = v[2]) %>% bind_cols(r)
}) %>% bind_rows()

results <- bind_rows(per_pop_rows, pooled_rows) %>%
  mutate(
    priority = population %in% PRIORITY,
    small_group = scope == "per_population" & n_cells < SMALL_GROUP_NOTE,
    note = case_when(
      scope == "all_cells_pooled" ~ "descriptive reference across all cells, not part of per-population multiple-testing family",
      small_group ~ sprintf("small group (n=%d) -- interpret cautiously", n_cells),
      TRUE ~ NA_character_
    )
  ) %>%
  group_by(scope) %>%
  mutate(padj = p.adjust(p_value, method = "BH")) %>%
  ungroup() %>%
  arrange(desc(priority), scope, population, pair) %>%
  select(scope, population, priority, pair, var1, var2, n_cells, rho, p_value, padj, small_group, note)

write_tsv(results, cell_out)
log_msg("Cell-level correlations -> %s (%d rows: %d per-population, %d pooled)",
        cell_out, nrow(results), sum(results$scope == "per_population"), sum(results$scope == "all_cells_pooled"))

log_msg("=== Priority populations, cell-level (EXPLORATORY -- see caveat above) ===")
for (i in which(results$priority & results$scope == "per_population")) {
  r <- results[i, ]
  log_msg("  %-22s %-24s n=%-6d rho=%7.4f  p=%.3g  padj=%.3g  %s",
          r$population, r$pair, r$n_cells, r$rho, r$p_value, r$padj, ifelse(is.na(r$note), "", r$note))
}
log_msg("=== All-cells-pooled descriptive reference ===")
for (i in which(results$scope == "all_cells_pooled")) {
  r <- results[i, ]
  log_msg("  %-24s n=%-6d rho=%7.4f  p=%.3g  padj=%.3g", r$pair, r$n_cells, r$rho, r$p_value, r$padj)
}

# ============================================================================
# 3. PATIENT-AWARE (pseudobulk) ARM
# ============================================================================
patient_means <- data_full %>%
  group_by(sample_id, population) %>%
  summarise(n_cells_in_patient = n(),
            Hypoxia_UCell = mean(Hypoxia_UCell), Warburg_UCell = mean(Warburg_UCell),
            Lactylation_UCell = mean(Lactylation_UCell), .groups = "drop") %>%
  filter(n_cells_in_patient >= MIN_CELLS_PATIENT)
log_msg("Patient x population pseudobulk cells (>= %d cells/patient/population required): %d rows across %d patients",
        MIN_CELLS_PATIENT, nrow(patient_means), n_distinct(patient_means$sample_id))

patient_rows <- lapply(unique(patient_means$population), function(pop) {
  sub <- patient_means %>% filter(population == pop)
  n_pat <- n_distinct(sub$sample_id)
  lapply(names(PAIRS), function(pname) {
    v <- PAIRS[[pname]]
    if (n_pat < MIN_PATIENTS_CORR) {
      tibble(population = pop, pair = pname, var1 = v[1], var2 = v[2], n_patients = n_pat,
             rho = NA_real_, p_value = NA_real_,
             status = sprintf("insufficient_patients (n=%d < min=%d)", n_pat, MIN_PATIENTS_CORR))
    } else {
      r <- spearman_row(sub, v[1], v[2])
      status <- if (n_pat < MIN_PATIENTS_MEAN) sprintf("computed but underpowered (n_patients=%d) -- point estimate only, not inferential", n_pat) else "computed"
      tibble(population = pop, pair = pname, var1 = v[1], var2 = v[2], n_patients = n_pat,
             rho = r$rho, p_value = r$p_value, status = status)
    }
  }) %>% bind_rows()
}) %>% bind_rows()

patient_results <- patient_rows %>%
  mutate(priority = population %in% PRIORITY) %>%
  group_by() %>%
  mutate(padj = ifelse(is.na(p_value), NA_real_, p.adjust(p_value, method = "BH"))) %>%
  ungroup() %>%
  arrange(desc(priority), population, pair) %>%
  select(population, priority, pair, var1, var2, n_patients, rho, p_value, padj, status)

write_tsv(patient_results, patient_out)
log_msg("Patient-aware correlations -> %s (%d rows, %d computed / %d insufficient-patients)",
        patient_out, nrow(patient_results), sum(!is.na(patient_results$rho)), sum(is.na(patient_results$rho)))
for (i in seq_len(nrow(patient_results))) {
  r <- patient_results[i, ]
  rho_str <- if (is.na(r$rho)) "NA" else sprintf("%.4f", r$rho)
  log_msg("  %-22s %-24s n_patients=%d  rho=%s  %s", r$population, r$pair, r$n_patients, rho_str, r$status)
}

# ============================================================================
# 4. SCATTERPLOTS -- priority populations x 3 pairs, rho/padj/n annotated
# ============================================================================
plot_data <- data_full %>% filter(population %in% PRIORITY) %>%
  mutate(population = factor(population, levels = intersect(PRIORITY, populations))) %>%
  filter(!is.na(population))

long_plot <- bind_rows(lapply(names(PAIRS), function(pname) {
  v <- PAIRS[[pname]]
  plot_data %>% transmute(population, pair = pname, x = .data[[v[1]]], y = .data[[v[2]]])
})) %>% mutate(pair = factor(pair, levels = names(PAIRS)))

labels_df <- results %>%
  filter(scope == "per_population", priority) %>%
  mutate(pair = factor(pair, levels = names(PAIRS)),
         population = factor(population, levels = intersect(PRIORITY, populations)),
         label = sprintf("rho=%.3f\npadj=%.3g\nn=%d", rho, padj, n_cells)) %>%
  filter(!is.na(population))

p <- ggplot(long_plot, aes(x = x, y = y)) +
  geom_point(alpha = 0.12, size = 0.4, color = "#4575B4") +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.6, color = "#D73027") +
  geom_text(data = labels_df, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.1, size = 2.6, lineheight = 0.85) +
  facet_grid(population ~ pair, scales = "free") +
  labs(title = "Within-population coupling: hypoxia / Warburg / lactylation per-cell scores",
       subtitle = "Cell-level, exploratory/descriptive (patients not independent) -- rho/padj from the BH-adjusted per-population family",
       x = NULL, y = NULL) +
  theme_bw(base_size = 9) +
  theme(strip.text.y = element_text(angle = 0, hjust = 0))
ggsave(plot_out, p, width = 12, height = 2.2 * length(intersect(PRIORITY, populations)), limitsize = FALSE)
log_msg("Scatterplot -> %s", plot_out)

log_msg("=== DONE ===")
boot$finalize()
