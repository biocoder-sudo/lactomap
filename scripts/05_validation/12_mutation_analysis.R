## Stage E — Somatic mutation (MAF) validation of the canonical 13-gene risk
## model (TCGA-CESC).
##
## READ-ONLY with respect to the risk model: reads patient_strata_full
## (canonical risk_group/risk_score) and multivariate_coefficients_full (the
## 13 gene names) exactly as already computed. Never refits, never modifies
## coefficients, never redefines risk groups, never reruns anything upstream
## -- this script is a genomic validation layer on top of the already-final
## model, nothing more.
##
## MAF DATA: 287 cases, open-access "Masked Somatic Mutation" (Aliquot
## Ensemble Somatic Variant Merging and Masking workflow -- verified via the
## live GDC API before fetching: single workflow, no multi-caller
## duplication), manually fetched via gdc-client. One *.wxs.aliquot_ensemble
## _masked.maf.gz per case, under project.yaml source_data.maf_dir. Tumor_
## Sample_Barcode's first 4 hyphen-delimited fields (e.g. TCGA-XX-XXXX-01A)
## match patient_strata_full's sample_id exactly -- verified directly
## against a real file before writing this parser, not assumed.
##
## EIGHT-PART ANALYSIS (user spec, 2026-08-14):
##   1. TMB per patient (nonsynonymous) -- High/Low Wilcoxon + Spearman vs
##      continuous risk_score.
##   2. Mutation spectrum -- 6-class SNV substitution (pyrimidine-normalized:
##      purine ref/alt pairs complemented onto the C>X/T>X convention).
##   3. Recurrent driver genes (prevalence-filtered) + maftools oncoplot.
##   4. 13-gene mutation status -- frequency + High-vs-Low Fisher's exact
##      per signature gene.
##   5. Differentially mutated genes -- High-vs-Low Fisher's exact, BH
##      within the prevalence-filtered gene family (section 3's set).
##   6. Mutation vs continuous risk_score -- mutated-vs-wild-type Wilcoxon,
##      SAME prevalence-filtered gene family as section 5 (not a second,
##      differently-thresholded set).
##   7. Immune/APM genomic validation -- HLA-A/B/C, B2M, TAP1/2, TAPBP,
##      PSMB8/9, STAT1, IRF1, IFNG, JAK1/2 (identical union to apm_scores'
##      apm_mhc1+apm_ifn panels) vs risk_group, risk_score, AND the existing
##      apm_mhc1/apm_mhc2/apm_ifn transcriptional scores -- a genomic-to-
##      transcriptomic check, not just genomic-to-clinical. Genes below
##      validation.mutation.min_mutated_n are marked underpowered and
##      excluded from testing (reported, not silently dropped).
##   8. Focused metabolic/hypoxia/epigenetic mutation analysis -- the
##      INTERSECTION of (hypoxia_genes UNION lactylation_genes) with
##      section 3's already-prevalence-filtered recurrent-gene set. This is
##      a pre-defined-by-construction intersection of two independently
##      existing sets (curated biology x recurrence filter), not a post-hoc
##      cherry-pick -- reuses section 5/6's already-computed Fisher/Wilcoxon
##      results, subset to this group, rather than recomputing.
##
## Inputs (registry): patient_strata_full, multivariate_coefficients_full,
##                     apm_scores, hypoxia_genes, lactylation_genes,
##                     maf_dir (raw, rule-local -- project.yaml
##                     source_data.maf_dir)
## Outputs (registry): mutation_tmb, mutation_tmb_test, mutation_tmb_plot,
##                      mutation_spectrum, mutation_spectrum_plot,
##                      mutation_recurrent_genes, mutation_oncoplot,
##                      mutation_signature13, mutation_differential,
##                      mutation_riskscore_corr, mutation_immune_apm,
##                      mutation_metabolic_epigenetic,
##                      mutation_validation_report
## Config: validation.mutation.*
##
## Standalone : Rscript scripts/05_validation/12_mutation_analysis.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> mutation_analysis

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
  library(maftools)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(scales)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

log_msg("=== Stage E — MAF mutation validation (canonical 13-gene model, read-only) ===")

maf_dir <- boot$IN_raw("maf_dir", debug_path = file.path(boot$root, boot$.project$source_data$maf_dir))
strata_path <- boot$IN("patient_strata_full")
coef_path   <- boot$IN("multivariate_coefficients_full")
apm_path    <- boot$IN("apm_scores")
hypoxia_path<- boot$IN("hypoxia_genes")
lact_path   <- boot$IN("lactylation_genes")

tmb_out            <- boot$OUT("mutation_tmb")
tmb_test_out       <- boot$OUT("mutation_tmb_test")
tmb_plot_out       <- boot$OUT("mutation_tmb_plot")
spectrum_out       <- boot$OUT("mutation_spectrum")
spectrum_plot_out  <- boot$OUT("mutation_spectrum_plot")
recurrent_out      <- boot$OUT("mutation_recurrent_genes")
oncoplot_out       <- boot$OUT("mutation_oncoplot")
sig13_out          <- boot$OUT("mutation_signature13")
diff_out           <- boot$OUT("mutation_differential")
riskcorr_out       <- boot$OUT("mutation_riskscore_corr")
immune_apm_out     <- boot$OUT("mutation_immune_apm")
metab_epi_out      <- boot$OUT("mutation_metabolic_epigenetic")
report_out         <- boot$OUT("mutation_validation_report")

NONSYN     <- unlist(boot$PAR("validation", "mutation", "nonsyn_classes", default = list(
  "Missense_Mutation","Nonsense_Mutation","Nonstop_Mutation","Frame_Shift_Del",
  "Frame_Shift_Ins","In_Frame_Del","In_Frame_Ins","Splice_Site","Translation_Start_Site")))
EXOME_MB   <- as.numeric(boot$PAR("validation", "mutation", "exome_size_mb", default = 38))
PREV_MIN   <- as.numeric(boot$PAR("validation", "mutation", "recurrent_prevalence_min", default = 0.05))
MIN_N      <- as.integer(boot$PAR("validation", "mutation", "min_mutated_n", default = 3))
IMMUNE_APM_GENES <- unlist(boot$PAR("validation", "mutation", "immune_apm_genes", default = list(
  "HLA-A","HLA-B","HLA-C","B2M","TAP1","TAP2","TAPBP","PSMB8","PSMB9","STAT1","IRF1","IFNG","JAK1","JAK2")))

fisher_2x2_p <- function(a, b, c, d) {
  tryCatch(fisher.test(matrix(c(a, b, c, d), nrow = 2))$p.value, error = function(e) NA_real_)
}

# ============================================================================
# 0. LOAD + MERGE MAF, RESTRICT TO THE CANONICAL COHORT
# ============================================================================
strata   <- read_tsv(strata_path, show_col_types = FALSE)
coef_tbl <- read_tsv(coef_path, show_col_types = FALSE)
apm      <- read_tsv(apm_path, show_col_types = FALSE)
GENES_13 <- coef_tbl$gene
log_msg(sprintf("Canonical model: %d genes (%s)", length(GENES_13), paste(GENES_13, collapse = ", ")))

maf_files <- list.files(maf_dir, pattern = "\\.maf\\.gz$", recursive = TRUE, full.names = TRUE)
log_msg(sprintf("Found %d MAF files under %s", length(maf_files), maf_dir))

NEEDED_COLS <- c("Hugo_Symbol", "Chromosome", "Start_Position", "End_Position",
                  "Variant_Classification", "Variant_Type", "Reference_Allele",
                  "Tumor_Seq_Allele1", "Tumor_Seq_Allele2", "Tumor_Sample_Barcode",
                  "HGVSp_Short", "t_depth", "t_alt_count")

read_one_maf <- function(path) {
  tryCatch({
    data.table::fread(cmd = paste("zcat", shQuote(path)), skip = "Hugo_Symbol",
                       sep = "\t", header = TRUE, data.table = FALSE, quote = "",
                       select = NEEDED_COLS, showProgress = FALSE)
  }, error = function(e) {
    log_msg(sprintf("  WARNING: failed to read %s (%s) -- skipping", basename(path), conditionMessage(e)))
    NULL
  })
}

maf_list <- lapply(maf_files, read_one_maf)
maf_list <- Filter(Negate(is.null), maf_list)
maf_all <- bind_rows(maf_list) %>%
  mutate(sample_id = str_extract(Tumor_Sample_Barcode, "^TCGA-[^-]+-[^-]+-[^-]+"))
## NOTE: sample universe is derived from mutation ROWS actually read, not
## re-verified per-file for the (essentially unheard-of in real WXS data)
## edge case of a case with a literal zero mutation calls -- such a file has
## no data row to read a barcode from at all. Logged explicitly below so a
## real gap would be visible (files vs unique samples), not silently assumed away.
n_unique_samples <- n_distinct(maf_all$sample_id)
log_msg(sprintf("MAF files: %d | unique samples with >=1 mutation row: %d%s",
                length(maf_files), n_unique_samples,
                if (n_unique_samples < length(maf_files)) sprintf(" (%d file(s) may be fully mutation-free -- see NOTE in script)", length(maf_files) - n_unique_samples) else ""))

shared <- intersect(unique(maf_all$sample_id), strata$sample_id)
log_msg(sprintf("Matched cohort (MAF x patient_strata_full): %d samples (MAF-only: %d, strata-only: %d)",
                length(shared), length(setdiff(unique(maf_all$sample_id), strata$sample_id)),
                length(setdiff(strata$sample_id, unique(maf_all$sample_id)))))
strata_shared <- strata %>% filter(sample_id %in% shared)
maf_matched <- maf_all %>% filter(sample_id %in% shared)

# ============================================================================
# 1. TMB PER PATIENT
# ============================================================================
log_msg("=== Section 1: Tumor mutational burden ===")
tmb_counts <- maf_matched %>% filter(Variant_Classification %in% NONSYN) %>%
  count(sample_id, name = "n_nonsyn_mut")

tmb_tbl <- tibble(sample_id = shared) %>%
  left_join(tmb_counts, by = "sample_id") %>%
  mutate(n_nonsyn_mut = replace_na(n_nonsyn_mut, 0L), TMB = n_nonsyn_mut / EXOME_MB) %>%
  left_join(strata_shared %>% select(sample_id, risk_group, risk_score), by = "sample_id")
write_tsv(tmb_tbl, tmb_out)

hi <- tmb_tbl$TMB[tmb_tbl$risk_group == "High"]; lo <- tmb_tbl$TMB[tmb_tbl$risk_group == "Low"]
wt_tmb <- wilcox.test(hi, lo)
sp_tmb <- suppressWarnings(cor.test(tmb_tbl$risk_score, tmb_tbl$TMB, method = "spearman"))
tmb_test_tbl <- tibble(
  test = c("High_vs_Low_Wilcoxon", "risk_score_Spearman"),
  n = c(length(hi) + length(lo), nrow(tmb_tbl)),
  estimate = c(NA_real_, unname(sp_tmb$estimate)),
  direction = c(ifelse(median(hi) > median(lo), "High > Low", "Low > High"),
                ifelse(sp_tmb$estimate > 0, "positive", "negative")),
  pval = c(wt_tmb$p.value, sp_tmb$p.value)
)
write_tsv(tmb_test_tbl, tmb_test_out)
log_msg(sprintf("  TMB High-vs-Low: median High=%.2f Low=%.2f, p=%.4g (%s)",
                median(hi), median(lo), wt_tmb$p.value, tmb_test_tbl$direction[1]))
log_msg(sprintf("  TMB vs risk_score: rho=%+.3f, p=%.4g", sp_tmb$estimate, sp_tmb$p.value))

p_tmb <- ggplot(tmb_tbl, aes(risk_group, TMB, fill = risk_group)) +
  geom_boxplot(outlier.alpha = 0.4, width = 0.6) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1), name = "TMB (mutations/Mb)") +
  scale_fill_manual(values = c(High = "#D55E00", Low = "#0072B2")) +
  labs(title = "Tumor Mutational Burden by Risk Group",
       subtitle = sprintf("TCGA-CESC n=%d | Wilcoxon p=%.3g", nrow(tmb_tbl), wt_tmb$p.value), x = NULL) +
  theme_classic(base_size = 11) + theme(legend.position = "none")
ggsave(tmb_plot_out, p_tmb, width = 5, height = 5.5)
log_msg(sprintf("TMB outputs -> %s, %s, %s", tmb_out, tmb_test_out, tmb_plot_out))

# ============================================================================
# 2. MUTATION SPECTRUM
# ============================================================================
log_msg("=== Section 2: Mutation spectrum ===")
COMPLEMENT <- c(A = "T", T = "A", C = "G", G = "C")
snv <- maf_matched %>%
  filter(Variant_Type == "SNP", Reference_Allele %in% names(COMPLEMENT), Tumor_Seq_Allele2 %in% names(COMPLEMENT)) %>%
  mutate(
    is_purine = Reference_Allele %in% c("A", "G"),
    ref2 = ifelse(is_purine, COMPLEMENT[Reference_Allele], Reference_Allele),
    alt2 = ifelse(is_purine, COMPLEMENT[Tumor_Seq_Allele2], Tumor_Seq_Allele2),
    subst_class = paste0(ref2, ">", alt2)
  ) %>%
  filter(ref2 != alt2, subst_class %in% c("C>A","C>G","C>T","T>A","T>C","T>G"))

spectrum_tbl <- snv %>% count(sample_id, subst_class) %>%
  complete(sample_id = shared, subst_class = c("C>A","C>G","C>T","T>A","T>C","T>G"), fill = list(n = 0)) %>%
  group_by(sample_id) %>% mutate(total = sum(n), fraction = ifelse(total > 0, n / total, NA_real_)) %>% ungroup()
write_tsv(spectrum_tbl, spectrum_out)

cohort_spectrum <- spectrum_tbl %>% group_by(subst_class) %>% summarise(total_n = sum(n), .groups = "drop") %>%
  mutate(fraction = total_n / sum(total_n)) %>% arrange(desc(fraction))
log_msg("Cohort-level substitution class fractions:")
for (i in seq_len(nrow(cohort_spectrum))) log_msg(sprintf("  %-5s %5d (%.1f%%)", cohort_spectrum$subst_class[i], cohort_spectrum$total_n[i], 100*cohort_spectrum$fraction[i]))

p_spectrum <- ggplot(cohort_spectrum, aes(x = reorder(subst_class, -fraction), y = fraction, fill = subst_class)) +
  geom_col() + labs(title = "Cohort-Level SNV Substitution Spectrum", x = NULL, y = "Fraction of SNVs") +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  theme_classic(base_size = 11) + theme(legend.position = "none")
ggsave(spectrum_plot_out, p_spectrum, width = 6, height = 5)
log_msg(sprintf("Spectrum outputs -> %s, %s", spectrum_out, spectrum_plot_out))

# ============================================================================
# 3. RECURRENT DRIVER GENES + ONCOPLOT
# ============================================================================
log_msg("=== Section 3: Recurrent driver genes ===")
gene_prev <- maf_matched %>% filter(Variant_Classification %in% NONSYN) %>%
  distinct(Hugo_Symbol, sample_id) %>%
  count(Hugo_Symbol, name = "n_samples_mutated") %>%
  mutate(prevalence = n_samples_mutated / length(shared)) %>%
  arrange(desc(prevalence))

recurrent_genes <- gene_prev %>% filter(prevalence >= PREV_MIN, n_samples_mutated >= MIN_N)
write_tsv(recurrent_genes, recurrent_out)
log_msg(sprintf("Recurrent genes (prevalence >= %.0f%%, n >= %d): %d / %d genes with any mutation",
                100 * PREV_MIN, MIN_N, nrow(recurrent_genes), nrow(gene_prev)))
log_msg(sprintf("Top 10: %s", paste(sprintf("%s(%.0f%%)", head(recurrent_genes$Hugo_Symbol, 10), 100*head(recurrent_genes$prevalence, 10)), collapse = ", ")))

## maf_matched already has a Tumor_Sample_Barcode column (the raw MAF
## aliquot barcode, e.g. TCGA-XX-XXXX-01A-11D-A42O-09) -- drop it and
## replace with the derived sample_id (matches clin_for_plot's barcode
## below) rather than rename(), which errors on the resulting duplicate name.
maf_for_plot <- maf_matched %>%
  filter(!is.na(Chromosome), !is.na(Start_Position), !is.na(End_Position)) %>%
  select(-Tumor_Sample_Barcode) %>%
  mutate(Tumor_Sample_Barcode = sample_id)
clin_for_plot <- strata_shared %>% rename(Tumor_Sample_Barcode = sample_id) %>%
  select(Tumor_Sample_Barcode, risk_group, risk_score)

maf_obj <- tryCatch(
  read.maf(maf = maf_for_plot, clinicalData = clin_for_plot, vc_nonSyn = NONSYN, verbose = FALSE),
  error = function(e) { log_msg(sprintf("  read.maf() failed: %s -- oncoplot skipped.", conditionMessage(e))); NULL }
)

if (!is.null(maf_obj) && nrow(recurrent_genes) > 0) {
  top_genes <- head(recurrent_genes$Hugo_Symbol, min(30, nrow(recurrent_genes)))
  pdf(oncoplot_out, width = 12, height = max(6, length(top_genes) * 0.25))
  tryCatch(
    oncoplot(maf_obj, genes = top_genes, clinicalFeatures = "risk_group", sortByAnnotation = TRUE,
             top = length(top_genes), showTumorSampleBarcodes = FALSE),
    error = function(e) log_msg(sprintf("  oncoplot() failed: %s", conditionMessage(e)))
  )
  dev.off()
  log_msg(sprintf("Oncoplot -> %s (top %d genes)", oncoplot_out, length(top_genes)))
} else {
  pdf(oncoplot_out, width = 6, height = 4)
  plot.new(); text(0.5, 0.5, "Oncoplot unavailable -- see log.")
  dev.off()
  log_msg("Oncoplot skipped (read.maf() failed or no recurrent genes).")
}

# ============================================================================
# 4. 13-GENE SIGNATURE MUTATION STATUS
# ============================================================================
log_msg("=== Section 4: 13-gene signature mutation status ===")
sig13_mut <- maf_matched %>% filter(Variant_Classification %in% NONSYN, Hugo_Symbol %in% GENES_13) %>%
  distinct(Hugo_Symbol, sample_id)

sample_risk <- strata_shared %>% select(sample_id, risk_group)
sig13_summary <- tibble(gene = GENES_13) %>%
  rowwise() %>%
  mutate(
    mutated_samples = list(sig13_mut$sample_id[sig13_mut$Hugo_Symbol == gene]),
    n_mutated = length(mutated_samples),
    prevalence = n_mutated / length(shared),
    n_mut_high = sum(sample_risk$sample_id[sample_risk$risk_group == "High"] %in% mutated_samples),
    n_mut_low  = sum(sample_risk$sample_id[sample_risk$risk_group == "Low"]  %in% mutated_samples),
    n_high = sum(sample_risk$risk_group == "High"), n_low = sum(sample_risk$risk_group == "Low"),
    fisher_p = if (n_mutated >= 1) fisher_2x2_p(n_mut_high, n_high - n_mut_high, n_mut_low, n_low - n_mut_low) else NA_real_
  ) %>%
  ungroup() %>% select(-mutated_samples) %>%
  mutate(padj = p.adjust(fisher_p, method = "BH")) %>%
  arrange(desc(n_mutated))
write_tsv(sig13_summary, sig13_out)
log_msg(sprintf("13-gene mutation status -> %s", sig13_out))
for (i in seq_len(nrow(sig13_summary))) {
  r <- sig13_summary[i, ]
  log_msg(sprintf("  %-10s n_mutated=%-3d prevalence=%.1f%%  High=%d/%d Low=%d/%d  p=%s",
                  r$gene, r$n_mutated, 100*r$prevalence, r$n_mut_high, r$n_high, r$n_mut_low, r$n_low,
                  if (is.na(r$fisher_p)) "NA (no mutations)" else sprintf("%.4g", r$fisher_p)))
}

# ============================================================================
# 5 & 6. DIFFERENTIAL MUTATION (High vs Low) + MUTATION vs CONTINUOUS RISK SCORE
#         -- SAME prevalence-filtered gene family (section 3's recurrent_genes)
# ============================================================================
log_msg("=== Sections 5-6: Differential mutation + continuous risk_score, prevalence-filtered genes ===")
diff_genes <- recurrent_genes$Hugo_Symbol
diff_mut_status <- maf_matched %>% filter(Variant_Classification %in% NONSYN, Hugo_Symbol %in% diff_genes) %>%
  distinct(Hugo_Symbol, sample_id)

gene_mutated_samples <- split(diff_mut_status$sample_id, diff_mut_status$Hugo_Symbol)
sample_riskscore <- strata_shared %>% select(sample_id, risk_group, risk_score)

diff_summary <- tibble(gene = diff_genes) %>%
  rowwise() %>%
  mutate(
    mut_samples = list(gene_mutated_samples[[gene]] %||% character(0)),
    n_mut_high = sum(sample_riskscore$sample_id[sample_riskscore$risk_group == "High"] %in% mut_samples),
    n_mut_low  = sum(sample_riskscore$sample_id[sample_riskscore$risk_group == "Low"]  %in% mut_samples),
    n_high = sum(sample_riskscore$risk_group == "High"), n_low = sum(sample_riskscore$risk_group == "Low"),
    fisher_p = fisher_2x2_p(n_mut_high, n_high - n_mut_high, n_mut_low, n_low - n_mut_low),
    direction = ifelse(n_mut_high / n_high > n_mut_low / n_low, "enriched_in_High", "enriched_in_Low")
  ) %>% ungroup() %>% select(-mut_samples) %>%
  mutate(padj = p.adjust(fisher_p, method = "BH")) %>% arrange(padj)
write_tsv(diff_summary, diff_out)
log_msg(sprintf("Differential mutation (%d genes tested) -> %s", nrow(diff_summary), diff_out))
n_sig_diff <- sum(diff_summary$padj < 0.05, na.rm = TRUE)
log_msg(sprintf("  Significant at FDR<0.05: %d/%d", n_sig_diff, nrow(diff_summary)))

riskcorr_tbl <- tibble(gene = diff_genes) %>%
  rowwise() %>%
  mutate(
    mut_samples = list(gene_mutated_samples[[gene]] %||% character(0)),
    n_mutated = length(mut_samples),
    risk_mut = list(sample_riskscore$risk_score[sample_riskscore$sample_id %in% mut_samples]),
    risk_wt  = list(sample_riskscore$risk_score[!sample_riskscore$sample_id %in% mut_samples]),
    median_risk_mutated = median(unlist(risk_mut)), median_risk_wt = median(unlist(risk_wt)),
    wilcox_p = tryCatch(wilcox.test(unlist(risk_mut), unlist(risk_wt))$p.value, error = function(e) NA_real_),
    direction = ifelse(median_risk_mutated > median_risk_wt, "mutated_higher_risk", "wt_higher_risk")
  ) %>% ungroup() %>% select(-mut_samples, -risk_mut, -risk_wt) %>%
  mutate(padj = p.adjust(wilcox_p, method = "BH")) %>% arrange(padj)
write_tsv(riskcorr_tbl, riskcorr_out)
log_msg(sprintf("Mutation vs continuous risk_score (%d genes tested) -> %s", nrow(riskcorr_tbl), riskcorr_out))

# ============================================================================
# 7. IMMUNE/APM GENOMIC VALIDATION
# ============================================================================
log_msg("=== Section 7: Immune/APM genomic validation ===")
immune_mut <- maf_matched %>% filter(Variant_Classification %in% NONSYN, Hugo_Symbol %in% IMMUNE_APM_GENES) %>%
  distinct(Hugo_Symbol, sample_id)
immune_mut_samples <- split(immune_mut$sample_id, immune_mut$Hugo_Symbol)

apm_shared <- apm %>% filter(sample_id %in% shared) %>% select(sample_id, apm_mhc1, apm_mhc2, apm_ifn)

immune_apm_tbl <- tibble(gene = IMMUNE_APM_GENES) %>%
  rowwise() %>%
  mutate(
    mut_samples = list(immune_mut_samples[[gene]] %||% character(0)),
    n_mutated = length(mut_samples),
    prevalence = n_mutated / length(shared),
    powered = n_mutated >= MIN_N
  ) %>% ungroup()

test_immune_gene <- function(gene, mut_samples) {
  mut_flag <- shared %in% mut_samples
  rs <- sample_riskscore[match(shared, sample_riskscore$sample_id), ]
  ap <- apm_shared[match(shared, apm_shared$sample_id), ]
  n_h <- sum(rs$risk_group == "High"); n_l <- sum(rs$risk_group == "Low")
  n_mh <- sum(mut_flag & rs$risk_group == "High"); n_ml <- sum(mut_flag & rs$risk_group == "Low")
  tibble(
    gene = gene,
    fisher_risk_group_p = fisher_2x2_p(n_mh, n_h - n_mh, n_ml, n_l - n_ml),
    wilcox_risk_score_p = tryCatch(wilcox.test(rs$risk_score[mut_flag], rs$risk_score[!mut_flag])$p.value, error = function(e) NA_real_),
    wilcox_apm_mhc1_p   = tryCatch(wilcox.test(ap$apm_mhc1[mut_flag], ap$apm_mhc1[!mut_flag])$p.value, error = function(e) NA_real_),
    wilcox_apm_mhc2_p   = tryCatch(wilcox.test(ap$apm_mhc2[mut_flag], ap$apm_mhc2[!mut_flag])$p.value, error = function(e) NA_real_),
    wilcox_apm_ifn_p    = tryCatch(wilcox.test(ap$apm_ifn[mut_flag],  ap$apm_ifn[!mut_flag])$p.value,  error = function(e) NA_real_),
    apm_mhc1_direction  = ifelse(mean(ap$apm_mhc1[mut_flag]) < mean(ap$apm_mhc1[!mut_flag]), "mutated_lower_MHC-I", "mutated_higher_or_equal_MHC-I")
  )
}

powered_genes <- immune_apm_tbl %>% filter(powered) %>% pull(gene)
log_msg(sprintf("Immune/APM genes: %d/%d powered (n_mutated >= %d): %s",
                length(powered_genes), length(IMMUNE_APM_GENES), MIN_N, paste(powered_genes, collapse = ", ")))
underpowered_genes <- setdiff(IMMUNE_APM_GENES, powered_genes)
if (length(underpowered_genes) > 0) log_msg(sprintf("  Underpowered (skipped): %s", paste(underpowered_genes, collapse = ", ")))

if (length(powered_genes) > 0) {
  test_results <- bind_rows(lapply(powered_genes, function(g) test_immune_gene(g, immune_mut_samples[[g]] %||% character(0))))
  ## BH within EACH test type's own family (across the powered genes) --
  ## same per-test-type family convention as apm_immune_correlation/TLS
  ## elsewhere in this pipeline, not one pooled family across different
  ## test types.
  test_pcols <- c("fisher_risk_group_p", "wilcox_risk_score_p", "wilcox_apm_mhc1_p", "wilcox_apm_mhc2_p", "wilcox_apm_ifn_p")
  test_results <- test_results %>% mutate(across(all_of(test_pcols), ~ p.adjust(.x, method = "BH"), .names = "{.col}adj"))
  immune_apm_final <- immune_apm_tbl %>% select(gene, n_mutated, prevalence, powered) %>%
    left_join(test_results, by = "gene")
} else {
  immune_apm_final <- immune_apm_tbl %>% select(gene, n_mutated, prevalence, powered) %>%
    mutate(note = "underpowered -- no immune/APM gene reached min_mutated_n")
}
write_tsv(immune_apm_final, immune_apm_out)
log_msg(sprintf("Immune/APM genomic validation -> %s", immune_apm_out))

# ============================================================================
# 8. FOCUSED METABOLIC/HYPOXIA/EPIGENETIC MUTATION ANALYSIS
# ============================================================================
log_msg("=== Section 8: Metabolic/hypoxia/epigenetic mutation analysis ===")
hypoxia_tbl <- read_tsv(hypoxia_path, show_col_types = FALSE)
lact_tbl    <- read_tsv(lact_path, show_col_types = FALSE)
metab_epi_genes <- union(hypoxia_tbl$gene, lact_tbl$gene)

## Pre-defined intersection of two independently-existing sets (curated
## biology x section 3's recurrence filter) -- not a post-hoc/cherry-picked
## selection. Reuses sections 5/6's already-computed results.
metab_epi_recurrent <- intersect(metab_epi_genes, diff_genes)
log_msg(sprintf("Curated hypoxia/lactylation genes recurrent enough to test: %d/%d (%s)",
                length(metab_epi_recurrent), length(metab_epi_genes), paste(metab_epi_recurrent, collapse = ", ")))

if (length(metab_epi_recurrent) > 0) {
  metab_epi_tbl <- diff_summary %>% filter(gene %in% metab_epi_recurrent) %>%
    left_join(riskcorr_tbl %>% select(gene, wilcox_risk_score_p = wilcox_p, riskscore_direction = direction), by = "gene") %>%
    mutate(gene_set = case_when(gene %in% hypoxia_tbl$gene & gene %in% lact_tbl$gene ~ "hypoxia+lactylation",
                                 gene %in% hypoxia_tbl$gene ~ "hypoxia", TRUE ~ "lactylation")) %>%
    arrange(padj)
} else {
  metab_epi_tbl <- tibble(note = "No curated hypoxia/lactylation gene cleared the recurrent-prevalence filter in this cohort.")
}
write_tsv(metab_epi_tbl, metab_epi_out)
log_msg(sprintf("Metabolic/epigenetic focused analysis -> %s", metab_epi_out))

# ============================================================================
# INTEGRATED REPORT
# ============================================================================
top_diff <- diff_summary %>% filter(padj < 0.05) %>% arrange(padj) %>% head(5)
report_lines <- c(
  "# Stage E MAF Mutation Validation -- Summary",
  "",
  sprintf("Cohort: %d samples matched between MAF (%d files) and patient_strata_full (%d samples).",
          length(shared), length(maf_files), nrow(strata)),
  "",
  "## 1. TMB",
  sprintf("- Median TMB: High=%.2f, Low=%.2f mut/Mb (Wilcoxon p=%.3g, %s).", median(hi), median(lo), wt_tmb$p.value, tmb_test_tbl$direction[1]),
  sprintf("- TMB vs continuous risk_score: Spearman rho=%+.3f, p=%.3g.", sp_tmb$estimate, sp_tmb$p.value),
  "",
  "## 2. Mutation spectrum",
  sprintf("- Dominant substitution class: %s (%.1f%% of SNVs).", cohort_spectrum$subst_class[1], 100*cohort_spectrum$fraction[1]),
  "",
  "## 3. Recurrent driver genes",
  sprintf("- %d/%d mutated genes clear the %.0f%% prevalence / n>=%d filter. Top 5: %s.",
          nrow(recurrent_genes), nrow(gene_prev), 100*PREV_MIN, MIN_N, paste(head(recurrent_genes$Hugo_Symbol, 5), collapse = ", ")),
  "",
  "## 4. 13-gene signature mutation status",
  sprintf("- Signature genes with >=1 mutation observed: %d/%d.", sum(sig13_summary$n_mutated >= 1), length(GENES_13)),
  "",
  "## 5-6. Differential mutation / continuous risk_score",
  sprintf("- %d/%d prevalence-filtered genes significant (FDR<0.05) for High-vs-Low mutation enrichment.", n_sig_diff, nrow(diff_summary)),
  if (nrow(top_diff) > 0) sprintf("- Top hits: %s.", paste(sprintf("%s(%s,padj=%.3g)", top_diff$gene, top_diff$direction, top_diff$padj), collapse = "; ")) else "- No gene reached FDR<0.05.",
  "",
  "## 7. Immune/APM genomic validation",
  sprintf("- %d/%d immune/APM genes powered for testing (n_mutated>=%d); %d underpowered.",
          length(powered_genes), length(IMMUNE_APM_GENES), MIN_N, length(underpowered_genes)),
  "",
  "## 8. Metabolic/hypoxia/epigenetic mutation analysis",
  sprintf("- %d curated hypoxia/lactylation genes cleared the recurrence filter: %s.",
          length(metab_epi_recurrent), if (length(metab_epi_recurrent) > 0) paste(metab_epi_recurrent, collapse = ", ") else "none"),
  "",
  "*Canonical 13-gene risk model was read-only throughout -- no refit, no coefficient changes, no risk-group redefinition.*"
)
writeLines(report_lines, report_out)
log_msg(sprintf("Integrated report -> %s", report_out))

log_msg("=== DONE ===")
boot$finalize()
