## Stage E.12 — DNA Methylation Analysis (HM450 array, promoter CpGs).
##
## Added 2026-08-13. Mirrors LactoMap_rerun's scripts/05_validation/
## 13_methylation_analysis.R, deliberately NOT folded into this replica's
## generic {omics} multi_omics_validation wildcard (07_multi_omics_
## validation.R) -- that wildcard enforces a single burden/DE-test + one-plot
## contract that fits mirna/cnv but would lose most of what the reference
## methylation methodology actually does (promoter-CpG restriction, limma DMP
## calling, signature-gene promoter methylation, methylation-expression
## correlation, 3 separate figures). Given its own dedicated rule instead,
## the same way immune_checkpoint/mechanism_immune_correlation got their own
## rules rather than being squeezed into immune_infiltration.
##
## Adaptations from the reference:
##   - Signature genes: this replica's canonical 13-gene lasso_signature
##     (LASSO-selected genes feeding the full multivariate model), not the
##     reference's old CSRP2/ALDOC/JUN 3-gene toy signature.
##   - Raw data layout: 303 *.methylation_array.sesame.level3betas.txt files
##     under data/raw/DNA_Methylation_data/<file_uuid>/ (gdc-client's
##     one-subdirectory-per-file convention -- same as cnv_dir/mirna), not
##     the reference's flat data/raw/tcga_cesc/methylation/<file_id>.txt +
##     a pre-built methylation_manifest.tsv. File UUID -> TCGA sample barcode
##     is instead resolved live via the GDC REST API (cached), identical
##     pattern to the mirna/cnv branches in 07_multi_omics_validation.R.
##   - Thresholds (promoter contexts, hyper/hypo cutoffs, IQR filter, DMP
##     padj/delta-beta cutoffs) moved to config/params.yaml
##     (validation.methylation.*) rather than hardcoded -- values themselves
##     carried over from the reference unchanged, no reason found to alter
##     them.
##   - HM450 CpG annotation (promoter regions, gene mapping) via
##     IlluminaHumanMethylation450kanno.ilmn12.hg19, added as a real conda
##     dependency to workflow/envs/r-tcga.yaml (available on bioconda,
##     unlike ESTIMATE/CIBERSORT -- not soft-optional, this script requires
##     it).
##   - Methylation-expression correlation figure: a single faceted ggplot
##     (facet_wrap ~ gene, with per-facet rho/p annotations from a precomputed
##     label table) instead of the reference's patchwork::wrap_plots(nrow=1)
##     -- with 13 signature genes instead of 3, a single fixed row of panels
##     doesn't scale; faceting does, and avoids adding a patchwork dependency
##     for one figure.
##
## Inputs (registry):  patient_strata_full, vst_batch_corrected, lasso_signature
## Raw input (rule-local, not registry): project.yaml source_data.methylation_dir
## Outputs (registry):  methylation_global, methylation_dmp, methylation_sig_genes
##                       methylation_volcano, methylation_heatmap,
##                       methylation_sig_genes_plot, methylation_expression_corr
##
## Standalone : Rscript scripts/05_validation/11_methylation_analysis.R
## Snakemake  : workflow/rules/stage_e_validation.smk -> methylation_analysis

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
  library(limma)
  library(httr)
  library(jsonlite)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

log_msg("=== Stage E.12 — DNA methylation analysis (HM450, promoter CpGs) ===")

strata_path <- boot$IN("patient_strata_full")
vst_path    <- boot$IN("vst_batch_corrected")
lasso_path  <- boot$IN("lasso_signature")

meth_dir <- boot$IN_raw(
  "methylation_dir",
  debug_path = file.path(boot$root, boot$.project$source_data$methylation_dir)
)

global_out     <- boot$OUT("methylation_global")
dmp_out        <- boot$OUT("methylation_dmp")
sig_out        <- boot$OUT("methylation_sig_genes")
volcano_out    <- boot$OUT("methylation_volcano")
heatmap_out    <- boot$OUT("methylation_heatmap")
sig_plot_out   <- boot$OUT("methylation_sig_genes_plot")
corr_plot_out  <- boot$OUT("methylation_expression_corr")

PROMOTER_CONTEXTS <- unlist(boot$PAR("validation", "methylation", "promoter_contexts",
                                      default = c("TSS200", "TSS1500", "5'UTR", "1stExon")))
HYPER_THR    <- boot$PAR("validation", "methylation", "hyper_threshold",       default = 0.6)
HYPO_THR     <- boot$PAR("validation", "methylation", "hypo_threshold",        default = 0.2)
IQR_CUTOFF   <- boot$PAR("validation", "methylation", "iqr_cutoff",            default = 0.05)
DMP_PADJ     <- boot$PAR("validation", "methylation", "dmp_padj_cutoff",       default = 0.05)
DMP_DBETA    <- boot$PAR("validation", "methylation", "dmp_delta_beta_cutoff", default = 0.1)

strata <- read_tsv(strata_path, show_col_types = FALSE)
sig_genes <- read_tsv(lasso_path, show_col_types = FALSE)$gene
log_msg("Cohort: %d samples | signature: %d genes (%s)",
        nrow(strata), length(sig_genes), paste(sig_genes, collapse = ", "))

# ============================================================================
# 1. HM450 ANNOTATION — promoter CpGs + signature-gene CpGs
# ============================================================================
ANNO_PKG <- "IlluminaHumanMethylation450kanno.ilmn12.hg19"
if (!requireNamespace(ANNO_PKG, quietly = TRUE))
  stop(sprintf("Package '%s' is required (added to workflow/envs/r-tcga.yaml) -- env may need rebuilding.", ANNO_PKG))

log_msg("Loading HM450 annotation from %s...", ANNO_PKG)
utils::data("Locations",    package = ANNO_PKG)
utils::data("Other",        package = ANNO_PKG)
utils::data("Islands.UCSC", package = ANNO_PKG)

loc_df <- as.data.frame(Locations) %>% rownames_to_column("cpg_id")
oth_df <- as.data.frame(Other) %>% rownames_to_column("cpg_id") %>%
  select(cpg_id, UCSC_RefGene_Name, UCSC_RefGene_Group)
isl_df <- as.data.frame(Islands.UCSC) %>% rownames_to_column("cpg_id") %>%
  select(cpg_id, Relation_to_Island)

anno_df <- loc_df %>%
  left_join(oth_df, by = "cpg_id") %>%
  left_join(isl_df, by = "cpg_id") %>%
  rename(chr_loc = chr, pos_loc = pos)
log_msg("HM450 annotation: %d CpGs", nrow(anno_df))

parse_genes <- function(x) unique(trimws(unlist(strsplit(x, ";"))))
promoter_pattern <- paste(PROMOTER_CONTEXTS, collapse = "|")

promoter_cpgs <- anno_df %>%
  filter(!is.na(UCSC_RefGene_Group), grepl(promoter_pattern, UCSC_RefGene_Group)) %>%
  pull(cpg_id)
log_msg("Promoter CpGs in HM450 annotation: %d", length(promoter_cpgs))

sig_cpgs <- anno_df %>%
  filter(!is.na(UCSC_RefGene_Name), nchar(UCSC_RefGene_Name) > 0) %>%
  filter(sapply(UCSC_RefGene_Name, function(x) any(sig_genes %in% parse_genes(x)))) %>%
  mutate(gene = sapply(UCSC_RefGene_Name, function(x) {
    g <- parse_genes(x); g[g %in% sig_genes][1]
  })) %>%
  filter(!is.na(gene), grepl(promoter_pattern, UCSC_RefGene_Group))
log_msg("Promoter CpGs overlapping signature genes: %d (%d/%d genes have >=1)",
        nrow(sig_cpgs), n_distinct(sig_cpgs$gene), length(sig_genes))

# ============================================================================
# 2. LOCATE RAW FILES + RESOLVE FILE UUID -> TCGA SAMPLE BARCODE (GDC API, cached)
# ============================================================================
meth_files <- list.files(meth_dir, pattern = "\\.methylation_array\\.sesame\\.level3betas\\.txt$",
                          full.names = TRUE, recursive = TRUE)
if (length(meth_files) == 0)
  stop("No methylation beta-value files found under ", meth_dir,
       " -- raw data is fetched manually, verify the GDC download is complete and placed there.")
log_msg("Found %d methylation beta-value files", length(meth_files))

## GDC download structure: <file_uuid>/<filename>.txt (dir name = file UUID).
file_uuids <- basename(dirname(meth_files))

barcode_cache <- file.path(boot$root, "data", "raw", "omics", "methylation_barcode_map.rds")
dir.create(dirname(barcode_cache), recursive = TRUE, showWarnings = FALSE)

if (file.exists(barcode_cache)) {
  log_msg("Using cached methylation barcode map: %s", barcode_cache)
  barcode_df <- readRDS(barcode_cache)
} else {
  log_msg("Querying GDC API for %d methylation file UUIDs (batch size 300)...", length(file_uuids))
  batch_size <- 300L
  batches    <- split(file_uuids, ceiling(seq_along(file_uuids) / batch_size))

  barcode_lst <- lapply(seq_along(batches), function(i) {
    batch <- batches[[i]]
    log_msg("  GDC API batch %d / %d (%d UUIDs)", i, length(batches), length(batch))
    body <- list(
      filters = list(op = "in", content = list(field = "file_id", value = as.list(batch))),
      fields  = "file_id,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type",
      size    = length(batch)
    )
    resp <- httr::POST(
      "https://api.gdc.cancer.gov/files",
      body = jsonlite::toJSON(body, auto_unbox = TRUE),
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
  log_msg("Methylation barcode map cached (%d records): %s", nrow(barcode_df), barcode_cache)
}

file_df <- tibble(path = meth_files, file_uuid = file_uuids) %>%
  left_join(barcode_df, by = "file_uuid") %>%
  filter(!is.na(sample_id), sample_type == "Primary Tumor", sample_id %in% strata$sample_id)
log_msg("Methylation files resolved to cohort Primary Tumor samples: %d", nrow(file_df))
if (nrow(file_df) == 0)
  stop("No methylation files resolved to cohort samples -- check barcode resolution / sample_type filter.")
dup_samples <- file_df %>% count(sample_id) %>% filter(n > 1)
if (nrow(dup_samples) > 0) {
  log_msg("WARNING: %d samples have >1 methylation file -- keeping first occurrence per sample.", nrow(dup_samples))
  file_df <- file_df %>% distinct(sample_id, .keep_all = TRUE)
}

# ============================================================================
# 3. BUILD BETA MATRIX (promoter CpGs only, for memory)
# ============================================================================
log_msg("Reading %d methylation files (promoter CpGs only)...", nrow(file_df))

read_meth <- function(fpath, sample_id) {
  df <- tryCatch(
    read_tsv(fpath, col_names = c("cpg_id", "beta"), col_types = "cd", progress = FALSE),
    error = function(e) NULL
  )
  if (is.null(df)) return(NULL)
  df %>% filter(cpg_id %in% promoter_cpgs) %>% mutate(sample_id = sample_id)
}

meth_list <- Map(read_meth, file_df$path, file_df$sample_id)
meth_list <- meth_list[!sapply(meth_list, is.null)]
log_msg("Successfully read: %d / %d files", length(meth_list), nrow(file_df))

meth_long <- bind_rows(meth_list)
log_msg("Long table: %d rows (%d CpGs, %d samples)",
        nrow(meth_long), n_distinct(meth_long$cpg_id), n_distinct(meth_long$sample_id))

meth_wide <- meth_long %>% pivot_wider(names_from = sample_id, values_from = beta)
meth_mat  <- as.matrix(meth_wide[, -1])
rownames(meth_mat) <- meth_wide$cpg_id
log_msg("Beta matrix: %d CpGs x %d samples", nrow(meth_mat), ncol(meth_mat))

# ============================================================================
# 4. GLOBAL METHYLATION PER SAMPLE
# ============================================================================
log_msg("Computing global methylation statistics...")

global_meth <- tibble(
  sample_id = colnames(meth_mat),
  mean_beta = colMeans(meth_mat, na.rm = TRUE),
  n_hyper   = colSums(meth_mat > HYPER_THR, na.rm = TRUE),
  n_hypo    = colSums(meth_mat < HYPO_THR,  na.rm = TRUE),
  n_total   = colSums(!is.na(meth_mat))
) %>%
  mutate(pct_hyper = 100 * n_hyper / n_total, pct_hypo = 100 * n_hypo / n_total) %>%
  left_join(strata %>% select(sample_id, risk_group, risk_score), by = "sample_id")

log_msg("=== Global methylation: High vs Low risk ===")
for (metric in c("mean_beta", "pct_hyper", "pct_hypo")) {
  hi <- global_meth[[metric]][global_meth$risk_group == "High"]
  lo <- global_meth[[metric]][global_meth$risk_group == "Low"]
  wt <- wilcox.test(hi, lo, exact = FALSE)
  star <- if (wt$p.value < 0.001) "***" else if (wt$p.value < 0.01) "**" else if (wt$p.value < 0.05) "*" else ""
  log_msg("  %-10s High=%.3f  Low=%.3f  p=%.4g %s", metric, mean(hi, na.rm=TRUE), mean(lo, na.rm=TRUE), wt$p.value, star)
}

write_tsv(global_meth, global_out)
log_msg("Global methylation table -> %s", global_out)

# ============================================================================
# 5. DIFFERENTIAL METHYLATION (limma)
# ============================================================================
log_msg("Running differential methylation analysis (limma)...")

iqr_vals <- apply(meth_mat, 1, IQR, na.rm = TRUE)
var_cpgs <- names(iqr_vals)[!is.na(iqr_vals) & iqr_vals > IQR_CUTOFF]
log_msg("Variable CpGs (IQR>%.2f): %d / %d", IQR_CUTOFF, length(var_cpgs), nrow(meth_mat))

meth_var <- meth_mat[var_cpgs, , drop = FALSE]
common_samples <- intersect(colnames(meth_var), strata$sample_id)
log_msg("Samples with both methylation and strata: %d", length(common_samples))

meth_use   <- meth_var[, common_samples, drop = FALSE]
strata_use <- strata %>% filter(sample_id %in% common_samples) %>% arrange(match(sample_id, common_samples))

complete_rows <- rowSums(is.na(meth_use)) == 0
meth_use <- meth_use[complete_rows, , drop = FALSE]
log_msg("Complete CpGs (no NA): %d", nrow(meth_use))

group  <- factor(strata_use$risk_group, levels = c("Low", "High"))
design <- model.matrix(~ group)
fit    <- lmFit(meth_use, design)
fit    <- eBayes(fit, trend = TRUE)

dmp <- topTable(fit, coef = "groupHigh", number = Inf, sort.by = "P") %>%
  rownames_to_column("cpg_id") %>%
  rename(delta_beta = logFC, pval = P.Value, padj = adj.P.Val) %>%
  left_join(anno_df %>% select(cpg_id, chr_loc, pos_loc, UCSC_RefGene_Name,
                               UCSC_RefGene_Group, Relation_to_Island),
            by = "cpg_id")

n_dmp <- sum(dmp$padj < DMP_PADJ & abs(dmp$delta_beta) > DMP_DBETA, na.rm = TRUE)
log_msg("DMPs (padj<%.2f, |delta_beta|>%.2f): %d", DMP_PADJ, DMP_DBETA, n_dmp)
log_msg("  Hypermethylated in High-risk: %d", sum(dmp$padj < DMP_PADJ & dmp$delta_beta >  DMP_DBETA, na.rm=TRUE))
log_msg("  Hypomethylated in High-risk:  %d", sum(dmp$padj < DMP_PADJ & dmp$delta_beta < -DMP_DBETA, na.rm=TRUE))

top_dmps <- dmp %>% filter(padj < DMP_PADJ, abs(delta_beta) > DMP_DBETA) %>% arrange(pval) %>% head(10)
log_msg("Top DMPs:")
for (i in seq_len(nrow(top_dmps))) {
  r <- top_dmps[i, ]
  gene <- if (!is.na(r$UCSC_RefGene_Name) && nchar(r$UCSC_RefGene_Name) > 0)
    strsplit(r$UCSC_RefGene_Name, ";")[[1]][1] else "intergenic"
  log_msg("  %s [%s]  delta_beta=%+.3f  padj=%.4g  %s",
          r$cpg_id, gene, r$delta_beta, r$padj, ifelse(r$delta_beta > 0, "Hyper in High", "Hypo in High"))
}

write_tsv(dmp, dmp_out)
log_msg("DMP table -> %s", dmp_out)

# ============================================================================
# 6. SIGNATURE-GENE PROMOTER METHYLATION
# ============================================================================
log_msg("=== Signature gene (lasso_signature) promoter methylation ===")

sig_results <- list()
for (gene in sig_genes) {
  gene_cpgs <- sig_cpgs %>% filter(gene == !!gene) %>% pull(cpg_id)
  gene_cpgs <- intersect(gene_cpgs, rownames(meth_use))
  if (length(gene_cpgs) == 0) {
    log_msg("  %s: no promoter CpGs in matrix", gene)
    next
  }
  betas <- meth_use[gene_cpgs, , drop = FALSE]
  mean_beta_per_sample <- colMeans(betas, na.rm = TRUE)
  df <- tibble(sample_id = names(mean_beta_per_sample), mean_promoter_beta = mean_beta_per_sample, gene = gene) %>%
    left_join(strata %>% select(sample_id, risk_group, risk_score), by = "sample_id")

  hi <- df$mean_promoter_beta[df$risk_group == "High"]
  lo <- df$mean_promoter_beta[df$risk_group == "Low"]
  wt <- wilcox.test(hi, lo, exact = FALSE)
  log_msg("  %s (%d promoter CpGs): High=%.3f  Low=%.3f  p=%.4g%s",
          gene, length(gene_cpgs), mean(hi, na.rm=TRUE), mean(lo, na.rm=TRUE),
          wt$p.value, ifelse(wt$p.value < 0.05, "*", ""))
  sig_results[[gene]] <- df
}

sig_meth_df <- bind_rows(sig_results)
write_tsv(sig_meth_df, sig_out)
log_msg("Signature gene methylation -> %s", sig_out)

# ============================================================================
# 7. METHYLATION-EXPRESSION CORRELATION (signature genes)
# ============================================================================
log_msg("Computing methylation-expression correlation for signature genes...")
vst <- readRDS(vst_path)

corr_summary <- list()
for (gene in names(sig_results)) {
  if (!gene %in% rownames(vst)) next
  expr_vec <- as.numeric(vst[gene, ]); names(expr_vec) <- colnames(vst)
  meth_g   <- sig_results[[gene]]
  shared   <- intersect(names(expr_vec), meth_g$sample_id)
  if (length(shared) < 20) next
  r <- suppressWarnings(cor.test(expr_vec[shared],
                                  meth_g$mean_promoter_beta[match(shared, meth_g$sample_id)],
                                  method = "spearman"))
  star <- if (r$p.value < 0.001) "***" else if (r$p.value < 0.01) "**" else if (r$p.value < 0.05) "*" else ""
  log_msg("  %s: methylation-expression rho=%.3f  p=%.4g %s", gene, r$estimate, r$p.value, star)
  corr_summary[[gene]] <- tibble(gene = gene, rho = unname(r$estimate), pval = r$p.value)
}
corr_summary_df <- bind_rows(corr_summary)

# ============================================================================
# 8. FIGURES
# ============================================================================

## ---- Volcano plot ----
dmp_plot <- dmp %>%
  mutate(
    sig = padj < DMP_PADJ & abs(delta_beta) > DMP_DBETA,
    direction = case_when(
      sig & delta_beta > 0 ~ "Hyper in High-risk",
      sig & delta_beta < 0 ~ "Hypo in High-risk",
      TRUE                 ~ "NS"
    )
  )

p_vol <- ggplot(dmp_plot, aes(x = delta_beta, y = -log10(pval), color = direction)) +
  geom_point(alpha = 0.5, size = 1.2) +
  geom_vline(xintercept = c(-DMP_DBETA, DMP_DBETA), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(DMP_PADJ), linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c("Hyper in High-risk" = "#D55E00", "Hypo in High-risk" = "#0072B2", "NS" = "grey70")) +
  labs(title = "Differentially Methylated CpGs: High vs Low Risk",
       subtitle = sprintf("Promoter CpGs | TCGA-CESC | DMPs (|delta_beta|>%.2f, padj<%.2f): n=%d", DMP_DBETA, DMP_PADJ, n_dmp),
       x = "Delta Beta (High - Low)", y = "-log10(p-value)", color = NULL) +
  theme_classic(base_size = 11) + theme(legend.position = "top")

ggsave(volcano_out, p_vol, width = 7, height = 5.5)
log_msg("Methylation volcano -> %s", volcano_out)

## ---- Heatmap of top DMPs ----
top_dmp_ids <- dmp %>% filter(padj < DMP_PADJ, abs(delta_beta) > DMP_DBETA) %>%
  arrange(pval) %>% head(50) %>% pull(cpg_id)

if (length(top_dmp_ids) >= 5) {
  top_dmp_ids <- intersect(top_dmp_ids, rownames(meth_use))
  heat_mat <- meth_use[top_dmp_ids, , drop = FALSE]
  heat_z   <- t(apply(heat_mat, 1, function(x) (x - mean(x, na.rm=TRUE)) / sd(x, na.rm=TRUE)))

  sample_order <- strata_use %>% arrange(risk_group, desc(risk_score)) %>% pull(sample_id)
  sample_order <- intersect(sample_order, colnames(heat_z))
  heat_z <- heat_z[, sample_order, drop = FALSE]

  heat_df <- as.data.frame(heat_z) %>%
    rownames_to_column("cpg_id") %>%
    pivot_longer(-cpg_id, names_to = "sample_id", values_to = "zscore") %>%
    left_join(strata %>% select(sample_id, risk_group), by = "sample_id") %>%
    mutate(cpg_id = factor(cpg_id, levels = rev(top_dmp_ids)), sample_id = factor(sample_id, levels = sample_order))

  p_heat <- ggplot(heat_df, aes(x = sample_id, y = cpg_id, fill = zscore)) +
    geom_tile() +
    scale_fill_gradientn(colors = colorRampPalette(c("#2166AC", "white", "#D73027"))(100),
                          limits = c(-2, 2), oob = scales::squish, name = "z-score") +
    facet_grid(. ~ risk_group, scales = "free_x", space = "free_x") +
    labs(title = "Top 50 Differentially Methylated CpGs", subtitle = "Promoter regions | TCGA-CESC", x = NULL, y = NULL) +
    theme_classic(base_size = 8) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = element_text(size = 5), strip.text = element_text(face = "bold"),
          panel.spacing = unit(0.5, "mm"))

  ggsave(heatmap_out, p_heat, width = 14, height = 10)
  log_msg("Methylation heatmap -> %s", heatmap_out)
} else {
  ggplot() + theme_void() + annotate("text", x = 0, y = 0, label = "Fewer than 5 DMPs -- heatmap skipped") +
    xlim(-1, 1) + ylim(-1, 1)
  ggsave(heatmap_out, width = 6, height = 4)
  log_msg("Fewer than 5 DMPs -- placeholder written to %s", heatmap_out)
}

## ---- Signature gene promoter methylation boxplot (faceted, scales to 13 genes) ----
if (nrow(sig_meth_df) > 0) {
  p_sig <- ggplot(sig_meth_df %>% filter(!is.na(risk_group)),
                  aes(x = risk_group, y = mean_promoter_beta, fill = risk_group)) +
    geom_boxplot(alpha = 0.7, outlier.size = 1.2, outlier.alpha = 0.5) +
    geom_jitter(width = 0.2, size = 0.5, alpha = 0.3) +
    facet_wrap(~ gene, ncol = 5) +
    scale_fill_manual(values = c(High = "#D55E00", Low = "#0072B2")) +
    scale_y_continuous(limits = c(0, 1)) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
    labs(title = "Promoter Methylation of Signature Genes (lasso_signature)",
         subtitle = "Mean beta across promoter CpGs | TCGA-CESC",
         x = "Risk Group", y = "Mean Promoter Beta (0=unmethylated, 1=methylated)", fill = NULL) +
    theme_classic(base_size = 10) +
    theme(legend.position = "bottom", strip.text = element_text(face = "bold.italic", size = 9))

  ggsave(sig_plot_out, p_sig, width = 12, height = max(5, 2.6 * ceiling(n_distinct(sig_meth_df$gene) / 5)))
  log_msg("Signature gene methylation boxplot -> %s", sig_plot_out)
} else {
  ggplot() + theme_void() + annotate("text", x = 0, y = 0, label = "No signature genes have promoter CpGs in the matrix") +
    xlim(-1, 1) + ylim(-1, 1)
  ggsave(sig_plot_out, width = 6, height = 4)
  log_msg("No signature-gene promoter CpGs -- placeholder written to %s", sig_plot_out)
}

## ---- Methylation-expression scatter (faceted, replaces reference's patchwork row) ----
if (nrow(corr_summary_df) > 0) {
  scatter_df <- bind_rows(lapply(names(sig_results), function(gene) {
    if (!gene %in% rownames(vst)) return(NULL)
    expr_vec <- as.numeric(vst[gene, ]); names(expr_vec) <- colnames(vst)
    meth_g   <- sig_results[[gene]]
    shared   <- intersect(names(expr_vec), meth_g$sample_id)
    if (length(shared) < 20) return(NULL)
    tibble(gene = gene, sample_id = shared, expression = expr_vec[shared],
           methylation = meth_g$mean_promoter_beta[match(shared, meth_g$sample_id)]) %>%
      left_join(strata %>% select(sample_id, risk_group), by = "sample_id")
  }))

  label_df <- corr_summary_df %>%
    mutate(label = sprintf("rho=%.2f\np=%.3g", rho, pval)) %>%
    left_join(scatter_df %>% group_by(gene) %>%
                summarise(x = min(methylation, na.rm=TRUE), y = max(expression, na.rm=TRUE) * 0.97, .groups="drop"),
              by = "gene")

  p_corr <- ggplot(scatter_df, aes(x = methylation, y = expression, color = risk_group)) +
    geom_point(alpha = 0.5, size = 1.3) +
    geom_smooth(method = "lm", se = FALSE, color = "grey30", linewidth = 0.6, linetype = "dashed") +
    geom_text(data = label_df, aes(x = x, y = y, label = label), inherit.aes = FALSE, size = 2.8, hjust = 0) +
    facet_wrap(~ gene, scales = "free", ncol = 5) +
    scale_color_manual(values = c(High = "#D55E00", Low = "#0072B2")) +
    labs(title = "Promoter Methylation vs Expression: Signature Genes (lasso_signature)",
         subtitle = "Spearman correlation | TCGA-CESC",
         x = "Mean promoter methylation (beta)", y = "Expression (VST)", color = NULL) +
    theme_classic(base_size = 10) +
    theme(legend.position = "bottom", strip.text = element_text(face = "bold.italic", size = 9))

  ggsave(corr_plot_out, p_corr, width = 12, height = max(5, 2.6 * ceiling(n_distinct(scatter_df$gene) / 5)))
  log_msg("Methylation-expression correlation plot -> %s", corr_plot_out)
} else {
  ggplot() + theme_void() + annotate("text", x = 0, y = 0, label = "No signature genes had both methylation and expression data") +
    xlim(-1, 1) + ylim(-1, 1)
  ggsave(corr_plot_out, width = 6, height = 4)
  log_msg("No methylation-expression pairs -- placeholder written to %s", corr_plot_out)
}

log_msg("=== STAGE E.12 COMPLETE ===")
boot$finalize()
