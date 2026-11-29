## scRNA Tier 3, step 1b — Exhaustion-specificity comparison for 5 key L-R pairs.
##
## 08_cellchat_analysis.R's significant-interactions table (subsetCommunication())
## only reports rows that PASS CellChat's significance filter -- it silently
## drops non-significant source/target/LR combinations, which makes
## "significant only in Exhausted_CD8" and "significant everywhere but
## numerically stronger toward Exhausted_CD8" look identical (both just show
## up as "present in the Exhausted row, absent elsewhere"). User-requested
## follow-up: read cellchat@net$prob and cellchat@net$pval directly -- these
## hold CellChat's estimated probability/permutation-p-value for EVERY
## source x target x LR-pair combination it computed, not just the
## significance-filtered subset -- for 5 checkpoint/exhaustion-relevant pairs
## (params.yaml scrna.cellchat.key_interactions: LGALS9_HAVCR2 i.e.
## Galectin-9/TIM-3, CD86_CTLA4, CXCL16_CXCR6, ICAM1_ITGAL, TNF_TNFRSF1B),
## comparing M1_like and M2_TAM (senders) into Naive_CD8/Effector_CD8/
## Exhausted_CD8 (targets) side by side.
##
## Reuses the ALREADY-COMPUTED cellchat_obj.rds from 08_cellchat_analysis.R
## -- no CellChat recomputation, this only re-reads the object's own
## internal probability/p-value arrays.
##
## Classification per (interaction_name, source), using
## scrna.cellchat.pval_cutoff (significance) and
## scrna.cellchat.stronger_fold_cutoff (how much higher Exhausted's prob
## must be than the next-highest SIGNIFICANT target's prob to count as
## "stronger", not just "also significant"):
##   Significant_only_in_Exhausted   -- sig in Exhausted, not sig in either
##                                       Effector or Naive.
##   Significantly_stronger_in_Exhausted -- sig in Exhausted AND at least one
##                                       other target, AND Exhausted's prob
##                                       is >= stronger_fold_cutoff x the
##                                       next-highest significant target's
##                                       prob.
##   Significant_but_not_concentrated -- sig in Exhausted and >=1 other
##                                       target, but not >= the fold cutoff
##                                       (i.e. genuinely similar strength
##                                       across subtypes).
##   Not_significant_in_Exhausted    -- Exhausted itself isn't significant
##                                       for this sender (can happen per
##                                       sender even if the pair is
##                                       significant overall -- e.g. TNF-
##                                       TNFRSF1B was M1_like-only in the
##                                       08_cellchat_analysis.R table).
##
## Inputs (registry):  scrna_cellchat_obj
## Outputs (registry): scrna_cellchat_exhaustion_comparison,
##                      scrna_cellchat_exhaustion_comparison_plot
##
## Standalone : Rscript scripts/07_scrna/08b_cellchat_exhaustion_comparison.R
## Snakemake  : workflow/rules/stage_scrna.smk -> scrna_cellchat_exhaustion_comparison

.root <- local({
  d <- getwd()
  while (!file.exists(file.path(d, "config", "paths.yaml")) && d != dirname(d))
    d <- dirname(d)
  d
})
source(file.path(.root, "scripts", "utils", "snakemake_bootstrap.R"))
boot <- boot_init(if (exists("snakemake", inherits = FALSE)) snakemake else NULL)
boot$set_seed()

if (!requireNamespace("CellChat", quietly = TRUE))
  stop("CellChat is not installed -- see 08_cellchat_analysis.R header for the install path.")

suppressPackageStartupMessages({
  library(CellChat)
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

log_msg("=== scRNA Tier 3.1b -- exhaustion-specificity comparison (5 key L-R pairs) ===")

obj_path <- boot$IN("scrna_cellchat_obj")
table_out <- boot$OUT("scrna_cellchat_exhaustion_comparison")
plot_out  <- boot$OUT("scrna_cellchat_exhaustion_comparison_plot")

KEY_INTERACTIONS <- boot$PAR("scrna", "cellchat", "key_interactions",
                              default = c("LGALS9_HAVCR2", "CD86_CTLA4", "CXCL16_CXCR6", "ICAM1_ITGAL", "TNF_TNFRSF1B"))
PVAL_CUTOFF   <- boot$PAR("scrna", "cellchat", "pval_cutoff", default = 0.05)
FOLD_CUTOFF   <- boot$PAR("scrna", "cellchat", "stronger_fold_cutoff", default = 2)
SOURCES <- c("M1_like", "M2_TAM")
TARGETS <- c("Exhausted_CD8", "Effector_CD8", "Naive_CD8")

cellchat <- readRDS(obj_path)
prob_arr <- cellchat@net$prob
pval_arr <- cellchat@net$pval
avail_lr <- dimnames(prob_arr)[[3]]
avail_grp <- dimnames(prob_arr)[[1]]

missing_lr  <- setdiff(KEY_INTERACTIONS, avail_lr)
missing_src <- setdiff(SOURCES, avail_grp)
missing_tgt <- setdiff(TARGETS, avail_grp)
if (length(missing_lr) > 0) log_msg("WARNING: interaction(s) not found in this CellChat object, skipped: %s", paste(missing_lr, collapse = ", "))
if (length(missing_src) > 0 || length(missing_tgt) > 0)
  stop(sprintf("Required communication group(s) missing from cellchat@net$prob dimnames: %s",
               paste(c(missing_src, missing_tgt), collapse = ", ")))

KEY_INTERACTIONS <- intersect(KEY_INTERACTIONS, avail_lr)
log_msg("Comparing %d interaction(s) x %d source(s) x %d target(s)", length(KEY_INTERACTIONS), length(SOURCES), length(TARGETS))

## ── L-R metadata (ligand/receptor/pathway) for readability ──────────────────
lr_meta <- tryCatch({
  as_tibble(cellchat@LR$LRsig) %>%
    distinct(interaction_name, .keep_all = TRUE) %>%
    select(any_of(c("interaction_name", "ligand", "receptor", "pathway_name")))
}, error = function(e) tibble(interaction_name = KEY_INTERACTIONS, ligand = NA_character_, receptor = NA_character_, pathway_name = NA_character_))

## ── long table: every (interaction, source, target) combo, sig or not ───────
long <- expand.grid(interaction_name = KEY_INTERACTIONS, source = SOURCES, target = TARGETS,
                     stringsAsFactors = FALSE) %>%
  as_tibble() %>%
  rowwise() %>%
  mutate(
    prob = prob_arr[source, target, interaction_name],
    pval = pval_arr[source, target, interaction_name]
  ) %>%
  ungroup() %>%
  mutate(significant = !is.na(pval) & pval < PVAL_CUTOFF & prob > 0) %>%
  left_join(lr_meta, by = "interaction_name")

log_msg("=== Raw prob/pval, every (interaction, source, target) combination ===")
for (i in seq_len(nrow(long))) {
  r <- long[i, ]
  log_msg("  %-16s %-9s -> %-14s prob=%.4g  pval=%.4g  %s",
          r$interaction_name, r$source, r$target, r$prob, r$pval, ifelse(r$significant, "SIGNIFICANT", "n.s."))
}

## ── wide comparison + classification, per (interaction_name, source) ────────
wide <- long %>%
  select(interaction_name, ligand, receptor, pathway_name, source, target, prob, pval, significant) %>%
  pivot_wider(names_from = target, values_from = c(prob, pval, significant),
              names_glue = "{.value}_{target}")

wide <- wide %>%
  rowwise() %>%
  mutate(
    ## next-highest prob among SIGNIFICANT non-Exhausted targets (NA if none significant)
    other_sig_probs = list(c(
      if (isTRUE(significant_Effector_CD8)) prob_Effector_CD8 else NA_real_,
      if (isTRUE(significant_Naive_CD8))    prob_Naive_CD8    else NA_real_
    )),
    next_highest_sig_prob = if (all(is.na(other_sig_probs))) NA_real_ else max(other_sig_probs, na.rm = TRUE),
    fold_exhausted_vs_next_sig = if (is.na(next_highest_sig_prob) || next_highest_sig_prob == 0) NA_real_ else prob_Exhausted_CD8 / next_highest_sig_prob,
    n_other_sig = sum(!is.na(other_sig_probs)),
    classification = case_when(
      !isTRUE(significant_Exhausted_CD8) ~ "Not_significant_in_Exhausted",
      n_other_sig == 0 ~ "Significant_only_in_Exhausted",
      !is.na(fold_exhausted_vs_next_sig) & fold_exhausted_vs_next_sig >= FOLD_CUTOFF ~ "Significantly_stronger_in_Exhausted",
      TRUE ~ "Significant_but_not_concentrated"
    )
  ) %>%
  ungroup() %>%
  select(-other_sig_probs) %>%
  arrange(interaction_name, source)

write_tsv(wide, table_out)
log_msg("Exhaustion comparison table -> %s (%d rows)", table_out, nrow(wide))

log_msg("=== Classification summary ===")
for (i in seq_len(nrow(wide))) {
  r <- wide[i, ]
  fold_str <- if (is.na(r$fold_exhausted_vs_next_sig)) "NA" else sprintf("%.2fx", r$fold_exhausted_vs_next_sig)
  log_msg("  %-16s %-9s : Exhausted=%.4g Effector=%.4g Naive=%.4g | fold(vs next sig)=%s | %s",
          r$interaction_name, r$source, r$prob_Exhausted_CD8, r$prob_Effector_CD8, r$prob_Naive_CD8, fold_str, r$classification)
}

## ── figure: heatmap of prob, faceted by source, tiles marked with significance ──
plot_df <- long %>%
  mutate(target = factor(target, levels = rev(TARGETS)),
         interaction_name = factor(interaction_name, levels = KEY_INTERACTIONS))

p <- ggplot(plot_df, aes(x = target, y = interaction_name, fill = prob)) +
  geom_tile(color = "white") +
  geom_text(aes(label = ifelse(significant, sprintf("%.3f*", prob), sprintf("%.3f", prob))),
            size = 3, color = "black") +
  facet_wrap(~ source) +
  scale_fill_gradient(low = "#F0F0F0", high = "#D73027", name = "prob") +
  coord_flip() +
  labs(title = "Myeloid subtype -> CD8 subtype: 5 key checkpoint/exhaustion L-R pairs",
       subtitle = sprintf("* = significant at p < %.2f (CellChat permutation test). Values are raw communication probability, shown regardless of significance.", PVAL_CUTOFF),
       x = "Target (CD8 subtype)", y = NULL) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(plot_out, p, width = 11, height = 5)
log_msg("Comparison heatmap -> %s", plot_out)

log_msg("=== DONE ===")
boot$finalize()
