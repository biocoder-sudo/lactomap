## Stage A — Compile curated lactylation gene set (literature-curated, no fetch).
##
## MAJOR DEPARTURE from LactoMap_rerun's 06_fetch_gene_sets.R SECTION 3.
## Every gene below was checked directly against PubMed (2026-08-04); only
## genes with an individually-confirmed lactylation role are included. This
## replaces the reference's ad hoc, partly-miscited 44-gene table (which
## conflated general lactate-metabolism genes with lactylation biology, and
## carried an UNVERIFIED Reader category) with a smaller but fully
## authenticated set spanning four roles:
##   Writer     — enzymes that catalyze lysine lactylation (Kla)
##   Eraser     — enzymes that remove Kla (delactylases)
##   Reader     — proteins that bind/recognize Kla marks
##   Substrate  — genes/proteins with a confirmed, site-mapped Kla event
##
## Several of these (KAT7/HBO1, KAT8, AARS1, BRD9, TRIM33, ENO1, PKM2, CCNE2,
## EEF1A2, TP53) are 2024-2025 discoveries postdating LactoMap_rerun's original
## compilation and were not in its gene list at all — this is a genuine
## expansion, not just a cleanup.
##
## Dropped from the reference (see prior version of this script / git history
## for full per-gene reasoning): the entire "Metabolic" category (PMID 22162139
## is about lactate transport, not lactylation), CREBBP/KAT2B (no confirmable
## lactylation-specific citation), SIRT5/SIRT6 (not covered by their cited
## paper), HMGB2 (not covered by its cited paper), and all 7 of the reference's
## original Reader genes (BRD2/3/4, BRPF1/3, TRIM24, TAF1 — none have valid
## citations; BRD9 and TRIM33 below are different genes with real evidence).
##
## Output: data/external/lactylation_genes.tsv (gene, categories, n_categories, pmids)
##
## Standalone : Rscript scripts/01_data_acquisition/06_compile_lactylation_genes.R
## Snakemake  : workflow/rules/stage_a_acquisition.smk -> compile_lactylation_genes

.root <- local({
  d <- getwd()
  while (!file.exists(file.path(d, "config", "paths.yaml")) && d != dirname(d))
    d <- dirname(d)
  d
})
source(file.path(.root, "scripts", "utils", "snakemake_bootstrap.R"))
boot <- boot_init(if (exists("snakemake", inherits = FALSE)) snakemake else NULL)

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

out_path <- boot$OUT("lactylation_genes")

log_msg("=== Lactylation gene set compilation (comprehensive, PubMed-verified) ===")

# --- Writers: catalyze lysine lactylation -----------------------------------
lact_writers <- bind_rows(
  # p300 catalyzes histone lactylation. Zhang D et al. 2019, Nature
  # 574(7779):575-80. PMID 31645732.
  tibble(gene = "EP300", pmid = "31645732"),
  # ACSS2 (lactyl-CoA synthetase) + KAT2A (the actual lactyltransferase,
  # H3K14la/H3K18la) act as a coupled writer complex. Zhu R et al. 2025,
  # Cell Metab 37(2):361-376.e7. PMID 39561764.
  tibble(gene = c("ACSS2", "KAT2A"), pmid = "39561764"),
  # KAT8 lactylates eEF1A2 at K408, boosting translation elongation in
  # colorectal cancer. Wang Y et al. 2024, PNAS 121(9):e2314128121.
  # PMID 38359291.
  tibble(gene = "KAT8", pmid = "38359291"),
  # KAT7/HBO1 catalyzes Kla and mediates H3K9la. Niu Z et al. 2024,
  # Nat Commun 15:3561. PMID 38670996.
  tibble(gene = "KAT7", pmid = "38670996"),
  # AARS1 (alanyl-tRNA synthetase) is a lactate sensor/lactyltransferase —
  # a non-canonical writer acting on p53 (see Substrate, below).
  # Zong Z et al. 2024, Cell 187(10):2375-2392.e33. PMID 38653238.
  tibble(gene = "AARS1", pmid = "38653238")
) %>% mutate(category = "Writer")

# --- Erasers: remove lactylation (delactylases) -----------------------------
lact_erasers <- bind_rows(
  # HDAC1-3 and SIRT1-3 identified as delactylases in vitro.
  # Moreno-Yruela C et al. 2022, Sci Adv 8(3):eabi6696. PMID 35044827.
  tibble(gene = c("HDAC1", "HDAC2", "HDAC3", "SIRT1", "SIRT2", "SIRT3"),
         pmid = "35044827"),
  # SIRT3 shown to be the dominant eraser of H4K16la specifically (crystal
  # structure + cellular validation). Fan Z et al. 2023, iScience
  # 26(10):107757. PMID 37720100.
  tibble(gene = "SIRT3", pmid = "37720100"),
  # SIRT3 delactylates cyclin E2 (CCNE2) in hepatocellular carcinoma — a
  # second, independent SIRT3 delactylase study. Jin J et al. 2023,
  # EMBO Rep 24(4):e56052. PMID 36896611.
  tibble(gene = "SIRT3", pmid = "36896611"),
  # SIRT1/SIRT3 knockout proteomics: SIRT1 delactylates PKM2-K207la and
  # (with SIRT3) ENO1-K228la. iScience 2024. PMID 39351192.
  tibble(gene = c("SIRT1", "SIRT3"), pmid = "39351192")
) %>% mutate(category = "Eraser")

# --- Readers: bind/recognize Kla marks --------------------------------------
lact_readers <- bind_rows(
  # BRD9 bromodomain recognizes H3K18la, recruiting the ncBAF remodeling
  # complex in hepatocellular carcinoma. Wei E et al. 2026, Cell Death
  # Differ. PMID 41792243.
  tibble(gene = "BRD9", pmid = "41792243"),
  # TRIM33 bromodomain is the only one (of 28 screened) that binds histone
  # Kla peptides, via a unique glutamic-acid pocket residue. Steen E et al.
  # 2024, ACS Chem Biol. PMID 39556662.
  tibble(gene = "TRIM33", pmid = "39556662")
) %>% mutate(category = "Reader")

# --- Substrate: confirmed, site-mapped lactylation events -------------------
lact_substrate <- bind_rows(
  # VEGFA: H3K18la-regulated target gene. Zhang D et al. 2019, Nature.
  # PMID 31645732.
  tibble(gene = "VEGFA", pmid = "31645732"),
  # HMGB1: lactate-driven lactylation in macrophage sepsis model.
  # Yang K et al. 2022, Cell Death Differ 29(1):133-46. PMID 34363018.
  tibble(gene = "HMGB1", pmid = "34363018"),
  # TP53: AARS1-catalyzed lactylation at K120/K139 impairs DNA binding and
  # drives radiotherapy resistance. Zong Z et al. 2024, Cell. PMID 38653238.
  tibble(gene = "TP53", pmid = "38653238"),
  # PKM2: K62la suppresses the macrophage Warburg effect (M1->M2 switch).
  # Wang J et al. 2022, Int J Biol Sci 18(16):6210-25. PMID 36439872.
  tibble(gene = "PKM2", pmid = "36439872"),
  # PKM2 (K207la) and ENO1 (K228la): SIRT1/SIRT3-regulated lactylation
  # sites. iScience 2024. PMID 39351192.
  tibble(gene = c("PKM2", "ENO1"), pmid = "39351192"),
  # CCNE2 (cyclin E2): K348la, delactylated by SIRT3, promotes HCC growth.
  # Jin J et al. 2023, EMBO Rep. PMID 36896611.
  tibble(gene = "CCNE2", pmid = "36896611"),
  # EEF1A2: K408la, catalyzed by KAT8, boosts translation in colorectal
  # cancer. Wang Y et al. 2024, PNAS. PMID 38359291.
  tibble(gene = "EEF1A2", pmid = "38359291")
) %>% mutate(category = "Substrate")

lact_long <- bind_rows(lact_writers, lact_erasers, lact_readers, lact_substrate) %>%
  filter(!is.na(gene), nzchar(gene)) %>%
  distinct(gene, category, pmid)

lact_df <- lact_long %>%
  group_by(gene) %>%
  summarise(
    categories   = paste(sort(unique(category)), collapse = ","),
    n_categories = dplyr::n_distinct(category),
    pmids        = paste(sort(unique(pmid)), collapse = ","),
    .groups      = "drop"
  ) %>%
  arrange(desc(n_categories), gene)

dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
write_tsv(lact_df, out_path)
log_msg(sprintf("Lactylation table: %d unique genes -> %s", nrow(lact_df), out_path))

cat_counts <- lact_long %>% dplyr::count(category)
for (i in seq_len(nrow(cat_counts))) {
  log_msg(sprintf("  %-10s : %d genes", cat_counts$category[i], cat_counts$n[i]))
}
log_msg(sprintf("  Genes spanning multiple categories: %d", sum(lact_df$n_categories > 1)))
log_msg("=== DONE ===")

boot$finalize()
