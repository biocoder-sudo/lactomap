## Stage A — Compile curated hypoxia gene set from manually-fetched sources.
##
## Reads three manually-fetched raw files (see CLAUDE.md "Gene-set format
## nuance" / config/project.yaml source_data) and combines them into the
## registry's hypoxia_genes.tsv, matching LactoMap_rerun's three-source
## design (HALLMARK_HYPOXIA + Buffa2010 + Winter2007):
##   - data/BUFFA_HYPOXIA_METAGENE.v2026.1.Hs.gmt   (MSigDB GMT, 50 genes)
##   - data/HALLMARK_HYPOXIA.v2026.1.Hs.gmt          (MSigDB GMT, 200 genes)
##   - data/winter et al hypoxia genes (99).ods      (single-column ODS, 101 genes)
##
## Symbol currency: the Winter 2007 list uses 2007-era HGNC nomenclature —
## many entries (GAPD, VEGF, C20orf20, LOC149464, KIAA1393, ...) are stale
## aliases that would silently fail to match the VST matrix's current gene
## symbols during Stage C's curated_gene_filter. Every raw symbol across all
## three sources is resolved against org.Hs.eg.db (current symbol kept as-is;
## otherwise a unique alias match is applied); anything that can't be
## resolved is logged and kept as its original symbol rather than dropped.
##
## Verified 2026-08-04: the user's own manually-compiled union
## (data/Hypoxia genes.csv, 312 genes) exactly matches the union of these
## three raw sources with zero discrepancy in either direction — used here
## as a cross-check, not as the input (this script reads the three sources
## directly so per-gene source_sets/n_sources/pmids can be tracked, which
## the flat union file doesn't carry).
##
## Output: data/external/hypoxia_genes.tsv (gene, source_sets, n_sources, pmids)
##
## Standalone : Rscript scripts/01_data_acquisition/06_compile_hypoxia_genes.R
## Snakemake  : workflow/rules/stage_a_acquisition.smk -> compile_hypoxia_genes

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
  library(readODS)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

buffa_path    <- boot$IN_raw("buffa_gmt",    debug_path = "data/BUFFA_HYPOXIA_METAGENE.v2026.1.Hs.gmt")
hallmark_path <- boot$IN_raw("hallmark_gmt", debug_path = "data/HALLMARK_HYPOXIA.v2026.1.Hs.gmt")
winter_path   <- boot$IN_raw("winter_ods",   debug_path = "data/winter et al hypoxia genes (99).ods")
out_path      <- boot$OUT("hypoxia_genes")

log_msg("=== Hypoxia gene set compilation ===")

read_gmt_genes <- function(path) {
  line <- readLines(path, n = 1)
  fields <- strsplit(line, "\t")[[1]]
  fields[-(1:2)]  # drop gene-set name + description/URL columns
}

buffa_raw    <- read_gmt_genes(buffa_path)
hallmark_raw <- read_gmt_genes(hallmark_path)
winter_raw   <- as.character(read_ods(winter_path, col_names = FALSE)[[1]])
winter_raw   <- winter_raw[!is.na(winter_raw) & nzchar(winter_raw)]

log_msg("Raw source sizes: Buffa2010=%d, HALLMARK_HYPOXIA=%d, Winter2007=%d",
        length(buffa_raw), length(hallmark_raw), length(winter_raw))

# --- Resolve every raw symbol to its current HGNC symbol --------------------
resolve_symbols <- function(genes) {
  genes <- unique(genes)
  is_current <- genes %in% suppressWarnings(
    AnnotationDbi::keys(org.Hs.eg.db, keytype = "SYMBOL")
  )
  resolved <- setNames(genes, genes)

  need_alias <- genes[!is_current]
  if (length(need_alias) > 0) {
    alias_map <- suppressWarnings(AnnotationDbi::select(
      org.Hs.eg.db, keys = need_alias, keytype = "ALIAS", columns = "SYMBOL"
    ))
    alias_map <- alias_map[!is.na(alias_map$SYMBOL), , drop = FALSE]
    dup_alias <- unique(alias_map$ALIAS[duplicated(alias_map$ALIAS) |
                                         duplicated(alias_map$ALIAS, fromLast = TRUE)])
    unique_alias <- alias_map[!(alias_map$ALIAS %in% dup_alias), , drop = FALSE]
    resolved[unique_alias$ALIAS] <- unique_alias$SYMBOL

    unresolved <- setdiff(need_alias, unique_alias$ALIAS)
    if (length(unresolved) > 0) {
      log_msg("  WARNING: %d symbol(s) unresolved via org.Hs.eg.db, kept as-is: %s",
              length(unresolved), paste(sort(unresolved), collapse = ", "))
    }
    if (length(dup_alias) > 0) {
      log_msg("  WARNING: %d symbol(s) had ambiguous alias matches, kept original: %s",
              length(dup_alias), paste(sort(dup_alias), collapse = ", "))
    }
  }
  unname(resolved[genes])
}

all_raw  <- unique(c(buffa_raw, hallmark_raw, winter_raw))
resolved <- resolve_symbols(all_raw)
names(resolved) <- all_raw

changed <- all_raw[all_raw != resolved[all_raw]]
if (length(changed) > 0) {
  log_msg("Resolved %d outdated/alias symbol(s) to current HGNC symbols:", length(changed))
  for (g in sort(changed)) log_msg("  %-14s -> %s", g, resolved[[g]])
}

buffa    <- unname(resolved[buffa_raw])
hallmark <- unname(resolved[hallmark_raw])
winter   <- unname(resolved[winter_raw])

# --- Combine into the registry table ----------------------------------------
hyp_long <- bind_rows(
  tibble(gene = hallmark, source = "HALLMARK_HYPOXIA", pmid = "26771021"),
  tibble(gene = buffa,    source = "Buffa2010",         pmid = "20087356"),
  tibble(gene = winter,   source = "Winter2007",        pmid = "17409455")
) %>%
  filter(!is.na(gene), nzchar(gene)) %>%
  distinct(gene, source, pmid)

hyp_df <- hyp_long %>%
  group_by(gene) %>%
  summarise(
    source_sets = paste(sort(unique(source)), collapse = ","),
    n_sources   = dplyr::n_distinct(source),
    pmids       = paste(sort(unique(pmid)), collapse = ","),
    .groups     = "drop"
  ) %>%
  arrange(desc(n_sources), gene)

dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
write_tsv(hyp_df, out_path)
log_msg(sprintf("Hypoxia table: %d unique genes -> %s", nrow(hyp_df), out_path))

src_counts <- hyp_long %>% dplyr::count(source)
for (i in seq_len(nrow(src_counts))) {
  log_msg(sprintf("  %-18s : %d genes", src_counts$source[i], src_counts$n[i]))
}
log_msg(sprintf("  Genes in >=2 sources: %d", sum(hyp_df$n_sources > 1)))
log_msg(sprintf("  Genes in all 3 sources: %d", sum(hyp_df$n_sources == 3)))
log_msg("=== DONE ===")

boot$finalize()
