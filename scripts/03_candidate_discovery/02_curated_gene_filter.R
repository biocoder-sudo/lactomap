## Stage C — Curated gene filter: build the biology-driven modeling gene pool.
##
## Computes: biology_pool = (Hypoxia ∪ Lactylation) ∩ WGCNA(non-grey modules)
##
## DEG is deliberately not part of this filter — see stage_c_discovery.smk /
## CLAUDE.md "Decision (2026-08-04)": the reference's DEG-inclusive
## candidate_genes table was an unused side-report even in LactoMap_rerun
## itself (its own code warns it may come back empty and falls back to
## biology_pool, which is exactly what Stage D's univariate Cox actually
## reads). Verified against a manually-compiled cross-check
## (results/tables/HYPOXIA_LACTYLATION_WGCNA_GENES.ods, 2026-08-04): 96/96
## genes matched exactly.
##
## Outputs:
##   biology_pool.tsv              — gene, in_hypoxia, hypoxia_sources,
##                                    in_lactylation, lactylation_categories,
##                                    wgcna_module (input to Stage D univariate Cox)
##   curated_overlap_venn.pdf      — Hypoxia / Lactylation / WGCNA-non-grey 3-way Venn
##   candidate_summary_barplot.pdf — biology_pool gene counts per WGCNA module
##
## Standalone : Rscript scripts/03_candidate_discovery/02_curated_gene_filter.R
## Snakemake  : workflow/rules/stage_c_discovery.smk -> curated_gene_filter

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
  library(tidyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  if (!requireNamespace("VennDiagram", quietly = TRUE))
    stop("Package 'VennDiagram' is required.")
  library(VennDiagram)
})

log_msg <- function(msg, ...) {
  formatted <- if (...length() == 0) msg else sprintf(msg, ...)
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%H:%M:%S"), formatted))
}

hypoxia_in <- boot$IN("hypoxia_genes")
lact_in    <- boot$IN("lactylation_genes")
wgcna_in   <- boot$IN("wgcna_modules")

pool_out       <- boot$OUT("biology_pool")
venn_out       <- boot$OUT("curated_overlap_venn")
mod_bar_out    <- boot$OUT("candidate_summary_barplot")

log_msg("=== Stage C — Curated gene filter (biology_pool) ===")

hyp   <- read_tsv(hypoxia_in, show_col_types = FALSE)
lact  <- read_tsv(lact_in,    show_col_types = FALSE)
wgcna <- read_tsv(wgcna_in,   show_col_types = FALSE)

log_msg(sprintf("Hypoxia genes: %d", nrow(hyp)))
log_msg(sprintf("Lactylation genes: %d", nrow(lact)))
log_msg(sprintf("WGCNA genes: %d (modules: %d)", nrow(wgcna), length(unique(wgcna$module))))

H_set  <- unique(hyp$gene)
L_set  <- unique(lact$gene)
HL_set <- union(H_set, L_set)

wgcna_nongrey <- wgcna %>% filter(tolower(module) != "grey")
W_set <- unique(wgcna_nongrey$gene)

log_msg("--- Layer sizes ---")
log_msg(sprintf("  H  (hypoxia)        : %d", length(H_set)))
log_msg(sprintf("  L  (lactylation)    : %d", length(L_set)))
log_msg(sprintf("  H ∩ L               : %d", length(intersect(H_set, L_set))))
log_msg(sprintf("  HL (H ∪ L)          : %d", length(HL_set)))
log_msg(sprintf("  W  (WGCNA non-grey) : %d", length(W_set)))

# ============================================================================
# biology_pool = (H ∪ L) ∩ W
# ============================================================================
biology_pool <- intersect(HL_set, W_set)
log_msg(sprintf("=== biology_pool: %d genes ===", length(biology_pool)))

hyp_lookup  <- hyp  %>% select(gene, hypoxia_sources = source_sets)
lact_lookup <- lact %>% select(gene, lactylation_categories = categories)
wgcna_lookup <- wgcna_nongrey %>% select(gene, wgcna_module = module)

pool_df <- tibble(gene = biology_pool) %>%
  left_join(hyp_lookup,  by = "gene") %>%
  mutate(in_hypoxia = !is.na(hypoxia_sources)) %>%
  left_join(lact_lookup, by = "gene") %>%
  mutate(in_lactylation = !is.na(lactylation_categories)) %>%
  left_join(wgcna_lookup, by = "gene") %>%
  select(gene, in_hypoxia, hypoxia_sources, in_lactylation,
         lactylation_categories, wgcna_module) %>%
  arrange(wgcna_module, gene)

write_tsv(pool_df, pool_out)
log_msg(sprintf("biology_pool table -> %s", pool_out))
log_msg(sprintf("  Hypoxia-only     : %d", sum(pool_df$in_hypoxia & !pool_df$in_lactylation)))
log_msg(sprintf("  Lactylation-only : %d", sum(!pool_df$in_hypoxia & pool_df$in_lactylation)))
log_msg(sprintf("  In both          : %d", sum(pool_df$in_hypoxia & pool_df$in_lactylation)))

mod_counts <- pool_df %>% dplyr::count(wgcna_module, sort = TRUE)
log_msg("  biology_pool by WGCNA module:")
for (i in seq_len(nrow(mod_counts)))
  log_msg(sprintf("    %-15s : %d", mod_counts$wgcna_module[i], mod_counts$n[i]))

if (length(biology_pool) < 5) {
  log_msg(sprintf("WARNING: only %d genes in biology_pool — Stage D's univariate Cox screen may be underpowered.",
                  length(biology_pool)))
}

# ============================================================================
# Figures
# ============================================================================
log_msg("Building 3-way Venn (Hypoxia / Lactylation / WGCNA non-grey)...")
futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")
venn_plot <- venn.diagram(
  x = list(Hypoxia = H_set, Lactylation = L_set, `WGCNA (non-grey)` = W_set),
  filename = NULL,
  fill = c("#F4A582", "#92C5DE", "#A6D96A"),
  alpha = 0.6,
  cex = 1.1,
  cat.cex = 1.0,
  main = "Hypoxia / Lactylation / WGCNA overlap",
  main.cex = 1.2
)
pdf(venn_out, width = 6, height = 6)
grid::grid.draw(venn_plot)
dev.off()
log_msg(sprintf("Venn diagram saved -> %s", venn_out))

log_msg("Building biology_pool module composition barplot...")
p_bar <- ggplot(mod_counts, aes(x = reorder(wgcna_module, -n), y = n, fill = wgcna_module)) +
  geom_col() +
  geom_text(aes(label = n), vjust = -0.4, size = 3.2) +
  scale_fill_identity() +
  labs(title = "biology_pool composition by WGCNA module",
       subtitle = sprintf("%d genes total ((Hypoxia + Lactylation) intersect WGCNA non-grey)", length(biology_pool)),
       x = "WGCNA module", y = "Genes in biology_pool") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), legend.position = "none")
ggsave(mod_bar_out, p_bar, width = 7, height = 4.5)
log_msg(sprintf("Module barplot saved -> %s", mod_bar_out))

log_msg("=== DONE ===")
boot$finalize()
