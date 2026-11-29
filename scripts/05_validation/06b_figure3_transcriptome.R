## ============================================================================
## Figure 3 — Transcriptomic and Functional Landscape of Prognostic Risk Groups
##
## Publication-oriented visualization built entirely from already-generated
## pipeline artifacts. No DEG testing, ORA, or GSEA inference is repeated here.
##
## Panels:
##   A. High-vs-Low risk DEG volcano plot
##   B. Heatmap of top risk-associated DEGs
##   C. GO Biological Process enrichment
##   D. KEGG pathway enrichment
##   E. GSEA pathway summary
##
## Inputs:
##   risk_deg_limma
##   go_enrichment
##   kegg_enrichment
##   gsea_results
##   vst_batch_corrected
##   patient_strata_full
##
## Output:
##   figure_3_transcriptome
## ============================================================================
##
## 1. BOOTSTRAP
## ============================================================================

.root <- local({
  d <- getwd()

  while (
    !file.exists(file.path(d, "config", "paths.yaml")) &&
    d != dirname(d)
  ) {
    d <- dirname(d)
  }

  d
})

source(
  file.path(
    .root,
    "scripts",
    "utils",
    "snakemake_bootstrap.R"
  )
)

boot <- boot_init(
  if (exists("snakemake", inherits = FALSE)) snakemake else NULL
)

boot$set_seed()

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
  library(ggplot2)
  library(tidyr)
  library(grid)
})

log_msg <- function(msg, ...) {

  formatted <- if (...length() == 0) {
    msg
  } else {
    sprintf(msg, ...)
  }

  cat(
    sprintf(
      "[%s] %s\n",
      format(Sys.time(), "%H:%M:%S"),
      formatted
    )
  )
}

log_msg("=== Figure 3 — Transcriptomic and functional landscape ===")


## ============================================================================
## 2. RESOLVE INPUTS / OUTPUT
## ============================================================================

deg_path <- boot$IN("risk_deg_limma")

go_path <- boot$IN("go_enrichment")

kegg_path <- boot$IN("kegg_enrichment")

gsea_path <- boot$IN("gsea_results")

vst_path <- boot$IN("vst_batch_corrected")

strata_path <- boot$IN("patient_strata_full")

out_path <- boot$OUT("figure_3_transcriptome")


## ============================================================================
## 3. LOAD DATA
## ============================================================================

deg_tbl <- read_tsv(
  deg_path,
  show_col_types = FALSE
)

go_tbl <- read_tsv(
  go_path,
  show_col_types = FALSE
)

kegg_tbl <- read_tsv(
  kegg_path,
  show_col_types = FALSE
)

gsea_tbl <- read_tsv(
  gsea_path,
  show_col_types = FALSE
)

vst <- readRDS(vst_path)

strata <- read_tsv(
  strata_path,
  show_col_types = FALSE
)

log_msg(
  "Loaded DEG=%d, GO=%d, KEGG=%d, GSEA=%d rows",
  nrow(deg_tbl),
  nrow(go_tbl),
  nrow(kegg_tbl),
  nrow(gsea_tbl)
)


## ============================================================================
## 4. HELPER FUNCTIONS
## ============================================================================

find_column <- function(data, candidates, required = TRUE) {

  nm <- names(data)

  idx <- match(
    tolower(candidates),
    tolower(nm)
  )

  idx <- idx[!is.na(idx)]

  if (length(idx) > 0) {
    return(nm[idx[1]])
  }

  if (required) {

    stop(
      "Could not find required column. Tried: ",
      paste(candidates, collapse = ", "),
      "\nAvailable columns: ",
      paste(nm, collapse = ", ")
    )
  }

  NULL
}


make_placeholder_plot <- function(title, message) {

  ggplot() +
    annotate(
      "text",
      x = 0,
      y = 0,
      label = message,
      size = 5
    ) +
    xlim(-1, 1) +
    ylim(-1, 1) +
    labs(title = title) +
    theme_void() +
    theme(
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      )
    )
}


## ============================================================================
## 5. STANDARDIZE DEG COLUMNS
## ============================================================================

gene_col <- find_column(
  deg_tbl,
  c(
    "gene",
    "symbol",
    "gene_symbol",
    "Gene"
  )
)

logfc_col <- find_column(
  deg_tbl,
  c(
    "logFC",
    "log2FoldChange",
    "log2FC"
  )
)

p_col <- find_column(
  deg_tbl,
  c(
    "adj.P.Val",
    "FDR",
    "padj",
    "p_adj",
    "adjusted_p_value"
  ),
  required = FALSE
)

raw_p_col <- find_column(
  deg_tbl,
  c(
    "P.Value",
    "pvalue",
    "p_value"
  ),
  required = FALSE
)


deg_plot <- deg_tbl %>%
  transmute(
    gene = as.character(.data[[gene_col]]),
    logFC = as.numeric(.data[[logfc_col]]),
    adj_p = if (!is.null(p_col)) {
      as.numeric(.data[[p_col]])
    } else {
      NA_real_
    },
    raw_p = if (!is.null(raw_p_col)) {
      as.numeric(.data[[raw_p_col]])
    } else {
      NA_real_
    }
  )


if (all(is.na(deg_plot$adj_p))) {

  deg_plot <- deg_plot %>%
    mutate(adj_p = raw_p)
}


deg_plot <- deg_plot %>%
  mutate(
    neg_log10_p = -log10(
      pmax(adj_p, .Machine$double.xmin)
    ),
    significance = case_when(
      !is.na(adj_p) &
        adj_p < 0.05 &
        logFC >= 1 ~ "Upregulated",
      !is.na(adj_p) &
        adj_p < 0.05 &
        logFC <= -1 ~ "Downregulated",
      TRUE ~ "Not significant"
    )
  )


log_msg(
  "DEG columns: gene=%s logFC=%s adjusted_p=%s",
  gene_col,
  logfc_col,
  ifelse(is.null(p_col), "none", p_col)
)


## ============================================================================
## 6. PANEL A — VOLCANO PLOT
## ============================================================================

panel_a <- ggplot(
  deg_plot,
  aes(
    x = logFC,
    y = neg_log10_p,
    colour = significance
  )
) +
  geom_point(
    alpha = 0.65,
    size = 1.4
  ) +
  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  labs(
    title = "A  Differential expression between risk groups",
    x = "log2 fold change (High vs Low risk)",
    y = expression(-log[10]("adjusted P value")),
    colour = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title = element_text(
      face = "bold"
    ),
    legend.position = "top"
  )


## ============================================================================
## 7. PANEL B — TOP DEG HEATMAP
## ============================================================================

strata_plot <- strata %>%
  select(
    sample_id,
    risk_group,
    risk_score
  ) %>%
  filter(
    !is.na(sample_id),
    !is.na(risk_group)
  ) %>%
  arrange(
    risk_group,
    risk_score
  )


top_genes <- deg_plot %>%
  filter(
    !is.na(adj_p)
  ) %>%
  arrange(
    adj_p,
    desc(abs(logFC))
  ) %>%
  distinct(gene, .keep_all = TRUE) %>%
  slice_head(n = 20) %>%
  pull(gene)


top_genes <- intersect(
  top_genes,
  rownames(vst)
)


common_samples <- intersect(
  strata_plot$sample_id,
  colnames(vst)
)


if (
  length(top_genes) >= 2 &&
  length(common_samples) >= 2
) {

  sample_order <- strata_plot %>%
    filter(sample_id %in% common_samples) %>%
    arrange(
      risk_group,
      risk_score
    ) %>%
    pull(sample_id)


  expr_mat <- vst[
    top_genes,
    sample_order,
    drop = FALSE
  ]


  expr_scaled <- t(
    scale(
      t(expr_mat)
    )
  )


  heatmap_df <- as.data.frame(expr_scaled) %>%
    rownames_to_column("gene") %>%
    pivot_longer(
      cols = -gene,
      names_to = "sample_id",
      values_to = "z_expression"
    ) %>%
    left_join(
      strata_plot %>%
        select(sample_id, risk_group),
      by = "sample_id"
    ) %>%
    mutate(
      sample_id = factor(
        sample_id,
        levels = sample_order
      ),
      gene = factor(
        gene,
        levels = rev(top_genes)
      )
    )


  panel_b <- ggplot(
    heatmap_df,
    aes(
      x = sample_id,
      y = gene,
      fill = z_expression
    )
  ) +
    geom_tile() +
    facet_grid(
      ~risk_group,
      scales = "free_x",
      space = "free_x"
    ) +
    labs(
      title = "B  Top risk-associated differentially expressed genes",
      x = "Patients ordered by risk group",
      y = NULL,
      fill = "Z-score"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      plot.title = element_text(
        face = "bold"
      ),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.spacing.x = unit(
        0.05,
        "lines"
      ),
      strip.text = element_text(
        face = "bold"
      )
    )

} else {

  panel_b <- make_placeholder_plot(
    "B  Top risk-associated differentially expressed genes",
    "Insufficient matched DEG/expression data"
  )
}


## ============================================================================
## 8. ENRICHMENT HELPER
## ============================================================================

make_enrichment_plot <- function(
  tbl,
  panel_title,
  top_n = 10
) {

  if (nrow(tbl) == 0) {

    return(
      make_placeholder_plot(
        panel_title,
        "No enrichment results available"
      )
    )
  }


  term_col <- find_column(
    tbl,
    c(
      "Description",
      "description",
      "term",
      "pathway",
      "ID"
    )
  )


  score_col <- find_column(
    tbl,
    c(
      "Count",
      "count",
      "GeneRatio",
      "gene_ratio",
      "NES",
      "enrichment_score"
    ),
    required = FALSE
  )


  pvalue_col <- find_column(
    tbl,
    c(
      "p.adjust",
      "p_adjust",
      "FDR",
      "padj",
      "qvalue",
      "pvalue"
    ),
    required = FALSE
  )


  plot_tbl <- tbl %>%
    mutate(
      term = as.character(.data[[term_col]])
    )


  if (!is.null(pvalue_col)) {

    plot_tbl <- plot_tbl %>%
      mutate(
        significance = -log10(
          pmax(
            as.numeric(.data[[pvalue_col]]),
            .Machine$double.xmin
          )
        )
      ) %>%
      arrange(
        desc(significance)
      )

  } else {

    plot_tbl <- plot_tbl %>%
      mutate(significance = seq_len(n()))
  }


  plot_tbl <- plot_tbl %>%
    slice_head(n = top_n) %>%
    mutate(
      term = factor(
        term,
        levels = rev(term)
      )
    )


  ggplot(
    plot_tbl,
    aes(
      x = term,
      y = significance
    )
  ) +
    geom_col() +
    coord_flip() +
    labs(
      title = panel_title,
      x = NULL,
      y = if (!is.null(pvalue_col)) {
        expression(-log[10]("adjusted P value"))
      } else {
        "Enrichment ranking"
      }
    ) +
    theme_bw(base_size = 10) +
    theme(
      plot.title = element_text(
        face = "bold"
      )
    )
}


## ============================================================================
## 9. PANEL C — GO ENRICHMENT
## ============================================================================

panel_c <- make_enrichment_plot(
  go_tbl,
  "C  GO biological processes",
  top_n = 10
)


## ============================================================================
## 10. PANEL D — KEGG ENRICHMENT
## ============================================================================

panel_d <- make_enrichment_plot(
  kegg_tbl,
  "D  KEGG pathway enrichment",
  top_n = 10
)


## ============================================================================
## 11. PANEL E — GSEA SUMMARY
## ============================================================================

if (nrow(gsea_tbl) > 0) {

  gsea_term_col <- find_column(
    gsea_tbl,
    c(
      "Description",
      "description",
      "pathway",
      "term",
      "ID"
    )
  )


  gsea_nes_col <- find_column(
    gsea_tbl,
    c(
      "NES",
      "nes",
      "enrichment_score"
    ),
    required = FALSE
  )


  gsea_p_col <- find_column(
    gsea_tbl,
    c(
      "p.adjust",
      "padj",
      "FDR",
      "qvalue"
    ),
    required = FALSE
  )


  if (!is.null(gsea_nes_col)) {

    gsea_plot <- gsea_tbl %>%
      transmute(
        pathway = as.character(
          .data[[gsea_term_col]]
        ),
        NES = as.numeric(
          .data[[gsea_nes_col]]
        ),
        p_adj = if (!is.null(gsea_p_col)) {
          as.numeric(
            .data[[gsea_p_col]]
          )
        } else {
          NA_real_
        }
      ) %>%
      filter(
        !is.na(NES)
      ) %>%
      arrange(
        desc(abs(NES))
      ) %>%
      slice_head(n = 15) %>%
      mutate(
        pathway = factor(
          pathway,
          levels = pathway[order(NES)]
        )
      )


    panel_e <- ggplot(
      gsea_plot,
      aes(
        x = pathway,
        y = NES,
        size = -log10(
          pmax(
            p_adj,
            .Machine$double.xmin
          )
        )
      )
    ) +
      geom_point(
        alpha = 0.8
      ) +
      coord_flip() +
      geom_hline(
        yintercept = 0,
        linetype = "dashed"
      ) +
      labs(
        title = "E  Gene set enrichment analysis",
        x = NULL,
        y = "Normalized enrichment score",
        size = expression(-log[10]("adjusted P value"))
      ) +
      theme_bw(base_size = 10) +
      theme(
        plot.title = element_text(
          face = "bold"
        )
      )

  } else {

    panel_e <- make_placeholder_plot(
      "E  Gene set enrichment analysis",
      "NES column not available"
    )
  }

} else {

  panel_e <- make_placeholder_plot(
    "E  Gene set enrichment analysis",
    "No GSEA results available"
  )
}


## ============================================================================
## 12. COMBINE PANELS
##
## Uses grid graphics rather than requiring patchwork/cowplot.
## ============================================================================

log_msg("Writing Figure 3 PDF: %s", out_path)

dir.create(
  dirname(out_path),
  recursive = TRUE,
  showWarnings = FALSE
)


pdf(
  out_path,
  width = 14,
  height = 16,
  useDingbats = FALSE
)


grid.newpage()

pushViewport(
  viewport(
    layout = grid.layout(
      nrow = 3,
      ncol = 2,
      heights = unit(
        c(1, 1.1, 1),
        "null"
      )
    )
  )
)


draw_panel <- function(
  plot,
  row,
  col
) {

  print(
    plot,
    vp = viewport(
      layout.pos.row = row,
      layout.pos.col = col
    )
  )
}


draw_panel(panel_a, 1, 1)

draw_panel(panel_b, 1, 2)

draw_panel(panel_c, 2, 1)

draw_panel(panel_d, 2, 2)

pushViewport(
  viewport(
    layout.pos.row = 3,
    layout.pos.col = 1:2
  )
)

print(
  panel_e,
  newpage = FALSE
)

popViewport(2)


dev.off()


## ============================================================================
## 13. OUTPUT VALIDATION
## ============================================================================

if (!file.exists(out_path)) {

  stop(
    "Figure 3 output was not created: ",
    out_path
  )
}


if (file.info(out_path)$size <= 0) {

  stop(
    "Figure 3 output is empty: ",
    out_path
  )
}


log_msg(
  "Figure 3 successfully generated (%0.2f MB)",
  file.info(out_path)$size / 1024^2
)

log_msg("=== Figure 3 completed successfully ===")
