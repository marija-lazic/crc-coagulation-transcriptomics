read_reactome_panel <- function(path) {
  assert_file_exists(path)
  panel <- utils::read.delim(
    path,
    sep = "\t",
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  required <- c("pathway_id", "pathway_name", "gene_symbol", "uniprot_id")
  missing <- setdiff(required, names(panel))
  if (length(missing) > 0L) {
    abort("Panel fajl nema kolone: ", paste(missing, collapse = ", "))
  }
  if (anyDuplicated(panel$gene_symbol)) {
    abort("Panel sadrzi duplirane gene simbole: ", path)
  }
  panel
}

extract_panel_results <- function(result_by_symbol, panel, alpha,
                                  absolute_log2fc) {
  required <- c(
    "feature_id", "symbol", "baseMean", "log2FoldChange", "pvalue", "padj"
  )
  missing <- setdiff(required, names(result_by_symbol))
  if (length(missing) > 0L) {
    abort("DE tabela nema kolone: ", paste(missing, collapse = ", "))
  }
  idx <- match(panel$gene_symbol, result_by_symbol$symbol)
  de <- result_by_symbol[idx, , drop = FALSE]
  names(de)[names(de) == "symbol"] <- "result_symbol"
  out <- cbind(panel, de)
  out$coverage_status <- ifelse(
    is.na(out$feature_id),
    "not_mapped_or_absent",
    ifelse(is.na(out$padj), "present_but_padj_NA", "tested")
  )
  out$panel_significant <- !is.na(out$padj) & out$padj < alpha &
    abs(out$log2FoldChange) >= absolute_log2fc
  out$panel_direction <- ifelse(
    is.na(out$log2FoldChange),
    NA_character_,
    ifelse(out$log2FoldChange > 0, "up_in_tumor", "down_in_tumor")
  )
  out
}

panel_summary <- function(panel_results) {
  data.frame(
    pathway_id = unique(panel_results$pathway_id)[1],
    pathway_name = unique(panel_results$pathway_name)[1],
    panel_genes = nrow(panel_results),
    genes_present = sum(!is.na(panel_results$feature_id)),
    genes_with_padj = sum(!is.na(panel_results$padj)),
    significant = sum(panel_results$panel_significant, na.rm = TRUE),
    significant_up_in_tumor = sum(
      panel_results$panel_significant & panel_results$log2FoldChange > 0,
      na.rm = TRUE
    ),
    significant_down_in_tumor = sum(
      panel_results$panel_significant & panel_results$log2FoldChange < 0,
      na.rm = TRUE
    )
  )
}

select_panel_plot_rows <- function(panel_results, max_genes) {
  tested <- panel_results[
    !is.na(panel_results$feature_id) & !is.na(panel_results$padj),
    , drop = FALSE
  ]
  if (nrow(tested) == 0L) {
    return(tested)
  }
  tested <- tested[
    order(
      !tested$panel_significant,
      tested$padj,
      -abs(tested$log2FoldChange),
      tested$gene_symbol
    ),
    , drop = FALSE
  ]
  tested[seq_len(min(as.integer(max_genes), nrow(tested))), , drop = FALSE]
}

make_panel_expression_plot <- function(dds, selected_rows, output_file) {
  assert_packages(c("DESeq2", "ggplot2"))
  if (nrow(selected_rows) == 0L) {
    inform("Nema panel gena za expression plot: %s", output_file)
    return(invisible(NULL))
  }
  feature_ids <- selected_rows$feature_id
  symbols <- selected_rows$gene_symbol
  norm <- DESeq2::counts(dds, normalized = TRUE)[feature_ids, , drop = FALSE]
  long <- data.frame(
    feature_id = rep(feature_ids, each = ncol(norm)),
    gene_symbol = rep(symbols, each = ncol(norm)),
    sample = rep(colnames(norm), times = nrow(norm)),
    normalized_count = as.vector(t(norm)),
    stringsAsFactors = FALSE
  )
  meta <- as.data.frame(SummarizedExperiment::colData(dds))
  meta$sample <- rownames(meta)
  m <- match(long$sample, meta$sample)
  long$patient <- as.character(meta$patient[m])
  long$group <- factor(as.character(meta$group[m]), levels = c("normal", "tumor"))
  long$log2_expression <- log2(long$normalized_count + 1)
  long$gene_symbol <- factor(long$gene_symbol, levels = symbols)

  p <- ggplot2::ggplot(
    long,
    ggplot2::aes(x = group, y = log2_expression)
  ) +
    ggplot2::geom_line(
      ggplot2::aes(group = patient),
      color = "grey65",
      linewidth = 0.25,
      alpha = 0.35
    ) +
    ggplot2::geom_boxplot(
      ggplot2::aes(fill = group),
      width = 0.22,
      outlier.shape = NA,
      alpha = 0.8
    ) +
    ggplot2::geom_point(
      ggplot2::aes(color = group),
      size = 0.75,
      alpha = 0.55
    ) +
    ggplot2::facet_wrap(~ gene_symbol, scales = "free_y", ncol = 3) +
    ggplot2::scale_fill_manual(values = c(normal = "#4C78A8", tumor = "#E45756")) +
    ggplot2::scale_color_manual(values = c(normal = "#4C78A8", tumor = "#E45756")) +
    ggplot2::labs(x = NULL, y = "log2(normalized counts + 1)") +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      legend.position = "none",
      strip.text = ggplot2::element_text(face = "bold.italic"),
      panel.grid.minor = ggplot2::element_blank()
    )
  ensure_directory(dirname(output_file))
  ggplot2::ggsave(
    output_file,
    p,
    width = 9,
    height = max(5, ceiling(length(symbols) / 3) * 2.3),
    dpi = 300,
    bg = "white"
  )
  invisible(p)
}

make_panel_heatmap <- function(vsd, dds, selected_rows, output_file) {
  assert_packages(c("pheatmap", "RColorBrewer"))
  if (nrow(selected_rows) < 2L) {
    inform("Premalo panel gena za heatmap: %s", output_file)
    return(invisible(NULL))
  }
  mat <- SummarizedExperiment::assay(vsd)[
    selected_rows$feature_id,
    , drop = FALSE
  ]
  rownames(mat) <- selected_rows$gene_symbol
  z <- row_zscore(mat)
  if (nrow(z) < 2L) {
    inform("Premalo varijabilnih panel gena za heatmap: %s", output_file)
    return(invisible(NULL))
  }
  annotation <- data.frame(group = as.character(dds$group))
  rownames(annotation) <- colnames(dds)
  ensure_directory(dirname(output_file))
  pheatmap::pheatmap(
    z,
    annotation_col = annotation,
    show_colnames = FALSE,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    color = grDevices::colorRampPalette(
      rev(RColorBrewer::brewer.pal(9, "RdBu"))
    )(255),
    filename = output_file,
    width = 10,
    height = max(6, nrow(z) * 0.20 + 2)
  )
  invisible(z)
}
