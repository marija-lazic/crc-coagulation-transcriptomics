row_zscore <- function(mat) {
  z <- t(scale(t(mat)))
  keep <- apply(z, 1L, function(v) all(is.finite(v)))
  z[keep, , drop = FALSE]
}

save_base_png <- function(path, width = 1800, height = 1600, res = 220, expr) {
  ensure_directory(dirname(path))
  grDevices::png(
    filename = path,
    width = width,
    height = height,
    res = res,
    bg = "white"
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  force(expr)
  invisible(path)
}

run_standard_qc <- function(dds, result_object, result_table, output_dir,
                            vst_file) {
  assert_packages(c("DESeq2", "ggplot2", "pheatmap", "RColorBrewer"))
  ensure_directory(output_dir)

  library_sizes <- data.frame(
    sample = colnames(dds),
    library_size = colSums(DESeq2::counts(dds)),
    patient = as.character(dds$patient),
    group = as.character(dds$group)
  )
  write_tsv(library_sizes, file.path(output_dir, "library_sizes.tsv"))

  save_base_png(file.path(output_dir, "dispersion_estimates.png"), expr = {
    DESeq2::plotDispEsts(dds)
  })
  save_base_png(file.path(output_dir, "MA_plot.png"), expr = {
    DESeq2::plotMA(result_object, alpha = cfg$thresholds$alpha, ylim = c(-6, 6))
  })

  vsd <- DESeq2::vst(dds, blind = TRUE)
  save_rds(vsd, vst_file)

  pca_data <- DESeq2::plotPCA(vsd, intgroup = "group", returnData = TRUE)
  percent_var <- round(100 * attr(pca_data, "percentVar"))
  pca_plot <- ggplot2::ggplot(
    pca_data,
    ggplot2::aes(x = PC1, y = PC2, color = group)
  ) +
    ggplot2::geom_point(size = 2.4, alpha = 0.8) +
    ggplot2::scale_color_manual(values = c(normal = "#4C78A8", tumor = "#E45756")) +
    ggplot2::labs(
      x = paste0("PC1: ", percent_var[1], "% variance"),
      y = paste0("PC2: ", percent_var[2], "% variance"),
      color = NULL
    ) +
    ggplot2::theme_bw(base_size = 11)
  ggplot2::ggsave(
    file.path(output_dir, "PCA_tumor_vs_normal.png"),
    pca_plot,
    width = 7,
    height = 6,
    dpi = 300,
    bg = "white"
  )

  sample_dists <- stats::dist(t(SummarizedExperiment::assay(vsd)))
  sample_dist_matrix <- as.matrix(sample_dists)
  annotation <- data.frame(group = as.character(dds$group))
  rownames(annotation) <- colnames(dds)
  distance_colors <- grDevices::colorRampPalette(
    rev(RColorBrewer::brewer.pal(9, "Blues"))
  )(255)
  pheatmap::pheatmap(
    sample_dist_matrix,
    clustering_distance_rows = sample_dists,
    clustering_distance_cols = sample_dists,
    color = distance_colors,
    annotation_col = annotation,
    show_rownames = FALSE,
    show_colnames = FALSE,
    filename = file.path(output_dir, "sample_distance_heatmap.png"),
    width = 8,
    height = 8
  )

  ranked <- result_table[!is.na(result_table$padj), , drop = FALSE]
  top_n <- min(25L, nrow(ranked))
  if (top_n > 1L) {
    features <- ranked$feature_id[seq_len(top_n)]
    mat <- SummarizedExperiment::assay(vsd)[features, , drop = FALSE]
    z <- row_zscore(mat)
    if (nrow(z) > 1L) {
      pheatmap::pheatmap(
        z,
        annotation_col = annotation,
        show_colnames = FALSE,
        cluster_rows = TRUE,
        cluster_cols = TRUE,
        color = grDevices::colorRampPalette(
          rev(RColorBrewer::brewer.pal(9, "RdBu"))
        )(255),
        filename = file.path(output_dir, "top25_DE_heatmap.png"),
        width = 9,
        height = 8
      )
    }
  }

  invisible(vsd)
}
