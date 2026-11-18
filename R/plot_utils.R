# Plotting utilities ---------------------------------------------------------

features_present <- function(object_or_matrix, features, warn = TRUE) {
  available <- rownames(object_or_matrix)
  present <- intersect(features, available)
  missing <- setdiff(features, available)
  if (warn && length(missing) > 0L) {
    warning("Feature(s) absent from the dataset: ", paste(missing, collapse = ", "))
  }
  present
}

save_ggplot <- function(plot, path, width, height, dpi = 300) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(
    filename = path,
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    limitsize = FALSE,
    bg = "white"
  )
  message("Saved: ", path)
  invisible(path)
}

plot_paired_pseudobulk <- function(
    gene,
    celltype,
    pseudobulk_counts,
    pseudobulk_metadata,
    condition_levels,
    celltype_column = "pb_celltype") {
  if (!gene %in% rownames(pseudobulk_counts)) {
    stop("Gene is absent from the pseudobulk matrix: ", gene)
  }
  if (!celltype_column %in% colnames(pseudobulk_metadata)) {
    stop("Missing pseudobulk metadata column: ", celltype_column)
  }

  log_cpm <- edgeR::cpm(pseudobulk_counts, log = TRUE, prior.count = 1)
  plot_data <- data.frame(
    pb_id = colnames(pseudobulk_counts),
    logCPM = as.numeric(log_cpm[gene, ]),
    stringsAsFactors = FALSE
  )
  plot_data <- merge(
    plot_data,
    pseudobulk_metadata,
    by = "pb_id",
    all.x = TRUE,
    sort = FALSE
  )
  plot_data <- plot_data[plot_data[[celltype_column]] == celltype, , drop = FALSE]
  plot_data$condition <- factor(plot_data$condition, levels = condition_levels)

  if (nrow(plot_data) == 0L) {
    stop("No pseudobulk profiles found for cell type: ", celltype)
  }

  ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = condition, y = logCPM, group = patient_id)
  ) +
    ggplot2::geom_line(linewidth = 0.7, alpha = 0.7) +
    ggplot2::geom_point(size = 2.7) +
    ggplot2::theme_bw() +
    ggplot2::labs(
      title = paste(gene, "in", celltype),
      x = NULL,
      y = "logCPM"
    )
}
