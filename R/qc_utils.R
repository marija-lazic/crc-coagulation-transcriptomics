# Quality-control utilities --------------------------------------------------

add_standard_qc_metrics <- function(
    object,
    mitochondrial_pattern = "^MT-",
    ribosomal_pattern = "^RP[SL]") {
  object[["percent.mt"]] <- Seurat::PercentageFeatureSet(
    object,
    pattern = mitochondrial_pattern
  )
  object[["percent.ribo"]] <- Seurat::PercentageFeatureSet(
    object,
    pattern = ribosomal_pattern
  )
  object
}

qc_keep_vector <- function(metadata, cutoffs) {
  required <- c("nFeature_RNA", "nCount_RNA", "percent.mt")
  missing <- setdiff(required, colnames(metadata))
  if (length(missing) > 0L) {
    stop("QC metadata missing: ", paste(missing, collapse = ", "))
  }

  with(
    metadata,
    nFeature_RNA >= cutoffs$min_features &
      nFeature_RNA <= cutoffs$max_features &
      nCount_RNA <= cutoffs$max_counts &
      percent.mt <= cutoffs$max_percent_mt
  )
}

qc_retention_summary <- function(metadata, keep, group_columns) {
  if (length(keep) != nrow(metadata)) {
    stop("keep must have one value per metadata row")
  }
  missing <- setdiff(group_columns, colnames(metadata))
  if (length(missing) > 0L) {
    stop("Grouping column(s) missing: ", paste(missing, collapse = ", "))
  }

  x <- metadata[group_columns]
  x$keep <- keep
  x$n <- 1L
  totals <- stats::aggregate(x$n, x[group_columns], sum)
  names(totals)[ncol(totals)] <- "n_before"
  retained <- stats::aggregate(
    x$n,
    c(x[group_columns], list(keep = x$keep)),
    sum
  )
  retained <- retained[retained$keep, , drop = FALSE]
  retained$keep <- NULL
  names(retained)[ncol(retained)] <- "n_after"
  out <- merge(totals, retained, by = group_columns, all.x = TRUE, sort = FALSE)
  out$n_after[is.na(out$n_after)] <- 0L
  out$retained_fraction <- out$n_after / out$n_before
  out
}

qc_quantile_summary <- function(metadata) {
  metrics <- intersect(
    c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"),
    colnames(metadata)
  )
  probabilities <- c(0, 0.01, 0.05, 0.5, 0.95, 0.99, 0.995, 1)

  do.call(
    rbind,
    lapply(metrics, function(metric) {
      values <- metadata[[metric]]
      q <- stats::quantile(values, probs = probabilities, na.rm = TRUE)
      data.frame(
        metric = metric,
        quantile = names(q),
        value = as.numeric(q),
        row.names = NULL,
        stringsAsFactors = FALSE
      )
    })
  )
}

qc_violin_plot <- function(object, features, group_by, ncol = length(features)) {
  Seurat::VlnPlot(
    object,
    features = features,
    group.by = group_by,
    pt.size = 0,
    ncol = ncol
  )
}
