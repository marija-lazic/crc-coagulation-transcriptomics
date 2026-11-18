# Pseudobulk and paired edgeR utilities -------------------------------------

join_assay_count_layers <- function(object, assay = "RNA") {
  if (!assay %in% SeuratObject::Assays(object)) {
    stop("Assay is absent from the Seurat object: ", assay)
  }
  count_layers <- SeuratObject::Layers(object[[assay]], search = "^counts")
  if (length(count_layers) == 0L) {
    stop("No counts layer found in assay: ", assay)
  }
  if (length(count_layers) > 1L) {
    object <- SeuratObject::JoinLayers(object, assay = assay)
  }
  object
}

aggregate_counts_to_pseudobulk <- function(
    object,
    group_columns = c("patient_id", "condition", "pb_celltype"),
    assay = "RNA",
    separator = "___") {
  missing <- setdiff(group_columns, colnames(object[[]]))
  if (length(missing) > 0L) {
    stop("Cannot pseudobulk; metadata missing: ", paste(missing, collapse = ", "))
  }

  object <- join_assay_count_layers(object, assay = assay)
  metadata <- object[[]]
  metadata <- metadata[colnames(object), , drop = FALSE]
  assert_no_missing_values(metadata, group_columns, "pseudobulk metadata")

  contains_separator <- vapply(
    metadata[group_columns],
    function(x) any(grepl(separator, as.character(x), fixed = TRUE)),
    logical(1)
  )
  if (any(contains_separator)) {
    stop(
      "The pseudobulk separator occurs inside metadata values for: ",
      paste(names(contains_separator)[contains_separator], collapse = ", ")
    )
  }

  group_id <- do.call(
    paste,
    c(lapply(metadata[group_columns], as.character), sep = separator)
  )
  group_factor <- factor(group_id, levels = unique(group_id))

  category_matrix <- Matrix::sparse.model.matrix(~ group_factor - 1)
  colnames(category_matrix) <- levels(group_factor)
  rownames(category_matrix) <- rownames(metadata)

  counts <- SeuratObject::LayerData(
    object = object,
    assay = assay,
    layer = "counts"
  )
  if (!identical(colnames(counts), rownames(category_matrix))) {
    stop("Count-matrix cells and metadata cells are not in identical order")
  }

  pseudobulk_counts <- counts %*% category_matrix
  pseudobulk_counts <- methods::as(pseudobulk_counts, "dgCMatrix")

  key <- data.frame(
    pb_id = group_id,
    metadata[group_columns],
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  key <- key[!duplicated(key$pb_id), , drop = FALSE]
  cell_counts <- table(group_factor)
  key$n_cells <- as.integer(cell_counts[key$pb_id])
  key <- key[match(colnames(pseudobulk_counts), key$pb_id), , drop = FALSE]
  rownames(key) <- key$pb_id

  if (anyNA(key$pb_id) || !identical(key$pb_id, colnames(pseudobulk_counts))) {
    stop("Failed to align pseudobulk counts and pseudobulk metadata")
  }

  list(counts = pseudobulk_counts, metadata = key)
}

paired_patients_for_celltype <- function(
    metadata,
    reference_condition,
    contrast_condition,
    patient_column = "patient_id",
    condition_column = "condition") {
  wanted <- c(reference_condition, contrast_condition)
  metadata <- metadata[metadata[[condition_column]] %in% wanted, , drop = FALSE]
  tab <- table(metadata[[patient_column]], metadata[[condition_column]])
  if (!all(wanted %in% colnames(tab))) {
    return(character())
  }
  rownames(tab)[rowSums(tab[, wanted, drop = FALSE] > 0L) == length(wanted)]
}

run_edger_paired_celltype <- function(
    celltype,
    pseudobulk_counts,
    pseudobulk_metadata,
    reference_condition,
    contrast_condition,
    min_cells_per_profile = 1L,
    min_paired_patients = 2L,
    patient_column = "patient_id",
    condition_column = "condition",
    celltype_column = "pb_celltype") {
  required <- c("pb_id", "n_cells", patient_column, condition_column, celltype_column)
  missing <- setdiff(required, colnames(pseudobulk_metadata))
  if (length(missing) > 0L) {
    stop("Pseudobulk metadata missing: ", paste(missing, collapse = ", "))
  }

  metadata <- pseudobulk_metadata[
    pseudobulk_metadata[[celltype_column]] == celltype &
      pseudobulk_metadata$n_cells >= min_cells_per_profile,
    ,
    drop = FALSE
  ]
  metadata <- metadata[
    metadata[[condition_column]] %in% c(reference_condition, contrast_condition),
    ,
    drop = FALSE
  ]

  paired_patients <- paired_patients_for_celltype(
    metadata,
    reference_condition = reference_condition,
    contrast_condition = contrast_condition,
    patient_column = patient_column,
    condition_column = condition_column
  )
  metadata <- metadata[metadata[[patient_column]] %in% paired_patients, , drop = FALSE]

  diagnostic <- data.frame(
    celltype = celltype,
    n_pairs = length(unique(metadata[[patient_column]])),
    n_profiles = nrow(metadata),
    min_cells_per_profile = if (nrow(metadata) > 0L) min(metadata$n_cells) else NA_integer_,
    status = "pending",
    reason = "",
    n_genes_tested = NA_integer_,
    stringsAsFactors = FALSE
  )

  if (diagnostic$n_pairs < min_paired_patients) {
    diagnostic$status <- "skipped"
    diagnostic$reason <- paste0("fewer than ", min_paired_patients, " eligible pairs")
    return(list(result = NULL, diagnostic = diagnostic))
  }

  duplicated_profile <- duplicated(metadata[c(patient_column, condition_column)])
  if (any(duplicated_profile)) {
    stop("More than one pseudobulk profile per patient-condition for ", celltype)
  }

  metadata[[patient_column]] <- factor(metadata[[patient_column]])
  metadata[[condition_column]] <- factor(
    metadata[[condition_column]],
    levels = c(reference_condition, contrast_condition)
  )
  metadata <- metadata[
    order(metadata[[patient_column]], metadata[[condition_column]]),
    ,
    drop = FALSE
  ]
  matrix_subset <- pseudobulk_counts[, metadata$pb_id, drop = FALSE]

  y <- edgeR::DGEList(counts = matrix_subset, samples = metadata)
  design_formula <- stats::reformulate(c(patient_column, condition_column))
  design <- stats::model.matrix(design_formula, data = metadata)
  if (qr(design)$rank < ncol(design)) {
    stop("Paired edgeR design is not full rank for ", celltype)
  }

  keep_genes <- edgeR::filterByExpr(y, design = design)
  if (!any(keep_genes)) {
    diagnostic$status <- "skipped"
    diagnostic$reason <- "no genes passed filterByExpr"
    return(list(result = NULL, diagnostic = diagnostic))
  }

  y <- y[keep_genes, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y)
  y <- edgeR::estimateDisp(y, design)
  fit <- edgeR::glmQLFit(y, design)

  condition_columns <- grep(
    paste0("^", make.names(condition_column)),
    colnames(design),
    value = TRUE
  )
  if (length(condition_columns) != 1L) {
    stop(
      "Could not identify one condition coefficient for ", celltype,
      ". Design columns: ", paste(colnames(design), collapse = ", ")
    )
  }

  qlf <- edgeR::glmQLFTest(fit, coef = condition_columns)
  result <- edgeR::topTags(qlf, n = Inf, sort.by = "PValue")$table
  result <- data.frame(
    celltype = celltype,
    gene = rownames(result),
    result,
    n_pairs = diagnostic$n_pairs,
    contrast = paste0(contrast_condition, "_vs_", reference_condition),
    row.names = NULL,
    check.names = FALSE
  )

  diagnostic$status <- "completed"
  diagnostic$reason <- ""
  diagnostic$n_genes_tested <- nrow(result)
  list(result = result, diagnostic = diagnostic)
}

run_edger_all_celltypes <- function(
    pseudobulk_counts,
    pseudobulk_metadata,
    reference_condition,
    contrast_condition,
    min_cells_per_profile = 1L,
    min_paired_patients = 2L,
    patient_column = "patient_id",
    condition_column = "condition",
    celltype_column = "pb_celltype") {
  celltypes <- sort(unique(as.character(pseudobulk_metadata[[celltype_column]])))
  fits <- lapply(celltypes, function(celltype) {
    message("Paired edgeR: ", celltype)
    run_edger_paired_celltype(
      celltype = celltype,
      pseudobulk_counts = pseudobulk_counts,
      pseudobulk_metadata = pseudobulk_metadata,
      reference_condition = reference_condition,
      contrast_condition = contrast_condition,
      min_cells_per_profile = min_cells_per_profile,
      min_paired_patients = min_paired_patients,
      patient_column = patient_column,
      condition_column = condition_column,
      celltype_column = celltype_column
    )
  })

  result_list <- lapply(fits, `[[`, "result")
  result_list <- Filter(Negate(is.null), result_list)
  results <- if (length(result_list) > 0L) {
    do.call(rbind, result_list)
  } else {
    data.frame()
  }
  diagnostics <- do.call(rbind, lapply(fits, `[[`, "diagnostic"))
  rownames(diagnostics) <- NULL

  list(results = results, diagnostics = diagnostics)
}
