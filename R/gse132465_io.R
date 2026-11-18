# GSE132465 download and import utilities -----------------------------------

download_file_checked <- function(url, destination, minimum_bytes) {
  if (file.exists(destination) && file.info(destination)$size >= minimum_bytes) {
    message("Already present: ", destination)
    return(invisible(destination))
  }

  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  temporary <- paste0(destination, ".download")
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  message("Downloading: ", basename(destination))
  utils::download.file(url, destfile = temporary, mode = "wb", quiet = FALSE)
  if (!file.exists(temporary) || file.info(temporary)$size < minimum_bytes) {
    stop("Downloaded file is unexpectedly small: ", temporary)
  }
  if (file.exists(destination)) {
    unlink(destination)
  }
  if (!file.rename(temporary, destination)) {
    stop("Could not move completed download to: ", destination)
  }
  message("Saved: ", destination)
  invisible(destination)
}

read_gse132465_annotation <- function(path) {
  annotation <- data.table::fread(path, data.table = FALSE, check.names = FALSE)
  required <- c("Index", "Patient", "Class", "Sample", "Cell_type", "Cell_subtype")
  missing <- setdiff(required, colnames(annotation))
  if (length(missing) > 0L) {
    stop("GSE132465 annotation missing: ", paste(missing, collapse = ", "))
  }

  character_columns <- vapply(annotation, is.character, logical(1))
  annotation[character_columns] <- lapply(
    annotation[character_columns],
    function(x) trimws(sub("\\r$", "", x))
  )

  metadata <- data.frame(
    cell_id = annotation$Index,
    patient_id = annotation$Patient,
    condition = annotation$Class,
    sample_id = annotation$Sample,
    author_cell_type = annotation$Cell_type,
    author_cell_subtype = annotation$Cell_subtype,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  metadata$condition <- factor(metadata$condition, levels = c("Normal", "Tumor"))
  metadata$pb_celltype <- metadata$author_cell_type
  rownames(metadata) <- metadata$cell_id
  metadata
}

validate_gse132465_annotation <- function(metadata, expected) {
  required <- c(
    "cell_id", "patient_id", "condition", "sample_id",
    "author_cell_type", "author_cell_subtype"
  )
  missing <- setdiff(required, colnames(metadata))
  if (length(missing) > 0L) {
    stop("Clean annotation missing: ", paste(missing, collapse = ", "))
  }
  assert_no_missing_values(metadata, required, "GSE132465 annotation")
  if (anyDuplicated(metadata$cell_id)) {
    stop("GSE132465 cell IDs are not unique")
  }
  if (nrow(metadata) != expected$n_cells) {
    stop("Expected ", expected$n_cells, " annotated cells; found ", nrow(metadata))
  }

  sample_metadata <- unique(
    metadata[c("patient_id", "condition", "sample_id")]
  )
  n_tumor <- sum(sample_metadata$condition == "Tumor")
  n_normal <- sum(sample_metadata$condition == "Normal")
  if (n_tumor != expected$n_tumor_samples || n_normal != expected$n_normal_samples) {
    stop(
      "Unexpected sample design: ", n_tumor, " tumor and ", n_normal,
      " normal samples"
    )
  }

  pair_table <- table(sample_metadata$patient_id, sample_metadata$condition)
  paired <- rownames(pair_table)[rowSums(pair_table > 0L) == 2L]
  if (!setequal(paired, expected$paired_patients)) {
    stop(
      "Paired-patient mismatch. Expected: ",
      paste(expected$paired_patients, collapse = ", "),
      "; observed: ", paste(paired, collapse = ", ")
    )
  }
  invisible(sample_metadata)
}

find_python3 <- function() {
  candidates <- list(
    list(command = "py", prefix = "-3"),
    list(command = "python3", prefix = character()),
    list(command = "python", prefix = character())
  )
  for (candidate in candidates) {
    output <- tryCatch(
      suppressWarnings(
        system2(
          candidate$command,
          args = c(candidate$prefix, "--version"),
          stdout = TRUE,
          stderr = TRUE
        )
      ),
      error = function(e) structure(character(), status = 1L)
    )
    status <- attr(output, "status")
    if (is.null(status)) status <- 0L
    if (status == 0L && any(grepl("Python 3", output, fixed = TRUE))) {
      return(candidate)
    }
  }
  NULL
}

convert_geo_wide_counts_python <- function(
    input_path,
    output_dir,
    expected_genes,
    expected_cells,
    root = find_project_root()) {
  python <- find_python3()
  if (is.null(python)) {
    stop("Python 3 was not found")
  }
  converter <- file.path(root, "tools", "geo_wide_tsv_to_mtx.py")
  assert_files_exist(converter, "Converter")

  args <- c(
    python$prefix,
    shQuote(converter),
    "--input", shQuote(input_path),
    "--output-dir", shQuote(output_dir),
    "--expected-genes", as.character(expected_genes),
    "--expected-cells", as.character(expected_cells),
    "--force"
  )
  status <- system2(python$command, args = args)
  if (!identical(status, 0L)) {
    stop("Python sparse conversion failed with exit status ", status)
  }
  invisible(output_dir)
}

convert_geo_wide_counts_r <- function(
    input_path,
    output_dir,
    expected_genes,
    expected_cells) {
  warning(
    "Python 3 was not found. Using the memory-safe but much slower base-R ",
    "converter. This can take hours for GSE132465."
  )
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  matrix_path <- file.path(output_dir, "matrix.mtx.gz")
  features_path <- file.path(output_dir, "features.tsv.gz")
  barcodes_path <- file.path(output_dir, "barcodes.tsv.gz")
  temporary_matrix <- paste0(matrix_path, ".tmp")
  on.exit(if (file.exists(temporary_matrix)) unlink(temporary_matrix), add = TRUE)

  source <- gzfile(input_path, open = "rt")
  on.exit(try(close(source), silent = TRUE), add = TRUE)
  header <- strsplit(readLines(source, n = 1L), "\t", fixed = TRUE)[[1L]]
  barcodes <- sub("\\r$", "", header[-1L])
  if (header[1L] != "Index" || length(barcodes) != expected_cells) {
    stop("Unexpected GEO count-table header")
  }

  genes <- character(expected_genes)
  nnz <- 0
  row_number <- 0L
  repeat {
    line <- readLines(source, n = 1L)
    if (length(line) == 0L) break
    row_number <- row_number + 1L
    if (row_number > expected_genes) stop("More gene rows than expected")
    fields <- strsplit(sub("\\r$", "", line), "\t", fixed = TRUE)[[1L]]
    if (length(fields) != expected_cells + 1L) {
      stop("Wrong field count at gene row ", row_number)
    }
    genes[row_number] <- fields[1L]
    nnz <- nnz + sum(fields[-1L] != "0")
    if (row_number %% 1000L == 0L) {
      message("Pass 1: ", row_number, " genes; nnz = ", nnz)
    }
  }
  close(source)
  if (row_number != expected_genes) {
    stop("Expected ", expected_genes, " genes; found ", row_number)
  }

  source <- gzfile(input_path, open = "rt")
  invisible(readLines(source, n = 1L))
  target <- gzfile(temporary_matrix, open = "wt", compression = 1)
  on.exit(try(close(target), silent = TRUE), add = TRUE)
  writeLines(
    c(
      "%%MatrixMarket matrix coordinate integer general",
      "% Generated from the GEO wide raw UMI table",
      paste(expected_genes, expected_cells, nnz)
    ),
    target
  )
  written_nnz <- 0
  for (row_number in seq_len(expected_genes)) {
    fields <- strsplit(
      sub("\\r$", "", readLines(source, n = 1L)),
      "\t",
      fixed = TRUE
    )[[1L]]
    values <- fields[-1L]
    nonzero <- which(values != "0")
    if (length(nonzero) > 0L) {
      writeLines(paste(row_number, nonzero, values[nonzero]), target)
      written_nnz <- written_nnz + length(nonzero)
    }
    if (row_number %% 1000L == 0L) {
      message("Pass 2: ", row_number, " genes; nnz = ", written_nnz)
    }
  }
  close(source)
  close(target)
  if (written_nnz != nnz) stop("Non-zero count changed between passes")

  feature_connection <- gzfile(features_path, "wt")
  writeLines(
    paste(genes, genes, "Gene Expression", sep = "\t"),
    feature_connection
  )
  close(feature_connection)
  barcode_connection <- gzfile(barcodes_path, "wt")
  writeLines(barcodes, barcode_connection)
  close(barcode_connection)
  if (file.exists(matrix_path)) unlink(matrix_path)
  if (!file.rename(temporary_matrix, matrix_path)) {
    stop("Could not finalize sparse matrix: ", matrix_path)
  }
  invisible(output_dir)
}

ensure_gse132465_sparse_files <- function(config, root = find_project_root()) {
  paths <- vapply(
    config$files[c("sparse_matrix", "sparse_features", "sparse_barcodes")],
    resolve_project_path,
    character(1),
    root = root
  )
  if (all(file.exists(paths)) && all(file.info(paths)$size > 0)) {
    message("Sparse cache already present: ", dirname(paths[1L]))
    return(invisible(paths))
  }

  input_path <- resolve_project_path(config$files$raw_counts, root)
  output_dir <- resolve_project_path(config$sparse_dir, root)
  assert_files_exist(input_path, "Raw count")
  backend <- config$import_backend
  if (backend == "auto") {
    backend <- if (is.null(find_python3())) "r_stream" else "python"
  }

  if (backend == "python") {
    convert_geo_wide_counts_python(
      input_path,
      output_dir,
      expected_genes = config$expected$n_genes,
      expected_cells = config$expected$n_cells,
      root = root
    )
  } else if (backend == "r_stream") {
    convert_geo_wide_counts_r(
      input_path,
      output_dir,
      expected_genes = config$expected$n_genes,
      expected_cells = config$expected$n_cells
    )
  } else if (backend != "fread") {
    stop("Unknown import_backend: ", backend)
  }
  invisible(paths)
}

read_sparse_10x_files <- function(matrix_path, features_path, barcodes_path) {
  features <- utils::read.delim(
    gzfile(features_path),
    header = FALSE,
    stringsAsFactors = FALSE,
    quote = ""
  )
  barcodes <- utils::read.delim(
    gzfile(barcodes_path),
    header = FALSE,
    stringsAsFactors = FALSE,
    quote = ""
  )[[1L]]
  counts <- Matrix::readMM(gzfile(matrix_path))
  counts <- methods::as(counts, "dgCMatrix")
  rownames(counts) <- make.unique(as.character(features[[2L]]))
  colnames(counts) <- barcodes
  counts
}

read_gse132465_counts <- function(config, root = find_project_root()) {
  backend <- config$import_backend
  count_path <- resolve_project_path(config$files$raw_counts, root)

  if (backend == "fread") {
    warning(
      "High-RAM import selected. The dense intermediate has >2.1 billion ",
      "entries and can exceed ordinary workstation memory."
    )
    dense <- data.table::fread(count_path, data.table = FALSE, check.names = FALSE)
    genes <- dense[[1L]]
    dense[[1L]] <- NULL
    counts <- as.matrix(dense)
    storage.mode(counts) <- "integer"
    rownames(counts) <- make.unique(genes)
    counts <- Matrix::Matrix(counts, sparse = TRUE)
    rm(dense)
    gc()
  } else {
    ensure_gse132465_sparse_files(config, root)
    counts <- read_sparse_10x_files(
      resolve_project_path(config$files$sparse_matrix, root),
      resolve_project_path(config$files$sparse_features, root),
      resolve_project_path(config$files$sparse_barcodes, root)
    )
  }

  expected_dim <- c(config$expected$n_genes, config$expected$n_cells)
  if (!identical(as.integer(dim(counts)), as.integer(expected_dim))) {
    stop(
      "Unexpected count dimensions: ", paste(dim(counts), collapse = " x "),
      "; expected ", paste(expected_dim, collapse = " x ")
    )
  }
  counts
}
