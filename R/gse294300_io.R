# GSE294300 download and sparse-import utilities ---------------------------

read_gse294300_filelist <- function(path) {
  assert_files_exist(path, "GSE294300 file list")
  
  listing <- utils::read.delim(
    path,
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
  if (ncol(listing) < 5L) {
    stop("Unexpected GSE294300 file-list structure")
  }
  
  listing <- listing[, seq_len(5L), drop = FALSE]
  colnames(listing) <- c(
    "archive_entry", "file_name", "modified", "expected_bytes", "entry_type"
  )
  character_columns <- vapply(listing, is.character, logical(1))
  listing[character_columns] <- lapply(
    listing[character_columns],
    function(x) trimws(sub("\\r$", "", x))
  )
  listing$expected_bytes <- suppressWarnings(
    as.numeric(listing$expected_bytes)
  )
  
  raw_files <- listing[
    grepl(
      paste0(
        "^GSM[0-9]+_.+_",
        "(barcodes\\.tsv\\.gz|features\\.tsv\\.gz|matrix\\.mtx\\.gz)$"
      ),
      listing$file_name
    ),
    ,
    drop = FALSE
  ]
  if (nrow(raw_files) == 0L || anyNA(raw_files$expected_bytes)) {
    stop("No valid per-sample 10x files were found in the GEO file list")
  }
  
  parsed <- lapply(raw_files$file_name, function(file_name) {
    match <- regexec(
      paste0(
        "^(GSM[0-9]+)_(.+)_",
        "(barcodes\\.tsv\\.gz|features\\.tsv\\.gz|matrix\\.mtx\\.gz)$"
      ),
      file_name
    )
    pieces <- regmatches(file_name, match)[[1L]]
    if (length(pieces) != 4L) {
      stop("Could not parse GEO file name: ", file_name)
    }
    data.frame(
      gsm_id = pieces[2L],
      batch = pieces[3L],
      file_kind = sub(
        "\\.(tsv|mtx)\\.gz$",
        "",
        pieces[4L]
      ),
      stringsAsFactors = FALSE
    )
  })
  parsed <- do.call(rbind, parsed)
  raw_files <- cbind(parsed, raw_files[, c("file_name", "expected_bytes")])
  
  groups <- split(
    raw_files,
    interaction(raw_files$gsm_id, raw_files$batch, drop = TRUE)
  )
  manifest <- do.call(rbind, lapply(groups, function(group) {
    required_kinds <- c("barcodes", "features", "matrix")
    if (!setequal(group$file_kind, required_kinds) || nrow(group) != 3L) {
      stop(
        "Incomplete 10x triplet for ",
        unique(group$gsm_id), " / ", unique(group$batch)
      )
    }
    files <- stats::setNames(group$file_name, group$file_kind)
    sizes <- stats::setNames(group$expected_bytes, group$file_kind)
    data.frame(
      gsm_id = unique(group$gsm_id),
      batch = unique(group$batch),
      barcode_file = files[["barcodes"]],
      barcode_bytes = sizes[["barcodes"]],
      feature_file = files[["features"]],
      feature_bytes = sizes[["features"]],
      matrix_file = files[["matrix"]],
      matrix_bytes = sizes[["matrix"]],
      stringsAsFactors = FALSE,
      row.names = NULL
    )
  }))
  
  batch_lower <- tolower(manifest$batch)
  manifest$condition <- ifelse(
    grepl("^nor", batch_lower),
    "Normal",
    ifelse(grepl("^tum", batch_lower), "Tumor", NA_character_)
  )
  patient_number <- suppressWarnings(
    as.integer(sub("^(nor|tum)_?", "", batch_lower))
  )
  if (anyNA(manifest$condition) || anyNA(patient_number)) {
    stop("Could not derive condition or patient from one or more batch names")
  }
  manifest$patient_id <- sprintf("P%02d", patient_number)
  manifest$sample_id <- manifest$batch
  manifest$patient_sample <- paste(
    manifest$patient_id,
    manifest$condition,
    sep = "_"
  )
  
  condition_order <- match(manifest$condition, c("Normal", "Tumor"))
  manifest <- manifest[
    order(manifest$patient_id, condition_order),
    ,
    drop = FALSE
  ]
  rownames(manifest) <- NULL
  manifest
}

read_gse294300_cell_batch <- function(path) {
  assert_files_exist(path, "GSE294300 cell-batch table")
  cell_batch <- utils::read.delim(
    gzfile(path),
    header = TRUE,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    quote = "",
    comment.char = ""
  )
  required <- c("Cell", "batch")
  missing <- setdiff(required, colnames(cell_batch))
  if (length(missing) > 0L) {
    stop("Cell-batch table missing: ", paste(missing, collapse = ", "))
  }
  cell_batch <- cell_batch[, required, drop = FALSE]
  cell_batch$Cell <- trimws(sub("\\r$", "", cell_batch$Cell))
  cell_batch$batch <- trimws(sub("\\r$", "", cell_batch$batch))
  if (anyNA(cell_batch) || any(cell_batch$Cell == "") || any(cell_batch$batch == "")) {
    stop("Cell-batch table contains missing or empty values")
  }
  cell_key <- paste(cell_batch$batch, cell_batch$Cell, sep = "::")
  if (anyDuplicated(cell_key)) {
    stop("Cell-batch table contains duplicated barcode/batch combinations")
  }
  cell_batch
}

validate_gse294300_design <- function(manifest, cell_batch, expected) {
  required_manifest <- c(
    "gsm_id", "batch", "condition", "patient_id", "sample_id",
    "barcode_file", "feature_file", "matrix_file"
  )
  missing <- setdiff(required_manifest, colnames(manifest))
  if (length(missing) > 0L) {
    stop("Sample manifest missing: ", paste(missing, collapse = ", "))
  }
  if (nrow(manifest) != expected$n_samples) {
    stop("Expected ", expected$n_samples, " samples; found ", nrow(manifest))
  }
  if (anyDuplicated(manifest$gsm_id) || anyDuplicated(manifest$batch)) {
    stop("GSM IDs and batch labels must each be unique")
  }
  
  n_normal <- sum(manifest$condition == "Normal")
  n_tumor <- sum(manifest$condition == "Tumor")
  if (n_normal != expected$n_normal_samples || n_tumor != expected$n_tumor_samples) {
    stop(
      "Unexpected design: ", n_normal, " normal and ", n_tumor,
      " tumor samples"
    )
  }
  if (length(unique(manifest$patient_id)) != expected$n_patients) {
    stop("Unexpected number of patients")
  }
  pair_table <- table(manifest$patient_id, manifest$condition)
  paired <- rownames(pair_table)[
    rowSums(pair_table[, c("Normal", "Tumor"), drop = FALSE] == 1L) == 2L
  ]
  if (!setequal(paired, expected$paired_patients)) {
    stop(
      "Paired-patient mismatch. Expected: ",
      paste(expected$paired_patients, collapse = ", "),
      "; observed: ", paste(paired, collapse = ", ")
    )
  }
  
  if (nrow(cell_batch) != expected$n_cells) {
    stop("Expected ", expected$n_cells, " cells; found ", nrow(cell_batch))
  }
  if (!setequal(unique(cell_batch$batch), manifest$batch)) {
    stop("Batch labels differ between file list and cell-batch table")
  }
  invisible(TRUE)
}

gse294300_sample_bucket <- function(gsm_id) {
  if (!grepl("^GSM[0-9]{4,}$", gsm_id)) {
    stop("Invalid GSM identifier: ", gsm_id)
  }
  paste0(substr(gsm_id, 1L, nchar(gsm_id) - 3L), "nnn")
}

gse294300_sample_url <- function(gsm_id, file_name, sample_base_url) {
  paste(
    sample_base_url,
    gse294300_sample_bucket(gsm_id),
    gsm_id,
    "suppl",
    file_name,
    sep = "/"
  )
}

gse294300_sample_directory <- function(raw_dir, gsm_id, batch) {
  file.path(raw_dir, "samples", paste(gsm_id, batch, sep = "_"))
}

gse294300_local_paths <- function(sample_row, raw_dir) {
  sample_dir <- gse294300_sample_directory(
    raw_dir,
    sample_row$gsm_id,
    sample_row$batch
  )
  c(
    barcodes = file.path(sample_dir, sample_row$barcode_file),
    features = file.path(sample_dir, sample_row$feature_file),
    matrix = file.path(sample_dir, sample_row$matrix_file)
  )
}

download_gse294300_file <- function(
    url,
    destination,
    label,
    expected_bytes = NULL,
    minimum_bytes = 1) {
  if (file.exists(destination)) {
    observed <- unname(file.info(destination)$size)
    complete <- if (is.null(expected_bytes)) {
      is.finite(observed) && observed >= minimum_bytes
    } else {
      is.finite(observed) && observed == expected_bytes
    }
    if (complete) {
      message("Reusing: ", destination)
      return(invisible(destination))
    }
    stop(
      label, " exists but has an unexpected size:\n", destination,
      "\nObserved: ", observed,
      if (is.null(expected_bytes)) {
        paste0("\nRequired minimum: ", minimum_bytes)
      } else {
        paste0("\nExpected: ", expected_bytes)
      },
      "\nMove or delete only this incomplete file, then rerun."
    )
  }
  
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  temporary <- paste0(destination, ".download")
  if (file.exists(temporary)) {
    unlink(temporary)
  }
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  message("Downloading ", label, ": ", basename(destination))
  status <- utils::download.file(
    url,
    destfile = temporary,
    mode = "wb",
    quiet = FALSE,
    method = "libcurl"
  )
  if (!identical(status, 0L) || !file.exists(temporary)) {
    stop("Download failed: ", url)
  }
  observed <- unname(file.info(temporary)$size)
  valid <- if (is.null(expected_bytes)) {
    is.finite(observed) && observed >= minimum_bytes
  } else {
    is.finite(observed) && observed == expected_bytes
  }
  if (!valid) {
    stop("Downloaded file has an unexpected size: ", temporary)
  }
  if (!file.rename(temporary, destination)) {
    stop("Could not finalize download: ", destination)
  }
  message("Saved: ", destination)
  invisible(destination)
}

validate_gse294300_downloads <- function(manifest, raw_dir) {
  for (i in seq_len(nrow(manifest))) {
    sample_row <- manifest[i, , drop = FALSE]
    paths <- gse294300_local_paths(sample_row, raw_dir)
    expected <- c(
      barcodes = sample_row$barcode_bytes,
      features = sample_row$feature_bytes,
      matrix = sample_row$matrix_bytes
    )
    if (!all(file.exists(paths))) {
      stop("Missing downloaded files for ", sample_row$gsm_id)
    }
    observed <- unname(file.info(paths)$size)
    if (!identical(as.numeric(observed), as.numeric(expected))) {
      stop("File-size validation failed for ", sample_row$gsm_id)
    }
  }
  invisible(TRUE)
}

read_gse294300_sample <- function(sample_row, raw_dir, expected_barcodes) {
  paths <- gse294300_local_paths(sample_row, raw_dir)
  assert_files_exist(paths, paste(sample_row$gsm_id, "10x input"))
  
  features <- utils::read.delim(
    gzfile(paths[["features"]]),
    header = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )
  barcodes <- utils::read.delim(
    gzfile(paths[["barcodes"]]),
    header = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = ""
  )[[1L]]
  barcodes <- trimws(sub("\\r$", "", barcodes))
  counts <- local({
    connection <- gzfile(paths[["matrix"]], open = "rt")
    on.exit(close(connection), add = TRUE)
    Matrix::readMM(connection)
  })
  # Matrix::readMM() returns a triplet sparse matrix. Convert it to a
  # column-compressed sparse representation without using the deprecated
  # direct dgTMatrix -> dgCMatrix coercion.
  counts <- methods::as(counts, "CsparseMatrix")
  
  if (ncol(features) < 2L) {
    stop("Feature table has fewer than two columns for ", sample_row$gsm_id)
  }
  if (!identical(
    as.integer(dim(counts)),
    as.integer(c(nrow(features), length(barcodes)))
  )) {
    stop("Matrix, feature, and barcode dimensions disagree for ", sample_row$gsm_id)
  }
  # GEO supplies each raw 10x sample separately, where barcodes use the local
  # GEM suffix "-1". The combined author cell-batch table assigns library-wide
  # suffixes (for example, tum_01 uses "-2", nor_02 uses "-5"). These suffixes
  # are technical identifiers, so match on the nucleotide barcode before the
  # final dash-number suffix. Preserve the full author barcode in metadata.
  raw_barcode_core <- sub("-[0-9]+$", "", barcodes)
  expected_barcode_core <- sub("-[0-9]+$", "", expected_barcodes)
  if (anyDuplicated(raw_barcode_core)) {
    stop("Raw matrix contains duplicated barcode cores for ", sample_row$batch)
  }
  if (anyDuplicated(expected_barcode_core)) {
    stop("Cell-batch table contains duplicated barcode cores for ", sample_row$batch)
  }
  barcode_index <- match(expected_barcode_core, raw_barcode_core)
  if (anyNA(barcode_index)) {
    missing_barcodes <- expected_barcodes[is.na(barcode_index)]
    stop(
      length(missing_barcodes),
      " author-retained barcode(s) are absent from the raw matrix for ",
      sample_row$batch,
      ". First missing barcode(s): ",
      paste(utils::head(missing_barcodes, 5L), collapse = ", ")
    )
  }
  raw_n_barcodes <- length(barcodes)
  counts <- counts[, barcode_index, drop = FALSE]
  barcodes <- expected_barcodes
  if (ncol(counts) != length(expected_barcodes)) {
    stop("Failed to retain the requested cells for ", sample_row$batch)
  }
  
  feature_symbol <- trimws(sub("\\r$", "", as.character(features[[2L]])))
  ensembl_id <- trimws(sub("\\r$", "", as.character(features[[1L]])))
  feature_symbol[is.na(feature_symbol) | feature_symbol == ""] <-
    ensembl_id[is.na(feature_symbol) | feature_symbol == ""]
  # Seurat replaces underscores in feature names with dashes. Do this
  # explicitly so the saved feature manifest exactly matches object row names.
  seurat_feature_symbol <- gsub("_", "-", feature_symbol, fixed = TRUE)
  feature_name <- make.unique(seurat_feature_symbol)
  rownames(counts) <- feature_name
  colnames(counts) <- paste(sample_row$batch, barcodes, sep = "_")
  
  feature_manifest <- data.frame(
    feature_name = feature_name,
    ensembl_id = ensembl_id,
    gene_symbol = feature_symbol,
    duplicated_gene_symbol = duplicated(feature_symbol) |
      duplicated(feature_symbol, fromLast = TRUE),
    stringsAsFactors = FALSE
  )
  list(
    counts = counts,
    barcodes = barcodes,
    raw_n_barcodes = raw_n_barcodes,
    feature_manifest = feature_manifest
  )
}
