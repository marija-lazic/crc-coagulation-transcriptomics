abort <- function(...) {
  stop(paste0(...), call. = FALSE)
}

inform <- function(...) {
  message(sprintf(...))
}

project_path <- function(...) {
  file.path(cfg$project_root, ...)
}

configured_path <- function(relative_path) {
  project_path(relative_path)
}

assert_file_exists <- function(path, hint = NULL) {
  if (!file.exists(path)) {
    msg <- paste0("Missing file:\n  ", path)
    if (!is.null(hint)) {
      msg <- paste0(msg, "\n", hint)
    }
    abort(msg)
  }
  invisible(path)
}

assert_packages <- function(packages) {
  missing <- packages[
    !vapply(packages, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))
  ]
  if (length(missing) > 0L) {
    abort(
      "Missing R packages: ", paste(missing, collapse = ", "),
      ".\nSee environment/README.md for validated package versions."
    )
  }
  invisible(TRUE)
}

ensure_directory <- function(path) {
  if (!dir.exists(path)) {
    ok <- dir.create(path, recursive = TRUE, showWarnings = FALSE)
    if (!ok && !dir.exists(path)) {
      abort("Could not create directory: ", path)
    }
  }
  invisible(path)
}

write_tsv <- function(x, path) {
  ensure_directory(dirname(path))
  utils::write.table(
    x,
    file = path,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE,
    na = "NA"
  )
  invisible(path)
}

save_rds <- function(x, path, compress = TRUE) {
  ensure_directory(dirname(path))
  saveRDS(x, file = path, compress = compress)
  invisible(path)
}

read_gzip_header <- function(path, sep = "\t") {
  assert_file_exists(path)
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  line <- readLines(con, n = 1L, warn = FALSE)
  if (length(line) != 1L) {
    abort("Fajl nema zaglavlje: ", path)
  }
  strsplit(line, split = sep, fixed = TRUE)[[1L]]
}

validate_count_matrix <- function(counts, label) {
  if (!is.matrix(counts)) {
    abort(label, ": count objekat nije matrica.")
  }
  if (is.null(rownames(counts)) || anyNA(rownames(counts)) ||
      any(!nzchar(rownames(counts)))) {
    abort(label, ": nedostaju validni identifikatori gena.")
  }
  if (is.null(colnames(counts)) || anyNA(colnames(counts)) ||
      any(!nzchar(colnames(counts)))) {
    abort(label, ": nedostaju validni identifikatori uzoraka.")
  }
  if (anyDuplicated(rownames(counts))) {
    abort(label, ": identifikatori gena nisu jedinstveni.")
  }
  if (anyDuplicated(colnames(counts))) {
    abort(label, ": identifikatori uzoraka nisu jedinstveni.")
  }
  if (anyNA(counts) || any(!is.finite(counts))) {
    abort(label, ": matrica sadrzi NA/Inf vrednosti.")
  }
  if (any(counts < 0)) {
    abort(label, ": matrica sadrzi negativne vrednosti.")
  }
  if (any(abs(counts - round(counts)) > 1e-8)) {
    abort(label, ": DESeq2 zahteva nenegativne celobrojne raw counts.")
  }
  if (max(counts) > .Machine$integer.max) {
    abort(label, ": najmanje jedan count prevazilazi R integer opseg.")
  }
  storage.mode(counts) <- "integer"
  counts
}

validate_exact_pairs <- function(metadata, expected_pairs, label) {
  required <- c("sample", "patient", "group")
  missing <- setdiff(required, names(metadata))
  if (length(missing) > 0L) {
    abort(label, ": metadata nema kolone: ", paste(missing, collapse = ", "))
  }
  if (anyNA(metadata[, required, drop = FALSE])) {
    abort(label, ": sample/patient/group sadrze NA vrednosti.")
  }
  if (anyDuplicated(metadata$sample)) {
    abort(label, ": sample ID nije jedinstven.")
  }
  unexpected <- setdiff(unique(metadata$group), c("normal", "tumor"))
  if (length(unexpected) > 0L) {
    abort(label, ": neocekivane grupe: ", paste(unexpected, collapse = ", "))
  }

  tab <- table(metadata$patient, factor(metadata$group, levels = c("normal", "tumor")))
  exact <- rownames(tab)[tab[, "normal"] == 1L & tab[, "tumor"] == 1L]
  bad <- setdiff(unique(as.character(metadata$patient)), exact)
  if (length(bad) > 0L) {
    abort(
      label, ": nisu svi pacijenti tacno 1 normal + 1 tumor. Problematicni: ",
      paste(utils::head(bad, 20L), collapse = ", ")
    )
  }
  if (length(exact) != expected_pairs) {
    abort(
      label, ": pronadjeno je ", length(exact),
      " kompletnih parova; ocekivano je ", expected_pairs, "."
    )
  }

  metadata$patient <- factor(metadata$patient)
  metadata$group <- factor(metadata$group, levels = c("normal", "tumor"))
  metadata <- metadata[order(metadata$patient, metadata$group), , drop = FALSE]
  rownames(metadata) <- metadata$sample
  metadata
}

align_counts_and_metadata <- function(counts, metadata, label) {
  missing_counts <- setdiff(metadata$sample, colnames(counts))
  extra_counts <- setdiff(colnames(counts), metadata$sample)
  if (length(missing_counts) > 0L || length(extra_counts) > 0L) {
    abort(
      label, ": count kolone i metadata se ne poklapaju. Nedostaje u counts: ",
      paste(missing_counts, collapse = ", "),
      "; visak u counts: ", paste(extra_counts, collapse = ", ")
    )
  }
  counts <- counts[, metadata$sample, drop = FALSE]
  if (!identical(colnames(counts), rownames(metadata))) {
    abort(label, ": poravnanje counts i metadata nije uspelo.")
  }
  list(counts = counts, metadata = metadata)
}

write_session_info <- function(path) {
  ensure_directory(dirname(path))
  writeLines(utils::capture.output(sessionInfo()), con = path, useBytes = TRUE)
  invisible(path)
}

sanitize_name <- function(x) {
  gsub("[^A-Za-z0-9._-]+", "_", x)
}
