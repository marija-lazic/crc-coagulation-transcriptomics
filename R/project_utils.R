# Shared project utilities ---------------------------------------------------

find_project_root <- function(start = getwd(), marker = ".crc-scrna-project") {
  override <- Sys.getenv("CRC_SCRNA_PROJECT_ROOT", unset = "")
  if (nzchar(override)) {
    root <- normalizePath(override, winslash = "/", mustWork = TRUE)
    if (!file.exists(file.path(root, marker))) {
      stop("CRC_SCRNA_PROJECT_ROOT does not point to this project: ", root)
    }
    return(root)
  }

  current <- normalizePath(start, winslash = "/", mustWork = TRUE)
  repeat {
    if (file.exists(file.path(current, marker))) {
      return(current)
    }
    parent <- dirname(current)
    if (identical(parent, current)) {
      stop(
        "Could not find the project root. Run from the folder containing .crc-scrna-project ",
        "or set CRC_SCRNA_PROJECT_ROOT."
      )
    }
    current <- parent
  }
}

project_path <- function(..., root = find_project_root()) {
  file.path(root, ...)
}

resolve_project_path <- function(path, root = find_project_root()) {
  is_absolute <- grepl("^(/|[A-Za-z]:[/\\\\])", path)
  if (is_absolute) path else file.path(root, path)
}

cross_cohort_run_dir <- function(root) {
  if (!file.exists(file.path(root, ".crc-scrna-project")))
    stop("Run from the CRC publication repository root.")
  run_id <- Sys.getenv("CRC_RUN_ID")
  if (!grepl("^[A-Za-z0-9][A-Za-z0-9_-]{0,63}$", run_id) ||
      grepl("^(CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9])$", run_id, ignore.case = TRUE))
    stop("Set CRC_RUN_ID to a safe run name, for example repro-001.")
  file.path(root, "results", "cross_cohort", "runs", run_id)
}

# Check existing components even when the final output does not yet exist.
check_run_path <- function(path, root) {
  current <- path
  while (!identical(current, root)) {
    if (!startsWith(current, paste0(root, "/"))) stop("Run path escapes the repository: ", path)
    link <- Sys.readlink(current)
    if ((!is.na(link) && nzchar(link)) ||
        (file.exists(current) && normalizePath(current, winslash = "/", mustWork = TRUE) != current))
      stop("Redirected run path: ", current)
    current <- dirname(current)
  }
  invisible(path)
}

repository_paths <- function(paths, root) {
  resolved <- normalizePath(paths, winslash = "/", mustWork = TRUE)
  outside <- !startsWith(resolved, paste0(root, "/"))
  if (any(outside)) stop("Input is outside the repository: ", paste(resolved[outside], collapse = ", "))
  substring(resolved, nchar(root) + 2L)
}

checked_md5 <- function(paths) {
  info <- file.info(paths)
  bad <- is.na(info$size) | info$isdir | info$size == 0
  if (any(bad)) stop("Missing or empty file(s):\n", paste(paths[bad], collapse = "\n"))
  hashes <- unname(tools::md5sum(paths))
  if (anyNA(hashes)) stop("Could not hash required file(s).")
  hashes
}

verify_output_hashes <- function(manifest, filenames, hashes, exact = FALSE) {
  if (!all(c("filename", "md5") %in% names(manifest)) || anyNA(manifest$filename) ||
      anyDuplicated(manifest$filename) || (exact && !setequal(manifest$filename, filenames)) ||
      !identical(manifest$md5[match(filenames, manifest$filename)], hashes))
    stop("Missing or changed output in completion manifest: ", paste(filenames, collapse = ", "))
}

read_project_config <- function(name, root = find_project_root()) {
  path <- file.path(root, "config", paste0(name, ".R"))
  if (!file.exists(path)) {
    stop("Missing configuration file: ", path)
  }
  dget(path)
}

require_packages <- function(packages) {
  available <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  if (!all(available)) {
    missing <- packages[!available]
    stop(
      "Install the missing package(s) before continuing: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

ensure_project_directories <- function(root = find_project_root()) {
  paths <- file.path(root, c("data", "plots", "results", "logs"))
  invisible(vapply(paths, dir.create, logical(1), recursive = TRUE, showWarnings = FALSE))
}

assert_files_exist <- function(paths, label = "Required input") {
  missing <- paths[!file.exists(paths)]
  if (length(missing) > 0L) {
    stop(label, " file(s) not found:\n- ", paste(missing, collapse = "\n- "))
  }
  invisible(TRUE)
}

assert_metadata_columns <- function(object_or_metadata, columns) {
  metadata <- if (inherits(object_or_metadata, "Seurat")) {
    object_or_metadata[[]]
  } else {
    object_or_metadata
  }
  missing <- setdiff(columns, colnames(metadata))
  if (length(missing) > 0L) {
    stop("Missing metadata column(s): ", paste(missing, collapse = ", "))
  }
  invisible(TRUE)
}

assert_no_missing_values <- function(data, columns, label = "metadata") {
  bad <- columns[vapply(data[columns], anyNA, logical(1))]
  if (length(bad) > 0L) {
    stop(label, " contains missing values in: ", paste(bad, collapse = ", "))
  }
  invisible(TRUE)
}

save_rds_checked <- function(object, path, compress = TRUE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(object, file = path, compress = compress)
  if (!file.exists(path) || file.info(path)$size <= 0) {
    stop("RDS was not written correctly: ", path)
  }
  message("Saved: ", path)
  invisible(path)
}

write_csv_checked <- function(data, path, row.names = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(data, file = path, row.names = row.names, na = "")
  if (!file.exists(path) || file.info(path)$size <= 0) {
    stop("CSV was not written correctly: ", path)
  }
  message("Saved: ", path)
  invisible(path)
}

write_session_info <- function(path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(capture.output(sessionInfo()), con = path)
  invisible(path)
}

log_section <- function(title) {
  message("\n", paste(rep("=", 72), collapse = ""))
  message(title)
  message(paste(rep("=", 72), collapse = ""))
}

set_reproducible_seed <- function(seed) {
  set.seed(seed)
  invisible(seed)
}
