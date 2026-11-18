source(file.path("R", "project_utils.R"))
source(file.path("R", "gse132465_io.R"))

root <- find_project_root()
config <- read_project_config("gse132465", root)
ensure_project_directories(root)
require_packages("data.table")

dataset_id <- "GSE132465"

# Dataset-specific output directories.
results_dir <- file.path(root, "results", dataset_id)
plots_dir <- file.path(root, "plots", dataset_id)
logs_dir <- file.path(root, "logs", dataset_id)

for (directory in c(results_dir, plots_dir, logs_dir)) {
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# Raw-data destinations remain controlled by the GSE132465 config.
raw_dir <- resolve_project_path(config$raw_dir, root)
annotation_path <- resolve_project_path(
  config$files$annotation,
  root
)
count_path <- resolve_project_path(
  config$files$raw_counts,
  root
)

dir.create(
  raw_dir,
  recursive = TRUE,
  showWarnings = FALSE
)
dir.create(
  dirname(annotation_path),
  recursive = TRUE,
  showWarnings = FALSE
)
dir.create(
  dirname(count_path),
  recursive = TRUE,
  showWarnings = FALSE
)

# Safety check: GSE132465 data must not be written into a generic
# or another dataset's directory.
data_destinations <- normalizePath(
  c(raw_dir, annotation_path, count_path),
  winslash = "/",
  mustWork = FALSE
)

if (any(!grepl(dataset_id, data_destinations, ignore.case = TRUE))) {
  stop(
    paste0(
      "GSE132465 data path does not contain '",
      dataset_id,
      "'. Check config/gse132465.R before downloading:\n",
      paste(data_destinations, collapse = "\n")
    )
  )
}

cat("\nGSE132465 paths:\n")
cat("Raw directory:   ", raw_dir, "\n")
cat("Annotation file: ", annotation_path, "\n")
cat("Raw UMI file:    ", count_path, "\n")
cat("Results:         ", results_dir, "\n\n")

# Reuse a complete existing download instead of downloading it again.
download_if_absent <- function(
    url,
    destination,
    minimum_bytes,
    label
) {
  if (file.exists(destination)) {
    existing_size <- unname(file.info(destination)$size)
    
    if (!is.finite(existing_size) ||
        existing_size < minimum_bytes) {
      stop(
        label,
        " already exists but is smaller than expected:\n",
        destination,
        "\nExisting size: ",
        format(existing_size, big.mark = ",", scientific = FALSE),
        " bytes\nExpected minimum: ",
        format(minimum_bytes, big.mark = ",", scientific = FALSE),
        " bytes\nRemove the incomplete file before rerunning."
      )
    }
    
    cat(
      "Reusing existing ",
      label,
      ": ",
      destination,
      " (",
      format(existing_size, big.mark = ",", scientific = FALSE),
      " bytes)\n",
      sep = ""
    )
    
    return(invisible(destination))
  }
  
  cat("Downloading ", label, " from:\n", url, "\n", sep = "")
  
  download_file_checked(
    url,
    destination,
    minimum_bytes = minimum_bytes
  )
  
  invisible(destination)
}

log_section("GSE132465: download the two required GEO files")

download_if_absent(
  config$urls$annotation,
  annotation_path,
  minimum_bytes = 400000,
  label = "author annotation"
)

download_if_absent(
  config$urls$raw_counts,
  count_path,
  minimum_bytes = 120000000,
  label = "raw UMI count table"
)

log_section("GSE132465: validate author annotation and sample design")

metadata <- read_gse132465_annotation(annotation_path)

sample_metadata <- validate_gse132465_annotation(
  metadata,
  config$expected
)

sample_metadata$is_paired_patient <- (
  sample_metadata$patient_id %in%
    config$expected$paired_patients
)

sample_metadata <- sample_metadata[
  order(
    sample_metadata$patient_id,
    sample_metadata$condition
  ),
  ,
  drop = FALSE
]

cell_counts <- as.data.frame(
  table(
    patient_id = metadata$patient_id,
    condition = metadata$condition,
    author_cell_type = metadata$author_cell_type
  )
)

cell_counts <- cell_counts[
  cell_counts$Freq > 0L,
  ,
  drop = FALSE
]

names(cell_counts)[
  names(cell_counts) == "Freq"
] <- "n_cells"

write_csv_checked(
  sample_metadata,
  file.path(
    results_dir,
    "GSE132465_sample_manifest.csv"
  )
)

write_csv_checked(
  cell_counts,
  file.path(
    results_dir,
    "GSE132465_author_celltype_counts.csv"
  )
)

cat(
  "\nValidated ",
  format(nrow(metadata), big.mark = ","),
  " author-filtered cells.\n",
  sep = ""
)

cat(
  "Paired patients: ",
  paste(
    config$expected$paired_patients,
    collapse = ", "
  ),
  "\n",
  sep = ""
)

cat(
  "Raw UMI table: ",
  format(
    file.info(count_path)$size,
    big.mark = ",",
    scientific = FALSE
  ),
  " bytes\n",
  sep = ""
)

cat(
  "The normalized TPM file was intentionally not downloaded; ",
  "raw UMI counts will be used downstream.\n",
  sep = ""
)

log_section("GSE132465: download and design validation completed")