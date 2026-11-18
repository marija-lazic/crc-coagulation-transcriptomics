source(file.path("R", "project_utils.R"))
source(file.path("R", "gse294300_io.R"))

root <- find_project_root()
config <- read_project_config("gse294300", root)
ensure_project_directories(root)

raw_dir <- resolve_project_path(config$raw_dir, root)
processed_dir <- resolve_project_path(config$processed_dir, root)
results_dir <- resolve_project_path(config$results_dir, root)
plots_dir <- resolve_project_path(config$plots_dir, root)
logs_dir <- resolve_project_path(config$logs_dir, root)

for (directory in c(raw_dir, processed_dir, results_dir, plots_dir, logs_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

filelist_path <- resolve_project_path(config$files$filelist, root)
cell_batch_path <- resolve_project_path(config$files$cell_batch, root)
manifest_path <- resolve_project_path(config$files$sample_manifest, root)

data_destinations <- normalizePath(
  c(raw_dir, processed_dir, filelist_path, cell_batch_path, manifest_path),
  winslash = "/",
  mustWork = FALSE
)
if (any(!grepl(config$accession, data_destinations, ignore.case = TRUE))) {
  stop(
    "A GSE294300 path does not contain the dataset accession. Check ",
    "config/gse294300.R before downloading:\n",
    paste(data_destinations, collapse = "\n")
  )
}

log_section("GSE294300: download GEO manifests")
download_gse294300_file(
  config$urls$filelist,
  filelist_path,
  label = "GEO file list",
  minimum_bytes = 5000
)
download_gse294300_file(
  config$urls$cell_batch,
  cell_batch_path,
  label = "cell-batch table",
  minimum_bytes = 500000
)

manifest <- read_gse294300_filelist(filelist_path)
cell_batch <- read_gse294300_cell_batch(cell_batch_path)
validate_gse294300_design(manifest, cell_batch, config$expected)

write_csv_checked(manifest, manifest_path)
cell_counts <- as.data.frame(table(batch = cell_batch$batch))
names(cell_counts)[names(cell_counts) == "Freq"] <- "n_cells"
cell_counts <- merge(
  manifest[, c("batch", "gsm_id", "patient_id", "condition")],
  cell_counts,
  by = "batch",
  all.x = TRUE,
  sort = FALSE
)
cell_counts <- cell_counts[
  order(cell_counts$patient_id, match(cell_counts$condition, c("Normal", "Tumor"))),
  ,
  drop = FALSE
]
write_csv_checked(
  cell_counts,
  file.path(results_dir, "GSE294300_cells_by_sample_before_QC.csv")
)

log_section("GSE294300: download 36 sparse 10x sample triplets")
cat(
  "This downloads 108 compressed sample files directly and does not download ",
  "or unpack GSE294300_RAW.tar. Completed files are reused on rerun.\n\n",
  sep = ""
)

file_kinds <- data.frame(
  kind = c("barcodes", "features", "matrix"),
  file_column = c("barcode_file", "feature_file", "matrix_file"),
  size_column = c("barcode_bytes", "feature_bytes", "matrix_bytes"),
  stringsAsFactors = FALSE
)
total_files <- nrow(manifest) * nrow(file_kinds)
counter <- 0L

for (i in seq_len(nrow(manifest))) {
  sample_row <- manifest[i, , drop = FALSE]
  sample_dir <- gse294300_sample_directory(
    raw_dir,
    sample_row$gsm_id,
    sample_row$batch
  )
  dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)

  for (j in seq_len(nrow(file_kinds))) {
    counter <- counter + 1L
    file_name <- sample_row[[file_kinds$file_column[j]]]
    expected_bytes <- sample_row[[file_kinds$size_column[j]]]
    url <- gse294300_sample_url(
      sample_row$gsm_id,
      file_name,
      config$urls$sample_base
    )
    destination <- file.path(sample_dir, file_name)
    message(
      "[", counter, "/", total_files, "] ",
      sample_row$patient_id, " ", sample_row$condition, " ",
      file_kinds$kind[j]
    )
    download_gse294300_file(
      url,
      destination,
      label = paste(sample_row$gsm_id, file_kinds$kind[j]),
      expected_bytes = expected_bytes
    )
  }
}

log_section("GSE294300: validate completed downloads")
validate_gse294300_downloads(manifest, raw_dir)
download_summary <- data.frame(
  dataset = config$accession,
  n_patients = length(unique(manifest$patient_id)),
  n_samples = nrow(manifest),
  n_cells_in_batch_table = nrow(cell_batch),
  n_downloaded_files = total_files,
  downloaded_bytes = sum(
    manifest$barcode_bytes + manifest$feature_bytes + manifest$matrix_bytes
  ),
  stringsAsFactors = FALSE
)
write_csv_checked(
  download_summary,
  file.path(results_dir, "GSE294300_download_validation_summary.csv")
)
write_session_info(
  file.path(logs_dir, "GSE294300_download_sessionInfo.txt")
)

cat(
  "\nValidated ", nrow(manifest), " samples from ",
  length(unique(manifest$patient_id)), " paired patients and ",
  format(nrow(cell_batch), big.mark = ","), " cell barcodes.\n",
  "Next: restart R and run scripts/gse294300/01_build_seurat_object.R\n",
  sep = ""
)
log_section("GSE294300: download and design validation completed")
