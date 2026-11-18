source(file.path("R", "project_utils.R"))
source(file.path("R", "qc_utils.R"))
source(file.path("R", "gse294300_io.R"))

root <- find_project_root()
config <- read_project_config("gse294300", root)
ensure_project_directories(root)
require_packages(c("Seurat", "SeuratObject", "Matrix", "dplyr"))

raw_dir <- resolve_project_path(config$raw_dir, root)
processed_dir <- resolve_project_path(config$processed_dir, root)
results_dir <- resolve_project_path(config$results_dir, root)
logs_dir <- resolve_project_path(config$logs_dir, root)
for (directory in c(processed_dir, results_dir, logs_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

filelist_path <- resolve_project_path(config$files$filelist, root)
cell_batch_path <- resolve_project_path(config$files$cell_batch, root)
manifest_path <- resolve_project_path(config$files$sample_manifest, root)
assert_files_exist(
  c(filelist_path, cell_batch_path, manifest_path),
  "GSE294300 validated input"
)

log_section("GSE294300: read and revalidate sample design")
manifest <- utils::read.csv(
  manifest_path,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
cell_batch <- read_gse294300_cell_batch(cell_batch_path)
validate_gse294300_design(manifest, cell_batch, config$expected)
validate_gse294300_downloads(manifest, raw_dir)

log_section("GSE294300: create one sparse Seurat object per sample")
sample_objects <- vector("list", nrow(manifest))
reference_features <- NULL

for (i in seq_len(nrow(manifest))) {
  sample_row <- manifest[i, , drop = FALSE]
  message(
    "[", i, "/", nrow(manifest), "] Reading ",
    sample_row$gsm_id, " / ", sample_row$batch
  )
  expected_barcodes <- cell_batch$Cell[
    cell_batch$batch == sample_row$batch
  ]
  sample_data <- read_gse294300_sample(
    sample_row,
    raw_dir,
    expected_barcodes
  )

  if (nrow(sample_data$counts) != config$expected$n_genes) {
    stop(
      sample_row$gsm_id, " contains ", nrow(sample_data$counts),
      " genes; expected ", config$expected$n_genes
    )
  }
  if (is.null(reference_features)) {
    reference_features <- sample_data$feature_manifest
  } else if (!identical(
    reference_features$feature_name,
    sample_data$feature_manifest$feature_name
  )) {
    stop("Feature names or order differ in sample ", sample_row$gsm_id)
  }

  cell_metadata <- data.frame(
    cell_id = colnames(sample_data$counts),
    original_barcode = sample_data$barcodes,
    gsm_id = sample_row$gsm_id,
    batch = sample_row$batch,
    sample_id = sample_row$sample_id,
    patient_id = sample_row$patient_id,
    condition = sample_row$condition,
    patient_sample = sample_row$patient_sample,
    is_paired_patient = TRUE,
    comparison_role = "paired_primary_analysis",
    stringsAsFactors = FALSE,
    row.names = colnames(sample_data$counts)
  )

  sample_object <- SeuratObject::CreateSeuratObject(
    counts = sample_data$counts,
    assay = "RNA",
    project = config$project_name,
    min.cells = 0,
    min.features = 0,
    meta.data = cell_metadata
  )
  sample_object <- add_standard_qc_metrics(sample_object)
  if (ncol(sample_object) != length(expected_barcodes)) {
    stop("Cell count changed while constructing ", sample_row$gsm_id)
  }
  sample_objects[[i]] <- sample_object
  rm(sample_data, sample_object, cell_metadata)
  invisible(gc(verbose = FALSE))
}

log_section("GSE294300: merge 36 raw-count Seurat objects")
gse294300 <- merge(
  x = sample_objects[[1L]],
  y = sample_objects[-1L],
  merge.data = FALSE,
  merge.dr = FALSE
)
rm(sample_objects)
invisible(gc(verbose = FALSE))

if (nrow(gse294300) != config$expected$n_genes ||
    ncol(gse294300) != config$expected$n_cells) {
  stop(
    "Unexpected final dimensions: ", nrow(gse294300), " x ", ncol(gse294300),
    "; expected ", config$expected$n_genes, " x ", config$expected$n_cells
  )
}
assert_metadata_columns(
  gse294300,
  c(
    "cell_id", "original_barcode", "gsm_id", "batch", "sample_id",
    "patient_id", "condition", "patient_sample", "is_paired_patient",
    "comparison_role", "nCount_RNA", "nFeature_RNA", "percent.mt",
    "percent.ribo"
  )
)
if (!setequal(unique(gse294300$patient_id), config$expected$paired_patients)) {
  stop("Final object does not contain the expected 18 paired patients")
}
if (anyDuplicated(colnames(gse294300))) {
  stop("Final Seurat object contains duplicated cell names")
}
object_validity <- methods::validObject(gse294300, test = TRUE)
if (!isTRUE(object_validity)) {
  stop(
    "Constructed Seurat object is invalid:\n",
    paste(object_validity, collapse = "\n")
  )
}

log_section("GSE294300: save lossless raw-count checkpoint and summaries")
write_csv_checked(
  reference_features,
  resolve_project_path(config$files$feature_manifest, root)
)

sample_qc <- gse294300[[]] |>
  dplyr::group_by(patient_id, condition, sample_id, gsm_id) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    median_nCount_RNA = stats::median(nCount_RNA, na.rm = TRUE),
    median_nFeature_RNA = stats::median(nFeature_RNA, na.rm = TRUE),
    median_percent_mt = stats::median(percent.mt, na.rm = TRUE),
    median_percent_ribo = stats::median(percent.ribo, na.rm = TRUE),
    q01_nFeature_RNA = stats::quantile(nFeature_RNA, 0.01, na.rm = TRUE),
    q99_nFeature_RNA = stats::quantile(nFeature_RNA, 0.99, na.rm = TRUE),
    .groups = "drop"
  )
write_csv_checked(
  sample_qc,
  file.path(results_dir, "GSE294300_sample_qc_after_import.csv")
)

layer_summary <- data.frame(
  assay = "RNA",
  layer = SeuratObject::Layers(gse294300[["RNA"]]),
  stringsAsFactors = FALSE
)
write_csv_checked(
  layer_summary,
  file.path(results_dir, "GSE294300_raw_RNA_layers.csv")
)

output_path <- resolve_project_path(config$files$seurat_raw, root)
save_rds_checked(gse294300, output_path)
write_session_info(
  file.path(logs_dir, "GSE294300_import_sessionInfo.txt")
)

cat(
  "\nCreated a ", format(nrow(gse294300), big.mark = ","),
  " gene x ", format(ncol(gse294300), big.mark = ","),
  " cell sparse Seurat object.\n",
  "No QC threshold, normalization, integration, clustering, or cell-type ",
  "annotation was applied.\n",
  "Saved: ", output_path, "\n",
  sep = ""
)
log_section("GSE294300: raw Seurat import completed")
