source(file.path("R", "project_utils.R"))
source(file.path("R", "qc_utils.R"))
source(file.path("R", "gse132465_io.R"))

root <- find_project_root()
config <- read_project_config("gse132465", root)
ensure_project_directories(root)

require_packages(c(
  "Seurat",
  "SeuratObject",
  "Matrix",
  "data.table",
  "dplyr"
))

processed_dir <- resolve_project_path(
  config$processed_dir,
  root
)
sparse_dir <- resolve_project_path(
  config$sparse_dir,
  root
)
results_dir <- resolve_project_path(
  config$results_dir,
  root
)
logs_dir <- resolve_project_path(
  config$logs_dir,
  root
)

for (directory in c(
  processed_dir,
  sparse_dir,
  results_dir,
  logs_dir
)) {
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

annotation_path <- resolve_project_path(
  config$files$annotation,
  root
)
count_path <- resolve_project_path(
  config$files$raw_counts,
  root
)

assert_files_exist(
  c(annotation_path, count_path),
  "GSE132465 raw input"
)

log_section("GSE132465: load and validate author metadata")

metadata <- read_gse132465_annotation(
  annotation_path
)

invisible(
  validate_gse132465_annotation(
    metadata,
    config$expected
  )
)

required_annotation_columns <- c(
  "cell_id",
  "patient_id",
  "condition",
  "sample_id",
  "author_cell_type",
  "author_cell_subtype"
)

missing_annotation_columns <- setdiff(
  required_annotation_columns,
  colnames(metadata)
)

if (length(missing_annotation_columns) > 0L) {
  stop(
    "Missing annotation column(s): ",
    paste(
      missing_annotation_columns,
      collapse = ", "
    )
  )
}

if (anyNA(metadata$cell_id) ||
    any(metadata$cell_id == "")) {
  stop(
    "Annotation contains missing or empty cell IDs"
  )
}

if (anyDuplicated(metadata$cell_id)) {
  stop(
    "Annotation contains duplicated cell IDs"
  )
}

metadata$is_paired_patient <- (
  metadata$patient_id %in%
    config$expected$paired_patients
)

metadata$comparison_role <- ifelse(
  metadata$is_paired_patient,
  "paired_primary_analysis",
  "tumor_only_context"
)

log_section(
  "GSE132465: convert and read sparse raw-count matrix"
)

cat(
  "Configured import backend: ",
  config$import_backend,
  "\n",
  sep = ""
)

counts <- read_gse132465_counts(
  config,
  root
)

if (!inherits(counts, "dgCMatrix")) {
  stop(
    "Count importer did not return a dgCMatrix sparse matrix. ",
    "Import has been stopped to protect memory."
  )
}

expected_dimensions <- c(
  config$expected$n_genes,
  config$expected$n_cells
)

if (!identical(
  as.integer(dim(counts)),
  as.integer(expected_dimensions)
)) {
  stop(
    "Unexpected count-matrix dimensions. Observed: ",
    paste(dim(counts), collapse = " x "),
    "; expected: ",
    paste(expected_dimensions, collapse = " x ")
  )
}

if (is.null(rownames(counts)) ||
    is.null(colnames(counts))) {
  stop(
    "Count matrix lacks gene or cell identifiers"
  )
}

if (anyDuplicated(rownames(counts))) {
  stop(
    "Count matrix contains duplicated feature names"
  )
}

if (anyDuplicated(colnames(counts))) {
  stop(
    "Count matrix contains duplicated cell identifiers"
  )
}

count_values <- counts@x

if (anyNA(count_values) ||
    any(!is.finite(count_values))) {
  stop(
    "Count matrix contains missing or non-finite values"
  )
}

if (any(count_values < 0) ||
    any(count_values != floor(count_values))) {
  stop(
    "Count matrix contains negative or non-integer values; ",
    "raw UMI counts were expected"
  )
}

matrix_summary <- data.frame(
  dataset = config$accession,
  n_genes = nrow(counts),
  n_cells = ncol(counts),
  nonzero_entries = length(count_values),
  matrix_density = length(count_values) /
    (as.double(nrow(counts)) * as.double(ncol(counts))),
  total_umi = sum(count_values),
  stringsAsFactors = FALSE
)

rm(count_values)
gc()

log_section(
  "GSE132465: align count matrix and author metadata"
)

missing_from_annotation <- setdiff(
  colnames(counts),
  metadata$cell_id
)

missing_from_counts <- setdiff(
  metadata$cell_id,
  colnames(counts)
)

if (length(missing_from_annotation) > 0L ||
    length(missing_from_counts) > 0L) {
  stop(
    "Count-matrix and annotation cell IDs differ. ",
    "Missing from annotation: ",
    length(missing_from_annotation),
    "; missing from counts: ",
    length(missing_from_counts)
  )
}

metadata_order <- match(
  colnames(counts),
  metadata$cell_id
)

if (anyNA(metadata_order)) {
  stop(
    "Failed to match count-matrix cells to metadata"
  )
}

metadata <- metadata[
  metadata_order,
  ,
  drop = FALSE
]

rownames(metadata) <- metadata$cell_id

if (!identical(
  rownames(metadata),
  colnames(counts)
)) {
  stop(
    "Failed to put metadata in count-matrix column order"
  )
}

log_section(
  "GSE132465: create lossless starting Seurat object"
)

gse132465 <- SeuratObject::CreateSeuratObject(
  counts = counts,
  assay = "RNA",
  project = config$project_name,
  min.cells = 0,
  min.features = 0,
  meta.data = metadata
)

rm(counts, metadata)
gc()

gse132465 <- add_standard_qc_metrics(
  gse132465
)

if (ncol(gse132465) != config$expected$n_cells ||
    nrow(gse132465) != config$expected$n_genes) {
  stop(
    "Seurat object dimensions changed during construction"
  )
}

assert_metadata_columns(
  gse132465,
  c(
    "patient_id",
    "condition",
    "sample_id",
    "author_cell_type",
    "author_cell_subtype",
    "is_paired_patient",
    "comparison_role",
    "nCount_RNA",
    "nFeature_RNA",
    "percent.mt",
    "percent.ribo"
  )
)

object_validity <- methods::validObject(
  gse132465,
  test = TRUE
)

if (!isTRUE(object_validity)) {
  stop(
    "Constructed Seurat object is invalid:\n",
    paste(
      object_validity,
      collapse = "\n"
    )
  )
}

log_section("GSE132465: summarize import-level QC")

sample_qc <- gse132465[[]] |>
  dplyr::group_by(
    patient_id,
    condition,
    sample_id
  ) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    median_nCount_RNA = stats::median(
      nCount_RNA,
      na.rm = TRUE
    ),
    median_nFeature_RNA = stats::median(
      nFeature_RNA,
      na.rm = TRUE
    ),
    median_percent_mt = stats::median(
      percent.mt,
      na.rm = TRUE
    ),
    q01_nFeature_RNA = stats::quantile(
      nFeature_RNA,
      0.01,
      na.rm = TRUE
    ),
    q99_nFeature_RNA = stats::quantile(
      nFeature_RNA,
      0.99,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

write_csv_checked(
  matrix_summary,
  file.path(
    results_dir,
    "GSE132465_import_matrix_summary.csv"
  )
)

write_csv_checked(
  sample_qc,
  file.path(
    results_dir,
    "GSE132465_sample_qc_after_import.csv"
  )
)

output_path <- resolve_project_path(
  config$files$seurat_raw,
  root
)

dir.create(
  dirname(output_path),
  recursive = TRUE,
  showWarnings = FALSE
)

save_rds_checked(
  gse132465,
  output_path
)

write_session_info(
  file.path(
    logs_dir,
    "GSE132465_import_sessionInfo.txt"
  )
)

cat(
  "\nCreated a ",
  format(nrow(gse132465), big.mark = ","),
  " gene x ",
  format(ncol(gse132465), big.mark = ","),
  " cell sparse Seurat object without applying any ",
  "additional cell or gene filtering.\n",
  sep = ""
)

cat(
  "Saved Seurat object:\n",
  output_path,
  "\n",
  sep = ""
)

log_section("GSE132465: import completed")