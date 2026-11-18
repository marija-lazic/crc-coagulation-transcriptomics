source(file.path("R", "project_utils.R"))
source(file.path("R", "qc_utils.R"))
source(file.path("R", "plot_utils.R"))

root <- find_project_root()
config <- read_project_config("gse132465", root)
ensure_project_directories(root)

require_packages(c(
  "Seurat",
  "SeuratObject",
  "dplyr",
  "ggplot2",
  "patchwork"
))

results_dir <- resolve_project_path(
  config$results_dir,
  root
)

plots_dir <- resolve_project_path(
  config$plots_dir,
  root
)

logs_dir <- resolve_project_path(
  config$logs_dir,
  root
)

for (directory in c(
  results_dir,
  plots_dir,
  logs_dir
)) {
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

input_path <- resolve_project_path(
  config$files$seurat_raw,
  root
)

assert_files_exist(
  input_path,
  "GSE132465 Seurat object"
)

log_section("GSE132465: load imported Seurat object")

gse132465 <- readRDS(input_path)

object_validity <- methods::validObject(
  gse132465,
  test = TRUE
)

if (!isTRUE(object_validity)) {
  stop(
    "Invalid GSE132465 Seurat object:\n",
    paste(object_validity, collapse = "\n")
  )
}

if (!identical(
  as.integer(dim(gse132465)),
  as.integer(c(
    config$expected$n_genes,
    config$expected$n_cells
  ))
)) {
  stop(
    "Unexpected Seurat object dimensions: ",
    paste(dim(gse132465), collapse = " x ")
  )
}

required_metadata <- c(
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

assert_metadata_columns(
  gse132465,
  required_metadata
)

SeuratObject::DefaultAssay(gse132465) <- "RNA"

rna_layers <- SeuratObject::Layers(
  gse132465[["RNA"]]
)

if (!"counts" %in% rna_layers) {
  stop("The RNA assay does not contain a raw-count layer")
}

metadata <- gse132465[[]]

log_section(
  "GSE132465: review author-filtered cells without additional filtering"
)

write_csv_checked(
  qc_quantile_summary(metadata),
  file.path(
    results_dir,
    "GSE132465_qc_quantiles_author_filtered.csv"
  )
)

sample_qc <- metadata |>
  dplyr::group_by(
    patient_id,
    condition,
    sample_id,
    is_paired_patient,
    comparison_role
  ) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    
    median_nCount_RNA = stats::median(
      nCount_RNA,
      na.rm = TRUE
    ),
    
    q01_nCount_RNA = stats::quantile(
      nCount_RNA,
      0.01,
      na.rm = TRUE
    ),
    
    q99_nCount_RNA = stats::quantile(
      nCount_RNA,
      0.99,
      na.rm = TRUE
    ),
    
    median_nFeature_RNA = stats::median(
      nFeature_RNA,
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
    
    median_percent_mt = stats::median(
      percent.mt,
      na.rm = TRUE
    ),
    
    q95_percent_mt = stats::quantile(
      percent.mt,
      0.95,
      na.rm = TRUE
    ),
    
    max_percent_mt = max(
      percent.mt,
      na.rm = TRUE
    ),
    
    median_percent_ribo = stats::median(
      percent.ribo,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  ) |>
  dplyr::arrange(
    patient_id,
    condition,
    sample_id
  )

write_csv_checked(
  sample_qc,
  file.path(
    results_dir,
    "GSE132465_qc_summary_by_sample.csv"
  )
)

patient_condition_counts <- metadata |>
  dplyr::count(
    patient_id,
    condition,
    is_paired_patient,
    comparison_role,
    name = "n_cells"
  ) |>
  dplyr::arrange(
    patient_id,
    condition
  )

write_csv_checked(
  patient_condition_counts,
  file.path(
    results_dir,
    "GSE132465_cell_counts_by_patient_condition.csv"
  )
)

log_section("GSE132465: determine informative QC variables")

qc_candidates <- c(
  "nFeature_RNA",
  "nCount_RNA",
  "percent.mt",
  "percent.ribo"
)

qc_feature_status <- data.frame(
  feature = qc_candidates,
  present = qc_candidates %in% colnames(metadata),
  variable = FALSE,
  minimum = NA_real_,
  maximum = NA_real_,
  stringsAsFactors = FALSE
)

for (i in seq_along(qc_candidates)) {
  feature <- qc_candidates[i]
  
  if (!feature %in% colnames(metadata)) {
    next
  }
  
  values <- metadata[[feature]]
  finite_values <- values[is.finite(values)]
  
  if (length(finite_values) == 0L) {
    next
  }
  
  qc_feature_status$minimum[i] <- min(finite_values)
  qc_feature_status$maximum[i] <- max(finite_values)
  qc_feature_status$variable[i] <- (
    length(unique(finite_values)) > 1L
  )
}

write_csv_checked(
  qc_feature_status,
  file.path(
    results_dir,
    "GSE132465_qc_feature_status.csv"
  )
)

plot_features <- qc_feature_status$feature[
  qc_feature_status$present &
    qc_feature_status$variable
]

omitted_features <- qc_feature_status$feature[
  !qc_feature_status$present |
    !qc_feature_status$variable
]

if (length(omitted_features) > 0L) {
  message(
    "Omitting absent or constant QC feature(s) from violin plots: ",
    paste(omitted_features, collapse = ", ")
  )
}

if (length(plot_features) == 0L) {
  stop("No informative QC variables are available for plotting")
}

log_section("GSE132465: QC distributions by condition")

p_condition <- qc_violin_plot(
  gse132465,
  features = plot_features,
  group_by = "condition",
  ncol = length(plot_features)
)

save_ggplot(
  p_condition,
  file.path(
    plots_dir,
    "GSE132465_qc_by_condition.png"
  ),
  width = 13,
  height = 4.5
)

log_section("GSE132465: QC distributions by sample")

sample_plot_features <- intersect(
  c(
    "nFeature_RNA",
    "nCount_RNA",
    "percent.mt"
  ),
  plot_features
)

p_sample <- qc_violin_plot(
  gse132465,
  features = sample_plot_features,
  group_by = "sample_id",
  ncol = length(sample_plot_features)
) &
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = 7
    )
  )

save_ggplot(
  p_sample,
  file.path(
    plots_dir,
    "GSE132465_qc_by_sample.png"
  ),
  width = 20,
  height = 6
)

log_section("GSE132465: author annotation counts")

annotation_counts <- metadata |>
  dplyr::count(
    patient_id,
    condition,
    sample_id,
    is_paired_patient,
    author_cell_type,
    author_cell_subtype,
    name = "n_cells"
  ) |>
  dplyr::arrange(
    author_cell_type,
    author_cell_subtype,
    patient_id,
    condition
  )

write_csv_checked(
  annotation_counts,
  file.path(
    results_dir,
    "GSE132465_author_annotation_counts.csv"
  )
)

broad_annotation_counts <- metadata |>
  dplyr::count(
    condition,
    is_paired_patient,
    author_cell_type,
    name = "n_cells"
  ) |>
  dplyr::arrange(
    author_cell_type,
    condition
  )

write_csv_checked(
  broad_annotation_counts,
  file.path(
    results_dir,
    "GSE132465_author_celltype_counts.csv"
  )
)

log_section(
  "GSE132465: log-normalize temporarily for marker visualization"
)

# NormalizeData adds an RNA data layer to the object currently in memory.
# It does not modify the saved raw object and does not alter raw counts.
gse132465 <- Seurat::NormalizeData(
  gse132465,
  assay = "RNA",
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = TRUE
)

marker_file <- file.path(
  root,
  "metadata",
  "canonical_markers.R"
)

assert_files_exist(
  marker_file,
  "Canonical marker definition"
)

marker_sets <- dget(marker_file)

marker_genes <- unique(
  unlist(
    marker_sets,
    use.names = FALSE
  )
)

marker_genes <- features_present(
  gse132465,
  marker_genes
)

if (length(marker_genes) == 0L) {
  stop(
    "None of the canonical marker genes are present in GSE132465"
  )
}

log_section(
  "GSE132465: validate author cell types with canonical markers"
)

p_markers <- Seurat::DotPlot(
  gse132465,
  features = marker_genes,
  group.by = "author_cell_type",
  assay = "RNA"
) +
  Seurat::RotatedAxis() +
  ggplot2::labs(
    title = "GSE132465 canonical markers by author cell type",
    x = NULL,
    y = "Author cell type"
  )

save_ggplot(
  p_markers,
  file.path(
    plots_dir,
    "GSE132465_canonical_markers_by_author_celltype.png"
  ),
  width = 18,
  height = 7
)

marker_dotplot_data <- p_markers$data

write_csv_checked(
  marker_dotplot_data,
  file.path(
    results_dir,
    "GSE132465_canonical_marker_dotplot_data.csv"
  )
)

write_session_info(
  file.path(
    logs_dir,
    "GSE132465_qc_audit_sessionInfo.txt"
  )
)

cat(
  "\nGSE132465 QC audit completed.\n",
  "No additional cell or gene filtering was applied.\n",
  "The normalized RNA data layer existed only in the temporary in-memory ",
  "object and was not saved over the raw import checkpoint.\n",
  sep = ""
)

log_section("GSE132465: QC audit completed")