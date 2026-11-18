source(file.path("R", "project_utils.R"))
source(file.path("R", "qc_utils.R"))
source(file.path("R", "plot_utils.R"))

root <- find_project_root()
config <- read_project_config("gse294300", root)
ensure_project_directories(root)

require_packages(c(
  "Seurat",
  "SeuratObject",
  "dplyr",
  "ggplot2",
  "patchwork"
))

results_dir <- resolve_project_path(config$results_dir, root)
plots_dir <- resolve_project_path(config$plots_dir, root)
logs_dir <- resolve_project_path(config$logs_dir, root)

for (directory in c(results_dir, plots_dir, logs_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

input_path <- resolve_project_path(config$files$seurat_raw, root)
output_path <- resolve_project_path(config$files$qc_filtered, root)
assert_files_exist(input_path, "GSE294300 raw Seurat object")

log_section("GSE294300: load imported raw-count Seurat object")
gse294300 <- readRDS(input_path)

object_validity <- methods::validObject(gse294300, test = TRUE)
if (!isTRUE(object_validity)) {
  stop(
    "Invalid GSE294300 Seurat object:\n",
    paste(object_validity, collapse = "\n")
  )
}

expected_dimensions <- c(
  config$expected$n_genes,
  config$expected$n_cells
)
if (!identical(
  as.integer(dim(gse294300)),
  as.integer(expected_dimensions)
)) {
  stop(
    "Unexpected Seurat object dimensions: ",
    paste(dim(gse294300), collapse = " x "),
    "; expected ",
    paste(expected_dimensions, collapse = " x ")
  )
}

required_metadata <- c(
  "cell_id",
  "original_barcode",
  "gsm_id",
  "batch",
  "sample_id",
  "patient_id",
  "condition",
  "patient_sample",
  "is_paired_patient",
  "comparison_role",
  "nCount_RNA",
  "nFeature_RNA",
  "percent.mt",
  "percent.ribo"
)
assert_metadata_columns(gse294300, required_metadata)

metadata <- gse294300[[]]
assert_no_missing_values(
  metadata,
  required_metadata,
  "GSE294300 imported metadata"
)

if (!setequal(
  unique(as.character(metadata$patient_id)),
  config$expected$paired_patients
)) {
  stop("Imported object does not contain the expected 18 patients")
}

sample_design <- unique(metadata[, c(
  "patient_id", "condition", "sample_id", "gsm_id"
)])
pair_table <- table(sample_design$patient_id, sample_design$condition)
if (!all(c("Normal", "Tumor") %in% colnames(pair_table)) ||
    any(pair_table[
      config$expected$paired_patients,
      c("Normal", "Tumor"),
      drop = FALSE
    ] != 1L)) {
  stop("At least one patient does not have exactly one Normal and one Tumor sample")
}

SeuratObject::DefaultAssay(gse294300) <- "RNA"
rna_layers <- SeuratObject::Layers(gse294300[["RNA"]])
count_layers <- grep(
  "^counts($|\\.)",
  rna_layers,
  value = TRUE
)
if (length(count_layers) == 0L) {
  stop("The RNA assay does not contain a raw-count layer")
}

write_csv_checked(
  data.frame(
    assay = "RNA",
    layer = rna_layers,
    is_count_layer = rna_layers %in% count_layers,
    stringsAsFactors = FALSE
  ),
  file.path(results_dir, "GSE294300_RNA_layers_before_QC.csv")
)

summarize_qc_by_sample <- function(metadata_table) {
  metadata_table |>
    dplyr::group_by(
      patient_id,
      condition,
      sample_id,
      gsm_id
    ) |>
    dplyr::summarise(
      n_cells = dplyr::n(),
      median_nCount_RNA = stats::median(nCount_RNA, na.rm = TRUE),
      q01_nCount_RNA = stats::quantile(nCount_RNA, 0.01, na.rm = TRUE),
      q99_nCount_RNA = stats::quantile(nCount_RNA, 0.99, na.rm = TRUE),
      median_nFeature_RNA = stats::median(nFeature_RNA, na.rm = TRUE),
      q01_nFeature_RNA = stats::quantile(nFeature_RNA, 0.01, na.rm = TRUE),
      q99_nFeature_RNA = stats::quantile(nFeature_RNA, 0.99, na.rm = TRUE),
      median_percent_mt = stats::median(percent.mt, na.rm = TRUE),
      q95_percent_mt = stats::quantile(percent.mt, 0.95, na.rm = TRUE),
      max_percent_mt = max(percent.mt, na.rm = TRUE),
      median_percent_ribo = stats::median(percent.ribo, na.rm = TRUE),
      .groups = "drop"
    ) |>
    dplyr::arrange(
      patient_id,
      match(condition, c("Normal", "Tumor"))
    )
}

informative_qc_features <- function(metadata_table, candidates) {
  status <- data.frame(
    feature = candidates,
    present = candidates %in% colnames(metadata_table),
    variable = FALSE,
    minimum = NA_real_,
    maximum = NA_real_,
    stringsAsFactors = FALSE
  )

  for (i in seq_along(candidates)) {
    feature <- candidates[i]
    if (!feature %in% colnames(metadata_table)) next

    values <- metadata_table[[feature]]
    finite_values <- values[is.finite(values)]
    if (length(finite_values) == 0L) next

    status$minimum[i] <- min(finite_values)
    status$maximum[i] <- max(finite_values)
    status$variable[i] <- length(unique(finite_values)) > 1L
  }

  status
}

log_section("GSE294300: QC audit before filtering")
write_csv_checked(
  qc_quantile_summary(metadata),
  file.path(results_dir, "GSE294300_qc_quantiles_before_filtering.csv")
)
write_csv_checked(
  summarize_qc_by_sample(metadata),
  file.path(results_dir, "GSE294300_qc_summary_by_sample_before_filtering.csv")
)

qc_candidates <- c(
  "nFeature_RNA",
  "nCount_RNA",
  "percent.mt",
  "percent.ribo"
)
qc_feature_status_before <- informative_qc_features(
  metadata,
  qc_candidates
)
write_csv_checked(
  qc_feature_status_before,
  file.path(results_dir, "GSE294300_qc_feature_status_before_filtering.csv")
)

plot_features_before <- qc_feature_status_before$feature[
  qc_feature_status_before$present & qc_feature_status_before$variable
]
if (length(plot_features_before) == 0L) {
  stop("No informative QC variables are available before filtering")
}

omitted_before <- setdiff(qc_candidates, plot_features_before)
if (length(omitted_before) > 0L) {
  message(
    "Omitting absent or constant QC feature(s) before filtering: ",
    paste(omitted_before, collapse = ", ")
  )
}

p_condition_before <- qc_violin_plot(
  gse294300,
  features = plot_features_before,
  group_by = "condition",
  ncol = length(plot_features_before)
)
save_ggplot(
  p_condition_before,
  file.path(plots_dir, "GSE294300_qc_before_by_condition.png"),
  width = 13,
  height = 4.5
)

p_sample_before <- qc_violin_plot(
  gse294300,
  features = intersect(
    c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    plot_features_before
  ),
  group_by = "sample_id",
  ncol = length(intersect(
    c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    plot_features_before
  ))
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
  p_sample_before,
  file.path(plots_dir, "GSE294300_qc_before_by_sample.png"),
  width = 22,
  height = 6
)

set_reproducible_seed(config$seed)
scatter_rows <- if (nrow(metadata) > 50000L) {
  sample(seq_len(nrow(metadata)), 50000L)
} else {
  seq_len(nrow(metadata))
}
scatter_data <- metadata[scatter_rows, , drop = FALSE]

p_scatter_features <- ggplot2::ggplot(
  scatter_data,
  ggplot2::aes(
    x = nCount_RNA,
    y = nFeature_RNA,
    color = condition
  )
) +
  ggplot2::geom_point(alpha = 0.18, size = 0.45) +
  ggplot2::scale_x_log10() +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::labs(
    title = "GSE294300 QC: counts versus detected features",
    x = "nCount_RNA (log10 scale)",
    y = "nFeature_RNA",
    color = NULL
  )

p_scatter_mt <- ggplot2::ggplot(
  scatter_data,
  ggplot2::aes(
    x = nCount_RNA,
    y = percent.mt,
    color = condition
  )
) +
  ggplot2::geom_point(alpha = 0.18, size = 0.45) +
  ggplot2::scale_x_log10() +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::labs(
    title = "GSE294300 QC: counts versus mitochondrial percentage",
    x = "nCount_RNA (log10 scale)",
    y = "percent.mt",
    color = NULL
  )

save_ggplot(
  p_scatter_features + p_scatter_mt,
  file.path(plots_dir, "GSE294300_qc_scatter_before_filtering.png"),
  width = 12,
  height = 5
)

log_section("GSE294300: apply published cell-level QC thresholds")
required_qc_settings <- c(
  "min_features",
  "max_features",
  "max_percent_mt"
)
missing_qc_settings <- setdiff(required_qc_settings, names(config$qc))
if (length(missing_qc_settings) > 0L) {
  stop(
    "GSE294300 config is missing QC setting(s): ",
    paste(missing_qc_settings, collapse = ", ")
  )
}

qc_thresholds <- data.frame(
  criterion = c(
    "minimum detected features",
    "maximum detected features",
    "maximum mitochondrial percentage"
  ),
  metadata_field = c(
    "nFeature_RNA",
    "nFeature_RNA",
    "percent.mt"
  ),
  operator = c(">=", "<=", "<="),
  threshold = c(
    config$qc$min_features,
    config$qc$max_features,
    config$qc$max_percent_mt
  ),
  stringsAsFactors = FALSE
)
write_csv_checked(
  qc_thresholds,
  file.path(results_dir, "GSE294300_qc_thresholds_applied.csv")
)

metadata$qc_low_features <- (
  metadata$nFeature_RNA < config$qc$min_features
)
metadata$qc_high_features <- (
  metadata$nFeature_RNA > config$qc$max_features
)
metadata$qc_high_percent_mt <- (
  metadata$percent.mt > config$qc$max_percent_mt
)
metadata$qc_pass <- !(
  metadata$qc_low_features |
    metadata$qc_high_features |
    metadata$qc_high_percent_mt
)

metadata$qc_status <- paste0(
  ifelse(metadata$qc_low_features, "low_features;", ""),
  ifelse(metadata$qc_high_features, "high_features;", ""),
  ifelse(metadata$qc_high_percent_mt, "high_percent_mt;", "")
)
metadata$qc_status <- sub(";$", "", metadata$qc_status)
metadata$qc_status[metadata$qc_status == ""] <- "retained"

exclusion_summary <- metadata |>
  dplyr::count(
    qc_status,
    qc_pass,
    name = "n_cells"
  ) |>
  dplyr::mutate(
    fraction_of_imported_cells = n_cells / nrow(metadata)
  ) |>
  dplyr::arrange(
    dplyr::desc(qc_pass),
    dplyr::desc(n_cells)
  )
write_csv_checked(
  exclusion_summary,
  file.path(results_dir, "GSE294300_qc_exclusion_reasons.csv")
)

retention_by_sample <- metadata |>
  dplyr::group_by(
    patient_id,
    condition,
    sample_id,
    gsm_id
  ) |>
  dplyr::summarise(
    n_before = dplyr::n(),
    n_after = sum(qc_pass),
    n_removed = n_before - n_after,
    retained_fraction = n_after / n_before,
    removed_low_features = sum(qc_low_features),
    removed_high_features = sum(qc_high_features),
    removed_high_percent_mt = sum(qc_high_percent_mt),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    patient_id,
    match(condition, c("Normal", "Tumor"))
  )
write_csv_checked(
  retention_by_sample,
  file.path(results_dir, "GSE294300_qc_retention_by_sample.csv")
)

if (!any(metadata$qc_pass)) {
  stop("The configured QC thresholds remove every cell")
}
if (any(retention_by_sample$n_after == 0L)) {
  failed_samples <- retention_by_sample$sample_id[
    retention_by_sample$n_after == 0L
  ]
  stop(
    "QC removed every cell from sample(s): ",
    paste(failed_samples, collapse = ", ")
  )
}

gse294300$qc_low_features <- metadata$qc_low_features
gse294300$qc_high_features <- metadata$qc_high_features
gse294300$qc_high_percent_mt <- metadata$qc_high_percent_mt
gse294300$qc_pass <- metadata$qc_pass
gse294300$qc_status <- metadata$qc_status

cells_keep <- rownames(metadata)[metadata$qc_pass]
gse294300_filtered <- subset(
  gse294300,
  cells = cells_keep
)
rm(gse294300)
invisible(gc(verbose = FALSE))

filtered_validity <- methods::validObject(
  gse294300_filtered,
  test = TRUE
)
if (!isTRUE(filtered_validity)) {
  stop(
    "Invalid QC-filtered GSE294300 object:\n",
    paste(filtered_validity, collapse = "\n")
  )
}

filtered_metadata <- gse294300_filtered[[]]
filtered_design <- filtered_metadata |>
  dplyr::count(
    patient_id,
    condition,
    sample_id,
    name = "n_cells"
  )
if (nrow(filtered_design) != config$expected$n_samples ||
    any(filtered_design$n_cells == 0L)) {
  stop("QC filtering did not preserve all 36 patient-condition samples")
}

filtered_pair_table <- table(
  filtered_design$patient_id,
  filtered_design$condition
)
if (any(filtered_pair_table[
  config$expected$paired_patients,
  c("Normal", "Tumor"),
  drop = FALSE
] != 1L)) {
  stop("QC filtering did not preserve all 18 Normal-Tumor pairs")
}

log_section("GSE294300: QC audit after filtering")
write_csv_checked(
  qc_quantile_summary(filtered_metadata),
  file.path(results_dir, "GSE294300_qc_quantiles_after_filtering.csv")
)
write_csv_checked(
  summarize_qc_by_sample(filtered_metadata),
  file.path(results_dir, "GSE294300_qc_summary_by_sample_after_filtering.csv")
)

qc_feature_status_after <- informative_qc_features(
  filtered_metadata,
  qc_candidates
)
write_csv_checked(
  qc_feature_status_after,
  file.path(results_dir, "GSE294300_qc_feature_status_after_filtering.csv")
)

plot_features_after <- qc_feature_status_after$feature[
  qc_feature_status_after$present & qc_feature_status_after$variable
]
if (length(plot_features_after) == 0L) {
  stop("No informative QC variables are available after filtering")
}

p_condition_after <- qc_violin_plot(
  gse294300_filtered,
  features = plot_features_after,
  group_by = "condition",
  ncol = length(plot_features_after)
)
save_ggplot(
  p_condition_after,
  file.path(plots_dir, "GSE294300_qc_after_by_condition.png"),
  width = 13,
  height = 4.5
)

p_sample_after <- qc_violin_plot(
  gse294300_filtered,
  features = intersect(
    c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    plot_features_after
  ),
  group_by = "sample_id",
  ncol = length(intersect(
    c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    plot_features_after
  ))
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
  p_sample_after,
  file.path(plots_dir, "GSE294300_qc_after_by_sample.png"),
  width = 22,
  height = 6
)

save_rds_checked(gse294300_filtered, output_path)
write_session_info(
  file.path(logs_dir, "GSE294300_qc_filter_sessionInfo.txt")
)

cat(
  "\nGSE294300 QC filtering completed.\n",
  "Imported cells: ", format(nrow(metadata), big.mark = ","), "\n",
  "Retained cells: ", format(ncol(gse294300_filtered), big.mark = ","), "\n",
  "Removed cells: ",
  format(nrow(metadata) - ncol(gse294300_filtered), big.mark = ","), "\n",
  "Retained fraction: ",
  formatC(ncol(gse294300_filtered) / nrow(metadata), format = "f", digits = 4),
  "\nSaved QC-filtered raw-count object: ", output_path, "\n",
  "No normalization, integration, clustering, or cell-type annotation was ",
  "performed.\n",
  sep = ""
)
log_section("GSE294300: QC filtering completed")
