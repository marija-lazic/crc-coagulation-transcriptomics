source(file.path("R", "project_utils.R"))
source(file.path("R", "plot_utils.R"))
source(file.path("R", "pseudobulk_utils.R"))

root <- find_project_root()
config <- read_project_config("gse294300", root)
ensure_project_directories(root)

require_packages(c(
  "Seurat",
  "SeuratObject",
  "dplyr",
  "ggplot2",
  "patchwork",
  "future",
  "harmony"
))

processed_dir <- resolve_project_path(config$processed_dir, root)
results_dir <- resolve_project_path(config$results_dir, root)
plots_dir <- resolve_project_path(config$plots_dir, root)
logs_dir <- resolve_project_path(config$logs_dir, root)

for (directory in c(
  processed_dir,
  results_dir,
  plots_dir,
  logs_dir
)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

input_path <- resolve_project_path(config$files$qc_filtered, root)
output_path <- file.path(
  processed_dir,
  "GSE294300_logNorm_Harmony_clustered.rds"
)

assert_files_exist(
  input_path,
  "GSE294300 QC-filtered Seurat object"
)

# These settings are deliberately recorded in one place and exported below.
# Harmony is applied to patient_id, not condition or sample_id. Each patient
# contributes both Normal and Tumor tissue, so this reduces donor effects while
# avoiding direct regression of the biological Normal-Tumor comparison.
analysis_settings <- list(
  normalization_method = "LogNormalize",
  scale_factor = 10000,
  n_variable_features = 3000L,
  scaled_features = "variable_features_only",
  regressed_variables = "none",
  npcs = 50L,
  harmony_dimensions = 1:30,
  harmony_group = "patient_id",
  neighbor_k = 30L,
  clustering_resolutions = c(0.2, 0.4, 0.6, 0.8),
  chosen_resolution = 0.4,
  umap_neighbors = 30L,
  umap_min_dist = 0.3,
  umap_metric = "cosine"
)

settings_table <- data.frame(
  parameter = c(
    "normalization_method",
    "scale_factor",
    "n_variable_features",
    "scaled_features",
    "regressed_variables",
    "npcs",
    "harmony_dimensions",
    "harmony_group",
    "neighbor_k",
    "clustering_resolutions",
    "chosen_resolution",
    "umap_neighbors",
    "umap_min_dist",
    "umap_metric"
  ),
  value = c(
    analysis_settings$normalization_method,
    analysis_settings$scale_factor,
    analysis_settings$n_variable_features,
    analysis_settings$scaled_features,
    analysis_settings$regressed_variables,
    analysis_settings$npcs,
    paste(analysis_settings$harmony_dimensions, collapse = ","),
    analysis_settings$harmony_group,
    analysis_settings$neighbor_k,
    paste(analysis_settings$clustering_resolutions, collapse = ","),
    analysis_settings$chosen_resolution,
    analysis_settings$umap_neighbors,
    analysis_settings$umap_min_dist,
    analysis_settings$umap_metric
  ),
  stringsAsFactors = FALSE
)
write_csv_checked(
  settings_table,
  file.path(results_dir, "GSE294300_normalization_clustering_settings.csv")
)

log_section("GSE294300: load and validate QC-filtered object")
gse294300 <- readRDS(input_path)

object_validity <- methods::validObject(gse294300, test = TRUE)
if (!isTRUE(object_validity)) {
  stop(
    "Invalid GSE294300 QC-filtered object:\n",
    paste(object_validity, collapse = "\n")
  )
}

required_metadata <- c(
  "cell_id",
  "gsm_id",
  "batch",
  "sample_id",
  "patient_id",
  "condition",
  "patient_sample",
  "nCount_RNA",
  "nFeature_RNA",
  "percent.mt",
  "percent.ribo",
  "qc_pass"
)
assert_metadata_columns(gse294300, required_metadata)
assert_no_missing_values(
  gse294300[[]],
  required_metadata,
  "GSE294300 QC-filtered metadata"
)

if (any(!gse294300$qc_pass)) {
  stop("The QC-filtered object still contains cells with qc_pass = FALSE")
}

if (!setequal(
  unique(as.character(gse294300$patient_id)),
  config$expected$paired_patients
)) {
  stop("The QC-filtered object does not contain the expected 18 patients")
}

pair_table <- table(gse294300$patient_id, gse294300$condition)
if (!all(c("Normal", "Tumor") %in% colnames(pair_table)) ||
    any(pair_table[
      config$expected$paired_patients,
      c("Normal", "Tumor"),
      drop = FALSE
    ] == 0L)) {
  stop("At least one patient lacks Normal or Tumor cells after QC")
}

SeuratObject::DefaultAssay(gse294300) <- "RNA"
gse294300 <- join_assay_count_layers(gse294300, assay = "RNA")

count_layers <- SeuratObject::Layers(
  gse294300[["RNA"]],
  search = "^counts$"
)
if (length(count_layers) != 1L) {
  stop("Expected exactly one joined RNA counts layer before normalization")
}

# Multisession workers would copy this very large Seurat object into separate
# R processes. Sequential execution is intentional and protects RAM.
future::plan("sequential")
options(
  future.globals.maxSize = 30 * 1024^3,
  Seurat.memsafe = TRUE
)
set_reproducible_seed(config$seed)

log_section("GSE294300: log-normalization")
gse294300 <- Seurat::NormalizeData(
  gse294300,
  assay = "RNA",
  normalization.method = analysis_settings$normalization_method,
  scale.factor = analysis_settings$scale_factor,
  verbose = TRUE
)

log_section("GSE294300: select variable features")
gse294300 <- Seurat::FindVariableFeatures(
  gse294300,
  assay = "RNA",
  selection.method = "vst",
  nfeatures = analysis_settings$n_variable_features,
  verbose = TRUE
)

variable_features <- SeuratObject::VariableFeatures(gse294300)
if (length(variable_features) < 1000L) {
  stop(
    "Too few variable features were identified: ",
    length(variable_features)
  )
}

write_csv_checked(
  data.frame(
    rank = seq_along(variable_features),
    gene = variable_features,
    stringsAsFactors = FALSE
  ),
  file.path(results_dir, "GSE294300_variable_features.csv")
)

p_variable_features <- Seurat::VariableFeaturePlot(gse294300) +
  ggplot2::labs(title = "GSE294300 variable features")
save_ggplot(
  p_variable_features,
  file.path(plots_dir, "GSE294300_variable_features.png"),
  width = 8,
  height = 6
)

log_section("GSE294300: scale variable features and run PCA")
gse294300 <- Seurat::ScaleData(
  gse294300,
  assay = "RNA",
  features = variable_features,
  verbose = TRUE
)

set_reproducible_seed(config$seed)
gse294300 <- Seurat::RunPCA(
  gse294300,
  assay = "RNA",
  features = variable_features,
  npcs = analysis_settings$npcs,
  seed.use = config$seed,
  verbose = TRUE
)

if (ncol(SeuratObject::Embeddings(gse294300, "pca")) <
    max(analysis_settings$harmony_dimensions)) {
  stop("PCA did not produce all configured dimensions")
}

p_elbow <- Seurat::ElbowPlot(
  gse294300,
  ndims = analysis_settings$npcs
)
save_ggplot(
  p_elbow,
  file.path(plots_dir, "GSE294300_PCA_elbow.png"),
  width = 7,
  height = 5
)

p_pca_condition <- Seurat::DimPlot(
  gse294300,
  reduction = "pca",
  group.by = "condition"
) + ggplot2::labs(title = "PCA before Harmony: condition")

p_pca_patient <- Seurat::DimPlot(
  gse294300,
  reduction = "pca",
  group.by = "patient_id"
) + ggplot2::labs(title = "PCA before Harmony: patient")

save_ggplot(
  p_pca_condition + p_pca_patient,
  file.path(plots_dir, "GSE294300_PCA_before_Harmony.png"),
  width = 14,
  height = 6
)

# Quantify whether the leading uncorrected PCs are strongly associated with
# basic QC metrics. This is an audit only and does not drive cell exclusion.
set_reproducible_seed(config$seed)
qc_audit_cells <- if (ncol(gse294300) > 50000L) {
  sample(colnames(gse294300), 50000L)
} else {
  colnames(gse294300)
}

pca_audit <- SeuratObject::Embeddings(
  gse294300,
  reduction = "pca"
)[qc_audit_cells, analysis_settings$harmony_dimensions, drop = FALSE]
metadata_audit <- gse294300[[]][qc_audit_cells, , drop = FALSE]

pca_qc_correlations <- do.call(
  rbind,
  lapply(seq_len(ncol(pca_audit)), function(i) {
    data.frame(
      dimension = colnames(pca_audit)[i],
      spearman_nCount_RNA = suppressWarnings(stats::cor(
        pca_audit[, i],
        metadata_audit$nCount_RNA,
        method = "spearman"
      )),
      spearman_nFeature_RNA = suppressWarnings(stats::cor(
        pca_audit[, i],
        metadata_audit$nFeature_RNA,
        method = "spearman"
      )),
      spearman_percent_mt = suppressWarnings(stats::cor(
        pca_audit[, i],
        metadata_audit$percent.mt,
        method = "spearman"
      )),
      spearman_percent_ribo = suppressWarnings(stats::cor(
        pca_audit[, i],
        metadata_audit$percent.ribo,
        method = "spearman"
      )),
      stringsAsFactors = FALSE
    )
  })
)
write_csv_checked(
  pca_qc_correlations,
  file.path(results_dir, "GSE294300_PCA_QC_correlations.csv")
)
rm(pca_audit, metadata_audit)
invisible(gc(verbose = FALSE))

log_section("GSE294300: Harmony correction of patient effects")
set_reproducible_seed(config$seed)
gse294300 <- harmony::RunHarmony(
  object = gse294300,
  group.by.vars = analysis_settings$harmony_group,
  reduction = "pca",
  dims.use = analysis_settings$harmony_dimensions,
  reduction.save = "harmony",
  project.dim = FALSE,
  plot_convergence = FALSE,
  verbose = TRUE
)

if (!"harmony" %in% SeuratObject::Reductions(gse294300)) {
  stop("Harmony reduction was not created")
}
if (ncol(SeuratObject::Embeddings(gse294300, "harmony")) <
    length(analysis_settings$harmony_dimensions)) {
  stop("Harmony reduction contains too few dimensions")
}

log_section("GSE294300: construct neighbor graph")
gse294300 <- Seurat::FindNeighbors(
  gse294300,
  reduction = "harmony",
  dims = seq_along(analysis_settings$harmony_dimensions),
  k.param = analysis_settings$neighbor_k,
  graph.name = c(
    "GSE294300_harmony_nn",
    "GSE294300_harmony_snn"
  ),
  verbose = TRUE
)

cluster_column_name <- function(resolution) {
  resolution_text <- format(
    resolution,
    trim = TRUE,
    scientific = FALSE
  )
  paste0(
    "cluster_res_",
    gsub("\\.", "_", resolution_text)
  )
}

log_section("GSE294300: cluster at several resolutions")
for (resolution in analysis_settings$clustering_resolutions) {
  cluster_column <- cluster_column_name(resolution)
  set_reproducible_seed(config$seed)
  gse294300 <- Seurat::FindClusters(
    gse294300,
    graph.name = "GSE294300_harmony_snn",
    cluster.name = cluster_column,
    resolution = resolution,
    algorithm = 1,
    n.start = 10,
    n.iter = 10,
    random.seed = config$seed,
    verbose = TRUE
  )
}

chosen_cluster_column <- cluster_column_name(
  analysis_settings$chosen_resolution
)
if (!chosen_cluster_column %in% colnames(gse294300[[]])) {
  stop("Chosen clustering column was not created: ", chosen_cluster_column)
}

chosen_clusters <- as.character(
  gse294300[[chosen_cluster_column]][, 1]
)
numeric_clusters <- suppressWarnings(as.integer(chosen_clusters))
if (anyNA(numeric_clusters)) {
  chosen_levels <- sort(unique(chosen_clusters))
} else {
  chosen_levels <- as.character(sort(unique(numeric_clusters)))
}
gse294300$seurat_clusters <- factor(
  chosen_clusters,
  levels = chosen_levels
)
SeuratObject::Idents(gse294300) <- "seurat_clusters"

log_section("GSE294300: run Harmony-based UMAP")
set_reproducible_seed(config$seed)
gse294300 <- Seurat::RunUMAP(
  gse294300,
  reduction = "harmony",
  dims = seq_along(analysis_settings$harmony_dimensions),
  n.neighbors = analysis_settings$umap_neighbors,
  min.dist = analysis_settings$umap_min_dist,
  metric = analysis_settings$umap_metric,
  umap.method = "uwot",
  uwot.sgd = TRUE,
  seed.use = config$seed,
  return.model = TRUE,
  reduction.name = "umap",
  verbose = TRUE
)

log_section("GSE294300: save UMAP and resolution diagnostics")
umap_specs <- list(
  clusters = list(group = "seurat_clusters", label = TRUE),
  condition = list(group = "condition", label = FALSE),
  patient = list(group = "patient_id", label = FALSE),
  sample = list(group = "sample_id", label = FALSE)
)

for (plot_name in names(umap_specs)) {
  specification <- umap_specs[[plot_name]]
  p <- Seurat::DimPlot(
    gse294300,
    reduction = "umap",
    group.by = specification$group,
    label = specification$label,
    repel = specification$label
  ) + ggplot2::labs(
    title = paste("GSE294300 UMAP:", plot_name)
  )

  save_ggplot(
    p,
    file.path(
      plots_dir,
      paste0("GSE294300_UMAP_", plot_name, ".png")
    ),
    width = if (plot_name == "sample") 11 else 9,
    height = 7
  )
}

p_condition_split <- Seurat::DimPlot(
  gse294300,
  reduction = "umap",
  group.by = "seurat_clusters",
  split.by = "condition",
  label = FALSE
) + ggplot2::labs(
  title = "GSE294300 clusters split by condition"
)
save_ggplot(
  p_condition_split,
  file.path(plots_dir, "GSE294300_UMAP_clusters_split_by_condition.png"),
  width = 15,
  height = 7
)

resolution_columns <- vapply(
  analysis_settings$clustering_resolutions,
  cluster_column_name,
  character(1)
)

resolution_plots <- lapply(
  seq_along(resolution_columns),
  function(i) {
    Seurat::DimPlot(
      gse294300,
      reduction = "umap",
      group.by = resolution_columns[i],
      label = TRUE,
      repel = TRUE
    ) +
      Seurat::NoLegend() +
      ggplot2::labs(
        title = paste0(
          "Resolution ",
          analysis_settings$clustering_resolutions[i]
        )
      )
  }
)

p_resolutions <- patchwork::wrap_plots(
  resolution_plots,
  ncol = 2
)
save_ggplot(
  p_resolutions,
  file.path(plots_dir, "GSE294300_UMAP_resolution_comparison.png"),
  width = 16,
  height = 13
)

metadata <- gse294300[[]]

cluster_sizes <- metadata |>
  dplyr::count(
    seurat_clusters,
    name = "n_cells"
  ) |>
  dplyr::mutate(
    fraction_of_all_cells = n_cells / nrow(metadata)
  )

cluster_by_condition <- metadata |>
  dplyr::count(
    seurat_clusters,
    condition,
    name = "n_cells"
  ) |>
  dplyr::group_by(seurat_clusters) |>
  dplyr::mutate(
    fraction_within_cluster = n_cells / sum(n_cells)
  ) |>
  dplyr::ungroup()

cluster_by_sample <- metadata |>
  dplyr::count(
    seurat_clusters,
    patient_id,
    condition,
    sample_id,
    name = "n_cells"
  ) |>
  dplyr::group_by(seurat_clusters) |>
  dplyr::mutate(
    fraction_within_cluster = n_cells / sum(n_cells)
  ) |>
  dplyr::ungroup()

cluster_sample_dominance <- cluster_by_sample |>
  dplyr::group_by(seurat_clusters) |>
  dplyr::slice_max(
    order_by = fraction_within_cluster,
    n = 1,
    with_ties = FALSE
  ) |>
  dplyr::ungroup() |>
  dplyr::transmute(
    seurat_clusters,
    largest_contributing_sample = sample_id,
    largest_sample_fraction = fraction_within_cluster
  )

write_csv_checked(
  cluster_sizes,
  file.path(results_dir, "GSE294300_cluster_sizes.csv")
)
write_csv_checked(
  cluster_by_condition,
  file.path(results_dir, "GSE294300_cluster_by_condition_counts.csv")
)
write_csv_checked(
  cluster_by_sample,
  file.path(results_dir, "GSE294300_cluster_by_sample_counts.csv")
)
write_csv_checked(
  cluster_sample_dominance,
  file.path(results_dir, "GSE294300_cluster_sample_dominance.csv")
)

gse294300@misc$GSE294300_normalization_clustering_settings <- settings_table

final_validity <- methods::validObject(gse294300, test = TRUE)
if (!isTRUE(final_validity)) {
  stop(
    "Invalid normalized and clustered GSE294300 object:\n",
    paste(final_validity, collapse = "\n")
  )
}

save_rds_checked(gse294300, output_path)
write_session_info(
  file.path(logs_dir, "GSE294300_normalize_cluster_sessionInfo.txt")
)

cat(
  "\nGSE294300 normalization and clustering completed.\n",
  "Cells: ", format(ncol(gse294300), big.mark = ","), "\n",
  "Primary clustering: ", chosen_cluster_column, "\n",
  "Primary cluster count: ", length(unique(gse294300$seurat_clusters)), "\n",
  "Saved clustered object:\n", output_path, "\n",
  "Raw RNA counts remain present and were not used for statistical ",
  "Tumor-Normal testing.\n",
  sep = ""
)

log_section("GSE294300: normalization and clustering completed")
