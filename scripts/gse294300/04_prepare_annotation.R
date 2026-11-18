# Generate canonical marker outputs by default. Set CRC_GSE294300_FULL_MARKER_REVIEW=1
# to also run the optional genome-wide marker scan and review exports.
source(file.path("R", "project_utils.R"))
source(file.path("R", "plot_utils.R"))

full_marker_review <- identical(Sys.getenv("CRC_GSE294300_FULL_MARKER_REVIEW"), "1")

root <- find_project_root()
config <- read_project_config("gse294300", root)
ensure_project_directories(root)

require_packages(c(
  "Seurat",
  "SeuratObject",
  "dplyr",
  "ggplot2"
))
if (full_marker_review) require_packages(c("patchwork", "writexl"))

processed_dir <- resolve_project_path(config$processed_dir, root)
results_dir <- resolve_project_path(config$results_dir, root)
plots_dir <- resolve_project_path(config$plots_dir, root)
logs_dir <- resolve_project_path(config$logs_dir, root)

for (directory in c(results_dir, plots_dir, logs_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

input_path <- file.path(
  processed_dir,
  "GSE294300_logNorm_Harmony_clustered.rds"
)
assert_files_exist(
  input_path,
  "GSE294300 normalized and clustered Seurat object"
)

log_section("GSE294300: load and validate clustered object")
gse294300 <- readRDS(input_path)

object_validity <- methods::validObject(gse294300, test = TRUE)
if (!isTRUE(object_validity)) {
  stop(
    "Invalid GSE294300 clustered object:\n",
    paste(object_validity, collapse = "\n")
  )
}

required_metadata <- c(
  "cell_id",
  "sample_id",
  "patient_id",
  "condition",
  "seurat_clusters"
)
assert_metadata_columns(gse294300, required_metadata)
assert_no_missing_values(
  gse294300[[]],
  required_metadata,
  "GSE294300 clustered metadata"
)

required_reductions <- c("pca", "harmony", "umap")
missing_reductions <- setdiff(
  required_reductions,
  SeuratObject::Reductions(gse294300)
)
if (length(missing_reductions) > 0L) {
  stop(
    "Missing dimensional reduction(s): ",
    paste(missing_reductions, collapse = ", ")
  )
}

SeuratObject::DefaultAssay(gse294300) <- "RNA"
rna_layers <- SeuratObject::Layers(gse294300[["RNA"]])
if (!"data" %in% rna_layers) {
  stop(
    "The RNA assay lacks a normalized data layer. Run script 03 first."
  )
}

SeuratObject::Idents(gse294300) <- "seurat_clusters"
cluster_levels <- levels(SeuratObject::Idents(gse294300))
if (length(cluster_levels) < 2L) {
  stop("Fewer than two clusters are available for annotation")
}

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
marker_sets_present <- lapply(
  marker_sets,
  function(genes) {
    intersect(genes, rownames(gse294300[["RNA"]]))
  }
)
marker_sets_present <- marker_sets_present[
  lengths(marker_sets_present) > 0L
]
marker_genes <- unique(
  unlist(marker_sets_present, use.names = FALSE)
)

if (length(marker_genes) == 0L) {
  stop("None of the canonical marker genes is present in GSE294300")
}

marker_manifest <- do.call(
  rbind,
  lapply(names(marker_sets_present), function(marker_group) {
    data.frame(
      marker_group = marker_group,
      gene = marker_sets_present[[marker_group]],
      stringsAsFactors = FALSE
    )
  })
)
write_csv_checked(
  marker_manifest,
  file.path(results_dir, "GSE294300_canonical_marker_manifest.csv")
)

log_section("GSE294300: canonical-marker DotPlot")
p_markers <- Seurat::DotPlot(
  gse294300,
  features = marker_genes,
  group.by = "seurat_clusters",
  assay = "RNA",
  dot.scale = 6
) +
  Seurat::RotatedAxis() +
  ggplot2::labs(
    title = "GSE294300 canonical markers by cluster",
    x = NULL,
    y = "Seurat cluster"
  )

save_ggplot(
  p_markers,
  file.path(plots_dir, "GSE294300_canonical_markers_by_cluster.png"),
  width = 18,
  height = max(8, 0.35 * length(cluster_levels) + 3)
)

canonical_dotplot_data <- p_markers$data
write_csv_checked(
  canonical_dotplot_data,
  file.path(results_dir, "GSE294300_canonical_marker_dotplot_data.csv")
)

if (!full_marker_review) {
  write_session_info(file.path(logs_dir, "GSE294300_canonical_dotplot_sessionInfo.txt"))
  log_section("GSE294300: canonical DotPlot complete")
} else {
  representative_markers <- c(
    "EPCAM",
    "MUC2",
    "CD3D",
    "NKG7",
    "MS4A1",
    "MZB1",
    "LYZ",
    "COL1A1",
    "PECAM1",
    "RGS5",
    "TPSAB1",
    "MKI67"
  )
  representative_markers <- features_present(
    gse294300[["RNA"]],
    representative_markers
  )

  if (length(representative_markers) > 0L) {
    log_section("GSE294300: representative-marker UMAPs")
    p_representative <- Seurat::FeaturePlot(
      gse294300,
      features = representative_markers,
      reduction = "umap",
      order = TRUE,
      raster = TRUE,
      ncol = 4
    )
    save_ggplot(
      p_representative,
      file.path(plots_dir, "GSE294300_representative_marker_UMAPs.png"),
      width = 16,
      height = 3.6 * ceiling(length(representative_markers) / 4)
    )
  }

  log_section("GSE294300: descriptive positive cluster markers")

  # Marker testing here is used for cluster annotation, not for biological
  # Tumor-Normal inference. To keep a 200k-cell dataset tractable, at most 5,000
  # cells per cluster are used. Formal condition testing will use patient-level
  # raw-count pseudobulk after the annotations have been reviewed.
  set_reproducible_seed(config$seed)
  cluster_markers <- Seurat::FindAllMarkers(
    gse294300,
    assay = "RNA",
    slot = "data",
    test.use = "wilcox",
    only.pos = TRUE,
    min.pct = 0.20,
    logfc.threshold = 0.25,
    max.cells.per.ident = 5000,
    random.seed = config$seed,
    return.thresh = 0.05,
    densify = FALSE,
    verbose = TRUE
  )

  if (nrow(cluster_markers) == 0L) {
    stop("FindAllMarkers returned no positive cluster markers")
  }

  fold_change_column <- intersect(
    c("avg_log2FC", "avg_logFC"),
    colnames(cluster_markers)
  )
  if (length(fold_change_column) == 0L) {
    stop("Cluster-marker table lacks an average log-fold-change column")
  }
  fold_change_column <- fold_change_column[1L]
  cluster_markers$ranking_log2fc <- cluster_markers[[fold_change_column]]
  cluster_markers$cluster <- as.character(cluster_markers$cluster)

  cluster_markers <- cluster_markers |>
    dplyr::arrange(
      cluster,
      p_val_adj,
      dplyr::desc(ranking_log2fc)
    )

  write_csv_checked(
    cluster_markers,
    file.path(results_dir, "GSE294300_all_positive_cluster_markers.csv")
  )

  top20_markers <- cluster_markers |>
    dplyr::group_by(cluster) |>
    dplyr::slice_max(
      order_by = ranking_log2fc,
      n = 20,
      with_ties = FALSE
    ) |>
    dplyr::arrange(
      cluster,
      dplyr::desc(ranking_log2fc),
      p_val_adj
    ) |>
    dplyr::ungroup()

  write_csv_checked(
    top20_markers,
    file.path(results_dir, "GSE294300_top20_cluster_markers.csv")
  )

  top_marker_strings <- top20_markers |>
    dplyr::group_by(cluster) |>
    dplyr::summarise(
      top_markers = paste(gene, collapse = "; "),
      .groups = "drop"
    )

  log_section("GSE294300: build cluster-annotation review table")
  metadata <- gse294300[[]]
  metadata$seurat_clusters <- as.character(metadata$seurat_clusters)

  cluster_summary <- metadata |>
    dplyr::group_by(seurat_clusters) |>
    dplyr::summarise(
      n_cells = dplyr::n(),
      n_patients = dplyr::n_distinct(patient_id),
      n_samples = dplyr::n_distinct(sample_id),
      normal_cells = sum(condition == "Normal"),
      tumor_cells = sum(condition == "Tumor"),
      normal_fraction = normal_cells / n_cells,
      tumor_fraction = tumor_cells / n_cells,
      .groups = "drop"
    )

  cluster_sample_counts <- metadata |>
    dplyr::count(
      seurat_clusters,
      sample_id,
      name = "sample_cells"
    ) |>
    dplyr::group_by(seurat_clusters) |>
    dplyr::mutate(
      sample_fraction = sample_cells / sum(sample_cells)
    ) |>
    dplyr::ungroup()

  dominant_sample <- cluster_sample_counts |>
    dplyr::group_by(seurat_clusters) |>
    dplyr::slice_max(
      order_by = sample_fraction,
      n = 1,
      with_ties = FALSE
    ) |>
    dplyr::ungroup() |>
    dplyr::transmute(
      seurat_clusters,
      largest_contributing_sample = sample_id,
      largest_sample_fraction = sample_fraction
    )

  cluster_summary <- merge(
    cluster_summary,
    dominant_sample,
    by = "seurat_clusters",
    all.x = TRUE,
    sort = FALSE
  )

  annotation_template <- merge(
    cluster_summary,
    top_marker_strings,
    by.x = "seurat_clusters",
    by.y = "cluster",
    all.x = TRUE,
    sort = FALSE
  )

  cluster_number <- suppressWarnings(
    as.integer(annotation_template$seurat_clusters)
  )
  if (anyNA(cluster_number)) {
    annotation_template <- annotation_template[
      order(annotation_template$seurat_clusters),
      ,
      drop = FALSE
    ]
  } else {
    annotation_template <- annotation_template[
      order(cluster_number),
      ,
      drop = FALSE
    ]
  }

  annotation_template$proposed_broad_celltype <- ""
  annotation_template$proposed_detailed_celltype <- ""
  annotation_template$annotation_confidence <- ""
  annotation_template$pb_celltype <- ""
  annotation_template$annotation_notes <- ""

  write_csv_checked(
    cluster_summary,
    file.path(results_dir, "GSE294300_cluster_annotation_summary.csv")
  )
  write_csv_checked(
    annotation_template,
    file.path(results_dir, "GSE294300_cluster_annotation_review_template.csv")
  )

  writexl::write_xlsx(
    list(
      annotation_template = annotation_template,
      cluster_summary = cluster_summary,
      top20_markers = top20_markers,
      canonical_markers = canonical_dotplot_data
    ),
    path = file.path(
      results_dir,
      "GSE294300_annotation_review.xlsx"
    )
  )

  write_session_info(
    file.path(logs_dir, "GSE294300_prepare_annotation_sessionInfo.txt")
  )

  cat(
    "\nGSE294300 annotation-preparation step completed.\n",
    "Clusters in the review workbook: ", length(cluster_levels), "\n",
    "No cell-type labels were assigned automatically.\n",
    "For annotation review, inspect the canonical-marker plots, marker tables, sample composition, ",
    "and GSE294300_annotation_review.xlsx.\n",
    sep = ""
  )

  log_section("GSE294300: annotation preparation completed")
}
