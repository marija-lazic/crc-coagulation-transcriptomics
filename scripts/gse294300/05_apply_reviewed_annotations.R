source(file.path("R", "project_utils.R"))
source(file.path("R", "plot_utils.R"))

root <- find_project_root()
config <- read_project_config("gse294300", root)

require_packages(c(
  "Seurat",
  "SeuratObject",
  "dplyr",
  "ggplot2",
  "writexl",
  "digest"
))

processed_dir <- resolve_project_path(config$processed_dir, root)
results_dir <- resolve_project_path(config$results_dir, root)
plots_dir <- resolve_project_path(config$plots_dir, root)
logs_dir <- resolve_project_path(config$logs_dir, root)

input_path <- file.path(
  processed_dir,
  "GSE294300_logNorm_Harmony_clustered.rds"
)

output_path <- resolve_project_path(
  config$files$annotated,
  root
)

assert_files_exist(
  input_path,
  "GSE294300 clustered Seurat object"
)

log_section("GSE294300: load clustered object")

gse294300 <- readRDS(input_path)

object_validity <- methods::validObject(
  gse294300,
  test = TRUE
)

if (!isTRUE(object_validity)) {
  stop(
    "Invalid clustered Seurat object:\n",
    paste(object_validity, collapse = "\n")
  )
}

assert_metadata_columns(
  gse294300,
  c(
    "cell_id",
    "sample_id",
    "patient_id",
    "condition",
    "seurat_clusters"
  )
)

required_reductions <- c("pca", "harmony", "umap")
missing_reductions <- setdiff(
  required_reductions,
  names(gse294300@reductions)
)

if (length(missing_reductions) > 0L) {
  stop(
    "Missing reduction(s) in clustered object: ",
    paste(missing_reductions, collapse = ", ")
  )
}

if (!"RNA" %in% names(gse294300@assays)) {
  stop("The clustered object does not contain an RNA assay")
}

rna_layers <- SeuratObject::Layers(gse294300[["RNA"]])

if (!any(grepl("^counts($|\\.)", rna_layers))) {
  stop("The RNA assay does not contain a raw-count layer")
}

# This reviewed map is intentionally defined inside the version-controlled
# script. It was derived by jointly reviewing the script-04 marker tables,
# canonical-marker profiles, UMAP structure, patient/sample mixing and
# condition distributions. The script exports the exact map used below
cluster_map <- data.frame(
  seurat_clusters = as.character(0:21),
  broad_celltype = c(
    "Plasma_cell",
    "CD4_T_cell",
    "Cytotoxic_T_NK",
    "B_cell",
    "Cytotoxic_T_NK",
    "CD4_T_cell",
    "Epithelial",
    "Macrophage",
    "Fibroblast_stromal",
    "Plasma_cell",
    "Cytotoxic_T_NK",
    "Pericyte_SMC_stromal",
    "Mast_cell",
    "B_cell",
    "Endothelial",
    "Epithelial",
    "Dendritic_cell",
    "Plasma_cell",
    "Plasma_cell",
    "Mixed_doublet",
    "Epithelial",
    "B_cell"
  ),
  detailed_celltype = c(
    "IgA_plasma_cell",
    "Naive_memory_CD4_T_cell",
    "Gamma_delta_NK_like_cytotoxic_lymphocyte",
    "Mature_naive_B_cell",
    "Activated_cytotoxic_T_NK",
    "Regulatory_T_cell",
    "Tumor_associated_epithelial",
    "Tumor_associated_macrophage",
    "Fibroblast",
    "IgG_plasma_cell",
    "Cycling_cytotoxic_T_NK",
    "Pericyte_smooth_muscle",
    "Mast_cell",
    "Germinal_center_like_B_cell",
    "Activated_endothelial",
    "Goblet_secretory_epithelial",
    "LAMP3_mature_dendritic_cell",
    "IgA_plasma_cell_minor",
    "IgM_mixed_isotype_plasma_cell",
    "Plasma_epithelial_mixed_suspected_doublet",
    "Mature_enterocyte_like_P04_specific",
    "Naive_B_cell_minor"
  ),
  annotation_confidence = c(
    rep("high", 10),
    "moderate",
    rep("high", 6),
    "moderate",
    "moderate",
    "low",
    "moderate",
    "moderate"
  ),
  pb_celltype = c(
    "Plasma_cell",
    "CD4_T_cell",
    "Cytotoxic_T_NK",
    "B_cell",
    "Cytotoxic_T_NK",
    "CD4_T_cell",
    "Epithelial",
    "Macrophage",
    "Fibroblast_stromal",
    "Plasma_cell",
    "Cytotoxic_T_NK",
    "Pericyte_SMC_stromal",
    "Mast_cell",
    "B_cell",
    "Endothelial",
    "Epithelial",
    "Dendritic_cell",
    "Plasma_cell",
    "Plasma_cell",
    "Exclude_from_pseudobulk",
    "Epithelial",
    "B_cell"
  ),
  use_for_pseudobulk = c(
    rep(TRUE, 19),
    FALSE,
    TRUE,
    TRUE
  ),
  annotation_notes = c(
    "Canonical plasma-cell program; IGHA1/IGHA2/JCHAIN/MZB1-rich.",
    "CD3D/CD3E/TRAC-positive T-cell cluster without a dominant cytotoxic program.",
    "Strong NKG7/GNLY/PRF1/GZMB cytotoxic program with gamma-delta/NK-like features.",
    "MS4A1/CD79A/CD79B-positive B-cell cluster.",
    "Activated cytotoxic lymphocyte program; collapsed with cytotoxic T/NK for pseudobulk.",
    "CD4-lineage regulatory T-cell program; collapsed with CD4 T cells for powered pseudobulk.",
    "EPCAM/KRT8/KRT19-positive epithelial cluster enriched in tumor samples.",
    "LYZ/LST1/C1QA/C1QB-rich macrophage program.",
    "COL1A1/COL1A2/COL3A1/DCN/LUM stromal fibroblast program.",
    "Plasma-cell program with an immunoglobulin isotype profile distinct from cluster 0.",
    "Cell-cycle markers dominate, but CD3D/CD3E/TRAC and NKG7/GNLY/PRF1 support cytotoxic T/NK identity.",
    "RGS5/ACTA2/TAGLN/MYH11-compatible mural-cell program.",
    "TPSAB1/TPSB2/KIT mast-cell program.",
    "B-cell cluster with a germinal-center-like activation program.",
    "PECAM1/VWF/KDR/ENG endothelial program.",
    "MUC2/TFF3/SPINK4/ZG16 secretory goblet-cell program.",
    "Mature antigen-presenting dendritic-cell program including LAMP3-like features.",
    "Small plasma-cell cluster with an IgA-associated program; collapsed with plasma cells for pseudobulk.",
    "Small plasma-cell cluster with an IgM/mixed-isotype profile; collapsed with plasma cells for pseudobulk.",
    "Concurrent plasma and epithelial/goblet programs suggest mixed droplets or doublets; retained in the annotated object but excluded from pseudobulk.",
    "Enterocyte-like epithelial program; almost entirely P04 Normal, so retained only inside broad epithelial pseudobulk and never interpreted as a standalone subtype.",
    "Small MS4A1/CD79A/CD79B-positive B-cell cluster; collapsed with B cells for pseudobulk."
  ),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (anyNA(cluster_map) || any(cluster_map == "")) {
  stop("The annotation map defined in script 05 contains missing values")
}

if (anyDuplicated(cluster_map$seurat_clusters)) {
  duplicated_clusters <- unique(
    cluster_map$seurat_clusters[
      duplicated(cluster_map$seurat_clusters)
    ]
  )
  stop(
    "Reviewed annotation map contains duplicated cluster(s): ",
    paste(duplicated_clusters, collapse = ", ")
  )
}

if (!is.logical(cluster_map$use_for_pseudobulk)) {
  stop("use_for_pseudobulk must be logical in the script-defined map")
}

observed_clusters <- sort(
  unique(as.character(gse294300$seurat_clusters))
)
mapped_clusters <- sort(cluster_map$seurat_clusters)

missing_annotations <- setdiff(
  observed_clusters,
  mapped_clusters
)
extra_annotations <- setdiff(
  mapped_clusters,
  observed_clusters
)

if (length(missing_annotations) > 0L ||
    length(extra_annotations) > 0L) {
  stop(
    "Reviewed cluster map does not match the clustered object. ",
    "Missing annotation(s): ",
    ifelse(
      length(missing_annotations) == 0L,
      "none",
      paste(missing_annotations, collapse = ", ")
    ),
    "; extra annotation(s): ",
    ifelse(
      length(extra_annotations) == 0L,
      "none",
      paste(extra_annotations, collapse = ", ")
    )
  )
}

verify_gse294300_membership <- function(cell_ids, clusters, object_cell_ids, reference) {
  expected <- as.character(0:21)
  fields <- c("seurat_clusters", "n_cells", "membership_sha256",
              "fingerprint_version", "source_checkpoint_md5")
  if (!identical(names(reference), fields) || anyNA(reference) ||
      nrow(reference) != length(expected) || anyDuplicated(reference$seurat_clusters) ||
      !setequal(reference$seurat_clusters, expected)) {
    stop("Invalid GSE294300 membership manifest: expected one row for each cluster 0-21.")
  }
  expected_counts <- suppressWarnings(as.integer(reference$n_cells))
  if (anyNA(expected_counts) || any(!grepl("^[1-9][0-9]*$", reference$n_cells)) ||
      any(!grepl("^[0-9a-f]{64}$", reference$membership_sha256)) ||
      any(reference$fingerprint_version != "utf8-byte-lf-v1") ||
      any(reference$source_checkpoint_md5 != "91c11916604255bd26dfe6103c0be41e")) {
    stop("Invalid GSE294300 membership manifest: check counts, SHA-256, version and source MD5.")
  }

  cell_ids <- enc2utf8(as.character(cell_ids))
  clusters <- as.character(clusters)
  if (length(cell_ids) != length(clusters) || anyNA(cell_ids) ||
      any(!validUTF8(cell_ids)) || any(!nzchar(trimws(cell_ids))) ||
      any(grepl("[\r\n]", cell_ids)) || anyDuplicated(cell_ids) ||
      !identical(cell_ids, enc2utf8(as.character(object_cell_ids)))) {
    stop("GSE294300 membership requires unique valid cell IDs aligned with the object columns.")
  }
  if (anyNA(clusters) || !setequal(clusters, expected)) {
    stop("GSE294300 membership cluster labels differ. Missing: ",
         paste(setdiff(expected, clusters), collapse = ", "),
         "; unexpected: ", paste(setdiff(clusters, expected), collapse = ", "))
  }

  members <- split(cell_ids, factor(clusters, levels = reference$seurat_clusters))
  hashes <- vapply(members, function(ids) {
    bytes <- charToRaw(paste0(paste(sort(ids, method = "radix"), collapse = "\n"), "\n"))
    digest::digest(bytes, algo = "sha256", serialize = FALSE)
  }, character(1))
  mismatch <- lengths(members) != expected_counts | hashes != reference$membership_sha256
  if (any(mismatch)) {
    stop("GSE294300 reviewed cluster membership mismatch for cluster(s): ",
         paste(reference$seurat_clusters[mismatch], collapse = ", "),
         ". Annotation was not applied.")
  }
  invisible(TRUE)
}

membership_path <- file.path(root, "metadata", "GSE294300_cluster_membership_v1.csv")
assert_files_exist(membership_path, "Reviewed GSE294300 cluster membership manifest")
membership_reference <- utils::read.csv(
  membership_path, colClasses = "character", check.names = FALSE,
  na.strings = character(), row.names = NULL, fill = FALSE
)
verify_gse294300_membership(
  gse294300$cell_id, gse294300$seurat_clusters, colnames(gse294300), membership_reference
)

ensure_project_directories(root)
for (directory in c(processed_dir, results_dir, plots_dir, logs_dir)) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

write_csv_checked(
  cluster_map,
  file.path(
    results_dir,
    "GSE294300_reviewed_cluster_annotation_map.csv"
  )
)

log_section("GSE294300: apply reviewed labels without changing cells")

cells_before <- colnames(gse294300)
cluster_index <- match(
  as.character(gse294300$seurat_clusters),
  cluster_map$seurat_clusters
)

if (anyNA(cluster_index)) {
  stop("Failed to match every cell to a reviewed cluster annotation")
}

gse294300$broad_celltype <- cluster_map$broad_celltype[cluster_index]
gse294300$detailed_celltype <- cluster_map$detailed_celltype[cluster_index]
gse294300$annotation_confidence <- cluster_map$annotation_confidence[cluster_index]
gse294300$pb_celltype <- cluster_map$pb_celltype[cluster_index]
gse294300$use_for_pseudobulk <- cluster_map$use_for_pseudobulk[cluster_index]
gse294300$annotation_notes <- cluster_map$annotation_notes[cluster_index]

assert_no_missing_values(
  gse294300[[]],
  c(
    "broad_celltype",
    "detailed_celltype",
    "annotation_confidence",
    "pb_celltype",
    "use_for_pseudobulk",
    "annotation_notes"
  ),
  "GSE294300 reviewed annotation metadata"
)

if (!identical(cells_before, colnames(gse294300))) {
  stop("Applying annotations changed the cell set or cell order")
}

if (any(
  gse294300$use_for_pseudobulk &
    gse294300$pb_celltype == "Exclude_from_pseudobulk"
)) {
  stop("Excluded cells were incorrectly marked for pseudobulk")
}

Seurat::Idents(gse294300) <- "broad_celltype"

log_section("GSE294300: annotation audit and pseudobulk readiness")

annotated_metadata <- gse294300[[]]
reference_condition <- config$pseudobulk$reference_condition
contrast_condition <- config$pseudobulk$contrast_condition
minimum_cells <- config$pseudobulk$min_cells_per_profile
minimum_pairs <- config$pseudobulk$min_paired_patients

if (!all(
  c(reference_condition, contrast_condition) %in%
    unique(annotated_metadata$condition)
)) {
  stop(
    "Expected conditions are absent after annotation: ",
    reference_condition,
    " and/or ",
    contrast_condition
  )
}

cluster_audit <- annotated_metadata |>
  dplyr::mutate(
    seurat_clusters = as.character(seurat_clusters)
  ) |>
  dplyr::group_by(
    seurat_clusters,
    broad_celltype,
    detailed_celltype,
    annotation_confidence,
    pb_celltype,
    use_for_pseudobulk,
    annotation_notes
  ) |>
  dplyr::summarise(
    n_cells = dplyr::n(),
    n_patients = dplyr::n_distinct(patient_id),
    n_samples = dplyr::n_distinct(sample_id),
    reference_cells = sum(condition == reference_condition),
    contrast_cells = sum(condition == contrast_condition),
    .groups = "drop"
  ) |>
  dplyr::mutate(
    cluster_number = suppressWarnings(
      as.integer(seurat_clusters)
    )
  ) |>
  dplyr::arrange(cluster_number) |>
  dplyr::select(-cluster_number)

profile_counts <- annotated_metadata |>
  dplyr::filter(use_for_pseudobulk) |>
  dplyr::count(
    pb_celltype,
    patient_id,
    condition,
    name = "n_cells"
  ) |>
  dplyr::arrange(
    pb_celltype,
    patient_id,
    condition
  )

pair_readiness <- profile_counts |>
  dplyr::group_by(pb_celltype, patient_id) |>
  dplyr::summarise(
    reference_cells = sum(
      n_cells[condition == reference_condition]
    ),
    contrast_cells = sum(
      n_cells[condition == contrast_condition]
    ),
    reference_meets_minimum = reference_cells >= minimum_cells,
    contrast_meets_minimum = contrast_cells >= minimum_cells,
    paired_profile_eligible = (
      reference_meets_minimum &
        contrast_meets_minimum
    ),
    .groups = "drop"
  ) |>
  dplyr::arrange(pb_celltype, patient_id)

celltype_readiness <- pair_readiness |>
  dplyr::group_by(pb_celltype) |>
  dplyr::summarise(
    patients_observed = dplyr::n_distinct(patient_id),
    paired_patients_meeting_minimum = sum(
      paired_profile_eligible
    ),
    min_cells_per_profile = minimum_cells,
    required_paired_patients = minimum_pairs,
    eligible_for_paired_pseudobulk = (
      paired_patients_meeting_minimum >= minimum_pairs
    ),
    .groups = "drop"
  ) |>
  dplyr::arrange(
    dplyr::desc(eligible_for_paired_pseudobulk),
    pb_celltype
  )

excluded_cells <- annotated_metadata |>
  dplyr::filter(!use_for_pseudobulk) |>
  dplyr::count(
    seurat_clusters,
    broad_celltype,
    detailed_celltype,
    patient_id,
    condition,
    name = "n_cells"
  ) |>
  dplyr::arrange(
    seurat_clusters,
    patient_id,
    condition
  )

write_csv_checked(
  cluster_audit,
  file.path(
    results_dir,
    "GSE294300_reviewed_cluster_annotations.csv"
  )
)

write_csv_checked(
  profile_counts,
  file.path(
    results_dir,
    "GSE294300_reviewed_cell_counts_by_pseudobulk_profile.csv"
  )
)

write_csv_checked(
  pair_readiness,
  file.path(
    results_dir,
    "GSE294300_pseudobulk_pair_readiness.csv"
  )
)

write_csv_checked(
  celltype_readiness,
  file.path(
    results_dir,
    "GSE294300_pseudobulk_celltype_readiness.csv"
  )
)

write_csv_checked(
  excluded_cells,
  file.path(
    results_dir,
    "GSE294300_cells_excluded_from_pseudobulk.csv"
  )
)

writexl::write_xlsx(
  list(
    cluster_annotations = cluster_audit,
    profile_counts = profile_counts,
    pair_readiness = pair_readiness,
    celltype_readiness = celltype_readiness,
    excluded_cells = excluded_cells
  ),
  path = file.path(
    results_dir,
    "GSE294300_reviewed_annotation_audit.xlsx"
  )
)

log_section("GSE294300: reviewed annotation plots")

p_broad <- Seurat::DimPlot(
  gse294300,
  reduction = "umap",
  group.by = "broad_celltype",
  label = TRUE,
  repel = TRUE,
  raster = TRUE,
  pt.size = 0.1
) +
  Seurat::NoLegend() +
  ggplot2::labs(
    title = "GSE294300 reviewed broad cell types"
  )

save_ggplot(
  p_broad,
  file.path(
    plots_dir,
    "GSE294300_UMAP_reviewed_broad_celltypes.png"
  ),
  width = 11,
  height = 8
)

p_detailed <- Seurat::DimPlot(
  gse294300,
  reduction = "umap",
  group.by = "detailed_celltype",
  label = TRUE,
  repel = TRUE,
  raster = TRUE,
  pt.size = 0.1
) +
  Seurat::NoLegend() +
  ggplot2::labs(
    title = "GSE294300 reviewed detailed cell types"
  )

save_ggplot(
  p_detailed,
  file.path(
    plots_dir,
    "GSE294300_UMAP_reviewed_detailed_celltypes.png"
  ),
  width = 14,
  height = 10
)

p_broad_condition <- Seurat::DimPlot(
  gse294300,
  reduction = "umap",
  group.by = "broad_celltype",
  split.by = "condition",
  label = TRUE,
  repel = TRUE,
  raster = TRUE,
  pt.size = 0.08
) +
  Seurat::NoLegend() +
  ggplot2::labs(
    title = "GSE294300 reviewed broad cell types by condition"
  )

save_ggplot(
  p_broad_condition,
  file.path(
    plots_dir,
    "GSE294300_UMAP_reviewed_broad_celltypes_by_condition.png"
  ),
  width = 16,
  height = 8
)

log_section("GSE294300: save annotated checkpoint")

final_validity <- methods::validObject(
  gse294300,
  test = TRUE
)

if (!isTRUE(final_validity)) {
  stop(
    "Annotated Seurat object is invalid:\n",
    paste(final_validity, collapse = "\n")
  )
}

save_rds_checked(
  gse294300,
  output_path
)

write_session_info(
  file.path(
    logs_dir,
    "GSE294300_reviewed_annotation_sessionInfo.txt"
  )
)

cat(
  "\nGSE294300 reviewed annotation completed.\n",
  "Resolution 0.4 was retained; 22 clusters were mapped to ",
  dplyr::n_distinct(gse294300$broad_celltype),
  " broad cell types.\n",
  sum(!gse294300$use_for_pseudobulk),
  " cells were retained in the Seurat object but flagged for exclusion ",
  "from pseudobulk.\n",
  "Annotated object saved to:\n",
  output_path,
  "\n",
  sep = ""
)

print(celltype_readiness, n = Inf)

log_section("GSE294300: reviewed annotation completed")
