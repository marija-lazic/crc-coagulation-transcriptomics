source(file.path("R", "project_utils.R"))

root <- find_project_root()
config <- read_project_config("gse132465", root)
ensure_project_directories(root)

require_packages(c(
  "Seurat",
  "SeuratObject",
  "dplyr"
))

results_dir <- resolve_project_path(
  config$results_dir,
  root
)

logs_dir <- resolve_project_path(
  config$logs_dir,
  root
)

for (directory in c(
  results_dir,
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

log_section(
  "GSE132465: load author-filtered Seurat object"
)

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

required_metadata <- c(
  "patient_id",
  "condition",
  "sample_id",
  "author_cell_type",
  "author_cell_subtype",
  "is_paired_patient",
  "comparison_role"
)

assert_metadata_columns(
  gse132465,
  required_metadata
)

reference_condition <- config$pseudobulk$reference_condition
contrast_condition <- config$pseudobulk$contrast_condition
min_cells <- config$pseudobulk$min_cells_per_profile
min_paired_patients <- config$pseudobulk$min_paired_patients

if (min_paired_patients < 5L) {
  stop(
    "Set config$pseudobulk$min_paired_patients to at least 5L ",
    "before continuing with GSE132465."
  )
}

observed_conditions <- unique(
  as.character(gse132465$condition)
)

expected_conditions <- c(
  reference_condition,
  contrast_condition
)

missing_conditions <- setdiff(
  expected_conditions,
  observed_conditions
)

if (length(missing_conditions) > 0L) {
  stop(
    "Missing expected condition(s): ",
    paste(missing_conditions, collapse = ", ")
  )
}

metadata <- gse132465[[]]

metadata$patient_id <- trimws(
  as.character(metadata$patient_id)
)

metadata$condition <- trimws(
  as.character(metadata$condition)
)

metadata$sample_id <- trimws(
  as.character(metadata$sample_id)
)

metadata$author_cell_type <- trimws(
  as.character(metadata$author_cell_type)
)

metadata$author_cell_subtype <- trimws(
  as.character(metadata$author_cell_subtype)
)

metadata$author_cell_subtype[
  is.na(metadata$author_cell_subtype) |
    metadata$author_cell_subtype == ""
] <- "Unspecified"

metadata$is_paired_patient <- as.logical(
  metadata$is_paired_patient
)

if (anyNA(metadata$is_paired_patient)) {
  stop(
    "is_paired_patient contains missing or non-logical values"
  )
}

log_section(
  "GSE132465: count author annotations by patient and condition"
)

profile_counts <- metadata |>
  dplyr::count(
    patient_id,
    condition,
    sample_id,
    is_paired_patient,
    comparison_role,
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
  profile_counts,
  file.path(
    results_dir,
    "GSE132465_author_subtype_counts_by_profile.csv"
  )
)

log_section(
  "GSE132465: summarize total cells for each author subtype"
)

subtype_totals <- metadata |>
  dplyr::group_by(
    author_cell_type,
    author_cell_subtype
  ) |>
  dplyr::summarise(
    n_cells_total = dplyr::n(),
    
    n_cells_reference = sum(
      condition == reference_condition,
      na.rm = TRUE
    ),
    
    n_cells_contrast = sum(
      condition == contrast_condition,
      na.rm = TRUE
    ),
    
    n_paired_cells_reference = sum(
      is_paired_patient &
        condition == reference_condition,
      na.rm = TRUE
    ),
    
    n_paired_cells_contrast = sum(
      is_paired_patient &
        condition == contrast_condition,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )

log_section(
  "GSE132465: calculate paired-patient coverage for each author subtype"
)

paired_profile_counts <- metadata |>
  dplyr::filter(is_paired_patient) |>
  dplyr::count(
    author_cell_type,
    author_cell_subtype,
    patient_id,
    condition,
    name = "n_cells"
  )

paired_patient_status <- paired_profile_counts |>
  dplyr::group_by(
    author_cell_type,
    author_cell_subtype,
    patient_id
  ) |>
  dplyr::summarise(
    n_cells_reference = sum(
      n_cells[condition == reference_condition],
      na.rm = TRUE
    ),
    
    n_cells_contrast = sum(
      n_cells[condition == contrast_condition],
      na.rm = TRUE
    ),
    
    cells_in_both_conditions = (
      n_cells_reference > 0L &
        n_cells_contrast > 0L
    ),
    
    sufficient_cells_in_both = (
      n_cells_reference >= min_cells &
        n_cells_contrast >= min_cells
    ),
    
    .groups = "drop"
  ) |>
  dplyr::arrange(
    author_cell_type,
    author_cell_subtype,
    patient_id
  )

write_csv_checked(
  paired_patient_status,
  file.path(
    results_dir,
    "GSE132465_author_subtype_paired_patient_coverage.csv"
  )
)

paired_coverage_summary <- paired_patient_status |>
  dplyr::group_by(
    author_cell_type,
    author_cell_subtype
  ) |>
  dplyr::summarise(
    n_paired_patients_with_any_cells =
      dplyr::n_distinct(patient_id),
    
    n_paired_patients_with_cells_in_both =
      sum(cells_in_both_conditions),
    
    n_paired_patients_with_min_cells_in_both =
      sum(sufficient_cells_in_both),
    
    .groups = "drop"
  )

annotation_review <- subtype_totals |>
  dplyr::left_join(
    paired_coverage_summary,
    by = c(
      "author_cell_type",
      "author_cell_subtype"
    )
  )

coverage_columns <- c(
  "n_paired_patients_with_any_cells",
  "n_paired_patients_with_cells_in_both",
  "n_paired_patients_with_min_cells_in_both"
)

for (column in coverage_columns) {
  annotation_review[[column]][
    is.na(annotation_review[[column]])
  ] <- 0L
}

annotation_review$eligible_as_separate_profile <- (
  annotation_review$
    n_paired_patients_with_min_cells_in_both >=
    min_paired_patients
)

annotation_review$suggested_review_action <- ifelse(
  annotation_review$eligible_as_separate_profile,
  "eligible candidate for separate pseudobulk category",
  paste0(
    "review for biologically coherent aggregation; fewer than ",
    min_paired_patients,
    " paired patients have at least ",
    min_cells,
    " cells in both conditions"
  )
)

# These fields are intentionally blank for manual annotation review.
annotation_review$proposed_pb_celltype <- NA_character_
annotation_review$include_in_primary_pseudobulk <- NA_character_
annotation_review$review_notes <- NA_character_

annotation_review <- annotation_review |>
  dplyr::arrange(
    author_cell_type,
    dplyr::desc(
      n_paired_patients_with_min_cells_in_both
    ),
    dplyr::desc(n_cells_total),
    author_cell_subtype
  )

write_csv_checked(
  annotation_review,
  file.path(
    results_dir,
    "GSE132465_annotation_mapping_review.csv"
  )
)

broad_type_coverage <- metadata |>
  dplyr::filter(is_paired_patient) |>
  dplyr::count(
    author_cell_type,
    patient_id,
    condition,
    name = "n_cells"
  ) |>
  dplyr::group_by(
    author_cell_type,
    patient_id
  ) |>
  dplyr::summarise(
    n_cells_reference = sum(
      n_cells[condition == reference_condition],
      na.rm = TRUE
    ),
    
    n_cells_contrast = sum(
      n_cells[condition == contrast_condition],
      na.rm = TRUE
    ),
    
    sufficient_cells_in_both = (
      n_cells_reference >= min_cells &
        n_cells_contrast >= min_cells
    ),
    
    .groups = "drop"
  ) |>
  dplyr::arrange(
    author_cell_type,
    patient_id
  )

write_csv_checked(
  broad_type_coverage,
  file.path(
    results_dir,
    "GSE132465_broad_celltype_paired_patient_coverage.csv"
  )
)

mapping_summary <- data.frame(
  dataset = config$accession,
  total_cells = nrow(metadata),
  author_broad_celltypes = dplyr::n_distinct(
    metadata$author_cell_type
  ),
  author_subtypes = dplyr::n_distinct(
    paste(
      metadata$author_cell_type,
      metadata$author_cell_subtype,
      sep = "::"
    )
  ),
  paired_patients = dplyr::n_distinct(
    metadata$patient_id[
      metadata$is_paired_patient
    ]
  ),
  min_cells_per_profile = min_cells,
  min_paired_patients = min_paired_patients,
  reference_condition = reference_condition,
  contrast_condition = contrast_condition,
  stringsAsFactors = FALSE
)

write_csv_checked(
  mapping_summary,
  file.path(
    results_dir,
    "GSE132465_annotation_mapping_summary.csv"
  )
)

write_session_info(
  file.path(
    logs_dir,
    "GSE132465_annotation_mapping_review_sessionInfo.txt"
  )
)

cat(
  "\nAnnotation mapping review completed.\n",
  "No Seurat object was modified or overwritten.\n",
  "No cell type was automatically merged or excluded.\n\n",
  "Primary review table:\n",
  file.path(
    results_dir,
    "GSE132465_annotation_mapping_review.csv"
  ),
  "\n",
  sep = ""
)

log_section(
  "GSE132465: annotation mapping review completed"
)
