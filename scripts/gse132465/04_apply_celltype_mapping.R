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

processed_dir <- resolve_project_path(
  config$processed_dir,
  root
)

for (directory in c(
  results_dir,
  logs_dir,
  processed_dir,
  file.path(root, "metadata")
)) {
  dir.create(
    directory,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

if (is.null(config$files$paired_annotated)) {
  stop(
    "Add config$files$paired_annotated to config/gse132465.R ",
    "before running this script."
  )
}

input_path <- resolve_project_path(
  config$files$seurat_raw,
  root
)

output_path <- resolve_project_path(
  config$files$paired_annotated,
  root
)

assert_files_exist(
  input_path,
  "GSE132465 author-filtered Seurat object"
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

assert_metadata_columns(
  gse132465,
  c(
    "patient_id",
    "condition",
    "sample_id",
    "author_cell_type",
    "author_cell_subtype",
    "is_paired_patient"
  )
)

SeuratObject::DefaultAssay(gse132465) <- "RNA"

if (!"counts" %in%
    SeuratObject::Layers(gse132465[["RNA"]])) {
  stop(
    "The RNA assay does not contain a raw-count layer"
  )
}

log_section(
  "GSE132465: define reviewed pseudobulk cell-type mapping"
)

celltype_mapping <- data.frame(
  author_cell_type = c(
    rep("B cells", 4),
    rep("Epithelial cells", 9),
    "Mast cells",
    rep("Myeloids", 5),
    rep("Stromal cells", 11),
    rep("T cells", 8)
  ),
  
  author_cell_subtype = c(
    # B lineage
    "CD19+CD20+ B",
    "IgA+ Plasma",
    "IgG+ Plasma",
    "Unknown",
    
    # Epithelial lineage
    "CMS1",
    "CMS2",
    "CMS3",
    "CMS4",
    "Stem-like/TA",
    "Mature Enterocytes type 1",
    "Mature Enterocytes type 2",
    "Intermediate",
    "Goblet cells",
    
    # Mast cells
    "Mast cells",
    
    # Myeloid lineage
    "SPP1+",
    "Pro-inflammatory",
    "Proliferating",
    "cDC",
    "Unknown",
    
    # Stromal lineage
    "Tip-like ECs",
    "Stalk-like ECs",
    "Lymphatic ECs",
    "Proliferative ECs",
    "Myofibroblasts",
    "Stromal 1",
    "Stromal 2",
    "Stromal 3",
    "Pericytes",
    "Smooth muscle cells",
    "Enteric glial cells",
    
    # T and NK lineage
    "CD4+ T cells",
    "Regulatory T cells",
    "T follicular helper cells",
    "T helper 17 cells",
    "CD8+ T cells",
    "NK cells",
    "gamma delta T cells",
    "Unknown"
  ),
  
  pb_celltype = c(
    # B lineage
    "B_cell",
    "Plasma_cell",
    "Plasma_cell",
    "Other_uncertain",
    
    # Epithelial lineage
    rep("Epithelial", 9),
    
    # Mast cells
    "Mast_cell",
    
    # Myeloid lineage
    "Macrophage",
    "Macrophage",
    "Macrophage",
    "Dendritic",
    "Other_uncertain",
    
    # Stromal lineage
    "Endothelial",
    "Endothelial",
    "Endothelial",
    "Endothelial",
    "Fibroblast_stromal",
    "Fibroblast_stromal",
    "Fibroblast_stromal",
    "Fibroblast_stromal",
    "Pericyte_SMC_stromal",
    "Pericyte_SMC_stromal",
    "Enteric_glia",
    
    # T and NK lineage
    "CD4_T_cell",
    "CD4_T_cell",
    "CD4_T_cell",
    "CD4_T_cell",
    "Cytotoxic_T_NK",
    "Cytotoxic_T_NK",
    "Cytotoxic_T_NK",
    "Other_uncertain"
  ),
  
  stringsAsFactors = FALSE
)

celltype_mapping$include_as_candidate <- (
  celltype_mapping$pb_celltype !=
    "Other_uncertain"
)

celltype_mapping$mapping_basis <- dplyr::case_when(
  celltype_mapping$pb_celltype == "Epithelial" ~
    paste(
      "Normal differentiation states and tumor CMS states are pooled",
      "for compartment-level tumor-normal comparison."
    ),
  
  celltype_mapping$pb_celltype == "B_cell" ~
    "Conventional CD19/CD20-positive B-cell compartment.",
  
  celltype_mapping$pb_celltype == "Plasma_cell" ~
    paste(
      "IgA-positive and IgG-positive plasma cells are pooled;",
      "author isotype labels remain available in metadata."
    ),
  
  celltype_mapping$pb_celltype == "Macrophage" ~
    paste(
      "SPP1-positive, pro-inflammatory, and proliferating",
      "macrophage states are pooled."
    ),
  
  celltype_mapping$pb_celltype == "Dendritic" ~
    "Author-defined conventional dendritic cells.",
  
  celltype_mapping$pb_celltype == "Endothelial" ~
    paste(
      "Tip-like, stalk-like, lymphatic, and proliferative",
      "endothelial states are pooled."
    ),
  
  celltype_mapping$pb_celltype == "Fibroblast_stromal" ~
    paste(
      "Myofibroblast and Stromal 1-3 states are pooled",
      "as the fibroblast compartment."
    ),
  
  celltype_mapping$pb_celltype ==
    "Pericyte_SMC_stromal" ~
    "Pericytes and smooth-muscle cells are pooled.",
  
  celltype_mapping$pb_celltype == "Enteric_glia" ~
    "Author-defined enteric glial cells.",
  
  celltype_mapping$pb_celltype == "CD4_T_cell" ~
    paste(
      "Conventional CD4, regulatory, follicular-helper,",
      "and TH17 states are pooled as the CD4 compartment."
    ),
  
  celltype_mapping$pb_celltype ==
    "Cytotoxic_T_NK" ~
    paste(
      "CD8 T, NK, and gamma-delta T cells are pooled",
      "as the cytotoxic lymphoid compartment."
    ),
  
  celltype_mapping$pb_celltype == "Mast_cell" ~
    "Author-defined mast cells.",
  
  TRUE ~
    "Ambiguous author subtype retained in the object but excluded from primary pseudobulk."
)

mapping_key <- paste(
  celltype_mapping$author_cell_type,
  celltype_mapping$author_cell_subtype,
  sep = ":::"
)

if (anyDuplicated(mapping_key)) {
  stop(
    "The reviewed cell-type mapping contains duplicated keys"
  )
}

metadata <- gse132465[[]]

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

observed_mapping <- unique(
  metadata[, c(
    "author_cell_type",
    "author_cell_subtype"
  )]
)

observed_key <- paste(
  observed_mapping$author_cell_type,
  observed_mapping$author_cell_subtype,
  sep = ":::"
)

unmapped_observed <- setdiff(
  observed_key,
  mapping_key
)

unused_mapping <- setdiff(
  mapping_key,
  observed_key
)

if (length(unmapped_observed) > 0L) {
  stop(
    "Observed author subtype(s) are missing from the mapping:\n",
    paste(
      unmapped_observed,
      collapse = "\n"
    )
  )
}

if (length(unused_mapping) > 0L) {
  stop(
    "Mapping contains subtype(s) absent from the object:\n",
    paste(
      unused_mapping,
      collapse = "\n"
    )
  )
}

write_csv_checked(
  celltype_mapping,
  file.path(
    root,
    "metadata",
    "GSE132465_pseudobulk_celltype_map.csv"
  )
)

log_section(
  "GSE132465: apply harmonized cell-type mapping"
)

cell_key <- paste(
  metadata$author_cell_type,
  metadata$author_cell_subtype,
  sep = ":::"
)

mapping_index <- match(
  cell_key,
  mapping_key
)

if (anyNA(mapping_index)) {
  stop(
    "At least one cell could not be assigned to the reviewed mapping"
  )
}

gse132465$pb_celltype <- (
  celltype_mapping$pb_celltype[mapping_index]
)

gse132465$pb_mapping_include <- (
  celltype_mapping$include_as_candidate[mapping_index]
)

assert_no_missing_values(
  gse132465[[]],
  c(
    "pb_celltype",
    "pb_mapping_include"
  ),
  "harmonized GSE132465 metadata"
)

log_section(
  "GSE132465: retain the ten paired patients"
)

paired_patients <- config$expected$paired_patients

observed_paired_patients <- sort(
  unique(
    as.character(
      gse132465$patient_id[
        gse132465$is_paired_patient
      ]
    )
  )
)

if (!setequal(
  paired_patients,
  observed_paired_patients
)) {
  stop(
    "Configured paired patients do not match the object.\n",
    "Configured: ",
    paste(paired_patients, collapse = ", "),
    "\nObserved: ",
    paste(observed_paired_patients, collapse = ", ")
  )
}

cells_keep <- colnames(gse132465)[
  as.character(gse132465$patient_id) %in%
    paired_patients
]

if (length(cells_keep) == 0L) {
  stop("No cells belong to the configured paired patients")
}

gse132465_paired <- subset(
  gse132465,
  cells = cells_keep
)

rm(gse132465)
gc()

gse132465_paired$patient_id <- factor(
  as.character(gse132465_paired$patient_id),
  levels = paired_patients
)

gse132465_paired$condition <- factor(
  as.character(gse132465_paired$condition),
  levels = c(
    config$pseudobulk$reference_condition,
    config$pseudobulk$contrast_condition
  )
)

pair_table <- table(
  gse132465_paired$patient_id,
  gse132465_paired$condition
)

if (any(pair_table == 0L)) {
  missing_pairs <- which(
    pair_table == 0L,
    arr.ind = TRUE
  )
  
  missing_labels <- apply(
    missing_pairs,
    1,
    function(index) {
      paste(
        rownames(pair_table)[index[1]],
        colnames(pair_table)[index[2]],
        sep = " / "
      )
    }
  )
  
  stop(
    "At least one required patient-condition profile has no cells:\n",
    paste(missing_labels, collapse = "\n")
  )
}

pair_counts <- as.data.frame(
  pair_table,
  stringsAsFactors = FALSE
)

names(pair_counts) <- c(
  "patient_id",
  "condition",
  "n_cells"
)

write_csv_checked(
  pair_counts,
  file.path(
    results_dir,
    "GSE132465_paired_cell_counts.csv"
  )
)

log_section(
  "GSE132465: evaluate harmonized pseudobulk coverage"
)

paired_metadata <- gse132465_paired[[]]

profile_counts <- paired_metadata |>
  dplyr::count(
    patient_id,
    condition,
    pb_celltype,
    pb_mapping_include,
    name = "n_cells"
  ) |>
  dplyr::arrange(
    pb_celltype,
    patient_id,
    condition
  )

write_csv_checked(
  profile_counts,
  file.path(
    results_dir,
    "GSE132465_harmonized_celltype_profile_counts.csv"
  )
)

pair_coverage <- profile_counts |>
  dplyr::group_by(
    pb_celltype,
    patient_id
  ) |>
  dplyr::summarise(
    n_cells_reference = sum(
      n_cells[
        condition ==
          config$pseudobulk$reference_condition
      ],
      na.rm = TRUE
    ),
    
    n_cells_contrast = sum(
      n_cells[
        condition ==
          config$pseudobulk$contrast_condition
      ],
      na.rm = TRUE
    ),
    
    cells_in_both_conditions = (
      n_cells_reference > 0L &
        n_cells_contrast > 0L
    ),
    
    sufficient_cells_in_both = (
      n_cells_reference >=
        config$pseudobulk$min_cells_per_profile &
        n_cells_contrast >=
        config$pseudobulk$min_cells_per_profile
    ),
    
    .groups = "drop"
  ) |>
  dplyr::arrange(
    pb_celltype,
    patient_id
  )

write_csv_checked(
  pair_coverage,
  file.path(
    results_dir,
    "GSE132465_harmonized_celltype_pair_coverage.csv"
  )
)

coverage_summary <- pair_coverage |>
  dplyr::group_by(pb_celltype) |>
  dplyr::summarise(
    n_paired_patients_with_any_cells =
      dplyr::n_distinct(patient_id),
    
    n_paired_patients_with_cells_in_both =
      sum(cells_in_both_conditions),
    
    n_paired_patients_with_min_cells_in_both =
      sum(sufficient_cells_in_both),
    
    .groups = "drop"
  )

candidate_status <- profile_counts |>
  dplyr::group_by(pb_celltype) |>
  dplyr::summarise(
    mapping_candidate = any(pb_mapping_include),
    .groups = "drop"
  )

coverage_summary <- coverage_summary |>
  dplyr::left_join(
    candidate_status,
    by = "pb_celltype"
  )

coverage_summary$eligible_for_primary_pseudobulk <- (
  coverage_summary$mapping_candidate &
    coverage_summary$pb_celltype !=
    "Other_uncertain" &
    coverage_summary$
    n_paired_patients_with_min_cells_in_both >=
    config$pseudobulk$min_paired_patients
)

coverage_summary <- coverage_summary |>
  dplyr::arrange(
    dplyr::desc(
      eligible_for_primary_pseudobulk
    ),
    dplyr::desc(
      n_paired_patients_with_min_cells_in_both
    ),
    pb_celltype
  )

write_csv_checked(
  coverage_summary,
  file.path(
    results_dir,
    "GSE132465_harmonized_celltype_coverage_summary.csv"
  )
)

eligible_celltypes <- coverage_summary$pb_celltype[
  coverage_summary$eligible_for_primary_pseudobulk
]

gse132465_paired$pb_primary_eligible <- (
  gse132465_paired$pb_celltype %in%
    eligible_celltypes
)

assert_no_missing_values(
  gse132465_paired[[]],
  c(
    "pb_celltype",
    "pb_mapping_include",
    "pb_primary_eligible"
  ),
  "paired harmonized GSE132465 metadata"
)

celltype_counts <- gse132465_paired[[]] |>
  dplyr::count(
    condition,
    pb_celltype,
    pb_mapping_include,
    pb_primary_eligible,
    name = "n_cells"
  ) |>
  dplyr::arrange(
    pb_celltype,
    condition
  )

write_csv_checked(
  celltype_counts,
  file.path(
    results_dir,
    "GSE132465_paired_harmonized_celltype_counts.csv"
  )
)

log_section(
  "GSE132465: validate and save paired annotated object"
)

if (!setequal(
  unique(as.character(
    gse132465_paired$patient_id
  )),
  paired_patients
)) {
  stop(
    "Paired object does not contain exactly the ten configured patients"
  )
}

if (!all(
  colnames(gse132465_paired) %in%
  cells_keep
)) {
  stop(
    "Paired object contains cells outside the selected paired patients"
  )
}

paired_validity <- methods::validObject(
  gse132465_paired,
  test = TRUE
)

if (!isTRUE(paired_validity)) {
  stop(
    "Invalid paired Seurat object:\n",
    paste(paired_validity, collapse = "\n")
  )
}

dir.create(
  dirname(output_path),
  recursive = TRUE,
  showWarnings = FALSE
)

save_rds_checked(
  gse132465_paired,
  output_path
)

write_session_info(
  file.path(
    logs_dir,
    "GSE132465_celltype_mapping_sessionInfo.txt"
  )
)

cat(
  "\nGSE132465 paired annotated object completed.\n",
  "Paired patients: ",
  paste(paired_patients, collapse = ", "),
  "\nCells retained: ",
  format(ncol(gse132465_paired), big.mark = ","),
  "\nEligible primary pseudobulk cell types: ",
  if (length(eligible_celltypes) > 0L) {
    paste(eligible_celltypes, collapse = ", ")
  } else {
    "none"
  },
  "\nSaved object:\n",
  output_path,
  "\n",
  sep = ""
)

log_section(
  "GSE132465: cell-type mapping completed"
)