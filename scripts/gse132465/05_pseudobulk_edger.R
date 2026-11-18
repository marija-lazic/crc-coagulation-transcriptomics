source(file.path("R", "project_utils.R"))
source(file.path("R", "pseudobulk_utils.R"))

root <- find_project_root()
config <- read_project_config("gse132465", root)
ensure_project_directories(root)

require_packages(c(
  "Seurat",
  "SeuratObject",
  "Matrix",
  "edgeR"
))

processed_dir <- resolve_project_path(
  config$processed_dir,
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
  config$files$paired_annotated,
  root
)

assert_files_exist(
  input_path,
  "GSE132465 paired annotated Seurat object"
)

log_section(
  "GSE132465: load paired annotated Seurat object"
)

gse132465 <- readRDS(input_path)

assert_metadata_columns(
  gse132465,
  c(
    "patient_id",
    "condition",
    "pb_celltype",
    "pb_mapping_include",
    "pb_primary_eligible"
  )
)

if (!isTRUE(methods::validObject(
  gse132465,
  test = TRUE
))) {
  stop("The paired annotated Seurat object is invalid")
}

cell_metadata <- gse132465[[]]

cells_keep <- rownames(cell_metadata)[
  cell_metadata$pb_mapping_include %in% TRUE &
    cell_metadata$pb_primary_eligible %in% TRUE
]

if (length(cells_keep) == 0L) {
  stop(
    "No cells are marked as eligible for primary pseudobulk analysis"
  )
}

gse132465_pb <- subset(
  gse132465,
  cells = cells_keep
)

rm(gse132465, cell_metadata, cells_keep)
gc()

expected_primary_celltypes <- c(
  "CD4_T_cell",
  "Cytotoxic_T_NK",
  "B_cell",
  "Epithelial",
  "Fibroblast_stromal",
  "Plasma_cell",
  "Endothelial",
  "Macrophage"
)

observed_primary_celltypes <- sort(
  unique(
    as.character(gse132465_pb$pb_celltype)
  )
)

if (!setequal(
  observed_primary_celltypes,
  expected_primary_celltypes
)) {
  stop(
    paste0(
      "Unexpected set of primary pseudobulk cell types.\n",
      "Expected: ",
      paste(
        sort(expected_primary_celltypes),
        collapse = ", "
      ),
      "\nObserved: ",
      paste(
        observed_primary_celltypes,
        collapse = ", "
      )
    )
  )
}

observed_patients <- sort(
  unique(
    as.character(gse132465_pb$patient_id)
  )
)

if (!setequal(
  observed_patients,
  config$expected$paired_patients
)) {
  stop(
    paste0(
      "The object does not contain exactly the configured paired patients.\n",
      "Observed: ",
      paste(observed_patients, collapse = ", ")
    )
  )
}

conditions_present <- sort(
  unique(
    as.character(gse132465_pb$condition)
  )
)

expected_conditions <- sort(
  c(
    config$pseudobulk$reference_condition,
    config$pseudobulk$contrast_condition
  )
)

if (!setequal(
  conditions_present,
  expected_conditions
)) {
  stop(
    paste0(
      "Unexpected condition labels.\n",
      "Expected: ",
      paste(expected_conditions, collapse = ", "),
      "\nObserved: ",
      paste(conditions_present, collapse = ", ")
    )
  )
}

cat(
  "\nPrimary pseudobulk cell types:\n",
  paste(
    paste0("- ", observed_primary_celltypes),
    collapse = "\n"
  ),
  "\n",
  sep = ""
)

cat(
  "\nCells retained for primary pseudobulk: ",
  format(
    ncol(gse132465_pb),
    big.mark = ","
  ),
  "\n",
  sep = ""
)

log_section(
  paste0(
    "GSE132465: aggregate raw RNA counts by ",
    "patient, condition, and cell type"
  )
)

SeuratObject::DefaultAssay(gse132465_pb) <- "RNA"

pseudobulk <- aggregate_counts_to_pseudobulk(
  gse132465_pb,
  group_columns = c(
    "patient_id",
    "condition",
    "pb_celltype"
  ),
  assay = "RNA"
)

required_pb_columns <- c(
  "pb_id",
  "patient_id",
  "condition",
  "pb_celltype",
  "n_cells"
)

missing_pb_columns <- setdiff(
  required_pb_columns,
  colnames(pseudobulk$metadata)
)

if (length(missing_pb_columns) > 0L) {
  stop(
    "Pseudobulk metadata lacks column(s): ",
    paste(
      missing_pb_columns,
      collapse = ", "
    )
  )
}

if (!identical(
  pseudobulk$metadata$pb_id,
  colnames(pseudobulk$counts)
)) {
  stop(
    "Pseudobulk count columns and metadata rows are misaligned"
  )
}

if (anyNA(pseudobulk$counts@x) ||
    any(pseudobulk$counts@x < 0)) {
  stop(
    "Pseudobulk count matrix contains invalid values"
  )
}

pseudobulk_path <- resolve_project_path(
  config$files$pseudobulk,
  root
)

save_rds_checked(
  pseudobulk,
  pseudobulk_path
)

write_csv_checked(
  pseudobulk$metadata,
  file.path(
    results_dir,
    "GSE132465_pseudobulk_metadata.csv"
  )
)

log_section(
  paste0(
    "GSE132465: paired cell-type-specific edgeR ",
    "Tumor versus Normal"
  )
)

de <- run_edger_all_celltypes(
  pseudobulk_counts = pseudobulk$counts,
  pseudobulk_metadata = pseudobulk$metadata,
  reference_condition =
    config$pseudobulk$reference_condition,
  contrast_condition =
    config$pseudobulk$contrast_condition,
  min_cells_per_profile =
    config$pseudobulk$min_cells_per_profile,
  min_paired_patients =
    config$pseudobulk$min_paired_patients
)

if (!is.data.frame(de$diagnostics)) {
  stop(
    "run_edger_all_celltypes() did not return a diagnostics table"
  )
}

if (!is.data.frame(de$results)) {
  stop(
    "run_edger_all_celltypes() did not return a results table"
  )
}

if (nrow(de$results) > 0L &&
    all(c("celltype", "FDR") %in% colnames(de$results))) {
  de$results <- de$results[
    order(
      de$results$celltype,
      de$results$FDR
    ),
    ,
    drop = FALSE
  ]
}

write_csv_checked(
  de$diagnostics,
  file.path(
    results_dir,
    "GSE132465_paired_pseudobulk_diagnostics.csv"
  )
)

write_csv_checked(
  de$results,
  file.path(
    results_dir,
    "GSE132465_paired_pseudobulk_all_genes.csv"
  )
)

if (nrow(de$results) > 0L &&
    "FDR" %in% colnames(de$results)) {
  significant_results <- de$results[
    !is.na(de$results$FDR) &
      de$results$FDR < 0.05,
    ,
    drop = FALSE
  ]
  
  if (nrow(significant_results) > 0L &&
      all(c("celltype", "FDR") %in%
          colnames(significant_results))) {
    significant_results <- significant_results[
      order(
        significant_results$celltype,
        significant_results$FDR
      ),
      ,
      drop = FALSE
    ]
  }
  
  write_csv_checked(
    significant_results,
    file.path(
      results_dir,
      paste0(
        "GSE132465_paired_pseudobulk_",
        "genomewide_FDR05.csv"
      )
    )
  )
}

edgeR_rds_path <- file.path(
  processed_dir,
  "GSE132465_paired_pseudobulk_edgeR.rds"
)

save_rds_checked(
  de,
  edgeR_rds_path
)

write_session_info(
  file.path(
    logs_dir,
    "GSE132465_pseudobulk_edgeR_sessionInfo.txt"
  )
)

cat(
  "\nPseudobulk settings:\n",
  "- minimum cells per patient-condition-cell-type profile: ",
  config$pseudobulk$min_cells_per_profile,
  "\n- minimum valid paired patients per cell type: ",
  config$pseudobulk$min_paired_patients,
  "\n- reference condition: ",
  config$pseudobulk$reference_condition,
  "\n- contrast condition: ",
  config$pseudobulk$contrast_condition,
  "\n",
  sep = ""
)

cat(
  "\nSaved pseudobulk object:\n",
  pseudobulk_path,
  "\n",
  sep = ""
)

cat(
  "\nSaved edgeR object:\n",
  edgeR_rds_path,
  "\n",
  sep = ""
)

log_section(
  "GSE132465: paired pseudobulk edgeR completed"
)