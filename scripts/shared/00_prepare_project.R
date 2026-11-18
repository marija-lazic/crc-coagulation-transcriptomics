source(file.path("scripts", "shared", "_load_project.R"))

directories <- c(
  file.path("data", "raw", "E-MTAB-12862"),
  file.path("data", "raw", "E-MTAB-12862", "optional_ensembl_input"),
  file.path("data", "raw", "GSE251845"),
  file.path("data", "processed", "E-MTAB-12862"),
  file.path("data", "processed", "GSE251845"),
  file.path("results", "E-MTAB-12862", "qc"),
  file.path("results", "E-MTAB-12862", "reactome"),
  file.path("results", "GSE251845", "qc"),
  file.path("results", "GSE251845", "reactome"),
  file.path("results", "cross_cohort")
)

invisible(lapply(project_path(directories), ensure_directory))

message(
  "Project directories are ready. ",
  "No existing files were moved or deleted."
)