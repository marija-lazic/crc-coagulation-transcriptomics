# Shared bootstrap. Do not run from inside the scripts directory.
project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
config_file <- file.path(project_root, "config", "analysis_config.R")

if (!file.exists(config_file)) {
  stop(
    paste0(
      "Could not find config/analysis_config.R.\n",
      "Run from the repository root containing CRC_publication.Rproj. ",
      "\nCurrent working directory: ", project_root
    ),
    call. = FALSE
  )
}

source(config_file)
source(file.path(cfg$project_root, "R", "utils.R"))
source(file.path(cfg$project_root, "R", "deseq_helpers.R"))
source(file.path(cfg$project_root, "R", "plot_helpers.R"))
source(file.path(cfg$project_root, "R", "panel_helpers.R"))
