source(file.path("scripts", "shared", "_load_project.R"))

processed_dir <- configured_path(cfg$emtab12862$processed_dir)
qc_dir <- file.path(configured_path(cfg$emtab12862$results_dir), "qc")
dds_file <- file.path(processed_dir, "dds_paired.rds")
result_file <- file.path(processed_dir, "result_object.rds")
table_file <- file.path(processed_dir, "DE_all_genes.rds")

assert_file_exists(dds_file, "Prvo pokreni scripts/emtab12862/02_deseq2.R.")
assert_file_exists(result_file, "Prvo pokreni scripts/emtab12862/02_deseq2.R.")
assert_file_exists(table_file, "Prvo pokreni scripts/emtab12862/02_deseq2.R.")

dds <- readRDS(dds_file)
result_object <- readRDS(result_file)
result_table <- readRDS(table_file)
run_standard_qc(
  dds,
  result_object,
  result_table,
  output_dir = qc_dir,
  vst_file = file.path(processed_dir, "vst_blind.rds")
)
inform("E-MTAB-12862 QC figures are saved in results/E-MTAB-12862/qc.")
