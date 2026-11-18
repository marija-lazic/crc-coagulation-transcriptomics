source(file.path("scripts", "shared", "_load_project.R"))
assert_packages("DESeq2")

processed_dir <- configured_path(cfg$emtab12862$processed_dir)
results_dir <- configured_path(cfg$emtab12862$results_dir)
counts_file <- file.path(processed_dir, "counts_paired.rds")
metadata_file <- file.path(processed_dir, "metadata_paired.tsv")
assert_file_exists(counts_file, "Prvo pokreni scripts/emtab12862/01_import.R.")
assert_file_exists(metadata_file, "Prvo pokreni scripts/emtab12862/01_import.R.")

counts <- readRDS(counts_file)
metadata <- utils::read.delim(
  metadata_file,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
metadata <- validate_exact_pairs(
  metadata,
  cfg$emtab12862$expected_pairs,
  cfg$emtab12862$accession
)
aligned <- align_counts_and_metadata(counts, metadata, cfg$emtab12862$accession)

# No arbitrary gene prefilter is used here: this keeps the primary reanalysis
# as close as possible to the full original symbol-count analysis. DESeq2 still
# performs its standard independent filtering when results() is called.
dds <- build_paired_dds(aligned$counts, aligned$metadata)
inform("Starting paired DESeq2: design = ~ patient + group...")
dds <- fit_paired_deseq2(dds, cfg$parallel_workers)
de <- extract_tumor_vs_normal(
  dds,
  alpha = cfg$thresholds$alpha,
  absolute_log2fc = cfg$thresholds$absolute_log2fc
)
de$table$symbol <- de$table$feature_id
de$table <- de$table[, c("feature_id", "symbol", setdiff(
  names(de$table), c("feature_id", "symbol")
))]

save_rds(dds, file.path(processed_dir, "dds_paired.rds"))
save_rds(de$result_object, file.path(processed_dir, "result_object.rds"))
save_rds(de$table, file.path(processed_dir, "DE_all_genes.rds"))
write_de_outputs(
  de$table,
  de$result_object,
  results_dir,
  cfg$thresholds$alpha,
  cfg$thresholds$absolute_log2fc
)
write_tsv(
  data.frame(coefficient = DESeq2::resultsNames(dds)),
  file.path(results_dir, "DESeq2_coefficients.tsv")
)
write_session_info(file.path(results_dir, "sessionInfo_DESeq2.txt"))
inform("E-MTAB-12862 paired DESeq2 is completed")
