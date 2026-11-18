source(file.path("scripts", "shared", "_load_project.R"))
assert_packages(c("DESeq2", "AnnotationDbi", "org.Hs.eg.db"))

processed_dir <- configured_path(cfg$gse251845$processed_dir)
results_dir <- configured_path(cfg$gse251845$results_dir)
counts_file <- file.path(processed_dir, "counts_paired.rds")
metadata_file <- file.path(processed_dir, "metadata_paired.tsv")
assert_file_exists(counts_file, "Prvo pokreni scripts/gse251845/01_import.R.")
assert_file_exists(metadata_file, "Prvo pokreni scripts/gse251845/01_import.R.")

counts <- readRDS(counts_file)
metadata <- utils::read.delim(
  metadata_file,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("NA", "")
)
metadata <- validate_exact_pairs(
  metadata,
  cfg$gse251845$expected_pairs,
  cfg$gse251845$accession
)
aligned <- align_counts_and_metadata(counts, metadata, cfg$gse251845$accession)
counts <- aligned$counts
metadata <- aligned$metadata

inform("Mapiram Ensembl gene IDs na simbole pomocu org.Hs.eg.db...")
symbols <- annotate_ensembl_symbols(rownames(counts))
annotation <- data.frame(
  feature_id = rownames(counts),
  symbol = symbols,
  total_count = rowSums(counts),
  stringsAsFactors = FALSE
)

panel_symbols <- unique(unlist(lapply(
  cfg$reactome$panels,
  function(info) {
    read_reactome_panel(configured_path(info$file))$gene_symbol
  }
)))

# Very low-count filtering is transparent and intentionally permissive.
# Every mapped Reactome-panel feature is retained even below the threshold.
keep <- annotation$total_count >= cfg$thresholds$gse251845_min_total_count |
  (!is.na(annotation$symbol) & annotation$symbol %in% panel_symbols)
annotation$kept_for_deseq2 <- keep
write_tsv(annotation, file.path(processed_dir, "gene_annotation_and_filter.tsv"))
counts_filtered <- counts[keep, , drop = FALSE]

dds <- build_paired_dds(counts_filtered, metadata)
SummarizedExperiment::rowData(dds)$symbol <- symbols[keep]
inform("Pokrecem GSE251845 paired DESeq2: design = ~ patient + group...")
dds <- fit_paired_deseq2(dds, cfg$parallel_workers)
de <- extract_tumor_vs_normal(
  dds,
  cfg$thresholds$alpha,
  cfg$thresholds$absolute_log2fc
)
de$table$symbol <- symbols[match(de$table$feature_id, rownames(counts))]
de$table <- de$table[, c("feature_id", "symbol", setdiff(
  names(de$table), c("feature_id", "symbol")
))]

collapsed <- collapse_results_by_symbol(de$table)
save_rds(dds, file.path(processed_dir, "dds_paired.rds"))
save_rds(de$result_object, file.path(processed_dir, "result_object.rds"))
save_rds(de$table, file.path(processed_dir, "DE_all_features.rds"))
save_rds(collapsed$collapsed, file.path(processed_dir, "DE_by_symbol.rds"))
write_de_outputs(
  de$table,
  de$result_object,
  results_dir,
  cfg$thresholds$alpha,
  cfg$thresholds$absolute_log2fc
)
write_tsv(collapsed$collapsed, file.path(results_dir, "DE_by_symbol.tsv"))
write_tsv(
  collapsed$duplicate_rows,
  file.path(results_dir, "DE_duplicate_symbol_features_not_selected.tsv")
)
write_tsv(
  data.frame(
    metric = c(
      "features_input", "features_kept_for_DESeq2", "mapped_symbols",
      "unique_symbols_after_highest_baseMean_rule"
    ),
    value = c(
      nrow(counts), sum(keep), sum(!is.na(symbols)), nrow(collapsed$collapsed)
    )
  ),
  file.path(results_dir, "filter_and_annotation_summary.tsv")
)
write_tsv(
  data.frame(coefficient = DESeq2::resultsNames(dds)),
  file.path(results_dir, "DESeq2_coefficients.tsv")
)
write_session_info(file.path(results_dir, "sessionInfo_DESeq2.txt"))
inform("GSE251845 paired DESeq2 is completed.")
