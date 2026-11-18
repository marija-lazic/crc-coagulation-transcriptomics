source(file.path("scripts", "shared", "_load_project.R"))
assert_packages(c("data.table", "R.utils"))

counts_path <- configured_path(cfg$gse251845$preferred_counts_file)
metadata_path <- configured_path(cfg$gse251845$bundled_metadata_file)
processed_dir <- configured_path(cfg$gse251845$processed_dir)
raw_dir <- dirname(counts_path)
ensure_directory(processed_dir)
assert_file_exists(metadata_path)

metadata <- utils::read.delim(
  metadata_path,
  sep = "\t",
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  na.strings = c("NA", "")
)
metadata$sample <- metadata$sample_title
metadata <- validate_exact_pairs(
  metadata,
  cfg$gse251845$expected_pairs,
  cfg$gse251845$accession
)

if (!file.exists(counts_path)) {
  ncbi_files <- list.files(
    raw_dir,
    pattern = cfg$gse251845$ncbi_counts_pattern,
    full.names = TRUE,
    ignore.case = TRUE
  )
  if (length(ncbi_files) > 0L) {
    ncbi_path <- ncbi_files[1L]
    if (grepl("\\.gz$", ncbi_path, ignore.case = TRUE)) {
      ncbi_samples <- read_gzip_header(ncbi_path, sep = "\t")[-1L]
    } else {
      ncbi_samples <- strsplit(
        readLines(ncbi_path, n = 1L, warn = FALSE),
        "\t",
        fixed = TRUE
      )[[1L]][-1L]
    }
    included <- metadata[metadata$geo_accession %in% ncbi_samples, , drop = FALSE]
    tab <- table(
      included$patient,
      factor(included$group, levels = c("normal", "tumor"))
    )
    complete_pairs <- sum(tab[, "normal"] == 1L & tab[, "tumor"] == 1L)
    abort(
      "Pronadjen je NCBI-generated fajl ", basename(ncbi_path),
      " sa ", length(ncbi_samples), " uzoraka i samo ", complete_pairs,
      " kompletnih parova. Za planiranu analizu 22 para koristi ",
      "GSE251845_htseq_raw_counts.csv.gz. Pokreni ",
      "scripts/gse251845/00_download_counts.R."
    )
  }
  abort(
    "Nedostaje ", counts_path,
    ". Pokreni scripts/gse251845/00_download_counts.R."
  )
}

inform("Citam autorsku GSE251845 HTSeq count matricu...")
count_table <- data.table::fread(
  counts_path,
  sep = ",",
  header = TRUE,
  data.table = FALSE,
  check.names = FALSE,
  showProgress = TRUE
)
feature_ids <- count_table[[1L]]
count_table[[1L]] <- NULL

normalize_sample_title <- function(x) {
  x <- sub("_htseq\\.out(\\.txt)?$", "", x, ignore.case = TRUE)
  valid <- grepl("^[0-9]+[CN]$", x, ignore.case = TRUE)
  if (any(!valid)) {
    abort(
      "Neocekivana imena count kolona: ",
      paste(utils::head(x[!valid], 20L), collapse = ", ")
    )
  }
  patient <- sub("[CN]$", "", x, ignore.case = TRUE)
  suffix <- toupper(sub("^.*([CN])$", "\\1", x, ignore.case = TRUE))
  paste0(patient, suffix)
}

clean_names <- normalize_sample_title(names(count_table))
if (anyDuplicated(clean_names)) {
  abort("Normalizovana GSE251845 sample imena nisu jedinstvena.")
}
names(count_table) <- clean_names

is_htseq_summary <- grepl("^__", feature_ids)
removed_summary <- data.frame(feature_id = feature_ids[is_htseq_summary])
write_tsv(
  removed_summary,
  file.path(processed_dir, "removed_HTSeq_summary_rows.tsv")
)
feature_ids <- feature_ids[!is_htseq_summary]
count_table <- count_table[!is_htseq_summary, , drop = FALSE]

counts <- as.matrix(count_table)
rownames(counts) <- feature_ids
counts <- validate_count_matrix(counts, cfg$gse251845$accession)
if (ncol(counts) != cfg$gse251845$expected_samples) {
  abort(
    "Autorska GSE251845 matrica ima ", ncol(counts),
    " uzoraka; ocekivano je ", cfg$gse251845$expected_samples, "."
  )
}

aligned <- align_counts_and_metadata(counts, metadata, cfg$gse251845$accession)
counts <- aligned$counts
metadata <- aligned$metadata
save_rds(counts, file.path(processed_dir, "counts_paired.rds"))
write_tsv(metadata, file.path(processed_dir, "metadata_paired.tsv"))

summary_table <- data.frame(
  metric = c(
    "genes_after_removing_HTSeq_summary_rows", "samples", "patients",
    "normal_samples", "tumor_samples", "minimum_library_size",
    "median_library_size", "maximum_library_size"
  ),
  value = c(
    nrow(counts), ncol(counts), nlevels(metadata$patient),
    sum(metadata$group == "normal"), sum(metadata$group == "tumor"),
    min(colSums(counts)), stats::median(colSums(counts)), max(colSums(counts))
  )
)
write_tsv(summary_table, file.path(processed_dir, "import_summary.tsv"))
inform("GSE251845 import completed: %d genes, %d samples, %d pairs.",
       nrow(counts), ncol(counts), nlevels(metadata$patient))
