source(file.path("scripts", "shared", "_load_project.R"))
assert_packages(c("data.table", "R.utils"))

counts_path <- configured_path(cfg$emtab12862$counts_file)
metadata_path <- configured_path(cfg$emtab12862$metadata_file)
processed_dir <- configured_path(cfg$emtab12862$processed_dir)
ensure_directory(processed_dir)

assert_file_exists(
  counts_path,
  "Run scripts/emtab12862/00_download.R from the repository root."
)
assert_file_exists(
  metadata_path,
  "Run scripts/emtab12862/00_download.R from the repository root."
)

inform("Citam E-MTAB-12862 SDRF metadata...")
metadata_raw <- data.table::fread(
  metadata_path,
  sep = "\t",
  header = TRUE,
  data.table = FALSE,
  check.names = FALSE,
  showProgress = FALSE
)
if (nrow(metadata_raw) != cfg$emtab12862$expected_total_samples) {
  abort(
    "E-MTAB-12862 SDRF ima ", nrow(metadata_raw),
    " redova; ocekivano je ", cfg$emtab12862$expected_total_samples, "."
  )
}

required_columns <- c(
  "Source Name",
  "Characteristics[individual]",
  "Characteristics[sampling site]",
  "Characteristics[sex]",
  "Characteristics[age]"
)
missing_columns <- setdiff(required_columns, names(metadata_raw))
if (length(missing_columns) > 0L) {
  abort("SDRF nema kolone: ", paste(missing_columns, collapse = ", "))
}

site_map <- c("normal tissue" = "normal", "neoplasm" = "tumor")
sampling_site <- metadata_raw[["Characteristics[sampling site]"]]
unexpected_sites <- setdiff(unique(sampling_site), names(site_map))
if (length(unexpected_sites) > 0L) {
  abort(
    "Neocekivane vrednosti Characteristics[sampling site]: ",
    paste(unexpected_sites, collapse = ", ")
  )
}

metadata_all <- data.frame(
  sample = metadata_raw[["Source Name"]],
  patient = metadata_raw[["Characteristics[individual]"]],
  group = unname(site_map[sampling_site]),
  sampling_site = sampling_site,
  sex = metadata_raw[["Characteristics[sex]"]],
  age = suppressWarnings(as.numeric(metadata_raw[["Characteristics[age]"]])),
  stringsAsFactors = FALSE
)

pair_table <- table(
  metadata_all$patient,
  factor(metadata_all$group, levels = c("normal", "tumor"))
)
paired_patients <- rownames(pair_table)[
  pair_table[, "normal"] == 1L & pair_table[, "tumor"] == 1L
]
metadata_paired <- metadata_all[
  metadata_all$patient %in% paired_patients,
  , drop = FALSE
]
metadata_paired <- validate_exact_pairs(
  metadata_paired,
  expected_pairs = cfg$emtab12862$expected_pairs,
  label = cfg$emtab12862$accession
)

header <- read_gzip_header(counts_path, sep = "\t")
if (header[1L] != "SYMBOL") {
  abort("Prva kolona E-MTAB-12862 count matrice mora biti SYMBOL.")
}
missing_in_matrix <- setdiff(metadata_paired$sample, header[-1L])
if (length(missing_in_matrix) > 0L) {
  abort(
    "U count matrici nedostaju paired uzorci: ",
    paste(utils::head(missing_in_matrix, 20L), collapse = ", ")
  )
}

inform("Citam samo 240 uparenih kolona iz velike count matrice...")
count_table <- data.table::fread(
  counts_path,
  sep = "\t",
  header = TRUE,
  select = c("SYMBOL", metadata_paired$sample),
  data.table = FALSE,
  check.names = FALSE,
  showProgress = TRUE
)
gene_ids <- count_table[["SYMBOL"]]
count_table[["SYMBOL"]] <- NULL
counts <- as.matrix(count_table)
rownames(counts) <- gene_ids
counts <- validate_count_matrix(counts, cfg$emtab12862$accession)

aligned <- align_counts_and_metadata(
  counts,
  metadata_paired,
  cfg$emtab12862$accession
)
counts <- aligned$counts
metadata_paired <- aligned$metadata

save_rds(counts, file.path(processed_dir, "counts_paired.rds"))
write_tsv(metadata_paired, file.path(processed_dir, "metadata_paired.tsv"))

summary_table <- data.frame(
  metric = c(
    "genes", "samples", "patients", "normal_samples", "tumor_samples",
    "minimum_library_size", "median_library_size", "maximum_library_size"
  ),
  value = c(
    nrow(counts),
    ncol(counts),
    nlevels(metadata_paired$patient),
    sum(metadata_paired$group == "normal"),
    sum(metadata_paired$group == "tumor"),
    min(colSums(counts)),
    stats::median(colSums(counts)),
    max(colSums(counts))
  )
)
write_tsv(summary_table, file.path(processed_dir, "import_summary.tsv"))
inform("E-MTAB-12862 import zavrsen: %d gena, %d uzoraka, %d parova.",
       nrow(counts), ncol(counts), nlevels(metadata_paired$patient))
