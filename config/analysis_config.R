# Central configuration for the paired bulk RNA-seq analyses.
# Run every script from the directory that contains CRC_publication.Rproj.

cfg <- list(
  project_root = normalizePath(getwd(), winslash = "/", mustWork = TRUE),
  parallel_workers = 12L,
  thresholds = list(
    alpha = 0.05,
    absolute_log2fc = 1,
    gse251845_min_total_count = 10L,
    panel_heatmap_max_genes = 30L,
    panel_expression_max_genes = 12L
  ),
  emtab12862 = list(
    accession = "E-MTAB-12862",
    expected_total_samples = 1183L,
    expected_pairs = 120L,
    counts_file = file.path(
      "data", "raw", "E-MTAB-12862",
      "CRC.SW.mRNA.symbol.count.txt.gz"
    ),
    metadata_file = file.path(
      "data", "raw", "E-MTAB-12862",
      "E-MTAB-12862.sdrf.txt"
    ),
    processed_dir = file.path("data", "processed", "E-MTAB-12862"),
    results_dir = file.path("results", "E-MTAB-12862")
  ),
  gse251845 = list(
    accession = "GSE251845",
    expected_samples = 44L,
    expected_pairs = 22L,
    preferred_counts_file = file.path(
      "data", "raw", "GSE251845",
      "GSE251845_htseq_raw_counts.csv.gz"
    ),
    geo_soft_file = file.path(
      "data", "raw", "GSE251845",
      "GSE251845_family.soft.gz"
    ),
    bundled_metadata_file = file.path(
      "config", "GSE251845_sample_metadata.tsv"
    ),
    ncbi_counts_pattern =
      "^GSE251845_raw_counts_GRCh38\\.p13_NCBI\\.tsv(\\.gz)?$",
    processed_dir = file.path("data", "processed", "GSE251845"),
    results_dir = file.path("results", "GSE251845")
  ),
  reactome = list(
    release = 97L,
    retrieval_date = "2026-09-07",
    panels = list(
      primary = list(
        pathway_id = "R-HSA-9769740",
        pathway_name = "Coagulation pathway",
        file = file.path(
          "config", "gene_panels",
          "reactome_coagulation_R-HSA-9769740_v97.tsv"
        )
      ),
      secondary = list(
        pathway_id = "R-HSA-456926",
        pathway_name =
          "Thrombin signalling through proteinase activated receptors (PARs)",
        file = file.path(
          "config", "gene_panels",
          "reactome_PAR_signalling_R-HSA-456926_v97.tsv"
        )
      )
    )
  ),
  cross_cohort_results_dir = file.path("results", "cross_cohort")
)

# Convert every configured relative path at the point of use with configured_path().
