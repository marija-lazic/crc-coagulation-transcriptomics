list(
  accession = "GSE294300",
  project_name = "GSE294300_Wang_CRC",
  seed = 123L,

  # GEO files downloaded without unpacking the 3.1-GB RAW tar archive.
  raw_dir = file.path(
    "data",
    "GSE294300_RAW"
  ),

  # Derived objects are kept separate from the immutable GEO inputs.
  processed_dir = file.path(
    "data",
    "GSE294300_PROCESSED"
  ),

  results_dir = file.path(
    "results",
    "GSE294300"
  ),

  plots_dir = file.path(
    "plots",
    "GSE294300"
  ),

  logs_dir = file.path(
    "logs",
    "GSE294300"
  ),

  urls = list(
    filelist = paste0(
      "https://ftp.ncbi.nlm.nih.gov/geo/series/",
      "GSE294nnn/GSE294300/suppl/filelist.txt"
    ),
    cell_batch = paste0(
      "https://ftp.ncbi.nlm.nih.gov/geo/series/",
      "GSE294nnn/GSE294300/suppl/",
      "GSE294300_cell_batch.tsv.gz"
    ),
    sample_base = "https://ftp.ncbi.nlm.nih.gov/geo/samples"
  ),

  files = list(
    filelist = file.path(
      "data",
      "GSE294300_RAW",
      "filelist.txt"
    ),
    cell_batch = file.path(
      "data",
      "GSE294300_RAW",
      "GSE294300_cell_batch.tsv.gz"
    ),
    sample_manifest = file.path(
      "data",
      "GSE294300_PROCESSED",
      "GSE294300_sample_manifest.csv"
    ),
    feature_manifest = file.path(
      "data",
      "GSE294300_PROCESSED",
      "GSE294300_feature_manifest.csv"
    ),
    seurat_raw = file.path(
      "data",
      "GSE294300_PROCESSED",
      "GSE294300_raw_sparse_seurat.rds"
    ),
    qc_filtered = file.path(
      "data",
      "GSE294300_PROCESSED",
      "GSE294300_qc_filtered.rds"
    ),
    annotated = file.path(
      "data",
      "GSE294300_PROCESSED",
      "GSE294300_annotated.rds"
    ),
    pseudobulk = file.path(
      "data",
      "GSE294300_PROCESSED",
      "GSE294300_pseudobulk.rds"
    )
  ),

  expected = list(
    n_genes = 62700L,
    n_cells = 214854L,
    n_samples = 36L,
    n_patients = 18L,
    n_normal_samples = 18L,
    n_tumor_samples = 18L,
    paired_patients = sprintf(
      "P%02d",
      c(1:4, 6:11, 15:21, 23)
    )
  ),

  # Published cell-level QC rules. They are recorded here but are NOT applied
  # by the import script; the next QC script should first audit retention per
  # patient, condition, and sample.
  qc = list(
    min_features = 200L,
    max_features = 6000L,
    max_percent_mt = 20
  ),

  pseudobulk = list(
    min_cells_per_profile = 20L,
    min_paired_patients = 5L,
    reference_condition = "Normal",
    contrast_condition = "Tumor"
  )
)
