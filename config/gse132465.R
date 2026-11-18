list(
  accession = "GSE132465",
  project_name = "GSE132465_Lee_CRC",
  seed = 123L,
  
  # Destination for the original GEO downloads.
  raw_dir = file.path(
    "data",
    "GSE132465_RAW"
  ),
  
  # Derived objects and sparse conversion outputs go separately.
  processed_dir = file.path(
    "data",
    "GSE132465_PROCESSED"
  ),
  
  sparse_dir = file.path(
    "data",
    "GSE132465_PROCESSED",
    "sparse_10x"
  ),
  
  results_dir = file.path(
    "results",
    "GSE132465"
  ),
  
  plots_dir = file.path(
    "plots",
    "GSE132465"
  ),
  
  logs_dir = file.path(
    "logs",
    "GSE132465"
  ),
  
  urls = list(
    annotation = paste0(
      "https://ftp.ncbi.nlm.nih.gov/geo/series/",
      "GSE132nnn/GSE132465/suppl/",
      "GSE132465_GEO_processed_CRC_10X_",
      "cell_annotation.txt.gz"
    ),
    raw_counts = paste0(
      "https://ftp.ncbi.nlm.nih.gov/geo/series/",
      "GSE132nnn/GSE132465/suppl/",
      "GSE132465_GEO_processed_CRC_10X_",
      "raw_UMI_count_matrix.txt.gz"
    )
  ),
  
  files = list(
    annotation = file.path(
      "data",
      "GSE132465_RAW",
      paste0(
        "GSE132465_GEO_processed_CRC_10X_",
        "cell_annotation.txt.gz"
      )
    ),
    
    raw_counts = file.path(
      "data",
      "GSE132465_RAW",
      paste0(
        "GSE132465_GEO_processed_CRC_10X_",
        "raw_UMI_count_matrix.txt.gz"
      )
    ),
    
    sparse_matrix = file.path(
      "data",
      "GSE132465_PROCESSED",
      "sparse_10x",
      "matrix.mtx.gz"
    ),
    
    sparse_features = file.path(
      "data",
      "GSE132465_PROCESSED",
      "sparse_10x",
      "features.tsv.gz"
    ),
    
    sparse_barcodes = file.path(
      "data",
      "GSE132465_PROCESSED",
      "sparse_10x",
      "barcodes.tsv.gz"
    ),
    
    seurat_raw = file.path(
      "data",
      "GSE132465_PROCESSED",
      "GSE132465_author_filtered_raw_seurat.rds"
    ),
    paired_annotated = file.path(
      "data",
      "GSE132465_PROCESSED",
      "GSE132465_paired_author_annotated.rds"
    ),
    
    pseudobulk = file.path(
      "data",
      "GSE132465_PROCESSED",
      "GSE132465_paired_pseudobulk.rds"
    )
  ),
  
  expected = list(
    n_genes = 33694L,
    n_cells = 63689L,
    n_tumor_samples = 23L,
    n_normal_samples = 10L,
    paired_patients = sprintf("SMC%02d", 1:10)
  ),
  
  # The dense "fread" backend can exceed workstation memory; use "auto".
  # "auto" should use the memory-safe Python converter when available.
  import_backend = "auto",
  
  pseudobulk = list(
    min_cells_per_profile = 20L,
    min_paired_patients = 5L,
    reference_condition = "Normal",
    contrast_condition = "Tumor"
  )
)
