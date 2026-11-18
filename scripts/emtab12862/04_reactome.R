source(file.path("scripts", "shared", "_load_project.R"))
assert_packages(c("DESeq2", "writexl"))

processed_dir <- configured_path(cfg$emtab12862$processed_dir)
reactome_dir <- file.path(
  configured_path(cfg$emtab12862$results_dir),
  "reactome"
)
ensure_directory(reactome_dir)

dds_file <- file.path(processed_dir, "dds_paired.rds")
table_file <- file.path(processed_dir, "DE_all_genes.rds")

assert_file_exists(
  dds_file,
  "Prvo pokreni scripts/emtab12862/02_deseq2.R."
)

assert_file_exists(
  table_file,
  "Prvo pokreni scripts/emtab12862/02_deseq2.R."
)

dds <- readRDS(dds_file)
result_table <- readRDS(table_file)

# The E-MTAB-12862 matrix is already keyed by unique HGNC-like symbols.
by_symbol <- collapse_results_by_symbol(result_table)$collapsed

vst_file <- file.path(processed_dir, "vst_blind.rds")

if (file.exists(vst_file)) {
  vsd <- readRDS(vst_file)
} else {
  vsd <- DESeq2::vst(dds, blind = TRUE)
  save_rds(vsd, vst_file)
}

panel_tables <- list()
summary_tables <- list()

for (role in names(cfg$reactome$panels)) {
  
  panel_info <- cfg$reactome$panels[[role]]
  
  panel <- read_reactome_panel(
    configured_path(panel_info$file)
  )
  
  panel_results <- extract_panel_results(
    by_symbol,
    panel,
    cfg$thresholds$alpha,
    cfg$thresholds$absolute_log2fc
  )
  
  # FDR značajnost i veličina efekta prikazuju se odvojeno.
  panel_results$fdr_significant <-
    !is.na(panel_results$padj) &
    panel_results$padj < cfg$thresholds$alpha
  
  panel_results$large_effect <-
    !is.na(panel_results$log2FoldChange) &
    abs(panel_results$log2FoldChange) >=
    cfg$thresholds$absolute_log2fc
  
  panel_results$fdr_and_large_effect <-
    panel_results$fdr_significant &
    panel_results$large_effect
  
  panel_results$direction <- ifelse(
    is.na(panel_results$log2FoldChange),
    NA_character_,
    ifelse(
      panel_results$log2FoldChange > 0,
      "up_in_tumor",
      ifelse(
        panel_results$log2FoldChange < 0,
        "down_in_tumor",
        "no_change"
      )
    )
  )
  
  stem <- paste0(
    role,
    "_",
    panel_info$pathway_id
  )
  
  write_tsv(
    panel_results,
    file.path(
      reactome_dir,
      paste0(stem, "_DE.tsv")
    )
  )
  
  # Informativan sažetak bez objedinjavanja FDR-a i veličine efekta.
  summary_tables[[role]] <- data.frame(
    panel_role = role,
    pathway_id = panel_info$pathway_id,
    panel_genes = nrow(panel_results),
    genes_with_result = sum(
      !is.na(panel_results$log2FoldChange)
    ),
    genes_with_padj = sum(
      !is.na(panel_results$padj)
    ),
    fdr_significant = sum(
      panel_results$fdr_significant,
      na.rm = TRUE
    ),
    fdr_up_in_tumor = sum(
      panel_results$fdr_significant &
        panel_results$direction == "up_in_tumor",
      na.rm = TRUE
    ),
    fdr_down_in_tumor = sum(
      panel_results$fdr_significant &
        panel_results$direction == "down_in_tumor",
      na.rm = TRUE
    ),
    large_effect = sum(
      panel_results$large_effect,
      na.rm = TRUE
    ),
    fdr_and_large_effect = sum(
      panel_results$fdr_and_large_effect,
      na.rm = TRUE
    )
  )
  
  panel_tables[[role]] <- panel_results[, c(
    "gene_symbol",
    "feature_id",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "padj",
    "coverage_status",
    "fdr_significant",
    "large_effect",
    "direction"
  )]
  
  heatmap_rows <- select_panel_plot_rows(
    panel_results,
    cfg$thresholds$panel_heatmap_max_genes
  )
  
  write_tsv(
    heatmap_rows,
    file.path(
      reactome_dir,
      paste0(stem, "_heatmap_genes.tsv")
    )
  )
  
  make_panel_heatmap(
    vsd,
    dds,
    heatmap_rows,
    file.path(
      reactome_dir,
      paste0(stem, "_heatmap.png")
    )
  )
  
  expression_rows <- select_panel_plot_rows(
    panel_results,
    cfg$thresholds$panel_expression_max_genes
  )
  
  write_tsv(
    expression_rows,
    file.path(
      reactome_dir,
      paste0(stem, "_expression_genes.tsv")
    )
  )
  
  make_panel_expression_plot(
    dds,
    expression_rows,
    file.path(
      reactome_dir,
      paste0(stem, "_paired_expression.png")
    )
  )
}

summary_all <- do.call(
  rbind,
  summary_tables
)

rownames(summary_all) <- NULL

write_tsv(
  summary_all,
  file.path(
    reactome_dir,
    "reactome_panel_summary.tsv"
  )
)

writexl::write_xlsx(
  c(
    list(summary = summary_all),
    panel_tables
  ),
  path = file.path(
    reactome_dir,
    "reactome_panel_DE_results.xlsx"
  )
)

inform("E-MTAB-12862 Reactome panel analysis is completed.")