build_paired_dds <- function(counts, metadata) {
  assert_packages("DESeq2")
  if (!identical(colnames(counts), rownames(metadata))) {
    abort("Counts i metadata nisu u istom redosledu.")
  }
  metadata$patient <- droplevels(factor(metadata$patient))
  metadata$group <- factor(metadata$group, levels = c("normal", "tumor"))
  DESeq2::DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = ~ patient + group
  )
}

fit_paired_deseq2 <- function(dds, workers = 1L) {
  workers <- as.integer(workers)
  if (is.na(workers) || workers < 1L) {
    workers <- 1L
  }
  if (workers == 1L) {
    return(DESeq2::DESeq(dds, parallel = FALSE))
  }
  assert_packages("BiocParallel")
  bp <- BiocParallel::SnowParam(workers = workers, progressbar = TRUE)
  DESeq2::DESeq(dds, parallel = TRUE, BPPARAM = bp)
}

extract_tumor_vs_normal <- function(dds, alpha, absolute_log2fc) {
  res <- DESeq2::results(
    dds,
    contrast = c("group", "tumor", "normal"),
    alpha = alpha,
    independentFiltering = TRUE
  )
  df <- as.data.frame(res)
  df$feature_id <- rownames(df)
  rownames(df) <- NULL
  df <- df[, c(
    "feature_id", "baseMean", "log2FoldChange", "lfcSE",
    "stat", "pvalue", "padj"
  )]
  df$significant <- !is.na(df$padj) &
    df$padj < alpha &
    abs(df$log2FoldChange) >= absolute_log2fc
  df$direction <- ifelse(
    is.na(df$log2FoldChange),
    NA_character_,
    ifelse(df$log2FoldChange > 0, "up_in_tumor", "down_in_tumor")
  )
  df <- df[order(df$padj, -abs(df$log2FoldChange), na.last = TRUE), ]
  rownames(df) <- NULL
  list(result_object = res, table = df)
}

annotate_ensembl_symbols <- function(feature_ids) {
  assert_packages(c("AnnotationDbi", "org.Hs.eg.db"))
  bare_ids <- sub("\\..*$", "", feature_ids)
  symbols <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = unique(bare_ids),
    keytype = "ENSEMBL",
    column = "SYMBOL",
    multiVals = "first"
  )
  unname(symbols[bare_ids])
}

collapse_results_by_symbol <- function(result_table) {
  if (!all(c("feature_id", "symbol", "baseMean") %in% names(result_table))) {
    abort("collapse_results_by_symbol(): nedostaju potrebne kolone.")
  }
  mapped <- result_table[
    !is.na(result_table$symbol) & nzchar(result_table$symbol),
    , drop = FALSE
  ]
  mapped <- mapped[
    order(mapped$symbol, -mapped$baseMean, mapped$feature_id, na.last = TRUE),
    , drop = FALSE
  ]
  duplicate_rows <- mapped[duplicated(mapped$symbol), , drop = FALSE]
  collapsed <- mapped[!duplicated(mapped$symbol), , drop = FALSE]
  rownames(collapsed) <- NULL
  rownames(duplicate_rows) <- NULL
  list(collapsed = collapsed, duplicate_rows = duplicate_rows)
}

write_de_outputs <- function(result_table, result_object, results_dir,
                             alpha, absolute_log2fc) {
  ensure_directory(results_dir)
  write_tsv(result_table, file.path(results_dir, "DE_all_genes.tsv"))
  significant <- result_table[
    !is.na(result_table$padj) & result_table$padj < alpha &
      abs(result_table$log2FoldChange) >= absolute_log2fc,
    , drop = FALSE
  ]
  write_tsv(significant, file.path(results_dir, "DE_significant.tsv"))

  summary_table <- data.frame(
    metric = c(
      "genes_tested_with_padj", "significant_total",
      "significant_up_in_tumor", "significant_down_in_tumor"
    ),
    value = c(
      sum(!is.na(result_table$padj)),
      nrow(significant),
      sum(significant$log2FoldChange > 0),
      sum(significant$log2FoldChange < 0)
    )
  )
  write_tsv(summary_table, file.path(results_dir, "DE_summary.tsv"))
  invisible(summary_table)
}
