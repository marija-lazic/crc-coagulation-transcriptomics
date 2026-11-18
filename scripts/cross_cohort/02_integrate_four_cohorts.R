# Two bulk + two SC cohorts, using the COMPLETED harmonized DE exports.
# Located in scripts/cross_cohort/ under the publication project root.
# Run from the project root: source("scripts/cross_cohort/02_integrate_four_cohorts.R")
# Uses the completed integration folder selected by CRC_RUN_ID.
# No Seurat, normalization, filtering, DE models, pooled effects or new FDR.
# Bulk values are read directly from the two final DESeq2 panel exports.

source(file.path("R", "project_utils.R"))

run_four_cohort_integration <- function() {
  root <- normalizePath(".", winslash = "/", mustWork = TRUE)
  out <- file.path(cross_cohort_run_dir(root), "integration")
  check_run_path(out, root)
  require_packages("writexl")
  alpha <- 0.05
  ids <- c("GSE132465", "GSE294300")
  paths <- setNames(file.path(out, paste0(ids, "_reactome_panels_pseudobulk_DE.csv")), ids)
  coverage_path <- file.path(out, "harmonization_summary.csv")
  # Each file is produced by its cohort's script 04.
  bulk_paths <- list(
    EMTAB12862 = c(
      `R-HSA-9769740` = file.path(root, "results", "E-MTAB-12862", "reactome", "primary_R-HSA-9769740_DE.tsv"),
      `R-HSA-456926` = file.path(root, "results", "E-MTAB-12862", "reactome", "secondary_R-HSA-456926_DE.tsv")),
    GSE251845 = c(
      `R-HSA-9769740` = file.path(root, "results", "GSE251845", "reactome", "primary_R-HSA-9769740_DE.tsv"),
      `R-HSA-456926` = file.path(root, "results", "GSE251845", "reactome", "secondary_R-HSA-456926_DE.tsv"))
  )
  required <- c(paths, harmonization_summary = coverage_path,
                unlist(bulk_paths, use.names = TRUE))
  completion_path <- file.path(out, "completed_outputs.csv")
  for (path in c(paths, coverage_path, completion_path)) check_run_path(path, root)
  assert_files_exist(c(required, completion_path), "Integration input (complete script 01 first)")
  completed <- utils::read.csv(completion_path, stringsAsFactors = FALSE)
  input_paths <- c(required, harmonization_completion = completion_path,
    integration_script = file.path(root, "scripts", "cross_cohort", "02_integrate_four_cohorts.R"),
    integration_helpers = file.path(root, "R", "project_utils.R"))
  inputs <- data.frame(input = names(input_paths), path = repository_paths(input_paths, root),
                       md5 = checked_md5(input_paths), stringsAsFactors = FALSE)
  sc_inputs <- match(c(ids, "harmonization_summary"), inputs$input)
  verify_output_hashes(completed, basename(c(paths, coverage_path)), inputs$md5[sc_inputs])
  target <- file.path(out, "Reactome_four_cohort_summary.xlsx")
  manifest_path <- file.path(out, "four_cohort_integration_manifest.csv")
  for (path in c(target, manifest_path)) check_run_path(path, root)
  workbook_row <- function(hash) {
    data.frame(input = "output_workbook", path = substring(target, nchar(root) + 2L),
               md5 = hash, stringsAsFactors = FALSE)
  }
  if (file.exists(target) || file.exists(manifest_path)) {
    if (!all(file.exists(c(target, manifest_path)))) stop("An incomplete integration export already exists. It was not overwritten.")
    saved <- utils::read.csv(manifest_path, stringsAsFactors = FALSE)
    if (!identical(saved, rbind(inputs, workbook_row(checked_md5(target)))))
      stop("Integration inputs, script or workbook changed. The existing export was not overwritten.")
    message("Four-cohort integration already complete; no new files were created: ", target)
    return(invisible(list(workbook = target)))
  }
  read_csv <- function(p) utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
  need <- function(x, cols, label) {
    missing <- setdiff(cols, names(x))
    if (length(missing)) stop(label, " lacks: ", paste(missing, collapse = ", "))
  }
  numeric_checked <- function(x, label, probability = FALSE) {
    value <- suppressWarnings(as.numeric(x))
    if (any(!is.na(x) & !is.finite(value)) || (probability && any(value < 0 | value > 1, na.rm = TRUE)))
      stop("Invalid numeric values: ", label)
    value
  }
  key <- function(gene, celltype) paste(gene, celltype, sep = "\r")
  # Reassemble the original genome-wide DE estimates (already panel-extracted)
  # without recalculating tests, FDR, normalization, or a fold-change cutoff.
  bulk_cols <- c("gene", "panel_name", "pathway_id", "baseMean_EMTAB12862", "log2FC_EMTAB12862", "padj_EMTAB12862",
                 "baseMean_GSE251845", "log2FC_GSE251845", "padj_GSE251845")
  pathway_names <- c(`R-HSA-9769740` = "Reactome coagulation",
                     `R-HSA-456926` = "Reactome thrombin/PAR signalling")
  expected_sizes <- c(`R-HSA-9769740` = 57L, `R-HSA-456926` = 31L)
  genes_per_pathway <- list()
  cohort_tables <- list()
  for (id in names(bulk_paths)) {
    parts <- list()
    for (pathway in names(bulk_paths[[id]])) {
      src <- bulk_paths[[id]][[pathway]]
      x <- utils::read.delim(src, header = TRUE, sep = "\t", check.names = FALSE,
                             stringsAsFactors = FALSE, na.strings = c("", "NA"))
      need(x, c("gene_symbol", "pathway_id", "baseMean", "log2FoldChange", "padj"), src)
      if (nrow(x) != expected_sizes[[pathway]] || anyNA(x$gene_symbol) ||
          anyDuplicated(x$gene_symbol) || any(x$pathway_id != pathway))
        stop("Unexpected pathway size, identifier or membership: ", src)
      this_genes <- sort(x$gene_symbol)
      if (is.null(genes_per_pathway[[pathway]])) genes_per_pathway[[pathway]] <- this_genes
      else if (!identical(genes_per_pathway[[pathway]], this_genes))
        stop("Bulk panel membership differs between cohorts: ", pathway)
      x <- x[, c("gene_symbol", "baseMean", "log2FoldChange", "padj")]
      for (col in c("baseMean", "log2FoldChange", "padj"))
        x[[col]] <- numeric_checked(x[[col]], paste(id, pathway, col), col == "padj")
      parts[[pathway]] <- x
    }
    combined <- do.call(rbind, parts)
    rownames(combined) <- NULL
    for (gene in unique(combined$gene_symbol[duplicated(combined$gene_symbol)])) {
      rows <- combined[combined$gene_symbol == gene, , drop = FALSE]
      for (col in c("baseMean", "log2FoldChange", "padj"))
        if (length(unique(rows[[col]])) != 1L)
          stop("Shared panel gene has inconsistent DE estimates: ", id, " / ", gene, " / ", col)
    }
    combined <- combined[!duplicated(combined$gene_symbol), , drop = FALSE]
    names(combined) <- c("gene", paste0(c("baseMean", "log2FC", "padj"), "_", id))
    cohort_tables[[id]] <- combined
  }
  bulk <- merge(cohort_tables[["EMTAB12862"]], cohort_tables[["GSE251845"]],
                by = "gene", all = TRUE, sort = FALSE)
  if (anyNA(bulk$gene) || anyDuplicated(bulk$gene) || nrow(bulk) != 86L)
    stop("Expected exactly 86 unique bulk genes from both cohorts.")
  # Preserve the canonical pathway ordering used in the finalized workbook.
  # For overlapping F2 and F2R this is PAR first, then coagulation.
  pathway_export_order <- c("R-HSA-456926", "R-HSA-9769740")
  bulk$pathway_id <- vapply(bulk$gene, function(gene) {
    ids <- pathway_export_order[vapply(pathway_export_order,
        function(pid) gene %in% genes_per_pathway[[pid]], logical(1))]
    paste(ids, collapse = ", ")
  }, character(1))
  bulk$panel_name <- vapply(bulk$gene, function(gene) {
    ids <- trimws(strsplit(bulk$pathway_id[bulk$gene == gene], ",", fixed = TRUE)[[1L]])
    paste(unname(pathway_names[ids]), collapse = ", ")
  }, character(1))
  bulk <- bulk[order(bulk$gene), bulk_cols]; rownames(bulk) <- NULL
  if (anyNA(bulk[c("gene", "panel_name", "pathway_id")])) stop("Missing bulk identifiers.")
  if (any(bulk$baseMean_EMTAB12862 < 0 | bulk$baseMean_GSE251845 < 0, na.rm = TRUE))
    stop("Negative bulk abundance.")
  coverage <- read_csv(coverage_path)
  need(coverage, c("dataset", "celltype", "status", "n_pairs", "n_profiles", "n_genes_input", "n_genes_tested",
                   "n_FDR05", "observed_min_cells", "configured_min_cells_per_profile"), "Harmonization summary")
  if (!setequal(coverage$dataset, ids) || anyDuplicated(coverage[c("dataset", "celltype")]) ||
      any(coverage$status != "completed") || any(coverage$n_profiles != 2 * coverage$n_pairs) ||
      any(coverage$n_pairs < 5 | coverage$observed_min_cells < 20 | coverage$configured_min_cells_per_profile != 20))
    stop("Incomplete/inconsistent harmonized model coverage.")
  sc <- members <- list()
  pathways <- c("R-HSA-9769740", "R-HSA-456926")
  for (id in ids) {
    x <- read_csv(paths[[id]])
    fields <- c("gene", "celltype", "n_pairs", "logFC", "logCPM", "PValue", "FDR", "test_status")
    need(x, c(fields, "pathway_id", "contrast", "tested_by_edgeR"), id)
    if (anyNA(x[c("gene", "celltype", "pathway_id", "n_pairs", "test_status", "contrast")]) ||
        any(x$contrast != "Tumor_vs_Normal") || anyDuplicated(x[c("gene", "celltype", "pathway_id")]))
      stop("Missing/duplicate identifiers or incorrect contrast: ", id)
    for (col in c("logFC", "logCPM", "PValue", "FDR", "n_pairs"))
      x[[col]] <- numeric_checked(x[[col]], paste(id, col), col %in% c("PValue", "FDR"))
    tested <- is.finite(x$logFC) & is.finite(x$FDR)
    if (!is.logical(x$tested_by_edgeR) || anyNA(x$tested_by_edgeR) || any(x$tested_by_edgeR != tested) ||
        any((x$test_status == "tested") != tested) || any(tested & !is.finite(x$PValue)))
      stop("Test flags/statistics disagree: ", id)
    if (!all(x$test_status %in% c("tested", "filtered_low_expression", "gene_absent_from_pseudobulk_input")))
      stop("Unexpected test status: ", id)
    members[[id]] <- unique(x[c("gene", "pathway_id")])
    members[[id]] <- members[[id]][order(members[[id]]$gene, members[[id]]$pathway_id), ]
    rownames(members[[id]]) <- NULL
    y <- unique(x[fields])
    if (anyDuplicated(y[c("gene", "celltype")])) stop("Overlapping panel results conflict: ", id)
    if (nrow(y) != length(unique(y$gene)) * length(unique(y$celltype))) stop("Incomplete SC panel grid: ", id)
    for (ct in unique(y$celltype)) {
      z <- y[y$celltype == ct, ]; row <- coverage[coverage$dataset == id & coverage$celltype == ct, ]
      if (nrow(row) != 1L || !all(z$n_pairs == row$n_pairs)) stop("Panel pair counts differ from model coverage: ", id, " / ", ct)
    }
    if (!setequal(unique(y$celltype), coverage$celltype[coverage$dataset == id])) stop("Panel/coverage populations differ: ", id)
    sc[[id]] <- y
  }
  if (!identical(members[[ids[1]]], members[[ids[2]]])) stop("SC Reactome memberships differ.")
  member <- members[[ids[1]]]
  if (!setequal(unique(member$gene), bulk$gene) || length(bulk$gene) != 86L ||
      !setequal(unique(member$pathway_id), pathways) ||
      !identical(as.integer(table(factor(member$pathway_id, levels = pathways))), c(57L, 31L)))
    stop("Expected identical 57/31-gene Reactome panels and 86-gene union across all inputs.")
  for (gene in bulk$gene) {
    a <- sort(trimws(strsplit(bulk$pathway_id[bulk$gene == gene], ",", fixed = TRUE)[[1L]]))
    b <- sort(member$pathway_id[member$gene == gene])
    if (!identical(a, b)) stop("Bulk/SC panel membership differs for ", gene)
  }
  celltypes <- sort(unique(unlist(lapply(sc, function(x) x$celltype))))
  evidence <- expand.grid(gene = bulk$gene, celltype = celltypes, stringsAsFactors = FALSE)
  evidence <- merge(evidence, bulk, by = "gene", all.x = TRUE, sort = FALSE)
  for (id in ids) {
    y <- sc[[id]]
    names(y)[!names(y) %in% c("gene", "celltype")] <- paste0(names(y)[!names(y) %in% c("gene", "celltype")], "_", id)
    evidence <- merge(evidence, y, by = c("gene", "celltype"), all.x = TRUE, sort = FALSE)
    status_col <- paste0("test_status_", id)
    evidence[[status_col]][is.na(evidence[[status_col]])] <- "celltype_not_analyzed_in_cohort"
  }
  tested <- function(x, effect, q) is.finite(x[[effect]]) & is.finite(x[[q]])
  significant <- function(x, effect, q) tested(x, effect, q) & x[[q]] < alpha & x[[effect]] != 0
  b1 <- significant(evidence, "log2FC_EMTAB12862", "padj_EMTAB12862")
  b2 <- significant(evidence, "log2FC_GSE251845", "padj_GSE251845")
  evidence$bulk_supported <- b1 & b2 & sign(evidence$log2FC_EMTAB12862) == sign(evidence$log2FC_GSE251845)
  evidence$bulk_supported[is.na(evidence$bulk_supported)] <- FALSE
  t1 <- tested(evidence, "logFC_GSE132465", "FDR_GSE132465")
  t2 <- tested(evidence, "logFC_GSE294300", "FDR_GSE294300")
  s1 <- significant(evidence, "logFC_GSE132465", "FDR_GSE132465")
  s2 <- significant(evidence, "logFC_GSE294300", "FDR_GSE294300")
  s1[is.na(s1)] <- FALSE
  s2[is.na(s2)] <- FALSE
  same_sc <- sign(evidence$logFC_GSE132465) == sign(evidence$logFC_GSE294300)
  evidence$sc_both_tested <- t1 & t2
  evidence$sc_replicated <- s1 & s2 & same_sc
  evidence$sc_replicated[is.na(evidence$sc_replicated)] <- FALSE
  opposite_sc <- s1 & s2 & !same_sc; opposite_sc[is.na(opposite_sc)] <- FALSE
  same_bulk <- sign(evidence$logFC_GSE132465) == sign(evidence$log2FC_EMTAB12862)
  evidence$four_cohort_consistent <- evidence$sc_replicated & evidence$bulk_supported & same_bulk
  evidence$four_cohort_consistent[is.na(evidence$four_cohort_consistent)] <- FALSE
  without_bulk <- evidence$sc_replicated & !evidence$bulk_supported
  opposite_bulk <- evidence$sc_replicated & evidence$bulk_supported & !same_bulk
  opposite_bulk[is.na(opposite_bulk)] <- FALSE
  group <- rep("No SC test", nrow(evidence))
  group[t1 | t2] <- "One SC cohort tested"
  group[t1 & t2] <- "Neither SC cohort significant"
  group[s1 | s2] <- "Single-cohort SC evidence"
  group[(s1 | s2) & t1 & t2] <- "One significant SC cohort"
  group[opposite_sc] <- "Opposite significant SC directions"
  group[opposite_bulk] <- "Replicated SC, opposite to bulk"
  group[without_bulk] <- "Replicated SC, no joint bulk support"
  group[evidence$four_cohort_consistent] <- "Replicated SC, same direction as bulk"
  evidence$evidence_group <- group
  export_cols <- c("panel_name", "pathway_id", "gene", "celltype", bulk_cols[4:9],
    unlist(lapply(ids, function(id) paste0(c("n_pairs", "logFC", "logCPM", "FDR", "test_status"), "_", id))),
    "bulk_supported", "sc_both_tested", "sc_replicated", "four_cohort_consistent", "evidence_group")
  evidence <- evidence[order(evidence$celltype, evidence$gene), export_cols]; rownames(evidence) <- NULL
  top <- evidence[evidence$sc_replicated, ]
  group_order <- c("Replicated SC, same direction as bulk", "Replicated SC, no joint bulk support", "Replicated SC, opposite to bulk")
  top <- top[order(match(top$evidence_group, group_order), top$celltype, top$gene), ]; rownames(top) <- NULL
  bulk$bulk_supported <- vapply(bulk$gene, function(gene) evidence$bulk_supported[match(gene, evidence$gene)], logical(1))
  for (j in seq_len(nrow(coverage))) {
    x <- sc[[coverage$dataset[j]]]; x <- x[x$celltype == coverage$celltype[j], ]
    coverage$panel_genes_tested[j] <- sum(is.finite(x$FDR))
    coverage$panel_genes_FDR05[j] <- sum(is.finite(x$FDR) & x$FDR < alpha)
    coverage$panel_genes_filtered[j] <- sum(x$test_status == "filtered_low_expression")
  }
  coverage <- coverage[c("dataset", "celltype", "n_pairs", "n_profiles", "observed_min_cells", "n_genes_input", "n_genes_tested",
                         "n_FDR05", "panel_genes_tested", "panel_genes_FDR05", "panel_genes_filtered")]
  names(coverage)[names(coverage) == "n_FDR05"] <- "genomewide_genes_FDR05"
  summary <- list()
  add <- function(scope, measure, count, unit) summary[[length(summary) + 1L]] <<-
    data.frame(scope = scope, measure = measure, count = as.integer(count), unit = unit, stringsAsFactors = FALSE)
  add("Study", "Included cohorts", 4, "cohorts")
  add("Study", "Predefined Reactome union", nrow(bulk), "genes")
  add("Study", "SC populations in either cohort", length(celltypes), "celltypes")
  add("Study", "SC populations shared by both cohorts", length(intersect(unique(sc[[ids[1]]]$celltype), unique(sc[[ids[2]]]$celltype))), "celltypes")
  add("Study", "Complete gene-celltype grid", nrow(evidence), "gene-celltype combinations")
  add("Union", "Tested in at least one SC cohort", sum(t1 | t2), "gene-celltype combinations")
  add("Union", "Tested in both SC cohorts", sum(t1 & t2), "gene-celltype combinations")
  add("Union", "Genes tested in both SC cohorts in at least one population", length(unique(evidence$gene[evidence$sc_both_tested])), "genes")
  add("Union", "Replicated significant SC direction", nrow(top), "gene-celltype combinations")
  add("Union", "Genes with replicated significant SC direction", length(unique(top$gene)), "genes")
  add("Union", "Replicated SC, same direction as replicated bulk", sum(evidence$four_cohort_consistent), "gene-celltype combinations")
  add("Union", "Genes with four-cohort agreement", length(unique(evidence$gene[evidence$four_cohort_consistent])), "genes")
  add("Union", "Replicated SC, no joint bulk support", sum(evidence$evidence_group == group_order[2]), "gene-celltype combinations")
  add("Union", "Replicated SC, opposite to replicated bulk", sum(evidence$evidence_group == group_order[3]), "gene-celltype combinations")
  add("Union", "Opposite significant SC directions", sum(opposite_sc), "gene-celltype combinations")
  add("Union", "Replicated bulk support", sum(bulk$bulk_supported), "genes")
  for (pathway in c("Union", pathways)) {
    genes <- if (pathway == "Union") bulk$gene else member$gene[member$pathway_id == pathway]
    scope <- if (pathway == "Union") "Union" else if (pathway == pathways[1]) "Coagulation" else "Thrombin/PAR signalling"
    x <- evidence[evidence$gene %in% genes, ]; b <- bulk[bulk$gene %in% genes, ]
    if (pathway != "Union") {
      add(scope, "Predefined panel", length(genes), "genes")
      add(scope, "Tested in both bulk cohorts", sum(tested(b, "log2FC_EMTAB12862", "padj_EMTAB12862") & tested(b, "log2FC_GSE251845", "padj_GSE251845")), "genes")
      add(scope, "Replicated bulk support", sum(b$bulk_supported), "genes")
      add(scope, "Replicated bulk increase", sum(b$bulk_supported & b$log2FC_EMTAB12862 > 0, na.rm = TRUE), "genes")
      add(scope, "Replicated bulk decrease", sum(b$bulk_supported & b$log2FC_EMTAB12862 < 0, na.rm = TRUE), "genes")
      add(scope, "Tested in both SC cohorts", sum(x$sc_both_tested), "gene-celltype combinations")
      add(scope, "Replicated significant SC direction", sum(x$sc_replicated), "gene-celltype combinations")
      add(scope, "Four-cohort agreement", sum(x$four_cohort_consistent), "gene-celltype combinations")
    }
    for (id in ids) {
      q <- x[[paste0("FDR_", id)]]
      add(paste(scope, id), "Panel tests available", sum(is.finite(q)), "gene-celltype combinations")
      add(paste(scope, id), "Panel FDR < 0.05", sum(q < alpha, na.rm = TRUE), "gene-celltype combinations")
    }
  }
  summary <- do.call(rbind, summary); rownames(summary) <- NULL
  definitions <- data.frame(field = c("Contrast", "Cohort scope", "Gene-celltype combination", "Complete grid", "Panels",
    "SC inference", "Genome-wide FDR", "bulk_supported", "sc_replicated", "four_cohort_consistent", "Top hits",
    "Missing tests", "No joint bulk support", "Bulk-SC differences", "Coverage", "Bulk abundance", "SC logCPM"),
    definition = c("Tumor vs Normal. Positive logFC means higher expression in Tumor.",
    "E-MTAB-12862 and GSE251845 bulk; GSE132465 and GSE294300 SC. GSE280311 is excluded.",
    "One gene evaluated in one broad cell population. The same gene can appear in several populations; rows are not unique genes.",
    "86 panel genes multiplied by the union of SC cell populations. Untested rows are retained and explicitly labeled.",
    "Coagulation: 57 genes; thrombin/PAR: 31 genes. F2 and F2R belong to both; union totals must not be obtained by adding panel totals.",
    "Each cohort/celltype has its own paired edgeR model, ~ patient_id + condition; min 20 cells/profile and min 5 complete pairs. TMM, condition-group filter, robust=TRUE, legacy=FALSE.",
    "SC FDR is BH across all tested genes within each separate cohort/celltype, copied from script 01. Bulk adjusted P values are copied unchanged. No panel-only or combined FDR.",
    "Both bulk cohorts have adjusted P < 0.05 and the same nonzero direction.",
    "Both SC cohorts have genome-wide FDR < 0.05 with the same nonzero direction for the same gene-celltype combination.",
    "Replicated SC direction also matches significant concordant effects in both bulk cohorts. This is a replication rule, not meta-analysis.",
    "All SC-replicated combinations, including results opposite to replicated bulk. Other findings remain in the full Gene-cell evidence sheet.",
    "Blank effects/FDR represent unavailable tests, never zero or nonsignificant effects. Reasons distinguish expression filtering from a celltype absent from a cohort's modeled scope.",
    "The two bulk cohorts do not jointly satisfy the significance/direction rule. One bulk may be significant, including in an opposing direction.",
    "Opposite bulk-SC directions are described as expression patterns. Changes in cell composition, within-population state and cohort differences are possible explanations, not proven mechanisms.",
    "SC pair counts are celltype-specific. Genome-wide genes and tested panel genes are separate columns. Bulk sample/pair counts must be documented from the original bulk metadata.",
    "baseMean values are platform/cohort-specific abundance summaries; compare within each cohort, without averaging across platforms.",
    "Average edgeR logCPM for the individual model; descriptive abundance, not a pooled expression scale shared with bulk."), stringsAsFactors = FALSE)
  for (j in seq_len(nrow(inputs))) definitions <- rbind(definitions,
    data.frame(field = paste("Input", inputs$input[j]), definition = paste(inputs$path[j], "MD5", inputs$md5[j])))
  if (anyDuplicated(evidence[c("gene", "celltype")]) || nrow(evidence) != nrow(bulk) * length(celltypes))
    stop("Incomplete or duplicate integrated grid.")
  tmp <- tempfile("four_cohort_", tmpdir = out, fileext = ".xlsx")
  tmp_manifest <- tempfile("four_cohort_", tmpdir = out, fileext = ".csv")
  on.exit(unlink(c(tmp, tmp_manifest)), add = TRUE)
  writexl::write_xlsx(list(Summary = summary, `Top hits` = top, `Gene-cell evidence` = evidence,
                         `Bulk genes` = bulk, Coverage = coverage, Definitions = definitions), tmp)
  utils::write.csv(rbind(inputs, workbook_row(checked_md5(tmp))), tmp_manifest,
                   row.names = FALSE, na = "", fileEncoding = "UTF-8")
  if (any(file.exists(c(target, manifest_path)))) stop("Integration export already exists; refusing to overwrite.")
  if (!file.rename(tmp, target)) stop("Cannot finish workbook export.")
  if (!file.rename(tmp_manifest, manifest_path)) stop("Cannot finish integration manifest export.")
  cat("\nFour-cohort integration completed.\nReplicated SC combinations: ", nrow(top),
      "\nUnique SC-replicated genes: ", length(unique(top$gene)),
      "\nFour-cohort combinations: ", sum(evidence$four_cohort_consistent),
      "\nWorkbook: ", normalizePath(target, winslash = "/"),
      "\nNo DE model or FDR was recalculated.\n", sep = "")
  invisible(list(workbook = target, summary = summary, top_hits = top))
}

four_cohort_integration <- run_four_cohort_integration()
