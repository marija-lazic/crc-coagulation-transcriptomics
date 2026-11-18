# FINAL SC analysis: GSE132465 + GSE294300; GSE280311 is excluded.
# Run from the project root: source("scripts/cross_cohort/01_harmonize_pseudobulk_DE.R")
# Reads SAVED raw pseudobulk counts. No Seurat/SCT, aggregation or celltype remapping.
# Each cohort AND celltype has its own paired model and genome-wide BH FDR.
# Set CRC_RUN_ID to select an isolated run. Rerunning resumes completed cohorts.

source(file.path("R", "project_utils.R"))

run_harmonized_pseudobulk <- function() {
  root <- normalizePath(".", winslash = "/", mustWork = TRUE)
  out <- file.path(cross_cohort_run_dir(root), "integration")
  require_packages(c("Matrix", "edgeR", "statmod"))
  if (utils::packageVersion("edgeR") < "4.0.0") stop("edgeR >= 4.0.0 is required.")
  datasets <- c("GSE132465", "GSE294300")
  filter_settings <- list(min.count = 10, min.total.count = 15, large.n = 10, min.prop = 0.7)
  method <- list(version = "paired_condition_filter_v1", datasets = datasets,
    excluded_cohort = "GSE280311", reference = "Normal", contrast = "Tumor",
    min_cells_per_profile = 20L, min_paired_patients = 5L,
    filter_group = "condition", filterByExpr = filter_settings, normalization = "TMM",
    design = "~ patient_id + condition", robust = TRUE, legacy = FALSE,
    FDR_scope = "BH across all tested genes separately within each cohort and celltype",
    edgeR_version = as.character(utils::packageVersion("edgeR")),
    limma_version = as.character(utils::packageVersion("limma")),
    statmod_version = as.character(utils::packageVersion("statmod")), R_version = R.version.string)
  panels <- read_project_config("gene_panels", root)
  panel_genes <- list(`R-HSA-9769740` = panels$reactome_coagulation_r_hsa_9769740,
                     `R-HSA-456926` = panels$reactome_thrombin_par_r_hsa_456926)
  panel_names <- c(`R-HSA-9769740` = "Reactome coagulation",
                  `R-HSA-456926` = "Reactome thrombin/PAR signalling")
  for (pathway in names(panel_genes)) {
    g <- panel_genes[[pathway]]
    if (!is.character(g) || !length(g) || anyNA(g) || any(!nzchar(g)) ||
        any(g != trimws(g)) || anyDuplicated(g)) stop("Invalid panel definition: ", pathway)
  }
  if (!identical(as.integer(lengths(panel_genes)), c(57L, 31L)) ||
      length(unique(unlist(panel_genes))) != 86L) stop("Expected the reviewed 57/31-gene panels and 86-gene union.")
  key <- function(patient, condition, celltype) paste(patient, condition, celltype, sep = "\r")
  require_cols <- function(x, cols, label) {
    if (length(setdiff(cols, names(x)))) stop(label, " lacks: ", paste(setdiff(cols, names(x)), collapse = ", "))
  }
  # Resolve inputs BEFORE writing. These are original counts/diagnostics, not a Seurat object.
  inputs <- input_paths <- configs <- list()
  for (id in datasets) {
    cfg <- read_project_config(tolower(id), root)
    p <- cfg$pseudobulk
    if (!identical(c(p$reference_condition, p$contrast_condition), c("Normal", "Tumor")) ||
        !isTRUE(p$min_cells_per_profile == 20L) || !isTRUE(p$min_paired_patients == 5L))
      stop(id, ": configuration differs from the reviewed Normal/Tumor, 20-cell, 5-pair settings.")
    pb_path <- if (!is.null(cfg$files$pseudobulk)) resolve_project_path(cfg$files$pseudobulk, root) else
      file.path(resolve_project_path(cfg$processed_dir, root), paste0(id, "_pseudobulk.rds"))
    result_dir <- resolve_project_path(cfg$results_dir, root)
    paths <- c(pseudobulk_counts = pb_path,
      original_diagnostics = file.path(result_dir, paste0(id, "_paired_pseudobulk_diagnostics.csv")),
      original_genomewide_DE = file.path(result_dir, paste0(id, "_paired_pseudobulk_all_genes.csv")))
    assert_files_exist(paths, paste(id, "original pseudobulk inputs"))
    relative <- repository_paths(paths, root)
    input_paths[[id]] <- paths
    inputs[[id]] <- data.frame(dataset = id, input_type = names(paths),
      path = relative, md5 = checked_md5(paths), stringsAsFactors = FALSE)
    configs[[id]] <- cfg
  }
  manifest <- do.call(rbind, inputs); rownames(manifest) <- NULL
  script_path <- file.path(root, "scripts", "cross_cohort", "01_harmonize_pseudobulk_DE.R")
  plan <- list(method = method, panel_genes = panel_genes, configs = configs, inputs = manifest,
               script_md5 = checked_md5(script_path),
               helpers_md5 = checked_md5(file.path(root, "R", "project_utils.R")))
  # Refuse a different analysis in this directory. Never overwrite originals or a previous plan.
  filenames <- c("analysis_plan.rds", paste0(datasets, "_harmonized_edgeR.rds"),
    paste0(datasets, "_paired_pseudobulk_all_genes.csv"), paste0(datasets, "_reactome_panels_pseudobulk_DE.csv"),
    "harmonization_summary.csv", "input_manifest.csv", "sessionInfo.txt")
  completion <- file.path(out, "completed_outputs.csv")
  for (path in c(file.path(out, filenames), completion)) check_run_path(path, root)
  plan_path <- file.path(out, "analysis_plan.rds")
  if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE)) && !file.exists(plan_path))
    stop("Output directory is nonempty but has no analysis_plan.rds: ", out)
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create output directory: ", out)
  save_new_rds <- function(x, path) {
    if (file.exists(path)) stop("Refusing to overwrite: ", path)
    tmp <- tempfile("writing_", tmpdir = dirname(path))
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(x, tmp, compress = TRUE)
    if (!file.rename(tmp, path)) stop("Cannot finish RDS checkpoint: ", path)
  }
  if (file.exists(plan_path)) {
    if (!identical(readRDS(plan_path), plan)) stop("Inputs, config or software changed since this run. The saved run will not be overwritten.")
  } else save_new_rds(plan, plan_path)
  if (file.exists(completion)) {
    saved <- utils::read.csv(completion, stringsAsFactors = FALSE)
    verify_output_hashes(saved, filenames, checked_md5(file.path(out, filenames)), exact = TRUE)
    message("This analysis is already complete; nothing was refitted or rewritten: ", out)
    return(invisible(list(output_directory = out, datasets = datasets)))
  }
  # On a resumed partial run, a CSV is reused only if its bytes match the regenerated table.
  write_csv <- function(x, stem) {
    path <- file.path(out, stem); tmp <- tempfile("writing_", tmpdir = out)
    on.exit(unlink(tmp), add = TRUE)
    utils::write.csv(x, tmp, row.names = FALSE, na = "", fileEncoding = "UTF-8")
    if (file.exists(path)) {
      if (unname(tools::md5sum(path)) != unname(tools::md5sum(tmp))) stop("Existing output differs; refusing overwrite: ", path)
    } else if (!file.rename(tmp, path)) stop("Cannot finish CSV: ", path)
  }
  summary_rows <- list()
  for (id in datasets) {
    checkpoint <- file.path(out, paste0(id, "_harmonized_edgeR.rds"))
    if (file.exists(checkpoint)) {
      de <- readRDS(checkpoint)
      if (!identical(de$plan, plan) || !identical(de$dataset, id)) stop("Checkpoint does not belong to this analysis: ", id)
      message("Reusing completed cohort: ", id)
    } else {
      cfg <- configs[[id]]; ip <- input_paths[[id]]
      pb <- readRDS(ip[["pseudobulk_counts"]])
      counts <- pb$counts; md <- pb$metadata
      if (!(is.matrix(counts) || inherits(counts, "Matrix")) || !is.data.frame(md)) stop("Invalid pseudobulk object: ", id)
      require_cols(md, c("pb_id", "patient_id", "condition", "pb_celltype", "n_cells"), id)
      for (name in c("pb_id", "patient_id", "condition", "pb_celltype")) {
        md[[name]] <- as.character(md[[name]])
        if (anyNA(md[[name]]) || any(!nzchar(md[[name]])) || any(md[[name]] != trimws(md[[name]])))
          stop("Invalid pseudobulk identifiers: ", id, " / ", name)
      }
      for (names_vector in list(rownames(counts), colnames(counts))) {
        if (is.null(names_vector) || anyNA(names_vector) || any(!nzchar(names_vector)) || anyDuplicated(names_vector))
          stop("Counts require unique, nonempty feature/profile identifiers: ", id)
      }
      if (!identical(md$pb_id, colnames(counts)) || anyDuplicated(key(md$patient_id, md$condition, md$pb_celltype)))
        stop("Count/metadata mismatch or duplicate biological profiles: ", id)
      values <- if (inherits(counts, "sparseMatrix")) counts@x else as.vector(counts)
      if (any(!is.finite(values)) || any(values < 0) || any(abs(values - round(values)) > 1e-8))
        stop("Saved counts must be raw nonnegative integer RNA counts: ", id)
      rm(values)
      if (!is.numeric(md$n_cells) || any(!is.finite(md$n_cells)) || any(md$n_cells < 1 | md$n_cells != floor(md$n_cells)))
        stop("Invalid cell numbers: ", id)
      expected_patients <- if (id == "GSE132465") sprintf("SMC%02d", 1:10) else
        sprintf("P%02d", c(1:4, 6:11, 15:21, 23))
      if (!setequal(unique(md$patient_id), expected_patients) || !setequal(unique(md$condition), c("Normal", "Tumor")))
        stop("Saved profiles differ from the reviewed patient/condition set: ", id)
      if (!is.null(cfg$expected$paired_patients) && !setequal(cfg$expected$paired_patients, expected_patients))
        stop("Configured patients differ from reviewed patients: ", id)
      expected_ct <- c("B_cell", "CD4_T_cell", "Cytotoxic_T_NK", "Endothelial", "Epithelial",
                       "Fibroblast_stromal", "Macrophage", "Plasma_cell")
      if (id == "GSE294300") expected_ct <- c(expected_ct, "Dendritic_cell", "Mast_cell", "Pericyte_SMC_stromal")
      if (!setequal(unique(md$pb_celltype), expected_ct)) stop("Saved celltypes differ from reviewed annotations: ", id)
      old_diag <- utils::read.csv(ip[["original_diagnostics"]], stringsAsFactors = FALSE)
      require_cols(old_diag, c("celltype", "n_pairs", "n_profiles", "status", "n_genes_tested"), id)
      if (anyDuplicated(old_diag$celltype) || !setequal(old_diag$celltype, expected_ct)) stop("Original diagnostics disagree with the reviewed celltypes: ", id)
      md$library_size_raw <- as.numeric(Matrix::colSums(counts))
      pa <- expand.grid(patient_id = expected_patients, pb_celltype = sort(expected_ct), stringsAsFactors = FALSE)
      for (condition in c("Normal", "Tumor")) {
        idx <- match(key(pa$patient_id, condition, pa$pb_celltype), key(md$patient_id, md$condition, md$pb_celltype))
        prefix <- if (condition == "Normal") "reference" else "contrast"
        pa[[paste0(prefix, "_pb_id")]] <- md$pb_id[idx]
        pa[[paste0(prefix, "_cells")]] <- ifelse(is.na(idx), 0, md$n_cells[idx])
        pa[[paste0(prefix, "_library_size")]] <- ifelse(is.na(idx), 0, md$library_size_raw[idx])
      }
      pa$paired_profile_eligible <- pa$reference_cells >= 20L & pa$contrast_cells >= 20L
      if (any(pa$paired_profile_eligible & (pa$reference_library_size <= 0 | pa$contrast_library_size <= 0)))
        stop("Eligible profiles have zero counts. Review the saved counts; patients will not be silently removed: ", id)
      pa$included_in_model <- FALSE
      pa$reason <- ifelse(pa$paired_profile_eligible, "eligible_pair",
        ifelse(pa$reference_cells == 0 | pa$contrast_cells == 0, "missing_profile", "below_20_cells"))
      results <- diagnostics <- models <- gene_masks <- expression <- list()
      for (ct in sort(expected_ct)) {
        chosen <- pa$pb_celltype == ct & pa$paired_profile_eligible
        patients <- sort(pa$patient_id[chosen]); n <- length(patients)
        ix <- which(md$pb_celltype == ct & md$patient_id %in% patients)
        sample_md <- md[ix, , drop = FALSE]
        sample_md <- sample_md[order(sample_md$patient_id, match(sample_md$condition, c("Normal", "Tumor"))), , drop = FALSE]
        old <- old_diag[old_diag$celltype == ct, , drop = FALSE]
        if (!isTRUE(old$n_pairs == n) || !isTRUE(old$n_profiles == nrow(sample_md)))
          stop("Pair/profile selection changed relative to original diagnostics: ", id, " / ", ct)
        old_min <- if (id == "GSE132465") old$min_cells_per_profile else old$min_profile_cells
        if (nrow(sample_md) && (length(old_min) != 1L || !isTRUE(old_min == min(sample_md$n_cells))))
          stop("Retained profile cell minimum changed relative to original diagnostics: ", id, " / ", ct)
        if ("patients" %in% names(old) && n > 0L &&
            !setequal(patients, trimws(strsplit(as.character(old$patients), ";", fixed = TRUE)[[1L]])))
          stop("Included patient identities changed relative to the saved diagnostics: ", id, " / ", ct)
        d <- data.frame(dataset = id, celltype = ct, status = "skipped_insufficient_pairs",
          n_pairs = n, n_profiles = nrow(sample_md), configured_min_cells_per_profile = 20L,
          observed_min_cells = if (nrow(sample_md)) min(sample_md$n_cells) else NA_integer_,
          n_genes_input = nrow(counts), n_genes_tested = 0L, n_FDR05 = 0L,
          design_rank = NA_integer_, nominal_residual_df = NA_integer_, stringsAsFactors = FALSE)
        if (n < 5L) {
          diagnostics[[ct]] <- d
          pa$reason[chosen] <- "celltype_insufficient_pairs"
          gene_masks[[ct]] <- setNames(rep(FALSE, nrow(counts)), rownames(counts))
          next
        }
        sample_md$patient_id <- factor(sample_md$patient_id, levels = patients)
        sample_md$condition <- factor(sample_md$condition, levels = c("Normal", "Tumor"))
        rownames(sample_md) <- sample_md$pb_id
        if (any(table(sample_md$patient_id, sample_md$condition) != 1L)) stop("Incomplete paired model: ", id, " / ", ct)
        design <- stats::model.matrix(~ patient_id + condition, data = sample_md,
          contrasts.arg = list(patient_id = stats::contr.treatment(patients),
                               condition = stats::contr.treatment(c("Normal", "Tumor"))))
        rownames(design) <- sample_md$pb_id
        coefficient <- match("conditionTumor", colnames(design))
        if (is.na(coefficient) || qr(design)$rank != ncol(design) || nrow(design) <= ncol(design))
          stop("Non-estimable model: ", id, " / ", ct)
        y <- edgeR::DGEList(counts = as.matrix(counts[, sample_md$pb_id, drop = FALSE]), group = sample_md$condition)
        keep <- do.call(edgeR::filterByExpr, c(list(y = y, group = sample_md$condition), filter_settings))
        gene_masks[[ct]] <- setNames(keep, rownames(counts))
        if (sum(keep) < 2L) stop("Too few expressed genes for fitting: ", id, " / ", ct)
        y <- y[keep, , keep.lib.sizes = FALSE]
        if (any(colSums(y$counts) <= 0)) stop("Zero filtered library: ", id, " / ", ct)
        y <- edgeR::calcNormFactors(y, method = "TMM")
        if (any(!is.finite(y$samples$norm.factors)) || any(y$samples$norm.factors <= 0)) stop("Invalid TMM factors: ", ct)
        fit <- edgeR::glmQLFit(y, design = design, dispersion = NULL, robust = TRUE, legacy = FALSE)
        test <- edgeR::glmQLFTest(fit, coef = coefficient)
        tab <- as.data.frame(edgeR::topTags(test, n = Inf, sort.by = "none")$table)
        if (nrow(tab) != sum(keep) || any(!is.finite(tab$PValue)) || any(tab$PValue < 0 | tab$PValue > 1) ||
            any(!is.finite(tab$logFC))) stop("Invalid genome-wide DE: ", id, " / ", ct)
        tab$gene <- rownames(tab); tab$celltype <- ct; tab$n_pairs <- n
        # This is computed across the complete genome-wide tested set, before panel extraction.
        tab$FDR <- stats::p.adjust(tab$PValue, method = "BH")
        tab$contrast <- "Tumor_vs_Normal"
        tab <- tab[c("gene", "celltype", "n_pairs", "logFC", "logCPM", "F", "PValue", "FDR", "contrast")]
        rownames(tab) <- NULL
        results[[ct]] <- tab
        sample_md$norm_factor <- y$samples$norm.factors
        sample_md$library_size_filtered <- y$samples$lib.size
        sample_md$effective_library_size <- y$samples$lib.size * y$samples$norm.factors
        models[[ct]] <- list(metadata = sample_md, design = design, coefficient = "conditionTumor", y = y, fit = fit, test = test)
        # Model-matched descriptive expression for a future paired Figure 3; no extra plots/CSVs.
        present_panel <- intersect(unique(unlist(panel_genes)), rownames(counts))
        lcpm <- edgeR::cpm(as.matrix(counts[present_panel, sample_md$pb_id, drop = FALSE]),
          lib.size = sample_md$effective_library_size, log = TRUE, prior.count = 2)
        expression[[ct]] <- list(logCPM = lcpm, metadata = sample_md, prior_count = 2)
        d$status <- "completed"; d$n_genes_tested <- nrow(tab); d$n_FDR05 <- sum(tab$FDR < 0.05)
        d$design_rank <- qr(design)$rank; d$nominal_residual_df <- nrow(design) - ncol(design)
        diagnostics[[ct]] <- d
        pa$included_in_model[chosen] <- TRUE; pa$reason[chosen] <- "included_pair"
        message(id, " / ", ct, ": ", n, " pairs; ", nrow(tab), " tested genes.")
      }
      if (!length(results)) stop("No completed models: ", id)
      de <- list(dataset = id, plan = plan, results = do.call(rbind, results),
        diagnostics = do.call(rbind, diagnostics), models = models, gene_filter_masks = gene_masks,
        pair_audit = pa, feature_universe = rownames(counts), profile_metadata = md, panel_expression = expression)
      rownames(de$results) <- rownames(de$diagnostics) <- NULL
      de$results <- de$results[order(de$results$celltype, de$results$FDR, de$results$gene), ]
      save_new_rds(de, checkpoint)
      rm(pb, counts, md, models, results, expression, y, fit, test); invisible(gc())
    }
    # Export only full genome-wide results and complete panel rows; audits stay in the RDS.
    write_csv(de$results, paste0(id, "_paired_pseudobulk_all_genes.csv"))
    panel <- do.call(rbind, lapply(names(panel_genes), function(pathway) {
      grid <- expand.grid(gene = panel_genes[[pathway]], celltype = de$diagnostics$celltype, stringsAsFactors = FALSE)
      idx <- match(paste(grid$gene, grid$celltype, sep = "\r"), paste(de$results$gene, de$results$celltype, sep = "\r"))
      dx <- match(grid$celltype, de$diagnostics$celltype)
      grid$panel_name <- unname(panel_names[pathway]); grid$pathway_id <- pathway
      grid$n_pairs <- de$diagnostics$n_pairs[dx]
      grid$contrast <- "Tumor_vs_Normal"
      for (col in c("logFC", "logCPM", "F", "PValue", "FDR")) grid[[col]] <- de$results[[col]][idx]
      grid$tested_by_edgeR <- !is.na(idx)
      grid$test_status <- ifelse(grid$tested_by_edgeR, "tested",
        ifelse(!grid$gene %in% de$feature_universe, "gene_absent_from_pseudobulk_input",
          ifelse(de$diagnostics$status[dx] != "completed", "celltype_insufficient_pairs", "filtered_low_expression")))
      grid[c("panel_name", "pathway_id", "gene", "celltype", "n_pairs", "contrast",
             "tested_by_edgeR", "test_status", "logFC", "logCPM", "F", "PValue", "FDR")]
    }))
    rownames(panel) <- NULL
    write_csv(panel, paste0(id, "_reactome_panels_pseudobulk_DE.csv"))
    # Summarize what changed; no result is forced to preserve an old significance call.
    old <- utils::read.csv(input_paths[[id]][["original_genomewide_DE"]], stringsAsFactors = FALSE)
    require_cols(old, c("gene", "celltype", "logFC", "FDR"), paste(id, "original DE"))
    if (anyDuplicated(old[c("gene", "celltype")])) stop("Duplicate original genome-wide DE keys: ", id)
    for (ct in de$diagnostics$celltype) {
      a <- old[old$celltype == ct, ]; b <- de$results[de$results$celltype == ct, ]
      common <- intersect(a$gene, b$gene)
      ia <- match(common, a$gene); ib <- match(common, b$gene)
      d <- de$diagnostics[de$diagnostics$celltype == ct, ]
      d$old_genes_tested <- nrow(a); d$old_FDR05 <- sum(a$FDR < 0.05, na.rm = TRUE)
      d$common_genes_tested <- length(common)
      d$common_genes_changed_sign <- sum(sign(a$logFC[ia]) != sign(b$logFC[ib]), na.rm = TRUE)
      d$old_significant_not_tested_now <- sum(a$FDR < 0.05 & !a$gene %in% b$gene, na.rm = TRUE)
      d$common_lost_FDR05 <- sum(a$FDR[ia] < 0.05 & b$FDR[ib] >= 0.05, na.rm = TRUE)
      d$common_gained_FDR05 <- sum(a$FDR[ia] >= 0.05 & b$FDR[ib] < 0.05, na.rm = TRUE)
      summary_rows[[length(summary_rows) + 1L]] <- d
    }
    rm(de, old, panel); invisible(gc())
  }
  summary_table <- do.call(rbind, summary_rows); rownames(summary_table) <- NULL
  write_csv(summary_table, "harmonization_summary.csv")
  write_csv(manifest, "input_manifest.csv")
  if (!file.exists(file.path(out, "sessionInfo.txt")))
    utils::capture.output(utils::sessionInfo(), file = file.path(out, "sessionInfo.txt"))
  write_csv(data.frame(filename = filenames, md5 = checked_md5(file.path(out, filenames))), "completed_outputs.csv")
  cat("\nCompleted: two separate SC cohorts; separate paired models within each celltype.\n",
    "GSE280311 excluded. Original inputs/results were not overwritten.\n",
    "New results: ", normalizePath(out, winslash = "/"), "\n",
    "Next review files: harmonization_summary.csv and the two *_reactome_panels_pseudobulk_DE.csv files.\n",
    "Next, run scripts/cross_cohort/02_integrate_four_cohorts.R with the same CRC_RUN_ID.\n", sep = "")
  invisible(list(output_directory = out, datasets = datasets, summary = summary_table))
}

harmonized_pseudobulk <- run_harmonized_pseudobulk()
