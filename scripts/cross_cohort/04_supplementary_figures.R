# GSE294300 supplementary figures from saved checkpoints and marker summaries.
# FigS1: QC; FigS2: annotated UMAP; FigS3: canonical-marker DotPlot.
# No filtering, normalization, clustering, annotation, or differential expression is run.
source(file.path("R", "project_utils.R"))
source(file.path("R", "qc_utils.R"))

run_supplementary_figures <- function() {
  root <- find_project_root()
  run_dir <- cross_cohort_run_dir(root)
  require_packages(c("Seurat", "SeuratObject", "ggplot2", "patchwork", "png", "ragg"))
  if (!capabilities("cairo")) stop("Cairo support is required for Arial PDF exports.")
  config <- read_project_config("gse294300", root)
  checkpoints <- file.path(root, unlist(config$files[c("seurat_raw", "qc_filtered", "annotated")]))
  names(checkpoints) <- c("raw", "filtered", "annotated")
  inputs <- c(checkpoints,
    dotplot = file.path(root, config$results_dir, "GSE294300_canonical_marker_dotplot_data.csv"),
    configuration = file.path(root, "config", "gse294300.R"),
    figure_script = file.path(root, "scripts", "cross_cohort", "04_supplementary_figures.R"),
    project_helpers = file.path(root, "R", "project_utils.R"),
    plot_helpers = file.path(root, "R", "qc_utils.R"))
  out <- file.path(root, "results", "figures")
  record_dir <- file.path(run_dir, "supplementary_figures")
  completion <- file.path(record_dir, "completed_outputs.csv")
  provenance <- file.path(record_dir, "Figure_inputs.csv")
  files <- file.path("results", "figures", as.vector(outer(paste0("FigS", 1:3), c(".pdf", ".png"), paste0)))
  for (path in c(inputs, file.path(root, files), record_dir)) check_run_path(path, root)
  assert_files_exist(inputs, "Supplementary figure input")
  hashes <- checked_md5(inputs)
  records <- data.frame(input = names(inputs), path = repository_paths(inputs, root), md5 = hashes)
  if (dir.exists(record_dir)) {
    assert_files_exist(c(completion, provenance), "Supplementary export record")
    verify_output_hashes(read.csv(completion), files, checked_md5(file.path(root, files)), exact = TRUE)
    if (!identical(read.csv(provenance, stringsAsFactors = FALSE), records))
      stop("Supplementary inputs changed; existing exports were preserved.")
    message("Supplementary figures already complete; no files were written.")
    return(invisible(out))
  }
  if (any(file.exists(file.path(root, files))))
    stop("Supplementary figure destination contains this script's outputs; nothing was overwritten.")
  dot <- utils::read.csv(inputs[["dotplot"]], stringsAsFactors = FALSE,
                         check.names = FALSE)
  required <- c("features.plot", "id", "pct.exp", "avg.exp.scaled")
  if (!all(required %in% names(dot))) {
    stop("DotPlot CSV does not have expected Seurat columns: ",
         paste(setdiff(required, names(dot)), collapse = ", "), call. = FALSE)
  }
  dot$features.plot <- as.character(dot$features.plot)
  dot$id <- as.character(dot$id)
  dot$pct.exp <- as.numeric(dot$pct.exp)
  dot$avg.exp.scaled <- as.numeric(dot$avg.exp.scaled)
  if (!nrow(dot) || anyNA(dot[, required]) || any(!nzchar(trimws(dot$features.plot))) ||
      any(!nzchar(trimws(dot$id))) || any(!is.finite(dot$pct.exp)) ||
      any(dot$pct.exp < 0 | dot$pct.exp > 100) || any(!is.finite(dot$avg.exp.scaled))) {
    stop("Invalid or missing DotPlot values in cached CSV.", call. = FALSE)
  }
  # Rebuild only plot layers from immutable metadata and stored UMAP coordinates.
  # Saved metrics and coordinates are plotted without changing the checkpoints.
  temporary <- tempfile("crc-publication-panels-")
  dir.create(temporary)
  on.exit(unlink(temporary, recursive = TRUE), add = TRUE)
  panel_pngs <- character(2)
  qc_metadata <- vector("list", 2)
  for (i in 1:2) {
    object <- readRDS(checkpoints[i])
    md <- object[[]]
    features <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo")
    stopifnot(all(features %in% names(md)), !anyDuplicated(rownames(md)),
              setequal(unique(as.character(md$condition)), c("Normal", "Tumor")))
    qc_metadata[[i]] <- md[, c("condition", features)]
    plot <- qc_violin_plot(object, features, "condition", ncol = 4) &
      ggplot2::scale_x_discrete(labels = c(Normal = "NAT", Tumor = "Tumor")) &
      ggplot2::labs(x = "Tissue condition")
    panel_pngs[i] <- file.path(temporary, paste0("qc-", i, ".png"))
    ggplot2::ggsave(panel_pngs[i], plot, width = 13, height = 4.5, dpi = 300, bg = "white", device = ragg::agg_png)
    stopifnot(identical(md[, c("condition", features)], qc_metadata[[i]]))
    rm(object, plot, md); invisible(gc())
  }
  object <- readRDS(checkpoints[["annotated"]])
  membership <- object[[]][, c("seurat_clusters", "broad_celltype"), drop = FALSE]
  coordinates <- SeuratObject::Embeddings(object[["umap"]])
  umap <- Seurat::DimPlot(object, reduction = "umap", group.by = "broad_celltype",
                          label = TRUE, repel = TRUE, raster = TRUE, pt.size = 0.1) +
    Seurat::NoLegend() + ggplot2::labs(title = NULL, x = "UMAP 1", y = "UMAP 2")
  # Preserve hue assignments and increase contrast by reducing RGB brightness by 20%.
  built <- ggplot2::ggplot_build(umap)
  scale <- built$plot$scales$get_scales("colour")
  levels <- scale$get_limits()
  rgb <- grDevices::col2rgb(scale$map(levels)) / 255
  palette <- grDevices::rgb(rgb[1, ] * 0.8, rgb[2, ] * 0.8, rgb[3, ] * 0.8)
  umap <- umap + ggplot2::scale_colour_manual(values = stats::setNames(palette, levels))
  umap_png <- file.path(temporary, "umap.png")
  ggplot2::ggsave(umap_png, umap, width = 11, height = 8, dpi = 300, bg = "white", device = ragg::agg_png)
  stopifnot(identical(coordinates, SeuratObject::Embeddings(object[["umap"]])),
            identical(membership, object[[]][, c("seurat_clusters", "broad_celltype"), drop = FALSE]))
  rm(object, umap, built); invisible(gc())
  panels <- lapply(c(panel_pngs, umap_png), png::readPNG)
  names(panels) <- c("A", "B", "C")
  if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Cannot create: ", out)
  out_dir <- out
  # Page coordinates are in millimetres, measured from the TOP LEFT.
  # Explicit positions avoid white space introduced by ggdraw/patchwork containers.
  new_canvas <- function() {
    grid::grid.newpage()
    grid::grid.rect(gp = grid::gpar(col = NA, fill = "white"))
  }
  heading <- function(tag, title, y_top, page_h) {
    grid::grid.text(tag, x = grid::unit(4, "mm"),
                    y = grid::unit(page_h - y_top, "mm"),
                    just = "left", gp = grid::gpar(fontfamily = "Arial",
                                                   fontface = "bold", fontsize = 12))
    grid::grid.text(title, x = grid::unit(14, "mm"),
                    y = grid::unit(page_h - y_top, "mm"),
                    just = "left", gp = grid::gpar(fontfamily = "Arial", fontsize = 9))
  }
  place_png <- function(img, left, top, box_w, box_h, page_h) {
    aspect <- dim(img)[2] / dim(img)[1]
    w <- min(box_w, box_h * aspect)
    h <- w / aspect
    grid::grid.raster(img,
                      x = grid::unit(left + box_w / 2, "mm"),
                      y = grid::unit(page_h - top - box_h / 2, "mm"),
                      width = grid::unit(w, "mm"), height = grid::unit(h, "mm"),
                      interpolate = TRUE)
  }

  # Open/close one graphics device per output. PDF vector headings + embedded PNGs.
  export_grid <- function(basename, width_mm, height_mm, painter) {
    for (format in c("pdf", "png")) {
      dest <- file.path(out_dir, paste0(basename, ".", format))
      if (file.exists(dest)) stop("Refusing to overwrite: ", dest)
      if (format == "pdf") {
        grDevices::cairo_pdf(dest, width = width_mm / 25.4,
                             height = height_mm / 25.4,
                             family = "Arial", bg = "white")
      } else {
        grDevices::png(dest, width = width_mm, height = height_mm,
                       units = "mm", res = 600, bg = "white")
      }
      tryCatch(painter(), finally = grDevices::dev.off())
      message("Created: ", normalizePath(dest, winslash = "/"))
    }
  }

  # FIG S1: two vertically stacked QC panels.
  export_grid("FigS1", 180, 147, function() {
    new_canvas()
    heading("A", "Quality control before filtering", 7, 147)
    place_png(panels[["A"]], left = 4, top = 12, box_w = 172,
              box_h = 61, page_h = 147)
    heading("B", "Quality control after filtering", 80, 147)
    place_png(panels[["B"]], left = 4, top = 85, box_w = 172,
              box_h = 59, page_h = 147)
  })

  # FIG S2: reviewed broad-cell-type UMAP.
  export_grid("FigS2", 180, 145, function() {
    new_canvas()
    place_png(panels[["C"]], left = 2, top = 3, box_w = 176,
              box_h = 139, page_h = 145)
  })

  # FigS3 uses the saved Seurat percent-expressed and scaled-expression values.
  marker_order <- unique(dot$features.plot)
  cluster_order <- unique(dot$id)
  if (all(grepl("^[0-9]+$", cluster_order))) {
    cluster_order <- as.character(sort(as.integer(cluster_order)))
  }
  dot$features.plot <- factor(dot$features.plot, levels = marker_order)
  dot$id <- factor(dot$id, levels = cluster_order)

  p <- ggplot2::ggplot(dot, ggplot2::aes(
    x = features.plot, y = id, size = pct.exp, colour = avg.exp.scaled)) +
    ggplot2::geom_point() +
    ggplot2::scale_size_continuous(name = "Percent expressed",
                                   limits = c(0, 100), breaks = c(0, 25, 50, 75, 100),
                                   range = c(0.15, 3)) +
    ggplot2::scale_colour_gradientn(name = "Average expression\n(scaled)",
                                    colours = c("#D1D1D1", "#A788EB", "#1538FF")) +
    ggplot2::labs(x = NULL, y = "Seurat cluster") +
    ggplot2::theme_classic(base_size = 8, base_family = "Arial") +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 75, hjust = 1,
                                          vjust = 1, size = 7.2, face = "italic"),
      axis.text.y = ggplot2::element_text(size = 8),
      axis.title.y = ggplot2::element_text(size = 9),
      axis.ticks = ggplot2::element_blank(),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 8),
      legend.text = ggplot2::element_text(size = 7),
      plot.margin = ggplot2::margin(5, 5, 5, 5))

  for (fmt in c("pdf", "png")) {
    dest <- file.path(out_dir, paste0("FigS3.", fmt))
    if (file.exists(dest)) stop("Refusing to overwrite: ", dest)
    ggplot2::ggsave(dest, plot = p, width = 180, height = 155,
                    units = "mm", dpi = 600, bg = "white",
                    device = if (fmt == "pdf") grDevices::cairo_pdf else ragg::agg_png)
    message("Created: ", normalizePath(dest, winslash = "/"))
  }

  stopifnot(identical(hashes, checked_md5(inputs)))
  if (!dir.create(record_dir, recursive = TRUE)) stop("Cannot create supplementary export records.")
  write.csv(records, provenance, row.names = FALSE)
  write.csv(data.frame(filename = files, md5 = checked_md5(file.path(root, files))),
            completion, row.names = FALSE)
  message("Created FigS1, FigS2 and FigS3 in PDF and 600-dpi PNG formats: ", out)
  invisible(out)
}
run_supplementary_figures()
