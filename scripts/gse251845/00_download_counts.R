source(file.path("scripts", "shared", "_load_project.R"))

raw_dir <- dirname(configured_path(cfg$gse251845$preferred_counts_file))
ensure_directory(raw_dir)

downloads <- data.frame(
  file = c(
    basename(cfg$gse251845$preferred_counts_file),
    basename(cfg$gse251845$geo_soft_file)
  ),
  url = c(
    paste0(
      "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE251nnn/GSE251845/suppl/",
      "GSE251845_htseq_raw_counts.csv.gz"
    ),
    paste0(
      "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE251nnn/GSE251845/soft/",
      "GSE251845_family.soft.gz"
    )
  ),
  stringsAsFactors = FALSE
)

download_if_missing <- function(url, destination) {
  if (file.exists(destination) && file.info(destination)$size > 0) {
    inform("Vec postoji, preskacem download: %s", destination)
    return(invisible(destination))
  }
  ensure_directory(dirname(destination))
  temporary <- tempfile(
    pattern = paste0(basename(destination), "_"),
    tmpdir = dirname(destination),
    fileext = ".part"
  )
  on.exit(unlink(temporary), add = TRUE)
  old_timeout <- getOption("timeout")
  on.exit(options(timeout = old_timeout), add = TRUE)
  options(timeout = max(600, old_timeout))
  inform("Preuzimam %s...", basename(destination))
  status <- utils::download.file(
    url,
    destfile = temporary,
    mode = "wb",
    method = "libcurl",
    quiet = FALSE
  )
  if (!identical(status, 0L) || !file.exists(temporary) ||
      file.info(temporary)$size == 0) {
    abort("Download nije uspeo: ", url)
  }
  if (!file.rename(temporary, destination)) {
    abort("Ne mogu da preimenujem privremeni download u: ", destination)
  }
  invisible(destination)
}

downloaded_paths <- file.path(raw_dir, downloads$file)
for (i in seq_len(nrow(downloads))) {
  download_if_missing(downloads$url[i], downloaded_paths[i])
}

manifest <- data.frame(
  file = downloads$file,
  source_url = downloads$url,
  bytes = unname(file.info(downloaded_paths)$size),
  md5 = unname(tools::md5sum(downloaded_paths)),
  downloaded_or_verified_on = format(Sys.Date(), "%Y-%m-%d"),
  stringsAsFactors = FALSE
)
write_tsv(manifest, file.path(raw_dir, "SOURCE_MANIFEST.tsv"))
inform("GSE251845 author provided count matrix and GEO metadata are ready.")
