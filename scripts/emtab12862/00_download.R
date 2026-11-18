# From the project root, run Rscript scripts/emtab12862/00_download.R,
# then run the existing project preparation and import scripts.
# BioStudies lists these two exact files and their byte sizes. The hash pins
# were calculated from the files obtained from the official archive.
local({
  source(file.path("scripts", "shared", "_load_project.R"), local = TRUE)
  assert_packages("digest")
  accession <- cfg$emtab12862$accession
  archive <- "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/862/E-MTAB-12862/Files"
  record <- "https://www.ebi.ac.uk/biostudies/api/v1/studies/E-MTAB-12862"
  paths <- configured_path(c(cfg$emtab12862$counts_file, cfg$emtab12862$metadata_file))
  files <- c("CRC.SW.mRNA.symbol.count.txt.gz", "E-MTAB-12862.sdrf.txt")
  stopifnot(identical(accession, "E-MTAB-12862"), identical(basename(paths), files),
            length(unique(dirname(paths))) == 1L)
  urls <- paste(archive, files, sep = "/")
  sizes <- c(34630676, 528250)
  sha256 <- c("2d8cbefca1929f5b6f517a5117cc8a188e002154f71885c25d88073970daf2a7", "bde420fb8095c18cdb51c16a246c9a495193b97040c3a88254ff6ab357bee94c")
  md5 <- c("4e4cc21a128d4b2fd0763a13c8f0d391", "6cd708773b8f44446ae904f7bb7f6969")
  raw_dir <- dirname(paths[1L])
  ensure_directory(raw_dir)
  manifest <- file.path(raw_dir, "SOURCE_MANIFEST.tsv")

  verify <- function(path, i) {
    if (!isTRUE(file.info(path)$size == sizes[i]) ||
        !identical(digest::digest(path, algo = "sha256", file = TRUE), sha256[i]) ||
        !identical(unname(tools::md5sum(path)), md5[i])) {
      abort("Size or checksum mismatch for ", files[i], " (", path, ")")
    }
  }

  publish <- function(staged, destination) {
    # Prefer atomic publication. On filesystems without hard links, fs uses
    # exclusive destination creation so a concurrent writer cannot be overwritten.
    if (!isTRUE(suppressWarnings(file.link(staged, destination)))) {
      assert_packages("fs")
      fs::file_copy(staged, destination, overwrite = FALSE)
    }
  }

  fetch <- function(i) {
    staged <- tempfile(pattern = paste0(files[i], "-"), tmpdir = raw_dir, fileext = ".part")
    on.exit(unlink(staged), add = TRUE)
    status <- utils::download.file(urls[i], staged, method = "libcurl", mode = "wb")
    if (!identical(status, 0L)) abort("Download failed: ", urls[i])
    verify(staged, i)
    publish(staged, paths[i])
  }

  validate_manifest <- function(path, expected) {
    existing <- utils::read.delim(path, colClasses = "character", check.names = FALSE)
    keys <- setdiff(names(expected), "file_mtime_utc")
    if (!identical(names(existing), names(expected)) || nrow(existing) != length(files) ||
        !all(vapply(keys, function(key) identical(existing[[key]], as.character(expected[[key]])),
                    logical(1)))) {
      abort("Existing source manifest conflicts with the verified source files: ", path)
    }
  }

  present <- file.exists(paths)
  for (i in which(present)) verify(paths[i], i)
  old_options <- options(timeout = max(600, getOption("timeout")))
  tryCatch({
    for (i in which(!present)) fetch(i)
  }, finally = options(old_options))
  for (i in seq_along(paths)) verify(paths[i], i)

  provenance <- data.frame(
    accession = accession, file = files, source_url = urls, record_url = record,
    bytes = sizes, sha256 = sha256, md5 = md5,
    checksum_source = "Calculated locally from official archive downloads",
    file_mtime_utc = format(file.info(paths)$mtime, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  )
  if (!file.exists(manifest)) {
    write_manifest <- function() {
      staged <- tempfile("source-manifest-", tmpdir = raw_dir, fileext = ".part")
      on.exit(unlink(staged), add = TRUE)
      write_tsv(provenance, staged)
      publish(staged, manifest)
    }
    write_manifest()
  }
  validate_manifest(manifest, provenance)
  inform("%s verified: %d downloaded, %d already present.", accession,
         sum(!present), sum(present))
})
