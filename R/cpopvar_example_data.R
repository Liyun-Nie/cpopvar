ui_tutorial_6sp_package_dir <- function() {
  path <- system.file("extdata", "tutorial_6sp", package = "cpopvar")
  if (!nzchar(path)) {
    path <- file.path("inst", "extdata", "tutorial_6sp")
  }
  if (dir.exists(path)) {
    return(normalizePath(path, winslash = "/", mustWork = FALSE))
  }
  NA_character_
}

ui_tutorial_6sp_dir <- function() {
  ui_tutorial_6sp_package_dir()
}

ui_tutorial_6sp_column_mappings <- function() {
  list(
    main_data = list(
      species = "V2",
      position = "V3",
      var_type = "V4",
      region_type = "V8",
      gene = "V14",
      sample_id = "sample_id",
      ref_allele = "V5",
      alt_allele = "V6",
      functional_annotation = "V12"
    ),
    genome_regions = list(
      species = "species",
      lsc_start = "lsc_start",
      lsc_end = "lsc_end",
      ir_start = "ir_start",
      ir_end = "ir_end",
      ssc_start = "ssc_start",
      ssc_end = "ssc_end",
      total_length = "total_length",
      special_handling = "special_handling"
    )
  )
}

ui_tutorial_6sp_archive_main <- function(root) {
  cands <- c(
    file.path(root, "all_combined_data.csv.xz"),
    file.path(root, "all_combined_data.csv.gz"),
    file.path(root, "all_combined_data.csv")
  )
  hit <- cands[file.exists(cands)]
  if (length(hit) == 0L) NA_character_ else hit[[1]]
}

ui_copy_file_unless <- function(from, to, overwrite) {
  if (file.exists(to) && !isTRUE(overwrite)) {
    return(invisible(to))
  }
  dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
  ok <- file.copy(from, to, overwrite = TRUE)
  if (!isTRUE(ok)) {
    stop(sprintf("Could not copy %s to %s", from, to), call. = FALSE)
  }
  invisible(to)
}

ui_decompress_main_table <- function(archive, dest_csv, overwrite) {
  if (file.exists(dest_csv) && !isTRUE(overwrite)) {
    return(invisible(dest_csv))
  }
  dir.create(dirname(dest_csv), recursive = TRUE, showWarnings = FALSE)
  if (grepl("\\.csv$", archive, ignore.case = TRUE) &&
      !grepl("\\.(gz|xz)$", archive, ignore.case = TRUE)) {
    ui_copy_file_unless(archive, dest_csv, overwrite = TRUE)
    return(invisible(dest_csv))
  }
  con <- if (grepl("\\.xz$", archive, ignore.case = TRUE)) {
    xzfile(archive, "rb")
  } else {
    gzfile(archive, "rb")
  }
  on.exit(close(con), add = TRUE)
  chunks <- list()
  repeat {
    b <- readBin(con, what = "raw", n = 1024L * 1024L)
    if (length(b) == 0L) {
      break
    }
    chunks[[length(chunks) + 1L]] <- b
  }
  writeBin(unlist(chunks, use.names = FALSE), dest_csv)
  invisible(dest_csv)
}

#' Copy the packaged six-species example data
#'
#' Public chloroplast genomes from six species (two rice, two soybean, two
#' cotton). Copies tables into `dest` and decompresses the main variant table.
#' Existing files in `dest` are kept unless `overwrite = TRUE`.
#'
#' @param dest Directory to write. Default
#'   `file.path(tempdir(), "cpopvar_example_6sp")`.
#' @param overwrite Replace files that already exist in `dest`.
#' @param quiet If `TRUE`, do not print the usage hint.
#'
#' @return A named list of absolute paths matching the Input & QC boxes:
#'   `main_data`, `annotations`, `genome_regions`, `group_info`,
#'   `species_order`, `gene_function_mapping`.
#' @export
#' @examples
#' \dontrun{
#' paths <- cpopvar_example_data()
#' paths$main_data
#' }
cpopvar_example_data <- function(dest = NULL, overwrite = FALSE, quiet = FALSE) {
  root <- ui_tutorial_6sp_package_dir()
  if (is.na(root)) {
    stop("Packaged example data were not found in inst/extdata/tutorial_6sp.", call. = FALSE)
  }
  if (is.null(dest) || !nzchar(as.character(dest)[1])) {
    dest <- file.path(tempdir(), "cpopvar_example_6sp")
  }
  dest <- normalizePath(dest, winslash = "/", mustWork = FALSE)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  archive <- ui_tutorial_6sp_archive_main(root)
  if (is.na(archive)) {
    stop("Packaged main variant table is missing.", call. = FALSE)
  }
  main <- ui_decompress_main_table(archive, file.path(dest, "all_combined_data.csv"), overwrite)
  spec <- list(
    annotations = c("annotations/Annotations4.csv", "annotations/Annotations4.csv"),
    genome_regions = c("species_genome_regions.csv", "species_genome_regions.csv"),
    group_info = c("group_info.csv", "group_info.csv"),
    species_order = c("species_label_order.csv", "species_label_order.csv"),
    gene_function_mapping = c("gene_function_map.csv", "gene_function_map.csv")
  )
  out <- list(main_data = normalizePath(main, winslash = "/", mustWork = FALSE))
  for (nm in names(spec)) {
    from <- file.path(root, spec[[nm]][[1]])
    to <- file.path(dest, spec[[nm]][[2]])
    if (!file.exists(from)) {
      stop(sprintf("Packaged example file missing: %s", spec[[nm]][[1]]), call. = FALSE)
    }
    ui_copy_file_unless(from, to, overwrite)
    out[[nm]] <- normalizePath(to, winslash = "/", mustWork = FALSE)
  }
  if (!isTRUE(quiet)) {
    message("Paste these paths into Input & QC, or use Browse. See Help \u203a Example data.")
  }
  out
}

ui_tutorial_6sp_inputs <- function() {
  paths <- tryCatch(cpopvar_example_data(quiet = TRUE), error = function(e) NULL)
  if (is.null(paths) || is.null(paths$main_data) || !file.exists(paths$main_data)) {
    return(NULL)
  }
  list(
    input_files = paths,
    column_mappings = ui_tutorial_6sp_column_mappings(),
    dataset_name = "tutorial_6sp"
  )
}
