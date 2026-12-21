ui_browse_default_extensions <- function() {
  c(".csv", ".tsv", ".txt", ".tab", ".gz")
}

ui_browse_normalize <- function(path) {
  path <- as.character(path %||% "")[1]
  if (!nzchar(path) || is.na(path)) {
    return(NA_character_)
  }
  normalizePath(path, winslash = "/", mustWork = FALSE)
}

ui_browse_start_dir <- function(current_path = "", output_dir = NULL) {
  cur <- as.character(current_path %||% "")[1]
  if (nzchar(cur) && !is.na(cur)) {
    if (dir.exists(cur)) {
      return(ui_browse_normalize(cur))
    }
    parent <- dirname(cur)
    if (nzchar(parent) && dir.exists(parent)) {
      return(ui_browse_normalize(parent))
    }
  }
  out <- as.character(output_dir %||% getOption("cpopvar.output_dir", "") %||% "")[1]
  if (nzchar(out) && dir.exists(out)) {
    return(ui_browse_normalize(out))
  }
  ui_browse_normalize(path.expand("~"))
}

ui_browse_parent <- function(path) {
  path <- ui_browse_normalize(path)
  if (is.na(path)) {
    return(NA_character_)
  }
  parent <- ui_browse_normalize(dirname(path))
  if (is.na(parent) || identical(tolower(parent), tolower(path))) {
    return(NA_character_)
  }
  parent
}

#' Breadcrumb segments of a folder path (label and full path of each level)
#'
#' @return A data.frame with `label` and `path`, from the drive / root down to
#'   the folder itself.
#' @keywords internal
ui_browse_breadcrumbs <- function(path) {
  path <- ui_browse_normalize(path)
  empty <- data.frame(label = character(), path = character(), stringsAsFactors = FALSE)
  if (is.na(path) || !nzchar(path)) {
    return(empty)
  }
  parts <- strsplit(path, "/", fixed = TRUE)[[1]]
  rooted <- startsWith(path, "/")
  parts <- parts[nzchar(parts)]
  if (!length(parts) && !rooted) {
    return(empty)
  }
  labels <- if (rooted) c("/", parts) else parts
  out_path <- character(length(labels))
  for (i in seq_along(labels)) {
    if (rooted) {
      out_path[[i]] <- if (i == 1L) "/" else paste0("/", paste(parts[seq_len(i - 1L)], collapse = "/"))
    } else {
      out_path[[i]] <- if (i == 1L) paste0(parts[[1]], "/") else paste(parts[seq_len(i)], collapse = "/")
    }
  }
  data.frame(label = labels, path = out_path, stringsAsFactors = FALSE)
}

#' Example path of each input file, relative to the example-data folder
#'
#' Same layout as `cpopvar_example_data()`. The Input page shows these under
#' the file boxes so that it is clear that a file (not a folder) is wanted.
#'
#' @keywords internal
ui_input_path_hints <- function() {
  c(
    main_data = "all_combined_data.csv",
    annotations = "annotations/Annotations4.csv",
    genome_regions = "species_genome_regions.csv",
    group_info = "group_info.csv",
    species_order = "species_label_order.csv",
    gene_function_mapping = "gene_function_map.csv"
  )
}

ui_browse_windows_drives <- function() {
  if (!identical(.Platform$OS.type, "windows")) {
    return(character())
  }
  letters <- paste0(LETTERS, ":/")
  found <- letters[dir.exists(letters)]
  unname(vapply(found, ui_browse_normalize, character(1)))
}

ui_browse_file_matches <- function(name, extensions, show_all = FALSE) {
  if (isTRUE(show_all)) {
    return(TRUE)
  }
  ext <- unique(tolower(as.character(extensions %||% ui_browse_default_extensions())))
  ext <- ext[nzchar(ext)]
  n <- tolower(as.character(name)[1])
  any(vapply(ext, function(e) {
    e <- if (startsWith(e, ".")) e else paste0(".", e)
    endsWith(n, e)
  }, logical(1)))
}

ui_browse_list_dir <- function(path,
                               extensions = ui_browse_default_extensions(),
                               show_all = FALSE,
                               directories_only = FALSE) {
  path <- ui_browse_normalize(path)
  empty <- data.frame(name = character(), path = character(), is_dir = logical(), stringsAsFactors = FALSE)
  if (is.na(path) || !nzchar(path)) {
    return(list(
      ok = FALSE, path = NA_character_, parent = NA_character_,
      drives = ui_browse_windows_drives(), dirs = empty, files = empty,
      error = "No folder selected."
    ))
  }
  readable <- tryCatch({
    info <- file.info(path)
    isTRUE(info$isdir) && !is.na(info$isdir)
  }, error = function(e) FALSE)
  if (!isTRUE(readable)) {
    return(list(
      ok = FALSE, path = path, parent = ui_browse_parent(path),
      drives = ui_browse_windows_drives(), dirs = empty, files = empty,
      error = "Cannot read this folder."
    ))
  }
  names_found <- tryCatch(
    list.files(path, all.files = FALSE, no.. = TRUE, include.dirs = TRUE),
    error = function(e) e
  )
  if (inherits(names_found, "error")) {
    return(list(
      ok = FALSE, path = path, parent = ui_browse_parent(path),
      drives = ui_browse_windows_drives(), dirs = empty, files = empty,
      error = "Cannot read this folder."
    ))
  }
  if (length(names_found) == 0L) {
    return(list(
      ok = TRUE, path = path, parent = ui_browse_parent(path),
      drives = ui_browse_windows_drives(), dirs = empty, files = empty,
      error = NULL
    ))
  }
  full <- file.path(path, names_found)
  info <- tryCatch(file.info(full, extra_cols = FALSE), error = function(e) NULL)
  if (is.null(info)) {
    return(list(
      ok = FALSE, path = path, parent = ui_browse_parent(path),
      drives = ui_browse_windows_drives(), dirs = empty, files = empty,
      error = "Cannot read this folder."
    ))
  }
  is_dir <- !is.na(info$isdir) & info$isdir
  is_dir[is.na(is_dir)] <- FALSE
  ord <- order(tolower(names_found), names_found)
  names_found <- names_found[ord]
  full <- full[ord]
  is_dir <- is_dir[ord]
  full <- vapply(full, ui_browse_normalize, character(1))
  dir_ix <- which(is_dir)
  file_ix <- which(!is_dir)
  dirs <- data.frame(
    name = names_found[dir_ix],
    path = full[dir_ix],
    is_dir = rep(TRUE, length(dir_ix)),
    stringsAsFactors = FALSE
  )
  files <- data.frame(
    name = names_found[file_ix],
    path = full[file_ix],
    is_dir = rep(FALSE, length(file_ix)),
    stringsAsFactors = FALSE
  )
  if (!isTRUE(directories_only) && nrow(files) > 0L) {
    keep <- vapply(files$name, ui_browse_file_matches, logical(1),
                   extensions = extensions, show_all = show_all)
    files <- files[keep, , drop = FALSE]
  } else if (isTRUE(directories_only)) {
    files <- empty
  }
  list(
    ok = TRUE, path = path, parent = ui_browse_parent(path),
    drives = ui_browse_windows_drives(), dirs = dirs, files = files,
    error = NULL
  )
}
