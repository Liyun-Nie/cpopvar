#' Build an export package from pinned Analysis runs

#' @param session_dir Path to one session directory.
ui_session_config <- function(session_dir) {
  ui_safe_read_yaml(file.path(session_dir, "results", "config_used.yml"))
}

ui_session_summary <- function(session_dir) {
  path <- file.path(session_dir, "results", "run_summary.rds")
  if (!file.exists(path)) {
    return(NULL)
  }
  tryCatch(readRDS(path), error = function(e) NULL)
}

ui_package_version_string <- function() {
  v <- tryCatch(as.character(utils::packageVersion("cpopvar")), error = function(e) NA_character_)
  if (is.na(v) || !nzchar(v)) {
    desc <- ui_package_file("DESCRIPTION")
    if (file.exists(file.path(dirname(desc), "DESCRIPTION"))) {
      d <- read.dcf(file.path(dirname(desc), "DESCRIPTION"))
      v <- d[1, "Version"]
    } else if (file.exists("DESCRIPTION")) {
      d <- read.dcf("DESCRIPTION")
      v <- d[1, "Version"]
    }
  }
  as.character(v)
}

#' Fill methods.md from config_used.yml / run_summary.rds facts only
#'
#' @export
#' @param session_dir Path to one session directory.
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_methods_md <- function(session_dir, module = NULL) {
  cfg <- ui_session_config(session_dir)
  sm <- ui_session_summary(session_dir)
  module <- ui_canonical_module(module %||% NA_character_)
  if (identical(module, "reporting")) {
    return(ui_summary_methods_md(session_dir, cfg))
  }
  ver <- sm$package_version %||% sm$cpopvar_version %||% ui_package_version_string()
  rver <- sm$r_version %||% paste(R.version$major, R.version$minor, sep = ".")
  tasks <- character(0)
  if (!is.null(cfg$analysis_tasks)) {
    tasks <- names(cfg$analysis_tasks)[vapply(
      cfg$analysis_tasks,
      function(t) isTRUE(t$enabled %||% FALSE),
      logical(1)
    )]
  }
  thr <- cfg$analysis_tasks$filtering$parameters$thresholds
  thr_txt <- if (is.list(thr) && length(thr)) {
    paste(sprintf("%s %s", names(thr), unlist(thr)), collapse = ", ")
  } else {
    "not recorded"
  }
  vtypes <- NULL
  if (!is.na(module) && !is.null(cfg$analysis_tasks[[module]]$parameters$data_scoping$target_var_types)) {
    vtypes <- cfg$analysis_tasks[[module]]$parameters$data_scoping$target_var_types
  }
  if (is.null(vtypes)) {
    vtypes <- cfg$analysis_tasks$M03_hotspot$parameters$data_scoping$target_var_types %||%
      cfg$analysis_tasks$M01_distribution$parameters$data_scoping$target_var_types
  }
  vtypes_txt <- if (is.null(vtypes)) "not recorded" else paste(unlist(vtypes), collapse = ", ")
  freq <- cfg$analysis_tasks$M03_hotspot$parameters$frequency_percentile %||%
    cfg$analysis_tasks$M04_igs_hotspot$parameters$hotspot_parameters$frequency_percentile
  min_n <- cfg$analysis_tasks$M03_hotspot$parameters$min_species_number %||%
    cfg$analysis_tasks$M04_igs_hotspot$parameters$hotspot_parameters$min_species_number
  fu <- cfg$analysis_tasks$normalization$parameters$frequency_unit
  ra <- cfg$analysis_tasks$normalization$parameters$rna_aggregation
  lines <- c(
    "# Methods record",
    "",
    "This paragraph lists facts copied from config_used.yml and run_summary.rds.",
    "It does not interpret results or make statistical claims.",
    "",
    sprintf("- cpopvar version: %s", ver),
    sprintf("- R version: %s", rver),
    sprintf("- Modules run: %s", paste(tasks, collapse = ", ")),
    sprintf("- Filtering thresholds: %s", thr_txt),
    sprintf("- Variant types: %s", vtypes_txt),
    sprintf("- Normalization frequency unit: %s", fu %||% "not recorded"),
    sprintf("- RNA aggregation: %s", ra %||% "not recorded")
  )
  if (!is.null(freq)) {
    lines <- c(lines, sprintf("- frequency_percentile: %s", freq))
  }
  if (!is.null(min_n)) {
    lines <- c(lines, sprintf("- min_species_number: %s", min_n))
  }
  lines <- c(
    lines,
    "",
    "Rerun with the same input files: cpopvar::run_analysis(config_file = \"config_used.yml\"); on another computer, first edit the input file paths in config_used.yml."
  )
  paste(lines, collapse = "\n")
}

#' methods.md of a summary-figure job: its source runs and options
#' @keywords internal
ui_summary_methods_md <- function(session_dir, cfg = NULL) {
  cfg <- cfg %||% ui_session_config(session_dir)
  ver <- ui_package_version_string()
  src <- unlist(cfg$session_info$source_jobs %||% list())
  opt <- cfg$analysis_tasks$reporting$parameters$summary_figure %||% list()
  as_txt <- function(x, none = "default") {
    x <- as.character(unlist(x))
    if (length(x) == 0L) none else paste(x, collapse = ", ")
  }
  lines <- c(
    "# Methods record",
    "",
    "This summary figure only plots result tables that the source runs already wrote;",
    "no test or statistic was computed for it.",
    "",
    sprintf("- cpopvar version: %s", ver),
    sprintf("- R version: %s", paste(R.version$major, R.version$minor, sep = ".")),
    sprintf("- Source runs: %s", if (length(src)) paste(sprintf("%s = %s", names(src), src), collapse = "; ") else "not recorded"),
    sprintf("- Preprocessing fingerprint: %s", cfg$session_info$pre_fingerprint %||% "not recorded"),
    sprintf("- M02 single-factor panels: %s", as_txt(opt$m02_single)),
    sprintf("- M02 dual-factor panel: %s", as_txt(opt$m02_dual)),
    sprintf("- Highlighted loci: %s", as_txt(opt$highlight_loci, "none")),
    sprintf("- Most loci per hotspot panel: %s", opt$max_loci %||% 40),
    "",
    "Panel sources and the draft legend are in summary_figure_sources.csv and summary_figure_legend.txt;",
    "the full record is summary_config_used.yml."
  )
  paste(lines, collapse = "\n")
}

# Files a run exports besides its listed figures and tables.
ui_extra_export_files <- function(session_dir, module) {
  if (!identical(ui_canonical_module(module), "reporting")) {
    return(character())
  }
  p <- file.path(session_dir, "results", "plots", "summary_report", "summary_config_used.yml")
  p[file.exists(p)]
}

ui_copy_if_exists <- function(from, to) {
  if (is.na(from) || !file.exists(from)) {
    return(FALSE)
  }
  dir.create(dirname(to), recursive = TRUE, showWarnings = FALSE)
  file.copy(from, to, overwrite = TRUE)
}

ui_write_export_config <- function(session_dir, dest) {
  cfg <- ui_session_config(session_dir)
  if (is.null(cfg)) {
    return(FALSE)
  }
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  ui_save_config_yaml(ui_config_for_export(cfg), dest)
  file.exists(dest)
}

#' Assemble a folder of selected runs for export
#'
#' @param output_dir App output directory.
#' @param sessions Data frame with `session_id`, `module`, and `path` or `session_path`.
#' @param dest Destination folder. Default `<output_dir>/exports/<timestamp>/`.
#' @param zip If `TRUE`, try `utils::zip` after writing the folder.
#' @return A list with `dest`, `manifest`, `zip_path`, and `ok`.
#' @export
ui_build_export_package <- function(output_dir, sessions, dest = NULL, zip = TRUE) {
  if (is.null(sessions) || !is.data.frame(sessions) || nrow(sessions) == 0L) {
    sessions <- data.frame(
      session_id = character(), module = character(), path = character(),
      stringsAsFactors = FALSE
    )
  }
  if (!"path" %in% names(sessions) && "session_path" %in% names(sessions)) {
    sessions$path <- sessions$session_path
  }
  pins <- sessions
  if (is.null(dest) || !nzchar(as.character(dest)[1])) {
    dest <- file.path(output_dir, "exports", format(Sys.time(), "%Y%m%d_%H%M%S"))
  }
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  dest <- normalizePath(dest, winslash = "/", mustWork = TRUE)
  man_rows <- list()
  add_man <- function(path, module, session_id) {
    if (!file.exists(path)) {
      return()
    }
    rel <- substring(normalizePath(path, winslash = "/", mustWork = TRUE), nchar(dest) + 2L)
    man_rows[[length(man_rows) + 1L]] <<- data.frame(
      file = rel,
      module = module %||% "",
      session = session_id %||% "",
      size = file.info(path)$size,
      stringsAsFactors = FALSE
    )
  }
  if (nrow(pins) == 0L) {
    man <- data.frame(file = character(), module = character(), session = character(), size = numeric(), stringsAsFactors = FALSE)
    utils::write.csv(man, file.path(dest, "MANIFEST.csv"), row.names = FALSE)
    add_man(file.path(dest, "MANIFEST.csv"), "", "")
    return(list(dest = dest, manifest = man, zip_path = NA_character_, ok = TRUE, n_pins = 0L))
  }
  for (i in seq_len(nrow(pins))) {
    session_id <- pins$session_id[[i]]
    module <- ui_canonical_module(pins$module[[i]])
    session_dir <- pins$path[[i]]
    if (!dir.exists(session_dir)) {
      listed <- ui_list_sessions(output_dir)
      hit <- Filter(function(s) identical(s$session_id, session_id), listed)
      if (length(hit) > 0L) {
        session_dir <- hit[[1]]$path
      }
    }
    folder <- file.path(dest, paste(session_id, ui_module_short_id(module), sep = "_"))
    dir.create(file.path(folder, "figures"), recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(folder, "tables"), recursive = TRUE, showWarnings = FALSE)
    arts <- ui_list_module_artifacts(session_dir, module)
    for (j in seq_len(nrow(arts))) {
      kind <- arts$kind[[j]]
      dest_sub <- if (kind %in% c("png", "pdf", "svg")) "figures" else "tables"
      to <- file.path(folder, dest_sub, arts$name[[j]])
      if (isTRUE(ui_copy_if_exists(arts$path[[j]], to))) {
        add_man(to, module, session_id)
      }
    }
    for (extra in ui_extra_export_files(session_dir, module)) {
      to <- file.path(folder, "tables", basename(extra))
      if (isTRUE(ui_copy_if_exists(extra, to))) {
        add_man(to, module, session_id)
      }
    }
    cfg_dst <- file.path(folder, "config_used.yml")
    if (isTRUE(ui_write_export_config(session_dir, cfg_dst))) {
      add_man(cfg_dst, module, session_id)
    }
    st <- ui_read_session_status(session_dir)
    if (!is.na(st$log_path) && file.exists(st$log_path)) {
      log_dst <- file.path(folder, "run.log")
      if (isTRUE(ui_copy_if_exists(st$log_path, log_dst))) {
        add_man(log_dst, module, session_id)
      }
    }
    methods_path <- file.path(folder, "methods.md")
    writeLines(ui_methods_md(session_dir, module), methods_path)
    add_man(methods_path, module, session_id)
    legends_df <- tryCatch(ui_build_figure_legends(module, session_dir), error = function(e) NULL)
    if (!is.null(legends_df) && is.data.frame(legends_df) && nrow(legends_df) > 0L) {
      legends_dst <- file.path(folder, "tables", "figure_legends.csv")
      dir.create(dirname(legends_dst), recursive = TRUE, showWarnings = FALSE)
      utils::write.csv(legends_df, legends_dst, row.names = FALSE)
      add_man(legends_dst, module, session_id)
    }
  }
  man <- if (length(man_rows)) do.call(rbind, man_rows) else {
    data.frame(file = character(), module = character(), session = character(), size = numeric(), stringsAsFactors = FALSE)
  }
  man_path <- file.path(dest, "MANIFEST.csv")
  utils::write.csv(man, man_path, row.names = FALSE)
  man <- rbind(
    man,
    data.frame(file = "MANIFEST.csv", module = "", session = "", size = file.info(man_path)$size, stringsAsFactors = FALSE)
  )
  utils::write.csv(man, man_path, row.names = FALSE)
  zip_path <- NA_character_
  if (isTRUE(zip)) {
    zip_path <- ui_zip_directory(dest, paste0(dest, ".zip"))
  }
  list(dest = dest, manifest = man, zip_path = zip_path, ok = TRUE, n_sessions = nrow(pins))
}
