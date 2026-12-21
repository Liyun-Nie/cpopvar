#' Reuse a completed preprocessing session for analysis modules (UI layer)

ui_pre_required_relpaths <- function() {
  c(
    "results/processed_data/P01_preprocessed/annotated_variants_full_genome.csv",
    "results/processed_data/P01_preprocessed/annotated_variants_ira_only.csv",
    "results/processed_data/P01_preprocessed/region_info_complete.csv",
    "results/processed_data/P01_preprocessed/processed_genome_regions.csv",
    "results/processed_data/P02_filtered/variants_filtered.csv",
    "results/processed_data/P03_normalized/normalized_frequencies.csv"
  )
}

ui_pre_session_completed <- function(session_dir) {
  rec <- ui_read_run_record(session_dir)
  if (identical(rec$status, "complete")) {
    return(TRUE)
  }
  st <- tryCatch(ui_read_session_status(session_dir), error = function(e) NULL)
  identical(st$status %||% "", "complete")
}

ui_pre_is_preprocessing_session <- function(session) {
  if (is.list(session) && !is.null(session$module)) {
    return(identical(ui_canonical_module(session$module), "preprocessing"))
  }
  if (is.list(session) && !is.null(session$path)) {
    rec <- ui_read_run_record(session$path)
    if (!is.null(rec$module) && nzchar(as.character(rec$module)[1])) {
      return(identical(ui_canonical_module(rec$module), "preprocessing"))
    }
    tasks <- as.character(session$enabled_tasks %||% character())
    analysis <- setdiff(vapply(tasks, ui_canonical_module, character(1)),
                        c("preprocessing", "filtering", "normalization", NA_character_))
    return(length(analysis) == 0L && any(tasks %in% c("preprocessing", "filtering", "normalization")))
  }
  FALSE
}

#' Validate a directory as a complete, finished preprocessing session
#'
#' @return A list with `ok`, `path`, `session_id`, `message`.
#' @export
#' @param session_dir Path to one session directory.
ui_validate_pre_session <- function(session_dir) {
  session_dir <- as.character(session_dir %||% "")[1]
  if (!nzchar(session_dir) || !dir.exists(session_dir)) {
    return(list(ok = FALSE, path = session_dir, session_id = basename(session_dir),
                message = "That folder is not a cpopvar session directory."))
  }
  session_dir <- normalizePath(session_dir, winslash = "/", mustWork = FALSE)
  missing <- ui_pre_required_relpaths()
  missing <- missing[!file.exists(file.path(session_dir, missing))]
  if (length(missing) > 0L) {
    return(list(
      ok = FALSE, path = session_dir, session_id = basename(session_dir),
      message = paste0(
        "This folder does not contain complete processed_data (missing ",
        paste(basename(missing), collapse = ", "), ")."
      )
    ))
  }
  rec <- ui_read_run_record(session_dir)
  mod <- ui_canonical_module(rec$module %||% "preprocessing")
  if (!identical(mod, "preprocessing") && !is.na(mod) &&
      !mod %in% c("preprocessing", "filtering", "normalization")) {
    tasks <- ui_enabled_analysis_modules(ui_session_config(session_dir))
    analysis <- setdiff(as.character(tasks), c("preprocessing", "filtering", "normalization"))
    if (length(analysis) > 0L && !ui_pre_session_completed(session_dir)) {
      return(list(ok = FALSE, path = session_dir, session_id = basename(session_dir),
                  message = "Pick a finished preprocessing session (status complete), not an analysis run."))
    }
  }
  if (!ui_pre_session_completed(session_dir)) {
    return(list(ok = FALSE, path = session_dir, session_id = basename(session_dir),
                message = "That preprocessing session is not complete. Run preprocessing first."))
  }
  list(ok = TRUE, path = session_dir, session_id = basename(session_dir), message = "")
}

ui_pre_species_from_processed <- function(session_dir) {
  p03 <- file.path(session_dir, "results", "processed_data", "P03_normalized", "normalized_frequencies.csv")
  if (!file.exists(p03)) {
    return(character())
  }
  df <- tryCatch(utils::read.csv(p03, nrows = 1e6, stringsAsFactors = FALSE, check.names = FALSE),
                 error = function(e) NULL)
  if (is.null(df) || !"species" %in% names(df)) {
    return(character())
  }
  unique(as.character(df$species[!is.na(df$species) & nzchar(df$species)]))
}

ui_pre_column_levels <- function(session_dir, column, files = c("p03", "p02", "p01")) {
  paths <- c(
    p03 = file.path(session_dir, "results", "processed_data", "P03_normalized", "normalized_frequencies.csv"),
    p02 = file.path(session_dir, "results", "processed_data", "P02_filtered", "variants_filtered.csv"),
    p01 = file.path(session_dir, "results", "processed_data", "P01_preprocessed", "annotated_variants_ira_only.csv")
  )
  for (key in files) {
    p <- paths[[key]]
    if (!file.exists(p)) next
    df <- tryCatch(utils::read.csv(p, nrows = 2e5, stringsAsFactors = FALSE, check.names = FALSE),
                   error = function(e) NULL)
    if (is.null(df) || !column %in% names(df)) next
    vals <- unique(as.character(df[[column]][!is.na(df[[column]]) & nzchar(as.character(df[[column]]))]))
    if (length(vals)) {
      return(vals)
    }
  }
  character()
}

#' Species / variant / region levels present in a PRE session's processed_data
#' @export
#' @param session_dir Path to one session directory.
ui_pre_observed_types <- function(session_dir) {
  list(
    species = ui_pre_species_from_processed(session_dir),
    var_types = ui_pre_column_levels(session_dir, "var_type"),
    region_types = ui_pre_column_levels(session_dir, "region_type"),
    genome_regions = ui_pre_column_levels(session_dir, "genome_region", files = c("p03", "p02", "p01"))
  )
}

ui_unknown_var_types <- function(var_types) {
  setdiff(as.character(var_types %||% character()), ui_form_var_types())
}

ui_unknown_region_types <- function(region_types) {
  setdiff(as.character(region_types %||% character()), ui_form_region_types())
}

#' English note for variant/region types outside the usual form set
#' @export
#' @param var_types Variant types.
#' @param region_types Region types.
ui_unknown_type_hint <- function(var_types = character(), region_types = character()) {
  extra_vt <- ui_unknown_var_types(var_types)
  extra_rt <- ui_unknown_region_types(region_types)
  if (length(extra_vt) == 0L && length(extra_rt) == 0L) {
    return("")
  }
  paste0(
    "Types outside snp/INDEL/complex/mnp and CDS/IGS/intron/RNA: ",
    "P01 maps unknown region types to others and keeps unknown variant types as written ",
    "(only ins/del/indel become INDEL). P02 still keeps them, using a default sample-count ",
    "threshold of 1 when no threshold is set. P03 includes others in frequency tables; RNA ",
    "is passed through without a per-kb frequency. M01 keeps a type only if it is selected above."
  )
}

ui_pre_completed_time <- function(session_dir) {
  rec <- ui_read_run_record(session_dir)
  t <- rec$completed %||% rec$started %||% ""
  if (!nzchar(as.character(t)[1])) {
    cfg <- ui_session_config(session_dir)
    t <- cfg$session_info$end_time %||% ""
  }
  as.character(t)[1]
}

ui_pre_choice_label <- function(item) {
  nsp <- item$n_species
  nsp_txt <- if (is.finite(nsp)) sprintf("%s species", nsp) else "species unknown"
  t <- item$completed %||% ""
  sprintf("%s \u00b7 %s \u00b7 %s", item$session_id, if (nzchar(t)) t else "completed", nsp_txt)
}

#' Completed preprocessing sessions under an output_dir, newest first
#' @export
#' @param output_dir Project output directory (the folder that holds `app_data/`).
ui_list_complete_pre_sessions <- function(output_dir) {
  sessions <- ui_list_sessions(output_dir)
  if (length(sessions) == 0L) {
    return(list())
  }
  out <- list()
  for (s in sessions) {
    if (!ui_pre_is_preprocessing_session(s)) {
      next
    }
    chk <- ui_validate_pre_session(s$path)
    if (!isTRUE(chk$ok)) {
      next
    }
    sp <- ui_pre_species_from_processed(s$path)
    rec <- ui_read_run_record(s$path)
    item <- list(
      session_id = s$session_id,
      path = s$path,
      completed = ui_pre_completed_time(s$path),
      n_species = length(sp),
      species = sp,
      fingerprint = rec$fingerprint %||% ui_stale_fingerprint_from_session(s$path),
      config = s$config
    )
    item$label <- ui_pre_choice_label(item)
    out[[length(out) + 1L]] <- item
  }
  if (length(out) <= 1L) {
    return(out)
  }
  times <- vapply(out, function(x) {
    t <- suppressWarnings(as.POSIXct(x$completed, tz = ""))
    if (is.na(t)) {
      info <- file.info(x$path)
      return(as.numeric(info$mtime))
    }
    as.numeric(t)
  }, numeric(1))
  out[order(times, decreasing = TRUE)]
}

ui_link_or_copy_file <- function(src, dest) {
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  if (file.exists(dest)) {
    unlink(dest)
  }
  linked <- isTRUE(tryCatch(file.link(src, dest), error = function(e) FALSE, warning = function(w) FALSE))
  if (linked && file.exists(dest)) {
    return("link")
  }
  ok <- isTRUE(file.copy(src, dest, overwrite = TRUE))
  if (!ok || !file.exists(dest)) {
    stop(sprintf("Failed to copy %s", basename(src)), call. = FALSE)
  }
  "copy"
}

ui_copy_processed_data <- function(from_session, to_session) {
  from <- file.path(from_session, "results", "processed_data")
  to <- file.path(to_session, "results", "processed_data")
  if (!dir.exists(from)) {
    stop("No processed_data in the selected preprocessing session.", call. = FALSE)
  }
  dir.create(to, recursive = TRUE, showWarnings = FALSE)
  files <- list.files(from, recursive = TRUE, full.names = TRUE, include.dirs = FALSE)
  files <- files[!dir.exists(files)]
  for (src in files) {
    rel <- substring(
      normalizePath(src, winslash = "/", mustWork = TRUE),
      nchar(normalizePath(from, winslash = "/", mustWork = TRUE)) + 2L
    )
    dest <- file.path(to, rel)
    ui_link_or_copy_file(src, dest)
  }
  missing <- ui_pre_required_relpaths()
  missing <- missing[!file.exists(file.path(to_session, missing))]
  if (length(missing) > 0L) {
    stop(paste("Failed to copy processed_data:", paste(basename(missing), collapse = ", ")), call. = FALSE)
  }
  invisible(to)
}

ui_prep_from_pre_config <- function(cfg) {
  if (!is.list(cfg)) {
    return(list())
  }
  thr <- cfg$analysis_tasks$filtering$parameters$thresholds %||% list()
  list(
    thr_snp = thr$snp %||% 3,
    thr_indel = thr$INDEL %||% thr$indel %||% 3,
    thr_complex = thr$complex %||% 3,
    thr_mnp = thr$mnp %||% 3,
    frequency_unit = cfg$analysis_tasks$normalization$parameters$frequency_unit %||% 1000,
    rna_aggregation = isTRUE(cfg$analysis_tasks$normalization$parameters$rna_aggregation %||% TRUE),
    thresholds = thr
  )
}

ui_pre_readonly_summary <- function(item_or_dir) {
  if (is.character(item_or_dir)) {
    path <- item_or_dir
    sid <- basename(path)
    cfg <- ui_session_config(path)
    prep <- ui_prep_from_pre_config(cfg)
    nsp <- length(ui_pre_species_from_processed(path))
    completed <- ui_pre_completed_time(path)
  } else {
    path <- item_or_dir$path
    sid <- item_or_dir$session_id
    cfg <- item_or_dir$config
    prep <- ui_prep_from_pre_config(cfg)
    nsp <- item_or_dir$n_species %||% length(item_or_dir$species)
    completed <- item_or_dir$completed
  }
  sprintf(
    "Using preprocessing %s: %s species \u00b7 \u2265%s individuals \u00b7 per %s bp \u00b7 RNA aggregation %s \u00b7 completed %s",
    sid,
    nsp %||% "?",
    prep$thr_snp %||% 3,
    prep$frequency_unit %||% 1000,
    if (isTRUE(prep$rna_aggregation %||% TRUE)) "on" else "off",
    completed %||% ""
  )
}

ui_config_skips_preprocess <- function(cfg) {
  isTRUE(cfg$session_info$skip_preprocessing %||% FALSE) ||
    isTRUE(cfg$analysis_tasks$M01_distribution$parameters$use_existing_data %||% FALSE) ||
    isTRUE(cfg$analysis_tasks$M02_comparative$parameters$use_existing_data %||% FALSE) ||
    isTRUE(cfg$analysis_tasks$M03_hotspot$parameters$use_existing_data %||% FALSE) ||
    isTRUE(cfg$analysis_tasks$M04_igs_hotspot$parameters$use_existing_data %||% FALSE) ||
    isTRUE(cfg$analysis_tasks$M05_hotspot_ideogram$parameters$use_existing_data %||% FALSE)
}

#' Disable P01-P03 and mark analysis tasks to load copied processed_data
#' @param cfg Run configuration list.
#' @param pre_session_dir Path to the completed preprocessing session.
#' @param pre_session_id Id of the completed preprocessing session.
ui_apply_pre_reuse <- function(cfg, pre_session_dir, pre_session_id = NULL) {
  raw <- unclass(cfg)
  pre_session_dir <- normalizePath(as.character(pre_session_dir)[1], winslash = "/", mustWork = FALSE)
  pre_session_id <- pre_session_id %||% basename(pre_session_dir)
  pre_cfg <- ui_session_config(pre_session_dir)
  pre_prep <- ui_prep_from_pre_config(pre_cfg)
  if (is.null(raw$session_info) || !is.list(raw$session_info)) {
    raw$session_info <- list()
  }
  raw$session_info$skip_preprocessing <- TRUE
  raw$session_info$pre_session_id <- pre_session_id
  raw$session_info$pre_session_path <- pre_session_dir
  rec <- ui_read_run_record(pre_session_dir)
  raw$session_info$pre_fingerprint <- rec$fingerprint %||% ui_stale_fingerprint_from_session(pre_session_dir)
  for (tn in c("preprocessing", "filtering", "normalization")) {
    if (is.null(raw$analysis_tasks[[tn]])) {
      raw$analysis_tasks[[tn]] <- list(enabled = FALSE, parameters = list())
    }
    raw$analysis_tasks[[tn]]$enabled <- FALSE
  }
  if (!is.null(raw$analysis_tasks$filtering$parameters)) {
    raw$analysis_tasks$filtering$parameters$thresholds <- list(
      snp = pre_prep$thr_snp, INDEL = pre_prep$thr_indel,
      complex = pre_prep$thr_complex, mnp = pre_prep$thr_mnp
    )
  }
  if (!is.null(raw$analysis_tasks$normalization$parameters)) {
    raw$analysis_tasks$normalization$parameters$frequency_unit <- pre_prep$frequency_unit
    raw$analysis_tasks$normalization$parameters$rna_aggregation <- pre_prep$rna_aggregation
  }
  for (tn in c("M01_distribution", "M02_comparative", "M03_hotspot",
               "M04_igs_hotspot", "M05_hotspot_ideogram")) {
    if (is.null(raw$analysis_tasks[[tn]])) next
    if (is.null(raw$analysis_tasks[[tn]]$parameters)) {
      raw$analysis_tasks[[tn]]$parameters <- list()
    }
    if (isTRUE(raw$analysis_tasks[[tn]]$enabled)) {
      raw$analysis_tasks[[tn]]$parameters$use_existing_data <- TRUE
    }
  }
  as_cpopvar_config(raw)
}

ui_materialize_pre_reuse <- function(cfg, output_dir, session_id) {
  pre_path <- cfg$session_info$pre_session_path %||% ""
  if (!nzchar(as.character(pre_path)[1])) {
    return(invisible(NULL))
  }
  sess_dir <- file.path(ui_session_root(output_dir), session_id)
  get_session_paths(session_id, create_dirs = TRUE, output_dir = output_dir)
  ui_copy_processed_data(pre_path, sess_dir)
  invisible(sess_dir)
}

#' Config suitable for Download config / export zip (full P01-P03 enabled)
#' @param cfg Run configuration list.
ui_config_for_export <- function(cfg) {
  raw <- unclass(cfg)
  if (!is.list(raw)) {
    return(cfg)
  }
  if (is.null(raw$analysis_tasks) || !is.list(raw$analysis_tasks)) {
    raw$analysis_tasks <- list()
  }
  for (tn in c("preprocessing", "filtering", "normalization")) {
    if (is.null(raw$analysis_tasks[[tn]]) || !is.list(raw$analysis_tasks[[tn]])) {
      raw$analysis_tasks[[tn]] <- list(enabled = TRUE, parameters = list())
    }
    raw$analysis_tasks[[tn]]$enabled <- TRUE
  }
  for (tn in names(raw$analysis_tasks)) {
    if (is.list(raw$analysis_tasks[[tn]]$parameters) &&
        "use_existing_data" %in% names(raw$analysis_tasks[[tn]]$parameters)) {
      raw$analysis_tasks[[tn]]$parameters$use_existing_data <- NULL
    }
  }
  if (is.list(raw$session_info)) {
    raw$session_info$skip_preprocessing <- NULL
  }
  as_cpopvar_config(raw)
}

ui_species_selection_equivalent <- function(selected, all_species) {
  sel <- unique(as.character(selected %||% character()))
  all_sp <- unique(as.character(all_species %||% character()))
  sel <- sel[nzchar(sel)]
  all_sp <- all_sp[nzchar(all_sp)]
  length(sel) == 0L || setequal(sel, all_sp)
}

ui_form_species_for_backend <- function(selected, all_species) {
  if (ui_species_selection_equivalent(selected, all_species)) {
    return(as.character(all_species))
  }
  as.character(selected)
}
