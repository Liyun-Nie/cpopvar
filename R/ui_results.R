#' Result page, Recent results, stale fingerprints, and display copies (U8b)

#' @param session_dir Path to one session directory.
ui_run_record_path <- function(session_dir) {
  file.path(session_dir, "ui_run.yml")
}

ui_interrupt_path <- function(session_dir) {
  file.path(session_dir, "results", "interrupted.yml")
}

ui_display_copy_dir <- function(session_dir) {
  file.path(session_dir, "results", "display_copies")
}

ui_md5_text <- function(text) {
  tf <- tempfile(fileext = ".txt")
  on.exit(unlink(tf), add = TRUE)
  writeBin(charToRaw(paste(as.character(text), collapse = "\n")), tf)
  unname(tools::md5sum(tf))
}

ui_file_stamp <- function(path) {
  path <- as.character(path %||% "")[1]
  if (!nzchar(path)) {
    return(list(path = "", exists = FALSE, size = NA_real_, mtime = NA_character_))
  }
  info <- tryCatch(file.info(path), error = function(e) NULL)
  if (is.null(info) || isTRUE(info$isdir) || is.na(info$size)) {
    return(list(path = path, exists = FALSE, size = NA_real_, mtime = NA_character_))
  }
  list(
    path = path,
    exists = TRUE,
    size = as.numeric(info$size)[1],
    mtime = format(info$mtime, "%Y-%m-%dT%H:%M:%S", tz = "UTC")
  )
}

#' Canonical stale-fingerprint string (prep settings + input stamps + QC copy)
#'
#' Components, in order:
#' 1. P02 thresholds (`snp`, `INDEL`, `complex`, `mnp`)
#' 2. P03 `frequency_unit` and `rna_aggregation`
#' 3. Each `input_files` entry: basename, size, UTC mtime (missing files: `missing`)
#' 4. QC-corrected copy stamp when present
#'
#' The hash is `tools::md5sum` of that canonical string. Absolute paths are
#' stored in the run record but are not part of the hash so moving a project
#' folder does not by itself mark results stale.
#' @param cfg Run configuration list, or `NULL`.
#' @param input_files Named list of input file paths.
#' @param prep Preparation settings list.
#' @param qc_copy Record of the corrected QC copy, or `NULL`.
#' @param stamps File stamps (modification time and size) of the input files.
ui_stale_fingerprint_payload <- function(cfg = NULL, input_files = NULL, prep = NULL,
                                         qc_copy = NULL, stamps = NULL) {
  thr <- prep$thresholds %||% list()
  if (is.null(thr$snp)) {
    if (!is.null(prep$thr_snp) || !is.null(prep$snp)) {
      thr <- list(
        snp = prep$snp %||% prep$thr_snp,
        INDEL = prep$INDEL %||% prep$thr_indel,
        complex = prep$complex %||% prep$thr_complex,
        mnp = prep$mnp %||% prep$thr_mnp
      )
    } else if (is.list(cfg$analysis_tasks$filtering$parameters$thresholds)) {
      thr <- cfg$analysis_tasks$filtering$parameters$thresholds
    }
  }
  fu <- prep$frequency_unit %||% cfg$analysis_tasks$normalization$parameters$frequency_unit %||% 1000
  ra <- prep$rna_aggregation
  if (is.null(ra)) {
    ra <- cfg$analysis_tasks$normalization$parameters$rna_aggregation %||% TRUE
  }
  files <- input_files %||% cfg$input_files %||% list()
  keys <- c("main_data", "annotations", "genome_regions", "group_info", "species_order", "gene_function_mapping")
  file_bits <- vapply(keys, function(k) {
    p <- as.character(files[[k]] %||% "")[1]
    st <- if (is.list(stamps) && !is.null(stamps[[k]])) stamps[[k]] else ui_file_stamp(p)
    sprintf(
      "%s=%s|%s|%s",
      k,
      basename(gsub("\\\\", "/", p)),
      if (isTRUE(st$exists)) as.character(st$size) else "missing",
      st$mtime %||% "NA"
    )
  }, character(1))
  qc_path <- ui_qc_copy_stamp(qc_copy %||% cfg$ui_qc_copy)
  qc_st <- if (nzchar(qc_path)) {
    if (is.list(stamps) && !is.null(stamps$qc_copy)) stamps$qc_copy else ui_file_stamp(qc_path)
  } else {
    list(exists = FALSE, size = NA, mtime = "NA")
  }
  qc_bit <- sprintf(
    "qc=%s|%s|%s",
    if (nzchar(qc_path)) basename(gsub("\\\\", "/", qc_path)) else "",
    if (isTRUE(qc_st$exists)) as.character(qc_st$size) else "none",
    qc_st$mtime %||% "NA"
  )
  paste(
    c(
      sprintf("snp=%s", thr$snp %||% 3),
      sprintf("INDEL=%s", thr$INDEL %||% thr$indel %||% 3),
      sprintf("complex=%s", thr$complex %||% 3),
      sprintf("mnp=%s", thr$mnp %||% 3),
      sprintf("frequency_unit=%s", fu),
      sprintf("rna_aggregation=%s", isTRUE(ra)),
      file_bits,
      qc_bit
    ),
    collapse = "\n"
  )
}

#' MD5 of the current project fingerprint payload
#'
#' @export
#' @param cfg Run configuration list, or `NULL`.
#' @param input_files Named list of input file paths.
#' @param prep Preparation settings list.
#' @param qc_copy Record of the corrected QC copy, or `NULL`.
#' @param stamps File stamps (modification time and size) of the input files.
ui_stale_fingerprint <- function(cfg = NULL, input_files = NULL, prep = NULL,
                                 qc_copy = NULL, stamps = NULL) {
  ui_md5_text(ui_stale_fingerprint_payload(
    cfg = cfg, input_files = input_files, prep = prep,
    qc_copy = qc_copy, stamps = stamps
  ))
}

ui_stale_fingerprint_from_session <- function(session_dir) {
  rec <- ui_read_run_record(session_dir)
  if (!is.null(rec$fingerprint) && nzchar(as.character(rec$fingerprint)[1])) {
    return(as.character(rec$fingerprint)[1])
  }
  cfg <- ui_session_config(session_dir)
  ui_stale_fingerprint(cfg = cfg)
}

#' Whether a finished run is stale versus the current project fingerprint
#'
#' @export
#' @param session_dir Path to one session directory.
#' @param current_fingerprint Fingerprint of the current inputs and settings.
ui_session_is_stale <- function(session_dir, current_fingerprint) {
  stored <- ui_stale_fingerprint_from_session(session_dir)
  if (!nzchar(stored %||% "")) {
    return(FALSE)
  }
  rec <- ui_read_run_record(session_dir)
  if (isTRUE(rec$skip_preprocessing) && nzchar(as.character(rec$pre_session_id %||% "")[1])) {
    pre_dir <- file.path(dirname(normalizePath(session_dir, winslash = "/", mustWork = FALSE)), rec$pre_session_id)
    if (!dir.exists(pre_dir)) {
      return(TRUE)
    }
    live <- ui_stale_fingerprint_from_session(pre_dir)
    if (!nzchar(live %||% "")) {
      return(TRUE)
    }
    return(!identical(stored, live))
  }
  if (!nzchar(current_fingerprint %||% "")) {
    return(FALSE)
  }
  !identical(stored, as.character(current_fingerprint)[1])
}

ui_qc_copy_stamp <- function(qc_copy) {
  if (is.null(qc_copy) || length(qc_copy) == 0L) {
    return("")
  }
  if (is.character(qc_copy)) {
    return(as.character(qc_copy)[1])
  }
  if (is.list(qc_copy)) {
    p <- as.character(qc_copy$copy_path %||% qc_copy$path %||% "")[1]
    if (length(p) == 0L || is.na(p)) {
      return("")
    }
    return(p)
  }
  ""
}

ui_is_session_raw_path <- function(path) {
  p <- gsub("\\\\", "/", as.character(path %||% "")[1])
  grepl("/app_data/sessions/ui_[^/]+/raw(/|$)", p, ignore.case = TRUE)
}

ui_user_input_files <- function(files) {
  if (!is.list(files)) {
    return(list())
  }
  out <- files
  for (nm in names(out)) {
    if (ui_is_session_raw_path(out[[nm]])) {
      out[[nm]] <- ""
    }
  }
  out
}

ui_current_project_fingerprint <- function(output_dir, input_files = NULL, prep = NULL, qc_copy = NULL) {
  st <- tryCatch(ui_state_read(output_dir), error = function(e) NULL)
  files <- ui_user_input_files(input_files %||% st$data %||% list())
  pr <- prep %||% st$prep %||% list()
  qc <- ui_qc_copy_stamp(qc_copy %||% st$qc_copy)
  ui_stale_fingerprint(input_files = files, prep = pr, qc_copy = qc)
}

ui_read_run_record <- function(session_dir) {
  path <- ui_run_record_path(session_dir)
  raw <- ui_safe_read_yaml(path)
  if (!is.list(raw)) {
    return(list())
  }
  raw
}

#' Write `ui_run.yml` for one session (fingerprint, module, start time)
#'
#' @export
#' @param session_dir Path to one session directory.
#' @param record Named list of fields to write to the run record.
ui_write_run_record <- function(session_dir, record) {
  dir.create(session_dir, recursive = TRUE, showWarnings = FALSE)
  cur <- ui_read_run_record(session_dir)
  for (nm in names(record)) {
    cur[[nm]] <- record[[nm]]
  }
  yaml::write_yaml(cur, ui_run_record_path(session_dir))
  invisible(ui_run_record_path(session_dir))
}

ui_primary_module <- function(session) {
  rec <- if (is.list(session) && !is.null(session$path)) ui_read_run_record(session$path) else list()
  if (!is.null(rec$module) && nzchar(as.character(rec$module)[1])) {
    return(ui_canonical_module(rec$module))
  }
  tasks <- as.character(session$enabled_tasks %||% character())
  analysis <- setdiff(tasks, c("preprocessing", "filtering", "normalization"))
  if (length(analysis) > 0L) {
    return(ui_canonical_module(analysis[[1]]))
  }
  if (any(tasks %in% c("preprocessing", "filtering", "normalization"))) {
    return("preprocessing")
  }
  NA_character_
}

ui_pretty_tool_name <- function(module) {
  can <- ui_canonical_module(module)
  switch(
    as.character(can),
    preprocessing = "PRE Preprocessing",
    M01_distribution = "M01 Variant distribution",
    M02_comparative = "M02 Group comparison",
    M03_hotspot = "M03 CDS hotspots",
    M04_igs_hotspot = "M04 IGS hotspots",
    M05_hotspot_ideogram = "M05 Hotspot atlas",
    reporting = "REP Summary figure",
    as.character(module %||% "")
  )
}

ui_page_for_module <- function(module) {
  can <- ui_canonical_module(module)
  switch(
    as.character(can),
    preprocessing = "prep",
    M01_distribution = "m01",
    M02_comparative = "m02",
    M03_hotspot = "hotspots",
    M04_igs_hotspot = "hotspots",
    M05_hotspot_ideogram = "m05",
    reporting = "report",
    "home"
  )
}

#' One-line settings used in Recent results and result headers
#'
#' @export
#' @param cfg Run configuration list.
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_run_settings_line <- function(cfg, module) {
  module <- ui_canonical_module(module)
  if (is.null(cfg)) {
    return("")
  }
  if (identical(module, "preprocessing") || is.na(module)) {
    fu <- cfg$analysis_tasks$normalization$parameters$frequency_unit %||% 1000
    thr <- cfg$analysis_tasks$filtering$parameters$thresholds
    n <- if (is.list(thr)) thr$snp %||% 3 else 3
    return(sprintf("\u2265%s individuals \u00b7 per %s bp", n, fu))
  }
  if (identical(module, "reporting")) {
    n_src <- length(cfg$session_info$source_jobs %||% list())
    opt <- cfg$analysis_tasks$reporting$parameters$summary_figure %||% list()
    hl <- as.character(unlist(opt$highlight_loci %||% character()))
    return(paste(c(
      sprintf("%s source run%s", n_src, if (n_src == 1L) "" else "s"),
      if (length(hl)) paste("highlight", paste(hl, collapse = ", "))
    ), collapse = " \u00b7 "))
  }
  scope <- cfg$analysis_tasks[[module]]$parameters$data_scoping %||% list()
  sp <- as.character(unlist(scope$target_species %||% character()))
  vt <- as.character(unlist(scope$target_var_types %||% character()))
  nsp <- if (length(sp)) length(sp) else NA_integer_
  bits <- c(
    if (is.finite(nsp)) sprintf("%s species", nsp) else NULL,
    if (length(vt)) paste(vt, collapse = ", ") else NULL
  )
  if (module %in% c("M03_hotspot", "M04_igs_hotspot")) {
    p <- cfg$analysis_tasks[[module]]$parameters
    pct <- p$frequency_percentile %||% p$hotspot_parameters$frequency_percentile
    min_n <- p$min_species_number %||% p$hotspot_parameters$min_species_number
    if (!is.null(pct)) {
      bits <- c(bits, sprintf("top %s %%", round((1 - as.numeric(pct)[1]) * 100)))
    }
    if (!is.null(min_n)) {
      bits <- c(bits, sprintf("shared \u2265%s", min_n))
    }
  }
  if (identical(module, "M01_distribution")) {
    bits <- c(bits, "parts A, B, C")
  }
  paste(bits, collapse = " \u00b7 ")
}

ui_format_elapsed <- function(sec) {
  sec <- suppressWarnings(as.integer(sec)[1])
  if (!is.finite(sec) || sec < 0) {
    return("")
  }
  sprintf("%02d:%02d", sec %/% 60, sec %% 60)
}

#' Join status-line fragments with a middle dot, dropping empty pieces.
#' @param ... Character fragments; empty and `NA` pieces are dropped.
ui_join_dot_bits <- function(...) {
  bits <- unlist(list(...), use.names = FALSE)
  bits <- as.character(bits)
  bits <- bits[!is.na(bits)]
  bits <- unlist(strsplit(bits, "\\s*\u00b7\\s*", perl = TRUE), use.names = FALSE)
  bits <- trimws(bits)
  bits <- bits[nzchar(bits)]
  paste(bits, collapse = " \u00b7 ")
}

ui_session_start_time <- function(session) {
  rec <- ui_read_run_record(session$path)
  t0 <- suppressWarnings(as.POSIXct(rec$started %||% NA, tz = ""))
  if (!is.na(t0)) {
    return(t0)
  }
  m <- regmatches(session$session_id %||% "", regexec("_([0-9]{8})_([0-9]{6})$", session$session_id %||% ""))[[1]]
  if (length(m) == 3L) {
    t0 <- as.POSIXct(paste(m[[2]], m[[3]]), format = "%Y%m%d %H%M%S", tz = "")
    if (!is.na(t0)) {
      return(t0)
    }
  }
  info <- tryCatch(file.info(session$path), error = function(e) NULL)
  info$mtime
}

ui_fail_reason_from_log <- function(log_path, default = "See the log.") {
  hits <- ui_log_error_lines(log_path)
  if (!length(hits)) {
    return(default)
  }
  why <- ui_log_line_body(hits[[1]])
  why <- gsub("\\s+", " ", why)
  why <- ui_hide_abs_paths(why)
  if (nchar(why) > 280) {
    why <- paste0(substr(why, 1, 277), "\u2026")
  }
  why
}

ui_write_interrupt_mark <- function(session_dir, reason) {
  ui_write_run_record(session_dir, list(status = "interrupted", interrupt_reason = reason))
  dir.create(dirname(ui_interrupt_path(session_dir)), recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(
    list(reason = reason, when = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
    ui_interrupt_path(session_dir)
  )
  invisible(ui_interrupt_path(session_dir))
}

#' Drop an interrupt mark when the job later finished cleanly
#' @param session_dir Path to one session directory.
ui_clear_interrupt_if_complete <- function(session_dir) {
  ip <- ui_interrupt_path(session_dir)
  rec <- ui_read_run_record(session_dir)
  already_complete <- identical(rec$status, "complete")
  if (!already_complete) {
    summary_path <- file.path(session_dir, "results", "run_summary.rds")
    log_path <- ui_session_latest_log_path(session_dir)
    log_text <- ui_read_log_text_cached(log_path)
    finished <- grepl("cpopvar R Package Analysis Finished", log_text, fixed = TRUE) ||
      grepl("Task-Driven Analysis Execution Completed", log_text, fixed = TRUE)
    has_summary <- file.exists(summary_path)
    if (!(finished && has_summary) || isTRUE(ui_log_plot_conversion_pending(log_text))) {
      return(invisible(FALSE))
    }
  }
  if (file.exists(ip)) {
    unlink(ip)
  }
  if (!is.null(rec$interrupt_reason) ||
      identical(rec$status, "interrupted") ||
      identical(rec$status, "running")) {
    ui_write_run_record(session_dir, list(status = "complete", interrupt_reason = NULL))
  }
  invisible(TRUE)
}

#' Mark incomplete sessions as interrupted when no live job remains
#'
#' Only for leftovers after the app process itself stopped, or a worker pid
#' that is known and dead. A live in-process handle or living worker pid is
#' not an interrupt. Browser refresh must not call this.
#'
#' @export
#' @param output_dir Project output directory (the folder that holds `app_data/`).
ui_mark_orphaned_runs <- function(output_dir) {
  sessions <- ui_list_sessions(output_dir)
  n <- 0L
  live <- ui_live_job_ids()
  reason <- "Job was interrupted when the app stopped or the worker was killed."
  for (s in sessions) {
    ui_clear_interrupt_if_complete(s$path)
    if (!identical(s$status, "incomplete")) {
      next
    }
    rec <- ui_read_run_record(s$path)
    if (identical(rec$status, "interrupted")) {
      next
    }
    sid <- s$session_id %||% rec$session_id
    if (!is.null(sid) && sid %in% live) {
      next
    }
    if (isTRUE(ui_job_is_alive(sid, s$path))) {
      next
    }
    ui_write_interrupt_mark(s$path, reason)
    n <- n + 1L
  }
  n
}

ui_prep_result_table_specs <- function() {
  list(
    list(
      id = "p01",
      title = "P01 \u00b7 per-species variant counts by region",
      expected = "results/processed_data/P01_preprocessed/preprocessing_stats_full_genome.csv",
      alts = character()
    ),
    list(
      id = "p02",
      title = "P02 \u00b7 per-species filter (before / after)",
      expected = "results/processed_data/P02_filtered/filtering_species_stats.csv",
      alts = character()
    ),
    list(
      id = "p03",
      title = "P03 \u00b7 per-species length-normalised counts",
      expected = "results/processed_data/P03_normalized/normalization_species_stats.csv",
      alts = character()
    )
  )
}

#' Large prep CSVs listed as downloads only (never read into the UI).
ui_prep_other_output_specs <- function() {
  list(
    list(
      id = "ann_full",
      filename = "annotated_variants_full_genome.csv",
      expected = "results/processed_data/P01_preprocessed/annotated_variants_full_genome.csv"
    ),
    list(
      id = "ann_ira",
      filename = "annotated_variants_ira_only.csv",
      expected = "results/processed_data/P01_preprocessed/annotated_variants_ira_only.csv"
    ),
    list(
      id = "region_info",
      filename = "region_info_complete.csv",
      expected = "results/processed_data/P01_preprocessed/region_info_complete.csv"
    ),
    list(
      id = "genome_regions",
      filename = "processed_genome_regions.csv",
      expected = "results/processed_data/P01_preprocessed/processed_genome_regions.csv"
    ),
    list(
      id = "variants_filtered",
      filename = "variants_filtered.csv",
      expected = "results/processed_data/P02_filtered/variants_filtered.csv"
    ),
    list(
      id = "norm_freq",
      filename = "normalized_frequencies.csv",
      expected = "results/processed_data/P03_normalized/normalized_frequencies.csv"
    )
  )
}

#' Drop write.csv row-name columns ("" or "X" holding 1..n).
#' @param df Data frame.
ui_drop_csv_index_column <- function(df) {
  if (is.null(df) || !is.data.frame(df) || ncol(df) < 1L || nrow(df) < 1L) {
    return(df)
  }
  nm <- names(df)[[1]]
  if (!identical(nm, "") && !identical(nm, "X")) {
    return(df)
  }
  col <- df[[1]]
  idx <- seq_len(nrow(df))
  is_index <- FALSE
  if (is.numeric(col) && !anyNA(col)) {
    is_index <- identical(as.integer(col), idx)
  } else {
    as_i <- suppressWarnings(as.integer(as.character(col)))
    is_index <- !anyNA(as_i) && identical(as_i, idx)
  }
  if (is_index) {
    df[[1]] <- NULL
  }
  df
}

#' List large prep outputs that exist. Does not read file contents.
#' @param session_dir Path to one session directory.
ui_prep_other_outputs <- function(session_dir) {
  out <- list()
  for (spec in ui_prep_other_output_specs()) {
    path <- file.path(session_dir, spec$expected)
    if (isTRUE(file.exists(path))) {
      out[[length(out) + 1L]] <- list(
        id = spec$id,
        filename = spec$filename,
        expected = spec$expected,
        path = path,
        exists = TRUE
      )
    }
  }
  out
}

ui_prep_resolve_table_path <- function(session_dir, expected, alts = character()) {
  rels <- c(expected, alts)
  abs_paths <- file.path(session_dir, rels)
  hit <- abs_paths[file.exists(abs_paths)]
  if (length(hit) > 0L) {
    return(hit[[1]])
  }
  bn <- basename(expected)
  extra <- list.files(
    file.path(session_dir, "results"),
    pattern = paste0("^", gsub("\\.", "\\\\.", bn), "$"),
    recursive = TRUE,
    full.names = TRUE
  )
  if (length(extra) > 0L) extra[[1]] else NA_character_
}

#' Tables shown on a preprocessing result page (P01 / P02 / P03 summaries).
#' @param session_dir Path to one session directory.
#' @param preview_rows Maximum number of rows to read for a preview.
ui_prep_result_tables <- function(session_dir, preview_rows = 50L) {
  preview_rows <- suppressWarnings(as.integer(preview_rows)[1])
  if (length(preview_rows) == 0L || is.na(preview_rows) || preview_rows < 1L) {
    preview_rows <- 50L
  }
  lapply(ui_prep_result_table_specs(), function(spec) {
    path <- ui_prep_resolve_table_path(session_dir, spec$expected, spec$alts)
    df <- NULL
    if (!is.na(path) && file.exists(path)) {
      df <- tryCatch(
        utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
        error = function(e) NULL
      )
      if (!is.null(df)) {
        df <- ui_drop_csv_index_column(df)
      }
    }
    found <- !is.null(df)
    cap <- if (found) sprintf("%s rows", nrow(df)) else ""
    list(
      id = spec$id,
      title = spec$title,
      expected = spec$expected,
      path = path,
      exists = found,
      filename = basename(spec$expected),
      data = df,
      caption = cap,
      missing_message = sprintf(
        "File not found: %s (expected under this run at %s).",
        basename(spec$expected),
        spec$expected
      )
    )
  })
}

ui_prep_result_summary <- function(session_dir) {
  tabs <- ui_prep_result_tables(session_dir, preview_rows = 500L)
  p02 <- Filter(function(t) identical(t$id, "p02") && isTRUE(t$exists), tabs)
  if (length(p02) > 0L && !is.null(p02[[1]]$data) && nrow(p02[[1]]$data) > 0L) {
    return(p02[[1]]$data)
  }
  p01 <- Filter(function(t) identical(t$id, "p01") && isTRUE(t$exists), tabs)
  if (length(p01) > 0L && !is.null(p01[[1]]$data) && nrow(p01[[1]]$data) > 0L) {
    return(p01[[1]]$data)
  }
  p03 <- Filter(function(t) identical(t$id, "p03") && isTRUE(t$exists), tabs)
  if (length(p03) > 0L) {
    return(p03[[1]]$data)
  }
  NULL
}

#' Suggested next tools after a finished module
#'
#' @export
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_next_steps <- function(module) {
  module <- ui_canonical_module(module)
  switch(
    as.character(module),
    preprocessing = list(
      list(page = "m01", label = "Run variant distribution (M01)"),
      list(page = "hotspots", label = "Run CDS hotspots (M03)")
    ),
    M01_distribution = list(
      list(page = "m02", label = "Run group comparison (M02)"),
      list(page = "hotspots", label = "Run CDS hotspots (M03)")
    ),
    M02_comparative = list(
      list(page = "hotspots", label = "Run CDS hotspots (M03)")
    ),
    M03_hotspot = list(
      list(page = "m05", label = "Draw these hotspots on genome maps (M05)"),
      list(page = "hotspots", label = "Run IGS hotspots (M04)", htab = "m04")
    ),
    M04_igs_hotspot = list(
      list(page = "m05", label = "Draw these hotspots on genome maps (M05)")
    ),
    M05_hotspot_ideogram = list(
      list(page = "report", label = "Build the summary figure (Report)"),
      list(page = "recent", label = "Download from Recent results")
    ),
    reporting = list(
      list(page = "recent", label = "Download from Recent results")
    ),
    list()
  )
}

ui_svg_numeric_attr <- function(head, attr) {
  m <- regmatches(head, regexec(sprintf("%s\\s*=\\s*[\"']?([0-9.]+)", attr), head, ignore.case = TRUE, perl = TRUE))[[1]]
  if (length(m) >= 2L) {
    return(suppressWarnings(as.numeric(m[[2]])))
  }
  NA_real_
}

#' Write an SVG display copy with xmlns and viewBox (original file unchanged)
#'
#' @export
#' @param src Source SVG file path.
#' @param dest Destination SVG file path.
ui_prepare_svg_display_copy <- function(src, dest) {
  if (!file.exists(src)) {
    return(list(ok = FALSE, path = dest))
  }
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  txt <- paste(readLines(src, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  head <- substr(txt, 1, 2000)
  if (!grepl("xmlns\\s*=", head, ignore.case = TRUE)) {
    txt <- sub("<svg\\b", '<svg xmlns="http://www.w3.org/2000/svg"', txt, ignore.case = TRUE, perl = TRUE)
  }
  if (!grepl("viewBox\\s*=", substr(txt, 1, 2000), ignore.case = TRUE)) {
    w <- ui_svg_numeric_attr(head, "width")
    h <- ui_svg_numeric_attr(head, "height")
    if (!is.finite(w)) w <- 744.0945
    if (!is.finite(h)) h <- 1052.362
    txt <- sub(
      "<svg\\b",
      sprintf('<svg viewBox="0 0 %s %s"', w, h),
      txt,
      ignore.case = TRUE,
      perl = TRUE
    )
  }
  writeLines(txt, dest, useBytes = TRUE)
  list(ok = TRUE, path = dest)
}

#' Plain copy of a PNG (kept for callers of the former trimming helper)
#'
#' The UI process does no image processing: the source PNG is copied as is.
#' `width` is ignored.
#'
#' @export
#' @param src Source PNG file path.
#' @param dest Destination PNG file path.
#' @param width Target width in pixels, or `NULL` to keep the original width.
ui_prepare_png_display_copy <- function(src, dest, width = NULL) {
  if (!file.exists(src)) {
    return(list(ok = FALSE, trimmed = FALSE, path = dest))
  }
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  file.copy(src, dest, overwrite = TRUE)
  list(ok = TRUE, trimmed = FALSE, path = dest)
}

#' PDF figures of a module that have no PNG (or SVG) preview next to them
#'
#' @keywords internal
ui_pdf_only_figures <- function(session_dir, module) {
  files <- ui_figure_files_for_module(session_dir, module)
  files <- files[vapply(basename(files), function(nm) ui_catalog_keep_figure_file(module, nm), logical(1))]
  pdfs <- files[grepl("\\.pdf$", files, ignore.case = TRUE)]
  if (length(pdfs) == 0L) {
    return(character())
  }
  has_png <- file.exists(sub("\\.pdf$", ".png", pdfs, ignore.case = TRUE))
  has_svg <- file.exists(sub("\\.pdf$", ".svg", pdfs, ignore.case = TRUE))
  sort(unique(normalizePath(pdfs[!has_png & !has_svg], winslash = "/", mustWork = FALSE)))
}

#' Display resources for a module's figures (no image processing)
#'
#' PNG figures are shown from the source file; the thumbnail written by the
#' analysis job (`results/display_copies/thumbs/`) is used when it exists and
#' otherwise the source PNG itself (`thumb_is_source = TRUE`, the page loads it
#' lazily). Only SVG files get a display copy (xmlns/viewBox patch).
#'
#' @export
#' @param session_dir Path to one session directory.
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_ensure_display_copies <- function(session_dir, module) {
  files <- ui_figure_files_for_module(session_dir, module)
  files <- files[vapply(basename(files), function(nm) ui_catalog_keep_figure_file(module, nm), logical(1))]
  pngs <- files[grepl("\\.png$", files, ignore.case = TRUE)]
  svgs <- files[grepl("\\.svg$", files, ignore.case = TRUE)]
  thumb_dir <- file.path(ui_display_copy_dir(session_dir), "thumbs")
  out <- list()
  for (p in pngs) {
    thumb <- file.path(thumb_dir, basename(p))
    has_thumb <- file.exists(thumb)
    out[[length(out) + 1L]] <- list(
      src = p, display = p, thumb = if (has_thumb) thumb else p,
      thumb_is_source = !has_thumb, kind = "png", name = basename(p)
    )
  }
  dest_dir <- ui_display_copy_dir(session_dir)
  for (p in svgs) {
    dest <- file.path(dest_dir, basename(p))
    if (!file.exists(dest) || file.info(dest)$mtime < file.info(p)$mtime) {
      ui_prepare_svg_display_copy(p, dest)
    }
    out[[length(out) + 1L]] <- list(src = p, display = dest, kind = "svg", name = basename(p))
  }
  out
}

ui_zip_copy_session <- function(session_dir, module, dest_folder) {
  dir.create(file.path(dest_folder, "figures"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(dest_folder, "tables"), recursive = TRUE, showWarnings = FALSE)
  copied <- character()
  arts <- ui_list_module_artifacts(session_dir, module)
  for (j in seq_len(nrow(arts))) {
    kind <- arts$kind[[j]]
    sub <- if (kind %in% c("png", "pdf", "svg")) "figures" else "tables"
    to <- file.path(dest_folder, sub, arts$name[[j]])
    if (isTRUE(ui_copy_if_exists(arts$path[[j]], to))) {
      copied <- c(copied, to)
    }
  }
  for (extra in ui_extra_export_files(session_dir, module)) {
    to <- file.path(dest_folder, "tables", basename(extra))
    if (isTRUE(ui_copy_if_exists(extra, to))) {
      copied <- c(copied, to)
    }
  }
  cfg_dst <- file.path(dest_folder, "config_used.yml")
  if (isTRUE(ui_write_export_config(session_dir, cfg_dst))) {
    copied <- c(copied, cfg_dst)
  }
  st <- ui_read_session_status(session_dir)
  if (!is.na(st$log_path) && file.exists(st$log_path)) {
    log_dst <- file.path(dest_folder, "run.log")
    if (isTRUE(ui_copy_if_exists(st$log_path, log_dst))) {
      copied <- c(copied, log_dst)
    }
  }
  methods_path <- file.path(dest_folder, "methods.md")
  writeLines(ui_methods_md(session_dir, module), methods_path)
  copied <- c(copied, methods_path)
  legends_df <- tryCatch(ui_build_figure_legends(module, session_dir), error = function(e) NULL)
  if (!is.null(legends_df) && is.data.frame(legends_df) && nrow(legends_df) > 0L) {
    legends_dst <- file.path(dest_folder, "tables", "figure_legends.csv")
    utils::write.csv(legends_df, legends_dst, row.names = FALSE)
    copied <- c(copied, legends_dst)
  }
  copied
}

#' Zip one run (figures, config_used.yml, log) and copy into exports/
#'
#' @export
#' @param output_dir Project output directory (the folder that holds `app_data/`).
#' @param session_dir Path to one session directory.
#' @param module Module id or alias, for example `"M03_hotspot"`.
#' @param dest_zip Path of the zip file to write, or `NULL` for the default location.
ui_zip_session_result <- function(output_dir, session_dir, module, dest_zip = NULL) {
  module <- ui_canonical_module(module)
  sid <- basename(session_dir)
  export_root <- file.path(output_dir, "exports")
  dir.create(export_root, recursive = TRUE, showWarnings = FALSE)
  folder <- file.path(export_root, paste(sid, ui_module_short_id(module), sep = "_"))
  if (dir.exists(folder)) {
    unlink(folder, recursive = TRUE)
  }
  ui_zip_copy_session(session_dir, module, folder)
  if (is.null(dest_zip) || !nzchar(dest_zip)) {
    dest_zip <- paste0(folder, ".zip")
  }
  zip_path <- ui_zip_directory(folder, dest_zip)
  list(folder = folder, zip_path = zip_path, ok = isTRUE(file.exists(zip_path %||% "")))
}

ui_zip_directory <- function(folder, dest_zip) {
  dest_zip <- normalizePath(dest_zip, winslash = "/", mustWork = FALSE)
  folder <- normalizePath(folder, winslash = "/", mustWork = TRUE)
  if (file.exists(dest_zip)) {
    unlink(dest_zip)
  }
  ok <- FALSE
  suppressWarnings(try({
    old <- getwd()
    on.exit(setwd(old), add = TRUE)
    setwd(dirname(folder))
    utils::zip(dest_zip, basename(folder), flags = "-r9Xq")
    ok <- file.exists(dest_zip)
  }, silent = TRUE))
  if (!isTRUE(ok) && identical(.Platform$OS.type, "windows")) {
    ps <- sprintf(
      "Compress-Archive -Path %s -DestinationPath %s -Force",
      shQuote(folder, type = "cmd"),
      shQuote(dest_zip, type = "cmd")
    )
    suppressWarnings(system2("powershell", c("-NoProfile", "-Command", ps), stdout = FALSE, stderr = FALSE))
    ok <- file.exists(dest_zip)
  }
  if (isTRUE(ok)) dest_zip else NA_character_
}

# Rows of finished runs, keyed by session path. A row is reused while the
# session's ui_run.yml and latest log (mtime, size) and the project
# fingerprint are unchanged.
ui_recent_row_cache <- new.env(parent = emptyenv())

ui_recent_file_stamp <- function(path) {
  if (is.null(path) || is.na(path) || !file.exists(path)) {
    return("-")
  }
  i <- file.info(path)
  paste(format(i$mtime, "%Y%m%d%H%M%OS3", tz = "UTC"), i$size)
}

ui_recent_row_key <- function(session_dir, fingerprint) {
  paste(
    ui_recent_file_stamp(ui_run_record_path(session_dir)),
    ui_recent_file_stamp(ui_session_latest_log_path(session_dir)),
    file.exists(ui_interrupt_path(session_dir)),
    fingerprint %||% "",
    sep = "|"
  )
}

#' Rows for the Recent results table
#'
#' Finished runs (Done, Completed with warnings, Failed, Modified) are read
#' once and then served from `cache` until their `ui_run.yml`, latest log or
#' the project fingerprint changes. Running jobs are always read again.
#'
#' @param output_dir Project folder.
#' @param current_fingerprint Fingerprint of the current project inputs.
#' @param cache Environment holding the cached rows (default: package level).
#' @export
ui_recent_run_rows <- function(output_dir, current_fingerprint = NULL, cache = ui_recent_row_cache) {
  if (is.null(current_fingerprint)) {
    current_fingerprint <- ui_current_project_fingerprint(output_dir)
  }
  root <- ui_session_root(output_dir)
  dirs <- if (dir.exists(root)) list.dirs(root, recursive = FALSE, full.names = TRUE) else character()
  if (length(dirs) > 0L) {
    dirs <- dirs[order(file.info(dirs)$mtime, decreasing = TRUE)]
  }
  empty <- data.frame(
    session_id = character(), module = character(), tool = character(),
    started = character(), elapsed = character(), status = character(),
    status_kind = character(), settings = character(), key_result = character(),
    fail_reason = character(), stale = logical(),
    path = character(), stringsAsFactors = FALSE
  )
  if (length(dirs) == 0L) {
    return(empty)
  }
  build_row <- function(s) {
    rec <- ui_read_run_record(s$path)
    mod <- ui_primary_module(s)
    prog <- ui_parse_task_progress_from_log(s$log_path)
    mode <- ui_module_card_status(s, prog, if (is.na(mod) || identical(mod, "preprocessing")) "M01_distribution" else mod)
    if (identical(s$status, "complete") || identical(rec$status, "complete")) {
      missing <- s$artifact_gaps$missing %||% rec$missing_figures %||% character()
      mode <- if (length(ui_log_error_lines(s$log_path)) > 0L || length(missing) > 0L) "warn" else "done"
    } else if (identical(s$status, "interrupted") || identical(rec$status, "interrupted") || file.exists(ui_interrupt_path(s$path))) {
      mode <- "interrupted"
    }
    stale <- FALSE
    if (identical(mode, "done")) {
      stale <- ui_session_is_stale(s$path, current_fingerprint)
    }
    t0 <- ui_session_start_time(s)
    t1 <- suppressWarnings(as.POSIXct(s$end_time, tz = ""))
    if (is.na(t1)) t1 <- Sys.time()
    sec <- if (!is.na(t0)) as.integer(difftime(t1, t0, units = "secs")) else NA_integer_
    kn <- tryCatch(ui_read_key_numbers(s$path, mod), error = function(e) NULL)
    kn_line <- if (!is.null(kn) && nrow(kn) > 0L) ui_format_key_line(kn) else ""
    cfg <- s$config
    fail <- ""
    if (mode %in% c("failed", "interrupted", "warn")) {
      fail <- rec$interrupt_reason %||% ui_fail_reason_from_log(s$log_path)
      missing <- s$artifact_gaps$missing %||% rec$missing_figures %||% character()
      if (length(missing) > 0L) {
        miss_txt <- paste("Missing figures:", paste(missing, collapse = ", "))
        fail <- if (nzchar(as.character(fail)[1])) paste(fail, miss_txt, sep = "\n") else miss_txt
      }
    }
    kind <- switch(mode, done = "ok", warn = "warn", failed = "bad", interrupted = "bad", running = "idle", "idle")
    if (isTRUE(stale)) {
      mode <- "stale"
      kind <- "warn"
    }
    data.frame(
      session_id = s$session_id,
      module = as.character(mod %||% ""),
      tool = ui_pretty_tool_name(mod),
      started = if (!is.na(t0)) format(t0, "%m-%d %H:%M") else "",
      elapsed = ui_format_elapsed(sec),
      status = switch(
        mode,
        done = "Done",
        warn = "Completed with warnings",
        failed = "Failed",
        interrupted = "Failed",
        stale = "Modified",
        running = "Running",
        "Unknown"
      ),
      status_kind = kind,
      settings = ui_run_settings_line(cfg, mod),
      key_result = kn_line,
      fail_reason = fail,
      stale = isTRUE(stale),
      path = s$path,
      stringsAsFactors = FALSE
    )
  }
  rows <- lapply(dirs, function(d) {
    ck <- normalizePath(d, winslash = "/", mustWork = FALSE)
    hit <- cache[[ck]]
    if (!is.null(hit) && identical(hit$key, ui_recent_row_key(d, current_fingerprint))) {
      return(hit$row)
    }
    row <- build_row(ui_read_session_status(d))
    if (row$status %in% c("Done", "Completed with warnings", "Failed", "Modified")) {
      # Key after the read: reading may itself update ui_run.yml.
      cache[[ck]] <- list(key = ui_recent_row_key(d, current_fingerprint), row = row)
    } else {
      rm(list = intersect(ck, ls(cache, all.names = TRUE)), envir = cache)
    }
    row
  })
  do.call(rbind, rows)
}

#' Form values reconstructed from config_used.yml (Edit settings)
#'
#' @export
#' @param cfg Run configuration list.
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_form_from_config <- function(cfg, module) {
  module <- ui_canonical_module(module)
  p <- cfg$analysis_tasks[[module]]$parameters %||% list()
  scope <- p$data_scoping %||% list()
  prep <- list(
    thr_snp = cfg$analysis_tasks$filtering$parameters$thresholds$snp %||% 3,
    thr_indel = cfg$analysis_tasks$filtering$parameters$thresholds$INDEL %||% 3,
    thr_complex = cfg$analysis_tasks$filtering$parameters$thresholds$complex %||% 3,
    thr_mnp = cfg$analysis_tasks$filtering$parameters$thresholds$mnp %||% 3,
    frequency_unit = cfg$analysis_tasks$normalization$parameters$frequency_unit %||% 1000,
    rna_aggregation = isTRUE(cfg$analysis_tasks$normalization$parameters$rna_aggregation %||% TRUE)
  )
  list(
    module = module,
    species = as.character(unlist(scope$target_species %||% character())),
    var_types = as.character(unlist(scope$target_var_types %||% character())),
    region_types = as.character(unlist(scope$target_region_types %||% character())),
    genome_regions = as.character(unlist(scope$target_genome_regions %||% character())),
    top_pct = {
      q <- p$frequency_percentile %||% p$hotspot_parameters$frequency_percentile
      if (is.null(q)) 25 else round((1 - as.numeric(q)[1]) * 100)
    },
    min_species = as.integer(p$min_species_number %||% p$hotspot_parameters$min_species_number %||% 3),
    threshold_mode = p$threshold_mode %||% p$hotspot_parameters$threshold_mode %||% "absolute",
    min_species_ratio = as.numeric(p$min_species_ratio %||% p$hotspot_parameters$min_species_ratio %||% 0.25),
    n_permutations = as.integer(p$n_permutations %||% p$hotspot_parameters$n_permutations %||% 9999),
    permutation_seed = as.integer(p$permutation_seed %||% p$hotspot_parameters$permutation_seed %||% 20251104),
    rank_permutation_seed = as.integer(p$rank_permutation_seed %||% p$hotspot_parameters$rank_permutation_seed %||% 20260915),
    prep = prep
  )
}
