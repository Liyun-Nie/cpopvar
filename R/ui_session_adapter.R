#' Session listing and log progress helpers for the local UI
#'
#' These functions only read session directories produced by [run_analysis()].
#' They do not call analysis workers.

#' @param output_dir Project output directory (the folder that holds `app_data/`).
ui_session_root <- function(output_dir) {
  file.path(output_dir, "app_data", "sessions")
}

ui_safe_read_yaml <- function(path) {
  if (!file.exists(path)) {
    return(NULL)
  }
  tryCatch(yaml::read_yaml(path), error = function(e) NULL)
}

ui_enabled_analysis_modules <- function(config) {
  tasks <- config$analysis_tasks
  if (is.null(tasks) || !is.list(tasks)) {
    return(character(0))
  }
  names(tasks)[vapply(tasks, function(task) isTRUE(task$enabled), logical(1))]
}

ui_log_text_cache <- new.env(parent = emptyenv())

ui_session_latest_log_path <- function(session_dir) {
  log_dir <- file.path(session_dir, "logs")
  if (!dir.exists(log_dir)) {
    return(NA_character_)
  }
  log_files <- list.files(log_dir, pattern = "\\.log$", full.names = TRUE)
  if (length(log_files) == 0) {
    return(NA_character_)
  }
  log_files[order(file.info(log_files)$mtime, decreasing = TRUE)][1]
}

ui_read_log_text_cached <- function(log_path) {
  if (is.null(log_path) || is.na(log_path) || !file.exists(log_path)) {
    return("")
  }
  key <- normalizePath(log_path, winslash = "/", mustWork = FALSE)
  info <- file.info(log_path)
  hit <- ui_log_text_cache[[key]]
  if (!is.null(hit) && identical(hit$mtime, info$mtime) && identical(hit$size, info$size)) {
    return(hit$text)
  }
  text <- paste(readLines(log_path, warn = FALSE), collapse = "\n")
  ui_log_text_cache[[key]] <- list(mtime = info$mtime, size = info$size, text = text)
  text
}

ui_session_poll_token <- function(session_dir) {
  if (is.null(session_dir) || !nzchar(as.character(session_dir)[1]) || !dir.exists(session_dir)) {
    return("")
  }
  rec_path <- file.path(session_dir, "ui_run.yml")
  log_path <- ui_session_latest_log_path(session_dir)
  rec_i <- if (file.exists(rec_path)) file.info(rec_path) else NULL
  log_i <- if (!is.na(log_path) && file.exists(log_path)) file.info(log_path) else NULL
  paste(
    rec_i$mtime %||% "", rec_i$size %||% 0,
    log_i$mtime %||% "", log_i$size %||% 0,
    ui_result_plots_signature(session_dir)
  )
}

ui_run_record_is_terminal <- function(rec) {
  is.list(rec) && (rec$status %||% "") %in% c("complete", "failed", "interrupted")
}

#' Infer session status from artifacts
#'
#' Terminal `ui_run.yml` statuses skip process probes and full log reads.
#' Logs are still available by path for the Log tab; parse them with mtime cache.
#'
#' @param session_dir Absolute path to one session directory.
#' @return A list with `session_id`, `path`, `status`, `enabled_tasks`,
#'   `config_path`, `summary_path`, `log_path`, and `end_time`.
#' @export
ui_read_session_status <- function(session_dir) {
  session_dir <- normalizePath(session_dir, winslash = "/", mustWork = FALSE)
  session_id <- basename(session_dir)
  config_path <- file.path(session_dir, "results", "config_used.yml")
  summary_path <- file.path(session_dir, "results", "run_summary.rds")
  log_path <- ui_session_latest_log_path(session_dir)
  rec <- ui_safe_read_yaml(file.path(session_dir, "ui_run.yml"))
  if (!is.list(rec)) {
    rec <- list()
  }

  config <- ui_safe_read_yaml(config_path)
  enabled <- ui_enabled_analysis_modules(config)
  summary <- NULL
  if (file.exists(summary_path)) {
    summary <- tryCatch(readRDS(summary_path), error = function(e) NULL)
  }

  status_pack <- function(status, gaps = list(missing = character(), not_produced = character())) {
    list(
      session_id = session_id,
      path = session_dir,
      status = status,
      enabled_tasks = enabled,
      config_path = if (file.exists(config_path)) config_path else NA_character_,
      summary_path = if (file.exists(summary_path)) summary_path else NA_character_,
      log_path = log_path,
      end_time = summary$end_time %||% NA,
      config = config,
      artifact_gaps = gaps
    )
  }

  if (identical(rec$status %||% "", "interrupted")) {
    ui_clear_interrupt_if_complete(session_dir)
    rec <- ui_read_run_record(session_dir)
  }
  if (identical(rec$status %||% "", "complete") || identical(rec$status %||% "", "failed")) {
    if (identical(rec$status, "complete")) {
      ui_clear_interrupt_if_complete(session_dir)
      rec <- ui_read_run_record(session_dir)
    }
    gaps <- list(
      missing = as.character(rec$missing_figures %||% character()),
      not_produced = as.character(rec$not_produced_figures %||% character())
    )
    if (identical(rec$status, "complete") && is.null(rec$missing_figures)) {
      gaps <- tryCatch(
        ui_session_artifact_gaps(session_dir),
        error = function(e) gaps
      )
    }
    return(status_pack(rec$status, gaps))
  }

  log_text <- ui_read_log_text_cached(log_path)
  task_crashed <- grepl("Task [^[:space:]]+ failed:", log_text)
  finished <- grepl("cpopvar R Package Analysis Finished", log_text, fixed = TRUE) ||
    grepl("Task-Driven Analysis Execution Completed", log_text, fixed = TRUE)
  started <- grepl("Executing task:", log_text, fixed = TRUE) ||
    grepl("Dispatching analysis tasks", log_text, fixed = TRUE)
  interrupted <- file.exists(file.path(session_dir, "results", "interrupted.yml"))
  if (identical(rec$status, "interrupted")) {
    interrupted <- TRUE
  }
  conversion_pending <- ui_log_plot_conversion_pending(log_text)
  svg_pending <- ui_log_svg_conversion_pending(log_text)
  worker_alive <- isTRUE(ui_job_is_alive(session_id, session_dir))
  stalled_convert <- isTRUE(svg_pending) && !finished && !worker_alive
  if (stalled_convert && !identical(rec$status, "failed")) {
    ui_write_run_record(session_dir, list(
      status = "failed",
      completed = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      interrupt_reason = "M05 stalled at rsvg SVG to PDF conversion; the worker is no longer running."
    ))
    rec <- ui_read_run_record(session_dir)
  }
  job_ok <- !stalled_convert && (
    identical(rec$status, "complete") ||
      (finished && !is.null(summary) && !isTRUE(conversion_pending) && !isTRUE(svg_pending))
  )
  if (job_ok) {
    ui_clear_interrupt_if_complete(session_dir)
    interrupted <- FALSE
    if (!identical(rec$status, "complete")) {
      ui_write_run_record(session_dir, list(
        status = "complete",
        completed = format(Sys.time(), "%Y-%m-%d %H:%M:%S")
      ))
    }
  }

  status <- if (identical(rec$status, "failed") || task_crashed || stalled_convert) {
    "failed"
  } else if (job_ok) {
    "complete"
  } else if (interrupted) {
    "interrupted"
  } else if (started || file.exists(config_path)) {
    "incomplete"
  } else {
    "unknown"
  }

  gaps <- list(missing = character(), not_produced = character())
  if (identical(status, "complete")) {
    gaps <- tryCatch(
      ui_session_artifact_gaps(session_dir),
      error = function(e) list(missing = character(), not_produced = character())
    )
  }
  status_pack(status, gaps)
}

ui_finalize_session_status <- function(session_path) {
  if (is.null(session_path) || !dir.exists(session_path)) {
    return(invisible(NULL))
  }
  gaps <- tryCatch(
    ui_session_artifact_gaps(session_path),
    error = function(e) list(missing = character(), not_produced = character())
  )
  ui_write_run_record(session_path, list(
    status = "complete",
    completed = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    missing_figures = gaps$missing %||% character(),
    not_produced_figures = gaps$not_produced %||% character()
  ))
  rec <- ui_read_run_record(session_path)
  invisible(session_path)
}

#' List sessions under an output directory
#'
#' @param output_dir Directory passed to [run_analysis()] as `output_dir`.
#' @return A list of [ui_read_session_status()] results, newest directory first.
#' @export
ui_list_sessions <- function(output_dir) {
  root <- ui_session_root(output_dir)
  if (!dir.exists(root)) {
    return(list())
  }
  dirs <- list.dirs(root, recursive = FALSE, full.names = TRUE)
  if (length(dirs) == 0) {
    return(list())
  }
  info <- file.info(dirs)
  dirs <- dirs[order(info$mtime, decreasing = TRUE)]
  lapply(dirs, ui_read_session_status)
}

#' Keep sessions that enabled a given analysis task
#'
#' @param sessions Output of [ui_list_sessions()].
#' @param module Canonical task name such as `M03_hotspot`.
#' @return Filtered session list.
#' @export
ui_filter_sessions_by_module <- function(sessions, module) {
  module <- ui_canonical_module(module)
  if (length(sessions) == 0) {
    return(list())
  }
  keep <- vapply(sessions, function(item) {
    tasks <- item$enabled_tasks %||% character(0)
    tasks <- vapply(as.character(tasks), ui_canonical_module, character(1))
    module %in% tasks
  }, logical(1))
  sessions[keep]
}

#' Parse per-task start / success / failure markers from a session log
#'
#' Strip timestamp / session prefixes from a log line
#' @keywords internal
ui_log_line_body <- function(line) {
  gsub("^(\\[[^]]+\\]\\s*)+", "", as.character(line)[1])
}

#' Error-level log lines (not INFO), for warnings and fail reasons
#' @keywords internal
ui_log_error_lines <- function(log_path) {
  if (is.null(log_path) || is.na(log_path) || !file.exists(log_path)) {
    return(character())
  }
  text <- ui_read_log_text_cached(log_path)
  if (!nzchar(text)) {
    return(character())
  }
  lines <- strsplit(text, "\n", fixed = TRUE)[[1]]
  body <- vapply(lines, ui_log_line_body, character(1), USE.NAMES = FALSE)
  keep <- grepl("^(error|ERROR|FATAL)\\s*:", body) |
    grepl("^Task [^[:space:]]+ failed:", body)
  keep <- keep & !grepl("^(INFO|info)\\s*:", body)
  unique(lines[keep])
}

#' Whether M05 SVG->PDF conversion started but did not finish
#' @keywords internal
ui_log_svg_conversion_pending <- function(log_text) {
  log_text <- paste(as.character(log_text %||% ""), collapse = "\n")
  started <- grepl("Converting SVG to PDF", log_text, fixed = TRUE)
  if (!started) {
    return(FALSE)
  }
  done <- grepl("PDF generated successfully", log_text, fixed = TRUE) ||
    grepl("Using SVG as final output", log_text, fixed = TRUE) ||
    grepl("PDF conversion failed", log_text, fixed = TRUE) ||
    grepl("rsvg PDF conversion completed", log_text, fixed = TRUE)
  !done
}

#' Whether PDF->PNG conversion has started in the log but not finished
#' @keywords internal
ui_log_plot_conversion_pending <- function(log_text) {
  log_text <- paste(as.character(log_text %||% ""), collapse = "\n")
  started <- grepl("Starting Plot Format Conversion", log_text, fixed = TRUE)
  if (!started) {
    return(FALSE)
  }
  done <- grepl("Conversion complete", log_text, fixed = TRUE) ||
    grepl("Plot conversion completed:", log_text, fixed = TRUE) ||
    grepl("No additional export formats specified, skipping conversion", log_text, fixed = TRUE) ||
    grepl("No PDF files found for conversion", log_text, fixed = TRUE) ||
    grepl("Plot conversion failed", log_text, fixed = TRUE) ||
    grepl("Plot conversion cannot start", log_text, fixed = TRUE)
  !done
}

#' Count and newest mtime of preview images under results/plots
#' @keywords internal
ui_result_plots_signature <- function(session_dir) {
  plots <- file.path(session_dir, "results", "plots")
  if (!dir.exists(plots)) {
    return("0|")
  }
  files <- list.files(plots, pattern = "(?i)\\.(png|svg)$", recursive = TRUE, full.names = TRUE)
  if (length(files) == 0L) {
    return("0|")
  }
  info <- file.info(files)
  mx <- max(info$mtime, na.rm = TRUE)
  sprintf("%d|%s", length(files), format(mx, "%Y-%m-%dT%H:%M:%OS", tz = "UTC"))
}

#' Seconds since ui_run.yml recorded complete (Inf if unknown/not complete)
#' @keywords internal
ui_session_complete_age_secs <- function(session_dir, rec = NULL) {
  rec <- rec %||% ui_read_run_record(session_dir)
  t0 <- suppressWarnings(as.POSIXct(rec$completed %||% NA, tz = ""))
  if (is.na(t0) && identical(rec$status, "complete")) {
    p <- ui_run_record_path(session_dir)
    if (file.exists(p)) {
      t0 <- file.info(p)$mtime
    }
  }
  if (is.na(t0)) {
    return(Inf)
  }
  as.numeric(difftime(Sys.time(), t0, units = "secs"))
}

#' Whether a session has reached a terminal job status
#' @keywords internal
ui_session_is_finished <- function(session_status) {
  if (is.null(session_status)) {
    return(FALSE)
  }
  (session_status$status %||% "") %in% c("complete", "failed", "interrupted")
}

#' Log lines use `Executing task: <name>`, `Task <name> completed successfully`,
#' and `Task <name> failed:` / `Task <name> error:`. That is the finest
#' progress grain the backend currently exposes without code changes.
#'
#' @param log_file Path to a session `.log` file.
#' @return A data frame with `task`, `event`, and `line`.
#' @export
ui_parse_task_progress_from_log <- function(log_file) {
  if (is.null(log_file) || is.na(log_file) || !file.exists(log_file)) {
    return(data.frame(task = character(), event = character(), line = character(), stringsAsFactors = FALSE))
  }
  text <- ui_read_log_text_cached(log_file)
  lines <- if (nzchar(text)) strsplit(text, "\n", fixed = TRUE)[[1]] else character()
  start <- regmatches(lines, regexec("Executing task: ([^ ]+)$", lines))
  done <- regmatches(lines, regexec("Task ([^ ]+) completed successfully", lines))
  fail <- regmatches(lines, regexec("Task ([^ ]+) failed:", lines))
  err <- regmatches(lines, regexec("Task ([^ ]+) error:", lines))

  collect <- function(matches, event, original) {
    keep <- vapply(matches, function(m) length(m) >= 2, logical(1))
    if (!any(keep)) {
      return(NULL)
    }
    data.frame(
      task = vapply(matches[keep], function(m) m[2], character(1)),
      event = event,
      line = original[keep],
      stringsAsFactors = FALSE
    )
  }

  rows <- rbind(
    collect(start, "start", lines),
    collect(done, "success", lines),
    collect(fail, "failed", lines),
    collect(err, "error", lines)
  )
  if (is.null(rows) || nrow(rows) == 0) {
    return(data.frame(task = character(), event = character(), line = character(), stringsAsFactors = FALSE))
  }
  rows
}
