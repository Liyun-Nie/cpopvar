#' Report page helpers: pick source jobs and run the summary-figure job
#'
#' The Report page builds the four-question summary figure from finished app
#' jobs. These functions hold everything that does not need Shiny: listing the
#' candidate jobs, choosing the newest compatible job per question, checking the
#' choice, reading the options a chosen M02/M03/M04 job offers, and running the
#' `ui_reporting_<time>` job in a background R process.

ui_report_sources <- function() {
  data.frame(
    key = c("PRE", "M01", "M02", "M03", "M04", "M05"),
    module = c("preprocessing", "M01_distribution", "M02_comparative", "M03_hotspot",
               "M04_igs_hotspot", "M05_hotspot_ideogram"),
    question = c("", "Q1", "Q2", "Q3", "Q3", "Q4"),
    label = c("Preprocessing", "Variant distribution", "Group comparison", "CDS hotspots",
              "IGS hotspots", "Hotspot atlas"),
    stringsAsFactors = FALSE
  )
}

ui_report_empty_candidates <- function() {
  data.frame(
    id = character(), key = character(), started = as.POSIXct(character()),
    fp = character(), path = character(), stringsAsFactors = FALSE
  )
}

#' Finished app jobs that can feed the summary figure, newest first
#'
#' Reads only `ui_run.yml` of each job. Jobs that are not complete and jobs of
#' other kinds (including earlier summary jobs) are left out.
#'
#' @param output_dir Project folder.
#' @return A data frame with `id`, `key` (PRE, M01..M05), `started`, `fp`
#'   (the preprocessing fingerprint the job was built on) and `path`.
#' @keywords internal
ui_report_candidates <- function(output_dir) {
  root <- ui_session_root(output_dir)
  dirs <- if (dir.exists(root)) list.dirs(root, recursive = FALSE, full.names = TRUE) else character()
  src <- ui_report_sources()
  rows <- lapply(dirs, function(d) {
    rec <- ui_read_run_record(d)
    if (!length(rec) || !identical(as.character(rec$status %||% "")[1], "complete")) {
      return(NULL)
    }
    mod <- ui_canonical_module(rec$module %||% NA_character_)
    key <- src$key[match(mod, src$module)]
    if (is.na(mod) || is.na(key)) {
      return(NULL)
    }
    t0 <- suppressWarnings(as.POSIXct(rec$started %||% NA, tz = ""))
    if (is.na(t0)) {
      t0 <- file.info(d)$mtime
    }
    fp <- as.character(rec$pre_fingerprint %||% rec$fingerprint %||% "")[1]
    if (is.na(fp)) fp <- ""
    data.frame(
      id = basename(d), key = key, started = t0, fp = fp,
      path = normalizePath(d, winslash = "/", mustWork = FALSE), stringsAsFactors = FALSE
    )
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) {
    return(ui_report_empty_candidates())
  }
  out <- do.call(rbind, rows)
  out[order(out$started, out$id, decreasing = TRUE), , drop = FALSE]
}

#' Newest finished job per question, all built on the same preprocessing
#'
#' The reference is the preprocessing fingerprint of the newest finished
#' analysis job (M01-M05; the newest preprocessing job when there is none).
#' For each source the newest job with that fingerprint is chosen
#' (`ready`). When a source only has jobs built on other preprocessing, the
#' newest of them is shown as `changed`; when it has no finished job, `missing`.
#'
#' @param cands Output of [ui_report_candidates()].
#' @return A data frame with one row per source: `key`, `question`, `label`,
#'   `state` (ready, changed, missing), `selected` (job id or `NA`), and
#'   `n_choices`.
#' @keywords internal
ui_report_plan <- function(cands) {
  src <- ui_report_sources()
  analysis <- cands[cands$key != "PRE", , drop = FALSE]
  ref <- if (nrow(analysis)) analysis$fp[[1]] else if (nrow(cands)) cands$fp[[1]] else NA_character_
  rows <- lapply(seq_len(nrow(src)), function(i) {
    sub <- cands[cands$key == src$key[[i]], , drop = FALSE]
    same <- sub[!is.na(ref) & sub$fp == ref, , drop = FALSE]
    state <- "missing"
    sel <- NA_character_
    if (nrow(same)) {
      state <- "ready"
      sel <- same$id[[1]]
    } else if (nrow(sub)) {
      state <- "changed"
      sel <- sub$id[[1]]
    }
    data.frame(
      key = src$key[[i]], question = src$question[[i]], label = src$label[[i]],
      state = state, selected = sel, n_choices = nrow(sub), stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  attr(out, "reference_fingerprint") <- ref
  out
}

#' Check a choice of source jobs
#'
#' @param selection Named character vector, source key to job id (missing or
#'   `NA` entries are ignored).
#' @param cands Output of [ui_report_candidates()].
#' @param validate If `TRUE`, also run the checks of [build_summary_figures()]
#'   (one job per module, completeness, M05 against M03/M04).
#' @return A list: `ok`, `problems` (character), `fingerprints`, `sources`.
#' @keywords internal
ui_report_check <- function(selection, cands, validate = TRUE) {
  selection <- selection[!is.na(selection) & nzchar(selection)]
  problems <- character()
  rows <- cands[cands$id %in% selection, , drop = FALSE]
  if (length(selection) == 0L) {
    return(list(ok = FALSE, problems = "Choose at least one finished run.", fingerprints = character(),
                sources = rows))
  }
  gone <- setdiff(unname(selection), rows$id)
  if (length(gone)) {
    problems <- c(problems, sprintf("Not a finished run any more: %s.", paste(gone, collapse = ", ")))
  }
  wrong <- vapply(names(selection), function(k) {
    r <- rows[rows$id == selection[[k]], , drop = FALSE]
    nrow(r) == 1L && !identical(r$key[[1]], k)
  }, logical(1))
  if (any(wrong)) {
    problems <- c(problems, sprintf("%s is not a %s run.", selection[wrong], names(selection)[wrong]))
  }
  fps <- unique(rows$fp)
  if (length(fps) > 1L) {
    by <- vapply(split(rows$id, rows$fp), function(x) paste(x, collapse = " / "), character(1))
    problems <- c(problems, sprintf(
      "These runs were built on different preprocessing: %s. Pick runs built on the same preprocessing.",
      paste(by, collapse = "  vs  ")
    ))
  }
  # The summary figure serves the complete M01-M05 workflow only.
  absent <- summary_missing_modules(unique(rows$key))
  if (length(absent)) {
    problems <- c(problems, sprintf(
      "Run %s first: the summary figure needs all of M01\u2013M05.", paste(absent, collapse = ", ")
    ))
  }
  if (!length(problems) && isTRUE(validate)) {
    err <- tryCatch({
      summary_validate_sources(summary_collect_sources(rows$path))
      NULL
    }, error = function(e) conditionMessage(e))
    if (!is.null(err)) {
      problems <- c(problems, trimws(sub("^Summary figures cannot be built:\\s*", "", err)))
    }
  }
  list(ok = length(problems) == 0L, problems = problems, fingerprints = fps, sources = rows)
}

# Within-species factors with a single-factor result in an M02 job.
ui_report_m02_options <- function(session_dir) {
  empty <- list(single = character(), dual = list())
  if (is.null(session_dir) || is.na(session_dir) || !dir.exists(session_dir)) {
    return(empty)
  }
  job <- summary_collect_sources(session_dir)$jobs[[1]]
  raw <- summary_read_table(job, "M02_raw_data_for_plotting.csv")$data
  tests <- summary_read_table(job, "M02_test_results.csv")$data
  if (is.null(raw) || is.null(tests) || !"analysis_id" %in% names(tests)) {
    return(empty)
  }
  ids <- unique(as.character(tests$analysis_id))
  within <- function(f) {
    if (!f %in% names(raw) || !"species" %in% names(raw)) {
      return(FALSE)
    }
    v <- raw[!is.na(raw[[f]]), c("species", f), drop = FALSE]
    nrow(v) > 0L && any(tapply(v[[f]], v$species, function(z) length(unique(z)) > 1L))
  }
  facs <- summary_figure_within_species_factors()
  facs <- facs[vapply(facs, within, logical(1))]
  single <- facs[paste0("single_", facs) %in% ids]
  dual <- list()
  for (a in facs) {
    for (b in setdiff(facs, a)) {
      if (paste0("dual_", a, "_", b) %in% ids) {
        dual[[length(dual) + 1L]] <- c(a, b)
      }
    }
  }
  list(single = single, dual = dual)
}

# Defaults of the Report page, as the summary figure itself would choose them.
ui_report_m02_defaults <- function(opts) {
  single <- intersect(c("region_type", "genome_region"), opts$single)
  dual <- NULL
  for (cand in list(c("genome_region", "region_type"), c("region_type", "genome_region"))) {
    if (any(vapply(opts$dual, function(p) identical(p, cand), logical(1)))) {
      dual <- cand
      break
    }
  }
  list(single = single, dual = dual)
}

#' Core-shared loci of M03 / M04 jobs, as values `highlight_loci` accepts
#'
#' @return A named character vector (names = text shown, values = locus) with
#'   `M03` genes first, then `M04` intervals.
#' @keywords internal
ui_report_highlight_choices <- function(m03_dir = NULL, m04_dir = NULL) {
  out <- character()
  read_ids <- function(dir, file, col) {
    if (is.null(dir) || is.na(dir) || !dir.exists(dir)) {
      return(character())
    }
    job <- summary_collect_sources(dir)$jobs[[1]]
    tab <- summary_read_table(job, file)$data
    if (is.null(tab) || !col %in% names(tab)) {
      return(character())
    }
    unique(as.character(tab[[col]]))
  }
  genes <- sort(read_ids(m03_dir, "M03_core_shared_hotspots.csv", "gene"))
  poigs <- sort(read_ids(m04_dir, "M04_core_shared_poigs_hotspots.csv", "poiGS_ID"))
  if (length(genes)) {
    out <- c(out, stats::setNames(genes, genes))
  }
  if (length(poigs)) {
    val <- sub("^(poiGS|IGS)_", "", poigs)
    out <- c(out, stats::setNames(val, val))
  }
  out[!duplicated(out)]
}

ui_report_session_log <- function(session_dir, ..., level = "INFO") {
  log_dir <- file.path(session_dir, "logs")
  dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  line <- sprintf("[%s] [%s] %s: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), basename(session_dir),
                  level, paste0(...))
  cat(line, "\n", file = file.path(log_dir, "summary_report.log"), append = TRUE, sep = "")
  invisible(line)
}

# Options as stored in ui_run.yml / config_used.yml and passed to build_summary_figures().
ui_report_clean_options <- function(options) {
  options <- options %||% list()
  m02_dual <- options$m02_dual
  if (!is.null(m02_dual) && !isFALSE(m02_dual)) {
    m02_dual <- as.character(unlist(m02_dual))
    if (!length(m02_dual)) m02_dual <- NULL
  }
  single <- options$m02_single
  if (!is.null(single)) {
    single <- as.character(unlist(single))
  }
  list(
    m02_single = single,
    m02_dual = m02_dual,
    highlight_loci = as.character(unlist(options$highlight_loci %||% character())),
    max_loci = as.integer(options$max_loci %||% 40L)[1]
  )
}

#' Create the `ui_reporting_<time>` job and run it
#'
#' Writes `ui_run.yml` (module `reporting`, the source job ids and the
#' preprocessing fingerprint), then runs [ui_run_summary_job()] in a background
#' R process (or in this process with `background = FALSE`). The source jobs are
#' only read. Everything the job writes stays inside its own session folder.
#'
#' @param output_dir Project folder.
#' @param sources Named character vector, source key (`PRE`, `M01`..`M05`) to
#'   job id.
#' @param options List with `m02_single`, `m02_dual`, `highlight_loci`,
#'   `max_loci` (see [build_summary_figures()]).
#' @param session_id Job id; default `ui_reporting_<time>`.
#' @param background Run in a callr background process.
#' @return A list with `session_id`, `session_path` and, in the background,
#'   `process`.
#' @export
ui_start_summary_job <- function(output_dir, sources, options = list(), session_id = NULL,
                                 background = TRUE) {
  sources <- sources[!is.na(sources) & nzchar(sources)]
  if (!length(sources)) {
    stop("Choose at least one finished run for the summary figure.", call. = FALSE)
  }
  root <- ui_session_root(output_dir)
  cands <- ui_report_candidates(output_dir)
  chk <- ui_report_check(sources, cands, validate = TRUE)
  if (!isTRUE(chk$ok)) {
    stop(paste(c("The summary figure cannot be built from this choice:", paste("-", chk$problems)),
               collapse = "\n"), call. = FALSE)
  }
  sid <- session_id %||% paste0("ui_reporting_", format(Sys.time(), "%Y%m%d_%H%M%S"))
  sess_dir <- file.path(root, sid)
  if (dir.exists(sess_dir)) {
    stop(sprintf("A job named %s already exists.", sid), call. = FALSE)
  }
  options <- ui_report_clean_options(options)
  fp <- chk$fingerprints[[1]]
  pre_id <- NULL
  if ("PRE" %in% names(sources)) {
    pre_id <- sources[["PRE"]]
  } else {
    for (p in chk$sources$path) {
      pid <- ui_read_run_record(p)$pre_session_id
      if (!is.null(pid) && nzchar(as.character(pid)[1])) {
        pre_id <- as.character(pid)[1]
        break
      }
    }
  }
  dir.create(file.path(sess_dir, "results"), recursive = TRUE)
  ui_write_run_record(sess_dir, list(
    session_id = sid,
    module = "reporting",
    started = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    fingerprint = fp,
    pre_session_id = pre_id,
    pre_fingerprint = fp,
    skip_preprocessing = TRUE,
    source_jobs = as.list(sources),
    summary_options = options,
    status = "running"
  ))
  yaml::write_yaml(list(
    session_info = list(session_id = sid, run_name = "ui_reporting",
                        pre_session_id = pre_id, pre_fingerprint = fp, skip_preprocessing = TRUE,
                        source_jobs = as.list(sources)),
    analysis_tasks = list(reporting = list(enabled = TRUE, parameters = list(summary_figure = options)))
  ), file.path(sess_dir, "results", "config_used.yml"))
  ui_report_session_log(sess_dir, "Summary figure job created from: ",
                        paste(sprintf("%s = %s", names(sources), sources), collapse = ", "))

  if (!isTRUE(background)) {
    ui_run_summary_job(output_dir, sid)
    return(list(mode = "foreground", session_id = sid,
                session_path = normalizePath(sess_dir, winslash = "/", mustWork = FALSE)))
  }
  deps <- ui_check_frontend_dependencies("callr")
  if (!deps$ok) {
    stop(deps$install_message, call. = FALSE)
  }
  log_dir <- file.path(output_dir, "app_data")
  dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
  lib_paths <- .libPaths()
  pkg_dir <- tryCatch(find.package("cpopvar"), error = function(e) NA_character_)
  use_load_all <- ui_worker_should_load_all(pkg_dir)
  proc <- callr::r_bg(
    function(output_dir, session_id, lib_paths, pkg_dir, use_load_all, mark_failed) {
      .libPaths(lib_paths)
      tryCatch({
        if (isTRUE(use_load_all)) {
          pkgload::load_all(pkg_dir, quiet = TRUE, export_all = FALSE)
        } else {
          suppressPackageStartupMessages(library(cpopvar))
        }
        utils::getFromNamespace("ui_run_summary_job", "cpopvar")(output_dir, session_id)
      }, error = function(e) {
        sess <- file.path(output_dir, "app_data", "sessions", session_id)
        tryCatch(mark_failed(sess, conditionMessage(e)), error = function(...) NULL)
        stop(e)
      })
    },
    args = list(
      output_dir = output_dir,
      session_id = sid,
      lib_paths = lib_paths,
      pkg_dir = pkg_dir,
      use_load_all = use_load_all,
      mark_failed = ui_worker_mark_failed
    ),
    stdout = file.path(log_dir, paste0(sid, "_callr.out")),
    stderr = file.path(log_dir, paste0(sid, "_callr.err"))
  )
  pid <- tryCatch(proc$get_pid(), error = function(e) NA_integer_)
  ui_write_run_record(sess_dir, list(worker_pid = as.integer(pid)[1], status = "running"))
  ui_register_job(proc, session_id = sid)
  list(mode = "background", session_id = sid,
       session_path = normalizePath(sess_dir, winslash = "/", mustWork = FALSE), process = proc)
}

#' Work of a summary job (runs in the job process)
#'
#' Calls [build_summary_figures()] on the source jobs recorded in `ui_run.yml`,
#' writing PDF, PNG and thumbnails under `results/plots/summary_report/`. The
#' job log uses the task markers the app reads for progress.
#'
#' @param output_dir Project folder.
#' @param session_id Job id (`ui_reporting_<time>`).
#' @keywords internal
ui_run_summary_job <- function(output_dir, session_id) {
  sess_dir <- file.path(ui_session_root(output_dir), session_id)
  rec <- ui_read_run_record(sess_dir)
  fail <- function(msg) {
    ui_report_session_log(sess_dir, "Task reporting failed: ", msg, level = "ERROR")
    ui_write_run_record(sess_dir, list(
      status = "failed", completed = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), interrupt_reason = msg
    ))
  }
  ui_report_session_log(sess_dir, "Executing task: reporting")
  ok <- tryCatch({
    ids <- unlist(rec$source_jobs)
    dirs <- file.path(ui_session_root(output_dir), unname(ids))
    opt <- ui_report_clean_options(rec$summary_options)
    out <- build_summary_figures(
      sessions = dirs,
      output_dir = file.path(sess_dir, "results", "plots", "summary_report"),
      m02_single = opt$m02_single, m02_dual = opt$m02_dual,
      highlight_loci = opt$highlight_loci, max_loci = opt$max_loci
    )
    info <- attr(out, "figure_info")
    ui_report_session_log(sess_dir, sprintf(
      "Summary figure written: %d page(s), %s", nrow(info), paste(basename(info$pdf), collapse = ", ")
    ))
    TRUE
  }, error = function(e) {
    fail(conditionMessage(e))
    FALSE
  })
  if (!isTRUE(ok)) {
    return(invisible(NULL))
  }
  ui_report_session_log(sess_dir, "Task reporting completed successfully")
  ui_report_session_log(sess_dir, "Task-Driven Analysis Execution Completed")
  saveRDS(list(session_id = session_id, end_time = Sys.time(), tasks_executed = "reporting"),
          file.path(sess_dir, "results", "run_summary.rds"))
  ui_finalize_session_status(sess_dir)
  invisible(sess_dir)
}
