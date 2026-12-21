#' App-level UI runtime: persisted chrome, error isolation, background jobs
#'
#' Settings remain in `app_data/ui_settings.yml` and are copied into
#' `app_data/ui_state.yml` on write so a refresh restores one snapshot.

#' @param output_dir Project output directory (the folder that holds `app_data/`).
ui_state_file <- function(output_dir) {
  file.path(output_dir, "app_data", "ui_state.yml")
}

ui_app_log_file <- function(output_dir) {
  file.path(output_dir, "app_data", "logs", "app.log")
}

ui_state_defaults <- function() {
  list(
    version = 1L,
    main_tab = "Data",
    selected_module = "M03_hotspot",
    enabled_modules = list("M03_hotspot"),
    data = list(
      main_data = "",
      annotations = "",
      genome_regions = "",
      group_info = "",
      species_order = "",
      gene_function_mapping = ""
    ),
    column_mappings = list(),
    settings = ui_settings_defaults(),
    pins = list(),
    analysis = list(
      initialized = FALSE,
      edited = FALSE
    ),
    prep = list()
  )
}

ui_atomic_write_yaml <- function(obj, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = paste0(basename(path), "_"), tmpdir = dirname(path), fileext = ".yml")
  yaml::write_yaml(obj, tmp)
  if (file.exists(path)) {
    unlink(path)
  }
  renamed <- file.rename(tmp, path)
  if (!isTRUE(renamed) || !file.exists(path)) {
    file.copy(tmp, path, overwrite = TRUE)
    unlink(tmp)
  }
  invisible(path)
}

#' Append one line to `<output_dir>/app_data/logs/app.log`
#'
#' @export
#' @param output_dir Project output directory (the folder that holds `app_data/`).
#' @param context Label of the calling context, used in the error log.
#' @param message Message to write.
ui_app_log_append <- function(output_dir, context, message) {
  out <- output_dir %||% getOption("cpopvar.output_dir", tempdir())
  path <- ui_app_log_file(out)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  line <- sprintf(
    "%s\t%s\t%s",
    format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    as.character(context)[1],
    gsub("[\r\n]+", " ", as.character(message)[1])
  )
  cat(line, "\n", file = path, append = TRUE, sep = "")
  invisible(path)
}

#' Read persisted UI chrome from `ui_state.yml`
#'
#' Missing or corrupt files return `ui_state_defaults()`.
#'
#' @export
#' @param output_dir Project output directory (the folder that holds `app_data/`).
ui_state_read <- function(output_dir) {
  defs <- ui_state_defaults()
  path <- ui_state_file(output_dir)
  if (!file.exists(path)) {
    return(defs)
  }
  raw <- tryCatch(yaml::read_yaml(path), error = function(e) NULL)
  if (!is.list(raw) || is.null(names(raw))) {
    return(defs)
  }
  ui_deep_merge(defs, raw)
}

#' Replace persisted UI chrome (merged onto defaults)
#'
#' @export
#' @param output_dir Project output directory (the folder that holds `app_data/`).
#' @param state State list to write.
ui_state_write <- function(output_dir, state) {
  merged <- ui_deep_merge(ui_state_defaults(), ui_as_named_list(state))
  ui_atomic_write_yaml(merged, ui_state_file(output_dir))
  invisible(ui_state_file(output_dir))
}

ui_is_true <- function(x) {
  isTRUE(x) || identical(x, 1) || identical(x, 1L) ||
    identical(tolower(as.character(x)[1]), "true") ||
    identical(tolower(as.character(x)[1]), "yes")
}

ui_is_empty_persist_value <- function(x) {
  if (is.null(x) || length(x) == 0L) {
    return(TRUE)
  }
  if (is.list(x)) {
    return(all(vapply(x, ui_is_empty_persist_value, logical(1))))
  }
  all(is.na(x) | !nzchar(as.character(x)))
}

ui_fill_empty_from_stored <- function(stored, incoming, empty_ok = character()) {
  if (!is.list(stored) || !is.list(incoming)) {
    return(incoming)
  }
  out <- incoming
  for (nm in union(names(stored), names(incoming))) {
    if (nm %in% empty_ok) {
      next
    }
    old <- stored[[nm]]
    new <- incoming[[nm]]
    if (!ui_is_empty_persist_value(old) && ui_is_empty_persist_value(new)) {
      out[[nm]] <- old
    }
  }
  out
}

#' Merge fields into `ui_state.yml` without rewriting pins/settings files
#'
#' Empty incoming data paths do not replace stored non-empty values unless the
#' key is listed in `empty_ok` (user cleared that input).
#'
#' @param empty_ok Character vector of `data` keys allowed to become empty.
#' @export
#' @param output_dir Project output directory (the folder that holds `app_data/`).
#' @param overlay Named list of values that replace the stored ones.
ui_state_patch <- function(output_dir, overlay, empty_ok = character()) {
  cur <- ui_state_read(output_dir)
  overlay <- ui_as_named_list(overlay)
  has_qc_copy <- "qc_copy" %in% names(overlay)
  qc_copy_overlay <- overlay$qc_copy
  if (isTRUE(has_qc_copy)) {
    overlay$qc_copy <- NULL
  }
  if (is.list(overlay$data)) {
    overlay$data <- ui_fill_empty_from_stored(cur$data, overlay$data, empty_ok)
  }
  if (is.list(overlay$analysis) && !ui_is_true(overlay$analysis$edited)) {
    cur$analysis <- list(
      initialized = ui_is_true(overlay$analysis$initialized %||% cur$analysis$initialized),
      edited = FALSE
    )
    overlay$analysis <- NULL
  }
  nms <- names(overlay)
  merged <- if (length(nms) && any(nzchar(nms))) {
    ui_deep_merge(cur, overlay)
  } else {
    cur
  }
  if (isTRUE(has_qc_copy)) {
    merged$qc_copy <- qc_copy_overlay
  }
  ui_atomic_write_yaml(merged, ui_state_file(output_dir))
  invisible(ui_state_file(output_dir))
}

ui_sync_settings_into_state <- function(output_dir, settings) {
  ui_state_patch(output_dir, list(settings = settings))
}

#' Short, actionable English text for common UI failures
#'
#' Full original messages are still written to `app.log`.
#' @param msg Error message text.
#' @param output_dir Project output directory (the folder that holds `app_data/`).
ui_format_user_error <- function(msg, output_dir = NULL) {
  msg <- as.character(msg)[1]
  if (length(msg) == 0L || is.na(msg)) {
    return("Unexpected error. See Log.")
  }
  if (grepl("file not found|cannot open the connection|No such file|does not exist", msg, ignore.case = TRUE)) {
    return(paste("File not found.", msg))
  }
  if (grepl("Missing required columns", msg, ignore.case = TRUE)) {
    return(msg)
  }
  if (grepl("Task .+ failed|run failed|run_analysis", msg, ignore.case = TRUE)) {
    log_path <- tryCatch(ui_app_log_file(output_dir %||% getOption("cpopvar.output_dir", tempdir())), error = function(e) NA_character_)
    return(sprintf("Run failed. See Log: %s", log_path))
  }
  msg
}

#' Evaluate UI code without disconnecting the Shiny session
#'
#' Errors become a notification plus one `app.log` line. The value is `NULL`.
#'
#' @export
#' @param expr Expression to evaluate; errors are caught and reported.
#' @param session Shiny session, or `NULL` outside the app.
#' @param context Label of the calling context, used in the error log.
#' @param output_dir Project output directory (the folder that holds `app_data/`).
ui_safely <- function(expr, session = NULL, context = "ui", output_dir = NULL) {
  expr <- substitute(expr)
  parent <- parent.frame()
  tryCatch(
    eval(expr, envir = parent),
    error = function(e) {
      if (inherits(e, "shiny.silent.error") || inherits(e, "validation")) {
        stop(e)
      }
      msg <- conditionMessage(e)
      out <- output_dir %||% getOption("cpopvar.output_dir", NULL)
      try(ui_app_log_append(out, context, msg), silent = TRUE)
      shown <- ui_format_user_error(msg, out)
      if (!is.null(session) && requireNamespace("shiny", quietly = TRUE)) {
        try(
          shiny::showNotification(
            paste0(context, ": ", shown),
            type = "error",
            duration = 8
          ),
          silent = TRUE
        )
      }
      NULL
    }
  )
}

ui_job_env <- new.env(parent = emptyenv())
ui_job_env$procs <- list()
ui_proc_probe_env <- new.env(parent = emptyenv())
ui_proc_probe_env$n_system2 <- 0L
ui_proc_probe_env$cache <- list()

ui_reset_proc_probe_stats <- function() {
  ui_proc_probe_env$n_system2 <- 0L
  invisible(ui_proc_probe_env$n_system2)
}

ui_proc_probe_count <- function() {
  as.integer(ui_proc_probe_env$n_system2 %||% 0L)
}

ui_proc_alive <- function(proc) {
  isTRUE(tryCatch(proc$is_alive(), error = function(e) FALSE))
}

ui_register_job <- function(proc, session_id = NULL) {
  if (is.null(proc)) {
    return(invisible(NULL))
  }
  key <- as.character(session_id %||% "")[1]
  if (!nzchar(key)) {
    key <- paste0("anon_", length(ui_job_env$procs) + 1L)
  }
  ui_job_env$procs[[key]] <- proc
  invisible(proc)
}

ui_job_proc <- function(session_id) {
  key <- as.character(session_id %||% "")[1]
  if (!nzchar(key) || !key %in% names(ui_job_env$procs)) {
    return(NULL)
  }
  ui_job_env$procs[[key]]
}

#' Whether a UI background worker is still alive (in-process handle or recorded pid)
#' @param session_id Session identifier.
#' @param session_dir Path to one session directory.
ui_job_is_alive <- function(session_id, session_dir = NULL) {
  proc <- ui_job_proc(session_id)
  if (ui_proc_alive(proc)) {
    return(TRUE)
  }
  rec <- if (!is.null(session_dir) && dir.exists(session_dir)) {
    ui_read_run_record(session_dir)
  } else {
    list()
  }
  if (!identical(rec$status %||% "", "running")) {
    return(FALSE)
  }
  pid <- suppressWarnings(as.integer(rec$worker_pid %||% NA)[1])
  if (!is.na(pid) && pid > 0L) {
    return(ui_pid_alive(pid))
  }
  FALSE
}

ui_live_job_ids <- function() {
  nms <- names(ui_job_env$procs)
  if (is.null(nms) || length(nms) == 0L) {
    return(character())
  }
  nms[vapply(ui_job_env$procs, ui_proc_alive, logical(1))]
}

#' Kill still-running callr jobs started by the UI
#'
#' Browser refresh and extra Shiny sessions must not call this. Only Cancel
#' (one session id) and app stop (all jobs) should.
#'
#' @export
#' @param output_dir Project output directory (the folder that holds `app_data/`).
#' @param reason Reason recorded in the run record, for example `"cancel"`.
#' @param session_id Session identifier.
ui_kill_running_jobs <- function(output_dir = NULL, reason = "session-end",
                                 session_id = NULL) {
  if (identical(reason, "session-end")) {
    return(invisible(0L))
  }
  n <- 0L
  keys <- names(ui_job_env$procs)
  if (is.null(keys) || length(keys) == 0L) {
    keys <- seq_along(ui_job_env$procs)
  }
  want <- as.character(session_id %||% "")[1]
  for (key in keys) {
    if (nzchar(want) && !identical(as.character(key), want)) {
      next
    }
    p <- ui_job_env$procs[[key]]
    if (ui_proc_alive(p)) {
      tryCatch(p$kill(), error = function(e) NULL)
      n <- n + 1L
    }
    ui_job_env$procs[[key]] <- NULL
  }
  if (n > 0L) {
    ui_app_log_append(output_dir, reason, sprintf("killed %d callr job(s)", n))
  }
  if (identical(reason, "app-stop") && !is.null(output_dir) && dir.exists(output_dir)) {
    tryCatch(ui_mark_orphaned_runs(output_dir), error = function(e) NULL)
  }
  invisible(n)
}

ui_tab_to_option <- function(label) {
  switch(
    as.character(label)[1],
    Home = "home",
    home = "home",
    Analysis = "home",
    analysis = "home",
    Export = "export",
    export = "export",
    Help = "help",
    help = "help",
    Settings = "prefs",
    settings = "prefs",
    Preferences = "prefs",
    prefs = "prefs",
    Data = "input",
    data = "input",
    input = "input",
    "Input & QC" = "input",
    Preprocessing = "prep",
    prep = "prep",
    Recent = "recent",
    recent = "recent",
    "data"
  )
}

ui_data_prefill <- function(output_dir = getOption("cpopvar.output_dir", tempdir())) {
  pre <- getOption("cpopvar.prefill_inputs", NULL)
  if (!is.list(pre)) {
    pre <- ui_state_read(output_dir)$data
  }
  pre
}

ui_text_or_empty <- function(x) {
  if (is.null(x) || length(x) == 0L) {
    return("")
  }
  v <- as.character(unlist(x, use.names = FALSE)[1])
  if (length(v) == 0L || is.na(v)) {
    return("")
  }
  v
}

#' Variant types from packaged backend defaults for one module
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_default_var_types_for_module <- function(module) {
  module <- ui_canonical_module(module)
  if (is.na(module) || !nzchar(module)) {
    return(character(0))
  }
  defaults <- ui_load_backend_defaults()
  vtypes <- ui_config_pluck(
    defaults,
    sprintf("analysis_tasks.%s.parameters.data_scoping.target_var_types", module)
  )
  if (is.null(vtypes)) {
    return(character(0))
  }
  as.character(unlist(vtypes))
}

#' Variant types recorded for one module in a run config (no cross-module fallback)
#' @param cfg Run configuration list.
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_module_var_types_from_config <- function(cfg, module) {
  module <- ui_canonical_module(module)
  if (is.null(cfg) || is.na(module) || !nzchar(module)) {
    return(NULL)
  }
  vtypes <- ui_config_pluck(
    cfg,
    sprintf("analysis_tasks.%s.parameters.data_scoping.target_var_types", module)
  )
  if (is.null(vtypes)) {
    return(NULL)
  }
  as.character(unlist(vtypes))
}

#' Pending variant types: explicit override, else that module's backend default
#' @param module Module id or alias, for example `"M03_hotspot"`.
#' @param var_types Variant types.
#' @param use_module_defaults If `TRUE`, compare against the module defaults.
ui_pending_var_types <- function(module, var_types = NULL, use_module_defaults = TRUE) {
  if (!isTRUE(use_module_defaults)) {
    vt <- as.character(unlist(var_types %||% character(0)))
    if (length(vt) > 0L) {
      return(vt)
    }
  }
  ui_default_var_types_for_module(module)
}

#' First-paint Data-scope controls: edited override, else module defaults
#' @param output_dir Project output directory (the folder that holds `app_data/`).
ui_initial_scope_controls <- function(output_dir = getOption("cpopvar.output_dir", tempdir())) {
  fallback <- list(var_types = character(0), min_samples = 3, edited = FALSE)
  st <- tryCatch(ui_state_read(output_dir), error = function(e) NULL)
  if (is.list(st) && ui_is_true(st$analysis$edited) && !is.null(st$analysis$var_types)) {
    ms <- suppressWarnings(as.numeric(st$analysis$min_samples)[1])
    if (length(ms) == 0L || is.na(ms)) {
      ms <- 3
    }
    return(list(
      var_types = as.character(unlist(st$analysis$var_types)),
      min_samples = ms,
      edited = TRUE
    ))
  }
  mod <- if (is.list(st)) st$selected_module %||% "M03_hotspot" else "M03_hotspot"
  sessions <- tryCatch(
    ui_filter_sessions_by_module(ui_list_sessions(output_dir), mod),
    error = function(e) list()
  )
  if (length(sessions) == 0L || is.null(sessions[[1]]$config)) {
    return(fallback)
  }
  scope <- ui_scope_from_config(sessions[[1]]$config, mod)
  list(var_types = character(0), min_samples = scope$min_samples, edited = FALSE)
}

ui_option_to_tab <- function(tab) {
  switch(
    as.character(tab)[1],
    home = "Home",
    Home = "Home",
    analysis = "Home",
    Analysis = "Home",
    export = "Recent results",
    Export = "Recent results",
    help = "Help",
    Help = "Help",
    settings = "Settings",
    Settings = "Settings",
    prefs = "Preferences",
    Preferences = "Preferences",
    input = "Input & QC",
    data = "Data",
    Data = "Data",
    prep = "Preprocessing",
    recent = "Recent results",
    report = "Report",
    qc = "Quality check report",
    m01 = "M01",
    m02 = "M02",
    m03 = "Hotspots",
    m04 = "Hotspots",
    hotspots = "Hotspots",
    m05 = "M05",
    run = "Run",
    result = "Result",
    "Home"
  )
}

#' Select a main tab and persist `main_tab` in ui_state.yml
#' @param session Shiny session, or `NULL` outside the app.
#' @param tab Tab id or label.
#' @param output_dir Project output directory, used for the log.
#' @param nav_id Id of the navigation set that holds the tabs.
ui_open_chrome_tab <- function(session, tab, output_dir, nav_id = "main_steps") {
  label <- ui_option_to_tab(tab)
  if (!is.null(session) && requireNamespace("bslib", quietly = TRUE)) {
    try(bslib::nav_select(nav_id, label, session = session), silent = TRUE)
  }
  ui_state_patch(output_dir, list(main_tab = label))
  invisible(label)
}

#' Data-scope values recorded in a run's config_used.yml
#'
#' @export
#' @param cfg Run configuration list.
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_scope_from_config <- function(cfg, module = "M03_hotspot") {
  module <- ui_canonical_module(module)
  vtypes <- NULL
  if (!is.na(module) && nzchar(module)) {
    vtypes <- ui_config_pluck(
      cfg,
      sprintf("analysis_tasks.%s.parameters.data_scoping.target_var_types", module)
    )
  }
  if (is.null(vtypes)) {
    vtypes <- ui_config_pluck(cfg, "analysis_tasks.M03_hotspot.parameters.data_scoping.target_var_types")
  }
  if (is.null(vtypes)) {
    vtypes <- ui_config_pluck(cfg, "analysis_tasks.M01_distribution.parameters.data_scoping.target_var_types")
  }
  if (is.null(vtypes)) {
    vtypes <- c("snp", "INDEL", "complex")
  }
  vtypes <- as.character(unlist(vtypes))
  thr <- ui_config_pluck(cfg, "analysis_tasks.filtering.parameters.thresholds")
  min_samples <- 3
  if (is.list(thr) && length(thr) > 0L) {
    min_samples <- suppressWarnings(as.numeric(thr[[1]]))[1]
  } else if (is.numeric(thr) && length(thr) > 0L) {
    min_samples <- as.numeric(thr)[1]
  }
  if (length(min_samples) == 0L || is.na(min_samples)) {
    min_samples <- 3
  }
  list(var_types = vtypes, min_samples = min_samples)
}

ui_scope_fingerprint <- function(var_types, min_samples) {
  vt <- sort(unique(as.character(unlist(var_types %||% character(0)))))
  sprintf("%s|%s", paste(vt, collapse = ","), as.character(as.numeric(min_samples)[1]))
}

#' Whether pending Data scope / Tune match a displayed run
#'
#' Variant types are compared for `module` only (that module's backend default
#' or the explicit override versus `config_used.yml`). `min_samples` stays global.
#'
#' @export
#' @param cfg Run configuration list.
#' @param module Module id or alias, for example `"M03_hotspot"`.
#' @param var_types Variant types.
#' @param min_samples Minimum number of samples.
#' @param tune_values Named list of tuned parameter values.
#' @param use_module_defaults If `TRUE`, compare against the module defaults.
ui_pending_matches_run <- function(cfg, module, var_types, min_samples,
                                   tune_values = list(), use_module_defaults = FALSE) {
  if (is.null(cfg)) {
    return(TRUE)
  }
  used <- ui_scope_from_config(cfg, module)
  pending_vt <- ui_pending_var_types(module, var_types, use_module_defaults)
  used_vt <- ui_module_var_types_from_config(cfg, module)
  if (is.null(used_vt) && length(pending_vt) == 0L) {
    same_vt <- TRUE
  } else if (is.null(used_vt)) {
    same_vt <- TRUE
  } else {
    same_vt <- identical(
      ui_scope_fingerprint(used_vt, 0),
      ui_scope_fingerprint(pending_vt, 0)
    )
  }
  same <- isTRUE(same_vt) && identical(
    as.character(as.numeric(used$min_samples)[1]),
    as.character(as.numeric(min_samples)[1])
  )
  entries <- ui_catalog_entries_for_module(module, key_only = TRUE)
  for (entry in entries) {
    got <- tune_values[[entry$id]]
    if (is.null(got)) {
      next
    }
    want <- ui_config_pluck(cfg, entry$config_key_path)
    if (ui_is_select_pairs_entry(entry)) {
      if (!identical(
        ui_normalize_dual_factor_pairs(want),
        ui_normalize_dual_factor_pairs(got)
      )) {
        same <- FALSE
      }
    } else if (!identical(as.character(unlist(want)), as.character(unlist(got)))) {
      same <- FALSE
    }
  }
  same
}

#' Format catalog key parameters from a session config
#'
#' @export
#' @param cfg Run configuration list.
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_key_settings_from_config <- function(cfg, module) {
  entries <- ui_catalog_entries_for_module(module, key_only = TRUE)
  if (length(entries) == 0L) {
    return("key settings: none")
  }
  bits <- vapply(entries, function(entry) {
    path <- entry$config_key_path
    key <- utils::tail(strsplit(path, ".", fixed = TRUE)[[1]], 1)
    val <- ui_config_pluck(cfg, path)
    shown <- if (is.null(val) || length(val) == 0L) {
      "n/a"
    } else if (ui_is_select_pairs_entry(entry)) {
      ui_format_dual_factor_pairs(val)
    } else {
      paste(unlist(val), collapse = ", ")
    }
    sprintf("%s %s", key, shown)
  }, character(1))
  paste("key settings:", paste(bits, collapse = "; "))
}

#' Modules enabled by a Question guide row
#'
#' The M03/M04 row turns on both hotspot modules. The M05 row turns on M03,
#' M04, and M05 because the map needs the hotspot lists from the same run.
#'
#' @export
#' @param turn_on Module being switched on.
ui_question_guide_enable_modules <- function(turn_on) {
  can <- ui_canonical_module(turn_on)
  if (identical(can, "M03_hotspot") || identical(can, "M04_igs_hotspot")) {
    return(c("M03_hotspot", "M04_igs_hotspot"))
  }
  if (identical(can, "M05_hotspot_ideogram")) {
    return(c("M03_hotspot", "M04_igs_hotspot", "M05_hotspot_ideogram"))
  }
  can
}

ui_instance_file <- function(output_dir) {
  file.path(output_dir, "app_data", "app_instance.yml")
}

ui_tasklist_has_pid <- function(out, pid) {
  pid <- suppressWarnings(as.integer(pid)[1])
  if (length(pid) == 0L || is.na(pid)) {
    return(FALSE)
  }
  any(grepl(
    sprintf("(^|\\D)%d(\\D|$)", pid),
    paste(out, collapse = " "),
    useBytes = TRUE
  ))
}

ui_pid_alive <- function(pid) {
  pid <- suppressWarnings(as.integer(pid)[1])
  if (length(pid) == 0L || is.na(pid) || pid <= 0L) {
    return(FALSE)
  }
  key <- as.character(pid)
  now <- Sys.time()
  hit <- ui_proc_probe_env$cache[[key]]
  if (!is.null(hit) && is.finite(as.numeric(difftime(now, hit$t, units = "secs"))) &&
      as.numeric(difftime(now, hit$t, units = "secs")) < 10) {
    return(isTRUE(hit$alive))
  }
  ui_proc_probe_env$n_system2 <- as.integer(ui_proc_probe_env$n_system2 %||% 0L) + 1L
  alive <- if (identical(.Platform$OS.type, "windows")) {
    out <- suppressWarnings(
      system2(
        "cmd",
        c("/c", sprintf("tasklist /FI \"PID eq %d\" /NH", pid)),
        stdout = TRUE,
        stderr = FALSE
      )
    )
    ui_tasklist_has_pid(out, pid)
  } else {
    identical(system2("kill", c("-0", as.character(pid)), stdout = FALSE, stderr = FALSE), 0L)
  }
  ui_proc_probe_env$cache[[key]] <- list(t = now, alive = isTRUE(alive))
  isTRUE(alive)
}

ui_port_accepts <- function(port, host = "127.0.0.1", timeout = 1) {
  port <- suppressWarnings(as.integer(port)[1])
  if (length(port) == 0L || is.na(port)) {
    return(FALSE)
  }
  con <- tryCatch(
    suppressWarnings(
      socketConnection(host, port = port, blocking = TRUE, open = "r", timeout = timeout)
    ),
    error = function(e) NULL
  )
  if (is.null(con)) {
    return(FALSE)
  }
  close(con)
  TRUE
}

ui_http_answers <- function(port, host = "127.0.0.1") {
  port <- suppressWarnings(as.integer(port)[1])
  if (length(port) == 0L || is.na(port)) {
    return(FALSE)
  }
  url <- sprintf("http://%s:%s/", host, port)
  tryCatch(
    {
      con <- url(url, open = "rb")
      on.exit(try(close(con), silent = TRUE), add = TRUE)
      length(readBin(con, what = "raw", n = 8L)) > 0L
    },
    error = function(e) FALSE
  )
}

#' First free TCP port in `[start, start + n]`
#' @param start First port to try.
#' @param host Host to bind to when testing a port.
#' @param n Number of further ports to try after `start`.
ui_find_free_port <- function(start = 3838L, host = "127.0.0.1", n = 20L) {
  start <- as.integer(start)[1]
  n <- as.integer(n)[1]
  for (p in start:(start + n)) {
    if (!ui_port_accepts(p, host = host, timeout = 0.3)) {
      return(as.integer(p))
    }
  }
  stop(sprintf("No free port in %s\u2013%s.", start, start + n), call. = FALSE)
}

ui_instance_read <- function(output_dir) {
  path <- ui_instance_file(output_dir)
  if (!file.exists(path)) {
    return(NULL)
  }
  raw <- tryCatch(yaml::read_yaml(path), error = function(e) NULL)
  if (!is.list(raw)) {
    return(NULL)
  }
  raw
}

ui_instance_write <- function(output_dir, pid, port, host = "127.0.0.1") {
  path <- ui_instance_file(output_dir)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  obj <- list(
    pid = as.integer(pid)[1],
    port = as.integer(port)[1],
    host = as.character(host)[1],
    started = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")
  )
  yaml::write_yaml(obj, path)
  invisible(path)
}

ui_instance_clear <- function(output_dir) {
  path <- ui_instance_file(output_dir)
  if (file.exists(path)) {
    unlink(path)
  }
  invisible(path)
}

ui_live_instance <- function(output_dir, host = "127.0.0.1") {
  inst <- ui_instance_read(output_dir)
  if (is.null(inst)) {
    return(NULL)
  }
  pid <- inst$pid
  port <- inst$port
  h <- inst$host %||% host
  if (!ui_pid_alive(pid)) {
    return(NULL)
  }
  if (!isTRUE(ui_http_answers(port, host = h)) && !isTRUE(ui_port_accepts(port, host = h))) {
    return(NULL)
  }
  inst
}

ui_instance_url <- function(inst) {
  host <- inst$host %||% "127.0.0.1"
  sprintf("http://%s:%s/", host, as.integer(inst$port)[1])
}

ui_kill_pid <- function(pid) {
  pid <- suppressWarnings(as.integer(pid)[1])
  if (length(pid) == 0L || is.na(pid)) {
    return(FALSE)
  }
  if (identical(.Platform$OS.type, "windows")) {
    suppressWarnings(system2("taskkill", c("/PID", as.character(pid), "/F"), stdout = FALSE, stderr = FALSE))
  } else {
    suppressWarnings(tools::pskill(pid))
  }
  TRUE
}

#' Stop the recorded local app instance for an output directory
#'
#' Reads `<output_dir>/app_data/app_instance.yml`, kills that process if it is
#' still running, removes the file, and appends a stop line to `app.log`.
#'
#' @param output_dir App output directory (same value passed to [run_cpopvar_app()]).
#' @return `TRUE` if an instance file was found and cleared, otherwise `FALSE`.
#' @export
stop_cpopvar_app <- function(output_dir) {
  if (is.null(output_dir) || !nzchar(as.character(output_dir)[1])) {
    stop("`output_dir` is required.", call. = FALSE)
  }
  inst <- ui_instance_read(output_dir)
  if (is.null(inst)) {
    ui_app_log_append(output_dir, "app", "stop: no app_instance.yml")
    return(invisible(FALSE))
  }
  if (ui_pid_alive(inst$pid)) {
    ui_kill_pid(inst$pid)
  }
  ui_instance_clear(output_dir)
  ui_app_log_append(
    output_dir,
    "app",
    sprintf("stop pid=%s port=%s", inst$pid %||% NA, inst$port %||% NA)
  )
  invisible(TRUE)
}

#' Count data rows in a CSV (header excluded) by scanning newlines
#' @param path CSV file path.
ui_count_csv_data_rows <- function(path) {
  if (is.null(path) || !nzchar(as.character(path)[1]) || !file.exists(path)) {
    return(NA_integer_)
  }
  n <- 0L
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  nl <- as.raw(10L)
  repeat {
    chunk <- readBin(con, what = "raw", n = 1024L * 1024L)
    if (length(chunk) == 0L) {
      break
    }
    n <- n + sum(chunk == nl)
  }
  as.integer(max(0L, n - 1L))
}

#' Truncate a table for UI display
#'
#' @return A list with `data`, `shown`, `total`, and `caption`.
#' @param df Data frame.
#' @param n Maximum number of rows to keep.
ui_table_preview <- function(df, n = 200L) {
  n <- suppressWarnings(as.integer(n)[1])
  if (length(n) == 0L || is.na(n) || n < 1L) {
    n <- 200L
  }
  if (is.null(df) || !is.data.frame(df)) {
    return(list(data = df, shown = 0L, total = 0L, caption = "showing 0 of 0 rows"))
  }
  total <- nrow(df)
  shown <- min(n, total)
  list(
    data = utils::head(df, shown),
    shown = shown,
    total = total,
    caption = sprintf("showing %s of %s rows", shown, total)
  )
}

#' Built-in M02 factors plus `group_info` column names
#' @param group_info_path Path to the group information file, or `NULL`.
ui_compare_by_choices <- function(group_info_path = NULL) {
  builtin <- c("region_type", "var_type", "genome_region")
  extra <- character()
  path <- as.character(group_info_path %||% "")[1]
  if (!is.null(path) && nzchar(path) && file.exists(path)) {
    hdr <- names(utils::read.csv(path, nrows = 1, stringsAsFactors = FALSE, check.names = FALSE))
    extra <- setdiff(hdr, c("species", "sample_id", builtin))
  }
  unique(c(builtin, extra))
}

ui_catalog_help <- function(entry) {
  if (!is.list(entry)) {
    return("")
  }
  h <- entry$help %||% entry$help_en %||% ""
  as.character(h)[1]
}

#' Version text for the app header, read from the installed package
#'
#' @keywords internal
ui_app_version_label <- function() {
  v <- tryCatch(as.character(utils::packageVersion("cpopvar")), error = function(e) NA_character_)
  if (length(v) == 0L || is.na(v)) {
    return("local")
  }
  paste(v, "local", sep = " \u00b7 ")
}

ui_asset_version <- function() {
  v <- tryCatch(as.character(utils::packageVersion("cpopvar")), error = function(e) NA_character_)
  files <- c(
    system.file("frontend", "www", "app.css", package = "cpopvar"),
    system.file("frontend", "www", "app.js", package = "cpopvar")
  )
  files <- files[nzchar(files) & file.exists(files)]
  stamp <- if (length(files)) {
    as.character(as.integer(max(as.numeric(file.info(files)$mtime), na.rm = TRUE)))
  } else {
    "0"
  }
  if (length(v) == 0L || is.na(v)) {
    v <- "0"
  }
  paste(v, stamp, sep = "-")
}
