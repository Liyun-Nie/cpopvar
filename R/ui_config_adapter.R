#' UI configuration adapter (no Shiny dependency)
#'
#' Pure helpers that map a UI state list onto [cpopvar_config()], YAML, and
#' [validate_cpopvar_config()]. Default numeric values live in
#' `inst/config/ui_backend_defaults.yml`, not in the parameter catalog.

#' @param ... Path components below the package installation folder, as in [file.path()].
ui_package_file <- function(...) {
  path <- system.file(..., package = "cpopvar")
  if (!nzchar(path)) {
    fallback <- file.path("inst", ...)
    if (file.exists(fallback)) {
      return(fallback)
    }
  }
  path
}

ui_as_named_list <- function(x) {
  if (is.null(x)) {
    return(list())
  }
  if (is.list(x)) {
    return(x)
  }
  stop("Expected a list.", call. = FALSE)
}

#' TRUE when `pkg_dir` is a source tree with `R/*.R` files
#'
#' Installed packages keep a `DESCRIPTION` and often an `R/` folder of
#' bytecode, but they have no `.R` sources. `pkgload::load_all()` on that
#' layout yields an empty namespace.
#'
#' @param pkg_dir Path from [find.package()].
#' @return Logical scalar.
#' @keywords internal
ui_pkg_is_source_tree <- function(pkg_dir) {
  if (length(pkg_dir) < 1L || is.na(pkg_dir[[1]]) || !nzchar(as.character(pkg_dir[[1]])[1])) {
    return(FALSE)
  }
  root <- as.character(pkg_dir[[1]])[1]
  if (!file.exists(file.path(root, "DESCRIPTION"))) {
    return(FALSE)
  }
  r_dir <- file.path(root, "R")
  if (!dir.exists(r_dir)) {
    return(FALSE)
  }
  length(list.files(r_dir, pattern = "\\.[Rr]$")) > 0L
}

#' Whether a callr worker should `pkgload::load_all()` this package directory
#'
#' @param pkg_dir Path from [find.package()].
#' @return Logical scalar.
#' @keywords internal
ui_worker_should_load_all <- function(pkg_dir) {
  isTRUE(ui_pkg_is_source_tree(pkg_dir)) && requireNamespace("pkgload", quietly = TRUE)
}

#' Write `status: failed` on `ui_run.yml` without using cpopvar exports
#'
#' Callr error handlers must not call exported cpopvar writers: after a
#' failed `load_all()` the namespace can be empty, which would leave the job
#' stuck at `running`.
#'
#' @param session_dir Path to one session directory.
#' @param message Failure reason stored as `interrupt_reason`.
#' @keywords internal
ui_worker_mark_failed <- function(session_dir, message) {
  rec_path <- file.path(session_dir, "ui_run.yml")
  rec <- list()
  if (file.exists(rec_path)) {
    rec <- tryCatch(yaml::read_yaml(rec_path), error = function(...) list())
    if (!is.list(rec) || is.null(rec)) {
      rec <- list()
    }
  }
  rec$status <- "failed"
  rec$completed <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  rec$interrupt_reason <- as.character(message)[[1]]
  dir.create(session_dir, recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(rec, rec_path)
  invisible(rec_path)
}

#' Get a nested config value by a dotted path
#'
#' @param x A nested list.
#' @param path Dotted path such as `analysis_tasks.M03_hotspot.parameters.frequency_percentile`.
#' @return The value at `path`, or `NULL` if any segment is missing.
#' @keywords internal
ui_config_pluck <- function(x, path) {
  parts <- strsplit(path, ".", fixed = TRUE)[[1]]
  cur <- x
  for (part in parts) {
    if (is.null(cur) || !is.list(cur) || is.null(names(cur)) || !part %in% names(cur)) {
      return(NULL)
    }
    cur <- cur[[part]]
  }
  cur
}

#' Set a nested config value by a dotted path
#'
#' @param x A nested list.
#' @param path Dotted path.
#' @param value Replacement value.
#' @return `x` with `path` updated.
#' @keywords internal
ui_config_assign <- function(x, path, value) {
  parts <- strsplit(path, ".", fixed = TRUE)[[1]]
  if (length(parts) == 1L) {
    x[[parts]] <- value
    return(x)
  }
  head1 <- parts[[1]]
  rest <- paste(parts[-1], collapse = ".")
  if (is.null(x[[head1]]) || !is.list(x[[head1]])) {
    x[[head1]] <- list()
  }
  x[[head1]] <- ui_config_assign(x[[head1]], rest, value)
  x
}

ui_is_named_list <- function(x) {
  is.list(x) && !is.null(names(x)) && any(nzchar(names(x)))
}

#' Dotted paths of named leaves in a nested list
#' @keywords internal
ui_named_leaf_paths <- function(x, prefix = "") {
  if (!ui_is_named_list(x)) {
    return(if (nzchar(prefix)) prefix else character())
  }
  unlist(lapply(names(x), function(nm) {
    if (!nzchar(nm)) {
      return(character())
    }
    p <- if (nzchar(prefix)) paste(prefix, nm, sep = ".") else nm
    val <- x[[nm]]
    if (ui_is_named_list(val)) {
      ui_named_leaf_paths(val, p)
    } else {
      p
    }
  }), use.names = FALSE)
}

#' Deep-merge named lists; overlay wins on conflicts
#' @keywords internal
ui_deep_merge <- function(base, overlay) {
  if (!ui_is_named_list(base) || !ui_is_named_list(overlay)) {
    if (missing(overlay) || is.null(overlay)) {
      return(base)
    }
    return(overlay)
  }
  out <- base
  for (nm in names(overlay)) {
    if (nm %in% names(out) && ui_is_named_list(out[[nm]]) && ui_is_named_list(overlay[[nm]])) {
      out[[nm]] <- ui_deep_merge(out[[nm]], overlay[[nm]])
    } else {
      out[[nm]] <- overlay[[nm]]
    }
  }
  out
}

#' Load the machine-readable UI parameter catalog
#'
#' @param path Optional catalog YAML path. Defaults to the packaged catalog.
#' @return A list with a `parameters` element.
#' @export
ui_load_parameter_catalog <- function(path = NULL) {
  if (is.null(path)) {
    path <- ui_package_file("config", "ui_parameter_catalog.yml")
  }
  if (!nzchar(path) || !file.exists(path)) {
    stop("UI parameter catalog not found.", call. = FALSE)
  }
  yaml::read_yaml(path)
}

#' Load backend parameter defaults used by the UI
#'
#' Numeric and structural defaults are read from this template at runtime.
#' The catalog itself does not store default values.
#'
#' @param path Optional YAML path. Defaults to the packaged template.
#' @return A nested list matching `analysis_tasks` / settings keys.
#' @export
ui_load_backend_defaults <- function(path = NULL) {
  if (is.null(path)) {
    path <- ui_package_file("config", "ui_backend_defaults.yml")
  }
  if (!nzchar(path) || !file.exists(path)) {
    stop("UI backend defaults template not found.", call. = FALSE)
  }
  yaml::read_yaml(path)
}

ui_flatten_catalog_entries <- function(catalog = NULL) {
  catalog <- catalog %||% ui_load_parameter_catalog()
  params <- catalog$parameters
  if (is.null(params)) {
    return(list())
  }
  if (!is.null(names(params))) {
    params <- list(params)
  }
  params
}

#' Merge packaged defaults under enabled tasks, then overlay user options
#' @keywords internal
ui_merge_defaults_into_config <- function(config, task_options = list()) {
  defaults <- ui_load_backend_defaults()
  cfg <- unclass(config)
  def_tasks <- defaults$analysis_tasks %||% list()
  for (task_name in names(cfg$analysis_tasks)) {
    def_params <- def_tasks[[task_name]]$parameters
    user_params <- task_options[[task_name]] %||% cfg$analysis_tasks[[task_name]]$parameters %||% list()
    merged <- ui_deep_merge(def_params %||% list(), user_params)
    if (length(merged) > 0) {
      cfg$analysis_tasks[[task_name]]$parameters <- merged
    }
  }
  if (!is.null(defaults$visualization_settings) && is.null(cfg$visualization_settings)) {
    cfg$visualization_settings <- defaults$visualization_settings
  }
  if (!is.null(defaults$output_settings) && is.null(cfg$output_settings)) {
    cfg$output_settings <- defaults$output_settings
  }
  as_cpopvar_config(cfg)
}

ui_extract_enabled_tasks <- function(state) {
  if (!is.null(state$tasks) && is.character(state$tasks) && length(state$tasks) > 0) {
    return(state$tasks)
  }
  enabled <- state$enabled_modules
  if (is.null(enabled)) {
    return(c("preprocessing", "filtering", "normalization"))
  }
  if (is.logical(enabled) && !is.null(names(enabled))) {
    return(names(enabled)[as.logical(enabled)])
  }
  as.character(enabled)
}

#' Build a `cpopvar_config` from a UI state list
#'
#' @param state Named list with `input_files`, optional `tasks` /
#'   `enabled_modules`, `task_options`, `column_mappings`, `session_id`,
#'   `visualization_settings`, and `output_settings`.
#' @param apply_defaults If `TRUE`, merge packaged backend defaults under each
#'   task so the saved YAML contains the actual run parameters.
#'
#' @return A `cpopvar_config` object.
#' @export
ui_state_to_config <- function(state, apply_defaults = TRUE) {
  if (!is.list(state)) {
    stop("`state` must be a list.", call. = FALSE)
  }
  files <- ui_as_named_list(state$input_files)
  if (is.null(files$main_data) && !is.null(state$main_data)) {
    files$main_data <- state$main_data
  }
  if (is.null(files$main_data) || !nzchar(as.character(files$main_data)[1])) {
    stop("UI state must include input_files$main_data.", call. = FALSE)
  }

  tasks <- ui_extract_enabled_tasks(state)
  task_options <- ui_as_named_list(state$task_options)

  cfg <- cpopvar_config(
    main_data = files$main_data,
    annotations = files$annotations,
    genome_regions = files$genome_regions,
    cds_lengths = files$cds_lengths,
    region_info = files$region_info,
    group_info = files$group_info,
    species_order = files$species_order,
    gene_function_mapping = files$gene_function_mapping,
    tasks = tasks,
    task_options = task_options,
    column_mappings = state$column_mappings,
    session_id = state$session_id,
    visualization_settings = state$visualization_settings,
    output_settings = state$output_settings
  )

  if (isTRUE(apply_defaults)) {
    cfg <- ui_merge_defaults_into_config(cfg, task_options)
    checked <- validate_cpopvar_config(cfg, error = TRUE)
    cfg <- checked$config
  }
  raw <- unclass(cfg)
  raw$analysis_tasks <- ui_reorder_analysis_tasks(raw$analysis_tasks)
  raw_df <- raw$analysis_tasks$M02_comparative$parameters$dual_factor
  if (!is.null(raw_df)) {
    raw$analysis_tasks$M02_comparative$parameters$dual_factor <-
      ui_normalize_dual_factor_pairs(raw_df, ui_compare_by_choices(files$group_info))
  }
  orig <- state$qc_copy$original_main_data %||% state$qc_original_main_data
  if (!is.null(orig) && nzchar(as.character(orig)[1])) {
    raw$session_info$qc_original_main_data <- as.character(orig)[1]
  }
  as_cpopvar_config(raw)
}

ui_reorder_analysis_tasks <- function(tasks) {
  order_names <- cpopvar_public_task_names()
  ordered <- list()
  for (nm in order_names) {
    if (!is.null(tasks[[nm]])) {
      ordered[[nm]] <- tasks[[nm]]
    }
  }
  extra <- setdiff(names(tasks), names(ordered))
  for (nm in extra) {
    ordered[[nm]] <- tasks[[nm]]
  }
  ordered
}

#' Write a configuration list to YAML (CLI-isomorphic)
#'
#' @param config A `cpopvar_config` or nested list.
#' @param path Destination YAML path.
#' @return The normalized path, invisibly.
#' @export
ui_save_config_yaml <- function(config, path) {
  if (missing(path) || !nzchar(as.character(path)[1])) {
    stop("`path` is required.", call. = FALSE)
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(unclass(config), path)
  invisible(normalizePath(path, winslash = "/", mustWork = TRUE))
}

#' Read a CLI-isomorphic YAML configuration
#'
#' @param path YAML path.
#' @return A `cpopvar_config` after successful validation.
#' @export
ui_load_config_yaml <- function(path) {
  result <- validate_cpopvar_config(path, error = TRUE)
  result$config
}

ui_issue_to_row <- function(issue, severity) {
  list(
    severity = severity,
    code = issue$code %||% NA_character_,
    path = issue$path %||% NA_character_,
    message = issue$message %||% NA_character_
  )
}

ui_looks_like_ui_state <- function(config) {
  is.list(config) &&
    !is.null(config$input_files) &&
    is.null(config$analysis_tasks) &&
    (is.character(config$tasks) || !is.null(config$enabled_modules) || !is.null(config$column_mappings))
}

ui_normalize_path_key <- function(path) {
  if (is.null(path) || length(path) == 0L) {
    return("")
  }
  p <- as.character(path)[1]
  if (!nzchar(p) || is.na(p)) {
    return("")
  }
  p <- gsub("\\\\", "/", p)
  tryCatch(normalizePath(p, winslash = "/", mustWork = FALSE), error = function(e) p)
}

#' TRUE when `path` is inside the packaged synthetic example directory.
#' @param path File path.
ui_path_in_synthetic_dir <- function(path) {
  p <- ui_normalize_path_key(path)
  if (!nzchar(p)) {
    return(FALSE)
  }
  syn <- ui_normalize_path_key(ui_synthetic_dir())
  if (nzchar(syn)) {
    p_l <- tolower(p)
    syn_l <- tolower(syn)
    if (identical(p_l, syn_l) || startsWith(p_l, paste0(syn_l, "/"))) {
      return(TRUE)
    }
  }
  grepl("(^|/)inst/extdata/synthetic(/|$)", tolower(gsub("\\\\", "/", p))) ||
    grepl("/extdata/synthetic(/|$)", tolower(gsub("\\\\", "/", p)))
}

ui_default_gene_function_map_path <- function() {
  path <- system.file("config", "gene_function_map.csv", package = "cpopvar")
  if (!nzchar(path) || !file.exists(path)) {
    fallback <- file.path("inst", "config", "gene_function_map.csv")
    if (file.exists(fallback)) {
      return(fallback)
    }
  }
  path
}

ui_input_file_list <- function(x) {
  if (is.null(x)) {
    return(list())
  }
  files <- if (!is.null(x$input_files) && is.list(x$input_files)) {
    x$input_files
  } else {
    x
  }
  ui_as_named_list(files)
}

#' Input keys (except Variants) that still point at packaged example files.
#' @param input_files Named list of input file paths.
ui_mixed_synthetic_input_keys <- function(input_files) {
  files <- ui_input_file_list(input_files)
  md <- files$main_data %||% ""
  if (!nzchar(as.character(md)[1]) || ui_path_in_synthetic_dir(md)) {
    return(character(0))
  }
  keys <- setdiff(names(files), "main_data")
  keys[vapply(keys, function(k) ui_path_in_synthetic_dir(files[[k]]), logical(1))]
}

#' Drop leftover example paths when Variants is no longer the packaged example.
#' @param input_files Named list of input file paths.
ui_reconcile_example_paths <- function(input_files) {
  files <- ui_input_file_list(input_files)
  mixed <- ui_mixed_synthetic_input_keys(files)
  hidden <- intersect(mixed, c("species_order", "gene_function_mapping"))
  if (length(hidden) == 0L) {
    return(list(
      input_files = files,
      cleared = character(0),
      notices = character(0),
      mixed_keys = mixed
    ))
  }
  if ("species_order" %in% hidden) {
    files$species_order <- ""
  }
  if ("gene_function_mapping" %in% hidden) {
    files$gene_function_mapping <- ui_default_gene_function_map_path()
  }
  list(
    input_files = files,
    cleared = hidden,
    notices = paste(
      "Example paths under More inputs were cleared because Variants is no longer the packaged example."
    ),
    mixed_keys = mixed
  )
}

ui_mixed_example_preflight_warning <- function(input_files) {
  mixed <- ui_mixed_synthetic_input_keys(input_files)
  if (length(mixed) == 0L) {
    return(NULL)
  }
  list(
    severity = "warning",
    code = "mixed_example_paths",
    path = "input_files",
    message = paste0(
      "Some input paths still point at the packaged example data (",
      paste(mixed, collapse = ", "),
      ") while Variants does not. Replace or clear those paths."
    )
  )
}

#' Validate a config and return UI-displayable issues
#'
#' UI state lists (`input_files` + `tasks`, no `analysis_tasks`) are converted
#' with [ui_state_to_config()] before the backend validator runs.
#'
#' @param config YAML path, in-memory `cpopvar_config`, or a UI state list.
#' @return A list with `valid`, `issues` (list of severity/code/path/message),
#'   `errors`, `warnings`, and `config`.
#' @export
ui_validate_for_display <- function(config) {
  mixed_files <- NULL
  if (ui_looks_like_ui_state(config)) {
    mixed_files <- ui_input_file_list(config)
    converted <- tryCatch(
      ui_state_to_config(config, apply_defaults = TRUE),
      error = function(e) e
    )
    if (inherits(converted, "error")) {
      msg <- ui_format_user_error(conditionMessage(converted))
      err <- list(list(code = "ui_state", path = "config", message = msg))
      mixed_warn <- ui_mixed_example_preflight_warning(mixed_files)
      issues <- list(list(severity = "error", code = "ui_state", path = "config", message = msg))
      warn_n <- 0L
      if (!is.null(mixed_warn)) {
        issues <- c(issues, list(mixed_warn))
        warn_n <- 1L
      }
      return(list(
        valid = FALSE,
        issues = issues,
        errors = err,
        warnings = if (warn_n > 0L) list(mixed_warn) else list(),
        config = NULL,
        error_count = 1L,
        warning_count = warn_n
      ))
    }
    config <- converted
  }
  result <- validate_cpopvar_config(config, error = FALSE)
  if (is.null(mixed_files) && !is.null(result$config)) {
    mixed_files <- result$config$input_files
  }
  issues <- c(
    lapply(result$errors, ui_issue_to_row, severity = "error"),
    lapply(result$warnings, ui_issue_to_row, severity = "warning")
  )
  mixed_warn <- ui_mixed_example_preflight_warning(mixed_files)
  extra_warnings <- result$warnings
  if (!is.null(mixed_warn)) {
    issues <- c(issues, list(mixed_warn))
    extra_warnings <- c(extra_warnings, list(mixed_warn))
  }
  list(
    valid = isTRUE(result$valid),
    issues = issues,
    errors = result$errors,
    warnings = extra_warnings,
    config = result$config,
    error_count = length(result$errors),
    warning_count = length(extra_warnings)
  )
}

#' Report missing optional UI runtime packages
#'
#' Interface packages stay in Suggests. Backend-only installs must keep
#' working; this helper only describes what to install.
#'
#' @param packages Character vector of optional packages.
#' @return A list with `ok`, `missing`, and `install_message`.
#' @export
ui_check_frontend_dependencies <- function(packages = c("shiny", "bslib", "callr")) {
  missing <- packages[!vapply(
    packages,
    function(pkg) requireNamespace(pkg, quietly = TRUE),
    logical(1)
  )]
  msg <- NULL
  if (length(missing) > 0) {
    msg <- paste0(
      "Optional UI packages are not installed: ",
      paste(missing, collapse = ", "),
      ". Install with install.packages(c(",
      paste(sprintf('"%s"', missing), collapse = ", "),
      ")) and retry. The analysis backend does not require these packages."
    )
  }
  list(ok = length(missing) == 0, missing = missing, install_message = msg)
}

#' Start `run_analysis()` in the foreground or in a background R process
#'
#' Background execution uses `callr` when it is installed. The package does
#' not Import `callr`; missing installs raise an installation hint.
#'
#' @param config A `cpopvar_config`, list, or YAML path.
#' @param output_dir Session parent directory passed to [run_analysis()].
#' @param session_id Optional session id.
#' @param background If `TRUE`, spawn a `callr` background process.
#' @return A list with `mode` and either `session_path` or `process`.
#' @export
ui_start_run <- function(config, output_dir, session_id = NULL, background = FALSE) {
  if (is.character(config)) {
    cfg <- ui_load_config_yaml(config)
  } else {
    cfg <- config
  }
  if (!is.null(session_id) && nzchar(as.character(session_id)[1])) {
    sess_dir <- file.path(ui_session_root(output_dir), session_id)
    enabled <- ui_enabled_analysis_modules(cfg)
    analysis <- setdiff(as.character(enabled), c("preprocessing", "filtering", "normalization"))
    mod <- if (length(analysis)) analysis[[1]] else "preprocessing"
    st <- tryCatch(ui_state_read(output_dir), error = function(e) NULL)
    user_files <- ui_user_input_files(st$data %||% cfg$input_files)
    fp <- ui_current_project_fingerprint(output_dir, input_files = user_files)
    pre_id <- cfg$session_info$pre_session_id %||% NULL
    pre_fp <- cfg$session_info$pre_fingerprint %||% NULL
    if (ui_config_skips_preprocess(cfg) && !is.null(pre_fp) && nzchar(as.character(pre_fp)[1])) {
      fp <- as.character(pre_fp)[1]
    }
    if (ui_config_skips_preprocess(cfg)) {
      ui_materialize_pre_reuse(cfg, output_dir, session_id)
    }
    ui_write_run_record(sess_dir, list(
      session_id = session_id,
      module = mod,
      started = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      fingerprint = fp,
      fingerprint_payload = ui_stale_fingerprint_payload(
        input_files = user_files,
        prep = st$prep,
        qc_copy = ui_qc_copy_stamp(st$qc_copy)
      ),
      pre_session_id = pre_id,
      pre_fingerprint = pre_fp,
      skip_preprocessing = ui_config_skips_preprocess(cfg),
      status = "running"
    ))
  }
  if (isTRUE(background)) {
    deps <- ui_check_frontend_dependencies("callr")
    if (!deps$ok) {
      stop(deps$install_message, call. = FALSE)
    }
    log_dir <- file.path(output_dir, "app_data")
    dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
    stdout_file <- file.path(log_dir, paste0(session_id %||% "run", "_callr.out"))
    stderr_file <- file.path(log_dir, paste0(session_id %||% "run", "_callr.err"))
    lib_paths <- .libPaths()
    pkg_dir <- tryCatch(find.package("cpopvar"), error = function(e) NA_character_)
    use_load_all <- ui_worker_should_load_all(pkg_dir)
    proc <- callr::r_bg(
      function(config, output_dir, session_id, lib_paths, pkg_dir, use_load_all, mark_failed) {
        .libPaths(lib_paths)
        tryCatch({
          if (isTRUE(use_load_all)) {
            pkgload::load_all(pkg_dir, quiet = TRUE, export_all = FALSE)
          } else {
            suppressPackageStartupMessages(library(cpopvar))
          }
          skip <- isTRUE(config$session_info$skip_preprocessing %||% FALSE)
          if (skip) {
            utils::getFromNamespace("ui_materialize_pre_reuse", "cpopvar")(config, output_dir, session_id)
          }
          path <- cpopvar::run_analysis(config, session_id = session_id, output_dir = output_dir)
          if (!is.null(path) && dir.exists(path)) {
            cpopvar::ui_convert_session_plots(path, list())
          }
          if (!is.null(path) && dir.exists(path)) {
            utils::getFromNamespace("ui_finalize_session_status", "cpopvar")(path)
          }
          path
        }, error = function(e) {
          sess <- file.path(output_dir, "app_data", "sessions", session_id)
          tryCatch(mark_failed(sess, conditionMessage(e)), error = function(...) NULL)
          stop(e)
        })
      },
      args = list(
        config = unclass(cfg),
        output_dir = output_dir,
        session_id = session_id,
        lib_paths = lib_paths,
        pkg_dir = pkg_dir,
        use_load_all = use_load_all,
        mark_failed = ui_worker_mark_failed
      ),
      stdout = stdout_file,
      stderr = stderr_file
    )
    pid <- tryCatch(proc$get_pid(), error = function(e) NA_integer_)
    if (!is.null(session_id) && nzchar(as.character(session_id)[1])) {
      ui_write_run_record(file.path(ui_session_root(output_dir), session_id), list(
        worker_pid = as.integer(pid)[1],
        status = "running"
      ))
    }
    ui_register_job(proc, session_id = session_id)
    return(list(mode = "background", process = proc, session_id = session_id))
  }
  if (ui_config_skips_preprocess(cfg)) {
    ui_materialize_pre_reuse(cfg, output_dir, session_id)
  }
  session_path <- tryCatch(
    run_analysis(cfg, session_id = session_id, output_dir = output_dir),
    error = function(e) {
      sess <- file.path(ui_session_root(output_dir), session_id)
      if (!is.null(session_id) && dir.exists(sess)) {
        ui_write_run_record(sess, list(
          status = "failed",
          completed = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
          interrupt_reason = conditionMessage(e)
        ))
      }
      stop(e)
    }
  )
  if (!is.null(session_path) && dir.exists(session_path)) {
    ui_convert_session_plots(session_path, ui_settings_read(output_dir))
  }
  if (!is.null(session_path) && dir.exists(session_path)) {
    ui_finalize_session_status(session_path)
  }
  list(mode = "foreground", session_path = session_path, session_id = session_id)
}
