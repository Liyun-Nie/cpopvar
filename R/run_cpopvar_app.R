#' Launch the local cpopvar visualization app
#'
#' Requires Suggested packages `shiny` and `bslib`. The analysis backend does
#' not depend on them. If `output_dir/app_data/app_instance.yml` points at a
#' live process that answers HTTP on that port, this function prints that URL
#' and returns instead of starting a second instance. If the requested `port`
#' is busy, the next free port up to `port + 20` is used.
#'
#' @param output_dir Project output directory (`ui_state.yml`, pins, logs).
#' @param port Preferred TCP port. Default is Shiny's default (3838).
#' @param host Bind address.
#' @param launch.browser Passed to [shiny::runApp()].
#' @param ... Passed to [shiny::runApp()].
#' @return The value of [shiny::runApp()], or invisibly `NULL` when an existing
#'   instance is reused.
#' @export
#' @param start_snippy If `TRUE`, open the Snippy panel on start.
#' @param snippy_root Folder with Snippy output.
#' @param open_tab Page to open on start.
#' @param selected_module Module to select on start.
#' @param auto_snippy_check If `TRUE`, run the Snippy check on start.
#' @param prefill_inputs Named list of input paths to prefill, or `NULL`.
run_cpopvar_app <- function(output_dir = NULL,
                            start_snippy = FALSE,
                            snippy_root = NULL,
                            open_tab = NULL,
                            selected_module = NULL,
                            auto_snippy_check = FALSE,
                            prefill_inputs = NULL,
                            port = NULL,
                            host = "127.0.0.1",
                            launch.browser = TRUE,
                            ...) {
  deps <- ui_check_frontend_dependencies(c("shiny", "bslib"))
  if (!deps$ok) {
    stop(deps$install_message, call. = FALSE)
  }
  out <- output_dir %||% getOption("cpopvar.output_dir", tempdir())
  if (!is.null(output_dir)) {
    options(cpopvar.output_dir = output_dir)
    st <- ui_state_read(output_dir)
    if (is.null(open_tab) && !is.null(st$main_tab) && nzchar(as.character(st$main_tab)[1])) {
      options(cpopvar.open_tab = ui_tab_to_option(st$main_tab))
    }
    if (is.null(selected_module) && !is.null(st$selected_module)) {
      options(cpopvar.selected_module = ui_canonical_module(st$selected_module))
    }
    if (is.null(prefill_inputs) && is.list(st$data)) {
      filled <- Filter(function(x) !is.null(x) && nzchar(as.character(x)[1]), st$data)
      if (length(filled) > 0L) {
        options(cpopvar.prefill_inputs = st$data)
      }
    }
  }
  options(cpopvar.start_snippy = isTRUE(start_snippy))
  if (!is.null(snippy_root)) {
    options(cpopvar.snippy_root = snippy_root)
  }
  if (!is.null(open_tab)) {
    options(cpopvar.open_tab = open_tab)
  }
  if (!is.null(selected_module)) {
    options(cpopvar.selected_module = ui_canonical_module(selected_module))
  }
  options(cpopvar.auto_snippy_check = isTRUE(auto_snippy_check))
  if (!is.null(prefill_inputs)) {
    options(cpopvar.prefill_inputs = prefill_inputs)
  }
  app_dir <- system.file("frontend", package = "cpopvar")
  if (!nzchar(app_dir) || !dir.exists(app_dir)) {
    app_dir <- file.path("inst", "frontend")
  }
  if (!file.exists(file.path(app_dir, "app.R"))) {
    stop("Frontend app was not found in inst/frontend.", call. = FALSE)
  }

  live <- ui_live_instance(out, host = host)
  if (!is.null(live)) {
    url <- ui_instance_url(live)
    message("cpopvar app already running at ", url)
    ui_app_log_append(out, "app", sprintf("reuse pid=%s port=%s url=%s", live$pid, live$port, url))
    return(invisible(NULL))
  }
  if (!is.null(ui_instance_read(out))) {
    ui_instance_clear(out)
  }

  requested <- port %||% getOption("shiny.port") %||% 3838L
  requested <- as.integer(requested)[1]
  chosen <- requested
  if (ui_port_accepts(requested, host = host, timeout = 0.3)) {
    chosen <- ui_find_free_port(requested + 1L, host = host, n = 19L)
    message(sprintf("Port %s is busy; using %s.", requested, chosen))
  }
  url <- sprintf("http://%s:%s/", host, chosen)
  message("cpopvar app: ", url)
  ui_instance_write(out, pid = Sys.getpid(), port = chosen, host = host)
  ui_app_log_append(out, "app", sprintf("start pid=%s port=%s url=%s", Sys.getpid(), chosen, url))
  tryCatch(ui_mark_orphaned_runs(out), error = function(e) NULL)
  on.exit(
    {
      ui_instance_clear(out)
      ui_app_log_append(out, "app", sprintf("stop pid=%s port=%s", Sys.getpid(), chosen))
    },
    add = TRUE
  )
  shiny::runApp(
    app_dir,
    port = chosen,
    host = host,
    launch.browser = launch.browser,
    ...
  )
}

ui_synthetic_dir <- function() {
  path <- system.file("extdata", "synthetic", package = "cpopvar")
  if (!nzchar(path)) {
    path <- file.path("inst", "extdata", "synthetic")
  }
  path
}

# ui_guess_column_mappings lives in R/ui_column_map.R

ui_count_variant_samples <- function(path) {
  if (is.null(path) || !file.exists(path)) {
    return(NA_integer_)
  }
  df <- tryCatch(
    utils::read.csv(path, stringsAsFactors = FALSE, colClasses = "character"),
    error = function(e) NULL
  )
  if (is.null(df)) {
    return(NA_integer_)
  }
  col <- if ("sample_id" %in% names(df)) {
    "sample_id"
  } else if ("V1" %in% names(df)) {
    "V1"
  } else {
    return(NA_integer_)
  }
  length(unique(df[[col]][nzchar(df[[col]])]))
}
