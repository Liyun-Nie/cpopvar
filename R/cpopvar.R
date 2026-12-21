#' @importFrom stats as.dist binom.test density end hclust median sd quantile mad pnorm pchisq start TukeyHSD aov kruskal.test na.omit shapiro.test as.formula cor cor.test dbinom fisher.test formula frequency p.adjust pairwise.wilcox.test prcomp reorder runif setNames var wilcox.test
#' @importFrom grDevices col2rgb colorRampPalette rainbow rgb
#' @importFrom utils capture.output head installed.packages read.csv read.table str tail write.csv write.table
NULL

#' Run cpopvar Analysis Pipeline
#'
#' Executes the complete back-end analysis pipeline from a YAML configuration
#' file or an in-memory config produced by [cpopvar_config()]. Both inputs
#' pass through [validate_cpopvar_config()] and the same parser/dispatcher.
#'
#' @param config A YAML configuration file path or an in-memory config list.
#' @param session_id Optional session identifier for tracking.
#' @param output_dir Working directory for output. Defaults to current directory.
#' @param config_file Backward-compatible alias for a YAML path. Do not supply
#'   both `config` and `config_file`.
#' @return Invisibly returns the path to the session output directory.
#' @export
#' @importFrom yaml read_yaml write_yaml
run_analysis <- function(config = NULL, session_id = NULL, output_dir = getwd(), config_file = NULL) {

  # --- Step 1: Input validation and configuration loading ---
  if (!is.null(config_file)) {
    if (!is.null(config)) {
      stop("Provide either `config` or `config_file`, not both.", call. = FALSE)
    }
    config <- config_file
  }
  if (is.null(config)) {
    stop("A configuration file path or in-memory config is required.", call. = FALSE)
  }

  loaded <- load_cpopvar_config_input(config)
  validation <- validate_cpopvar_config(loaded$data, error = TRUE)
  config_data <- fill_task_parameter_defaults(unclass(validation$config))
  config_data <- apply_generate_report_switch(config_data)

  output_dir <- normalizePath(output_dir, mustWork = FALSE)
  previous_output_dir <- getOption("cpopvar.output_dir", NULL)
  options(cpopvar.output_dir = output_dir)
  on.exit(options(cpopvar.output_dir = previous_output_dir), add = TRUE)

  # Determine session_id: function parameter > config file > auto-generate
  session_id <- session_id %||% config_data$session_info$session_id %||% paste0("session_", format(Sys.time(), "%Y%m%d_%H%M%S"))

  # --- Step 2: Session initialization and logging setup ---
  
  # Initialize session directories and logging with dynamic output directory
  session_paths <- get_session_paths(session_id, create_dirs = TRUE, output_dir = output_dir)
  initialize_session_logging(session_id, output_dir = output_dir)

  if (is.null(config_data$session_info)) {
    config_data$session_info <- list()
  }
  if (is.null(loaded$source_path)) {
    memory_config_file <- file.path(session_paths$results, "config_used.yml")
    yaml::write_yaml(config_data, memory_config_file)
    config_data$session_info$config_file_path <- normalizePath(memory_config_file, winslash = "/", mustWork = TRUE)
    config_source_label <- "in-memory cpopvar_config"
  } else {
    config_data$session_info$config_file_path <- loaded$source_path
    config_source_label <- loaded$source_path
  }

  log_message("=== cpopvar R Package Analysis Run Initialized ===", session_id = session_id)
  log_message(paste("Config source:", config_source_label), session_id = session_id)

  # --- Step 3: Task configuration parsing ---

  log_message("Parsing task configuration...", session_id = session_id)
  # V3.14: Pass config_data object to preserve injected config_file_path
  # Note: Removed override_mode since in package mode, this should be fully controlled by config file
  parsed_task_config <- parse_task_configuration(config_data = config_data)

  # Override session_id in the parsed config if it was provided via function parameter
  if (!is.null(session_id)) {
      parsed_task_config$config_data$session_info$session_id <- session_id
  }

  # Display the execution plan to the user
  log_message("--- Execution Plan Summary ---", session_id = session_id)
  log_message(get_execution_plan_summary(parsed_task_config$execution_plan), session_id = session_id)
  log_message("----------------------------", session_id = session_id)

  # --- Step 4: Core analysis execution ---

  log_message("Dispatching analysis tasks...", session_id = session_id)
  # Remove progress_callback or adapt to be more suitable for R package logging
  analysis_results <- dispatch_analysis_tasks(
    parsed_config = parsed_task_config,
    session_id = session_id,
    output_dir = output_dir
  )

  # --- Step 5: Results summary and export ---

  log_message("Analysis complete. Saving summary...", session_id = session_id)
  summary_data <- list(
    session_id = session_id,
    config_file = config_data$session_info$config_file_path,
    config_source = config_source_label,
    execution_mode = "full_analysis",  # V3.16: Simplified configuration
    tasks_executed = names(analysis_results$task_results),
    end_time = Sys.time(),
    session_paths = session_paths
  )

  summary_file <- file.path(session_paths$results, "run_summary.rds")
  saveRDS(summary_data, summary_file)

  # Save the exact configuration that was used for this run
  config_used_file <- file.path(session_paths$results, "config_used.yml")
  yaml::write_yaml(parsed_task_config$config_data, config_used_file)

  log_message(paste("All results are available in:", session_paths$base), session_id = session_id)
  log_message("=== cpopvar R Package Analysis Finished ===", session_id = session_id)

  # --- Step 6: Return session path ---
  invisible(session_paths$base)
}

#' Honour `output_settings.generate_report`
#'
#' When the switch is `TRUE` and the task list has no `reporting` entry, a
#' `reporting` task is appended at the end. A `reporting` entry that is listed
#' explicitly (enabled or not) is left alone.
#'
#' @param config_data Configuration list.
#' @return `config_data`, with a `reporting` task appended when requested.
#' @keywords internal
apply_generate_report_switch <- function(config_data) {
  if (!isTRUE(config_data$output_settings$generate_report)) {
    return(config_data)
  }
  tasks <- config_data$analysis_tasks
  if (is.null(tasks) || is.null(names(tasks))) {
    return(config_data)
  }
  canonical <- vapply(names(tasks), canonical_cpopvar_task_name, character(1))
  if ("reporting" %in% canonical) {
    return(config_data)
  }
  config_data$analysis_tasks$reporting <- list(enabled = TRUE, parameters = list())
  config_data
}

#' Fill missing task parameters from the packaged defaults
#'
#' The same `inst/config/ui_backend_defaults.yml` the app merges, so a
#' command-line config that omits a parameter runs with the app default.
#' Values present in the config always win.
#'
#' @keywords internal
fill_task_parameter_defaults <- function(config_data) {
  def_tasks <- ui_load_backend_defaults()$analysis_tasks %||% list()
  for (task_name in names(config_data$analysis_tasks)) {
    def_params <- def_tasks[[task_name]]$parameters
    if (is.null(def_params) || !is.list(config_data$analysis_tasks[[task_name]])) {
      next
    }
    user_params <- config_data$analysis_tasks[[task_name]]$parameters %||% list()
    config_data$analysis_tasks[[task_name]]$parameters <- ui_deep_merge(def_params, user_params)
  }
  config_data
}