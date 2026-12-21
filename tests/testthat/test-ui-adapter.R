synthetic_config_dir <- function() {
  system.file("extdata", "synthetic", package = "cpopvar")
}

load_synthetic_yaml_config <- function(absolute_paths = TRUE) {
  example_dir <- synthetic_config_dir()
  config <- yaml::read_yaml(file.path(example_dir, "config.yml"))
  if (isTRUE(absolute_paths)) {
    config$input_files <- lapply(config$input_files, function(path) {
      file.path(example_dir, path)
    })
  }
  config
}

synthetic_ui_state <- function() {
  yaml_cfg <- load_synthetic_yaml_config(absolute_paths = TRUE)
  enabled <- names(yaml_cfg$analysis_tasks)[vapply(
    yaml_cfg$analysis_tasks,
    function(task) isTRUE(task$enabled %||% TRUE),
    logical(1)
  )]
  task_options <- lapply(yaml_cfg$analysis_tasks, function(task) {
    task$parameters %||% list()
  })
  list(
    input_files = yaml_cfg$input_files,
    tasks = enabled,
    task_options = task_options,
    column_mappings = yaml_cfg$column_mappings,
    session_id = "ui_adapter_synthetic",
    visualization_settings = yaml_cfg$visualization_settings,
    output_settings = yaml_cfg$output_settings
  )
}

comparable_task_payload <- function(cfg) {
  tasks <- unclass(cfg)$analysis_tasks
  lapply(tasks, function(task) {
    list(
      enabled = isTRUE(task$enabled %||% TRUE),
      parameters = task$parameters %||% list()
    )
  })
}

test_that("catalog keys exist in the backend defaults template", {
  catalog <- ui_load_parameter_catalog()
  defaults <- ui_load_backend_defaults()
  params <- catalog$parameters
  expect_true(length(params) > 0)

  for (entry in params) {
    paths <- unique(c(entry$config_key_path, entry$apply_to %||% character(0)))
    for (path in paths) {
      value <- cpopvar:::ui_config_pluck(defaults, path)
      expect_false(
        is.null(value),
        info = paste("missing template key:", path)
      )
    }
  }
})

test_that("each catalog key can be changed and still validate", {
  state <- synthetic_ui_state()
  cfg <- unclass(ui_state_to_config(state))
  catalog <- ui_load_parameter_catalog()
  defaults <- ui_load_backend_defaults()

  for (entry in catalog$parameters) {
    path <- entry$config_key_path
    original <- cpopvar:::ui_config_pluck(defaults, path)
    expect_false(is.null(original), info = path)

    replacement <- original
    if (is.numeric(original) && !is.list(original) && length(original) == 1) {
      replacement <- original + 1
    } else if (is.character(original) && length(original) >= 1 && path != "analysis_tasks.M02_comparative.parameters.analysis_mode") {
      replacement <- original
    } else if (identical(path, "analysis_tasks.M02_comparative.parameters.analysis_mode")) {
      replacement <- "by_variant_type"
    } else if (is.list(original) && !is.null(names(original)) && "snp" %in% names(original)) {
      replacement <- original
      replacement$snp <- as.integer(original$snp) + 1L
    }

    mutated <- cpopvar:::ui_config_assign(cfg, path, replacement)
    result <- validate_cpopvar_config(mutated)
    expect_true(result$valid, info = paste("validate failed after mutating", path))
  }
})

test_that("YAML round-trip preserves enabled tasks and catalog keys", {
  state <- synthetic_ui_state()
  cfg <- ui_state_to_config(state)
  yaml_path <- tempfile(fileext = ".yml")
  ui_save_config_yaml(cfg, yaml_path)
  loaded <- ui_load_config_yaml(yaml_path)

  expect_setequal(
    cpopvar:::collect_enabled_task_names(unclass(cfg)$analysis_tasks),
    cpopvar:::collect_enabled_task_names(unclass(loaded)$analysis_tasks)
  )
  expect_equal(
    cpopvar:::ui_config_pluck(unclass(cfg), "analysis_tasks.filtering.parameters.thresholds"),
    cpopvar:::ui_config_pluck(unclass(loaded), "analysis_tasks.filtering.parameters.thresholds")
  )
  expect_equal(
    cpopvar:::ui_config_pluck(unclass(cfg), "analysis_tasks.M03_hotspot.parameters.frequency_percentile"),
    cpopvar:::ui_config_pluck(unclass(loaded), "analysis_tasks.M03_hotspot.parameters.frequency_percentile")
  )
})

test_that("UI state -> config -> YAML -> config is equivalent", {
  state <- synthetic_ui_state()
  cfg1 <- ui_state_to_config(state)
  yaml_path <- tempfile(fileext = ".yml")
  ui_save_config_yaml(cfg1, yaml_path)
  cfg2 <- ui_load_config_yaml(yaml_path)
  expect_equal(comparable_task_payload(cfg1), comparable_task_payload(cfg2))
  display <- ui_validate_for_display(cfg2)
  expect_true(display$valid)
  expect_equal(display$error_count, 0)
})

test_that("ui_start_run writes config_used.yml for the synthetic example", {
  state <- synthetic_ui_state()
  cfg <- ui_state_to_config(state)
  out_dir <- tempfile("cpopvar-ui-run-")
  dir.create(out_dir)
  result <- ui_start_run(cfg, output_dir = out_dir, session_id = "ui_adapter_synthetic")
  expect_equal(result$mode, "foreground")
  used <- file.path(result$session_path, "results", "config_used.yml")
  expect_true(file.exists(used))
  used_cfg <- yaml::read_yaml(used)
  expect_true(isTRUE(used_cfg$analysis_tasks$preprocessing$enabled))
  expect_true(isTRUE(used_cfg$analysis_tasks$M03_hotspot$enabled))
  expect_equal(
    used_cfg$analysis_tasks$M03_hotspot$parameters$frequency_percentile,
    cpopvar:::ui_config_pluck(unclass(cfg), "analysis_tasks.M03_hotspot.parameters.frequency_percentile")
  )

  sessions <- ui_list_sessions(out_dir)
  expect_true(length(sessions) >= 1)
  m03 <- ui_filter_sessions_by_module(sessions, "M03_hotspot")
  expect_true(length(m03) >= 1)
  progress <- ui_parse_task_progress_from_log(sessions[[1]]$log_path)
  expect_true(nrow(progress) >= 1)
  expect_true("preprocessing" %in% progress$task)

  unlink(out_dir, recursive = TRUE)
})

test_that("ui_check_frontend_dependencies reports missing packages without loading shiny", {
  status <- ui_check_frontend_dependencies("this_package_should_not_exist_cpopvar_ui")
  expect_false(status$ok)
  expect_match(status$install_message, "install.packages")
})

test_that("dual_factor adapter normalises lists, legacy strings, and rejects bad pairs", {
  listed <- cpopvar:::ui_normalize_dual_factor_pairs(list(
    c("region_type", "var_type"),
    c("genome_region", "region_type")
  ))
  expect_equal(length(listed), 2L)
  expect_equal(listed[[1]], c("region_type", "var_type"))
  expect_equal(listed[[2]], c("genome_region", "region_type"))

  nested <- cpopvar:::ui_normalize_dual_factor_pairs(list(
    list("Phylogeny", "var_type"),
    list("Status", "region_type")
  ))
  expect_equal(nested[[1]], c("Phylogeny", "var_type"))
  expect_equal(nested[[2]], c("Status", "region_type"))

  legacy <- cpopvar:::ui_normalize_dual_factor_pairs(
    "region_type, genome_region, genome_region, region_type"
  )
  expect_equal(length(legacy), 2L)
  expect_equal(legacy[[1]], c("region_type", "genome_region"))
  expect_equal(legacy[[2]], c("genome_region", "region_type"))

  odd <- cpopvar:::ui_normalize_dual_factor_pairs("a, b, c")
  expect_equal(odd, list(c("a", "b")))

  expect_equal(
    cpopvar:::ui_normalize_dual_factor_pairs(list(c("region_type", "region_type"))),
    list()
  )
  expect_equal(
    cpopvar:::ui_normalize_dual_factor_pairs(list(
      c("region_type", "var_type"),
      c("region_type", "var_type")
    )),
    list(c("region_type", "var_type"))
  )

  choices <- c("region_type", "var_type", "genome_region")
  filtered <- cpopvar:::ui_normalize_dual_factor_pairs(
    list(
      c("region_type", "var_type"),
      c("Phylogeny", "var_type"),
      c("Status", "genome_region")
    ),
    choices = choices
  )
  expect_equal(filtered, list(c("region_type", "var_type")))
})

test_that("built M02 config dual_factor is a list of length-2 character vectors", {
  defs <- ui_load_backend_defaults()
  expect_equal(
    defs$analysis_tasks$M02_comparative$parameters$single_factor,
    c("region_type", "var_type", "genome_region")
  )
  expect_equal(
    length(cpopvar:::ui_normalize_dual_factor_pairs(
      defs$analysis_tasks$M02_comparative$parameters$dual_factor
    )),
    13L
  )
  out <- withr::local_tempdir()
  saved <- list(c("region_type", "var_type"), c("genome_region", "region_type"))
  ui_state_write(out, list(m02_dual_factor = saved))
  expect_equal(
    cpopvar:::ui_normalize_dual_factor_pairs(ui_state_read(out)$m02_dual_factor),
    saved
  )
  state <- synthetic_ui_state()
  state$tasks <- unique(c(state$tasks, "M02_comparative"))
  state$task_options$M02_comparative <- defs$analysis_tasks$M02_comparative$parameters
  cfg <- ui_state_to_config(state, apply_defaults = TRUE)
  df <- unclass(cfg)$analysis_tasks$M02_comparative$parameters$dual_factor
  expect_true(is.list(df))
  expect_gt(length(df), 0L)
  expect_true(all(vapply(df, function(p) is.character(p) && length(p) == 2L, logical(1))))
  choices <- cpopvar:::ui_compare_by_choices(state$input_files$group_info)
  expect_true(all(vapply(df, function(p) all(p %in% choices), logical(1))))
  chk <- validate_cpopvar_config(cfg)
  expect_true(chk$valid)

  yaml_path <- tempfile(fileext = ".yml")
  ui_save_config_yaml(cfg, yaml_path)
  loaded <- yaml::read_yaml(yaml_path)
  again <- cpopvar:::ui_normalize_dual_factor_pairs(
    loaded$analysis_tasks$M02_comparative$parameters$dual_factor
  )
  expect_equal(again, df)

  assigned <- cpopvar:::ui_assign_catalog_value(
    list(analysis_tasks = list(M02_comparative = list(parameters = list()))),
    list(
      id = "m02_dual_factor",
      control = "select_pairs",
      config_key_path = "analysis_tasks.M02_comparative.parameters.dual_factor"
    ),
    "region_type, var_type, genome_region, region_type"
  )
  got <- assigned$analysis_tasks$M02_comparative$parameters$dual_factor
  expect_equal(got, list(c("region_type", "var_type"), c("genome_region", "region_type")))
})
