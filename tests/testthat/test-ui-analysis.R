load_frontend_env <- function() {
  root <- system.file("frontend", "R", package = "cpopvar")
  if (!nzchar(root) || !dir.exists(root)) {
    root <- file.path("inst", "frontend", "R")
  }
  env <- new.env(parent = globalenv())
  for (f in list.files(root, pattern = "[.]R$", full.names = TRUE)) {
    sys.source(f, envir = env)
  }
  env
}

tiny_session <- function(root, module = "M03_hotspot") {
  plots <- file.path(root, "results", "plots", "M03_hotspot", "M03_hotspot")
  dir.create(plots, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(root, "logs"), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(
    data.frame(gene = c("psbA", "rbcL", "psbA"), species = c("A", "A", "B"), stringsAsFactors = FALSE),
    file.path(plots, "M03_candidate_hotspots.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(gene = "psbA", stringsAsFactors = FALSE),
    file.path(plots, "M03_core_shared_hotspots.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(gene = "rbcL", stringsAsFactors = FALSE),
    file.path(plots, "M03_private_hotspots.csv"),
    row.names = FALSE
  )
  writeLines("png", file.path(plots, "M03_candidate_upset.png"))
  writeLines("Task M03_hotspot completed successfully", file.path(root, "logs", "run.log"))
  yaml::write_yaml(
    list(analysis_tasks = list(M03_hotspot = list(enabled = TRUE))),
    file.path(root, "results", "config_used.yml")
  )
  root
}

test_that("M05 run plan is plot-only plus P01-P03", {
  tasks <- ui_tasks_for_module_run("M05_hotspot_ideogram")
  expect_true(all(c("preprocessing", "filtering", "normalization", "M05_hotspot_ideogram") %in% tasks))
  expect_false("M03_hotspot" %in% tasks)
  expect_false("M04_igs_hotspot" %in% tasks)
  expect_false("M01_distribution" %in% tasks)
  m03 <- ui_tasks_for_module_run("M03_hotspot")
  expect_false("M05_hotspot_ideogram" %in% m03)
  expect_true("M03_hotspot" %in% m03)
  expect_equal(ui_tasks_for_module_run("prep"), c("preprocessing", "filtering", "normalization"))
})

test_that("key numbers and artifacts read from a tiny session", {
  root <- tiny_session(withr::local_tempdir())
  kn <- ui_read_key_numbers(root, "M03_hotspot")
  expect_equal(kn$value[kn$id == "n_candidate_genes"], 2)
  expect_equal(kn$value[kn$id == "n_shared_candidates"], 1)
  expect_equal(kn$value[kn$id == "n_private_candidates"], 1)
  expect_equal(kn$display[kn$id == "n_candidate_genes"], "2 candidate genes")
  expect_match(cpopvar:::ui_format_key_line(kn), "2 candidate genes")
  expect_match(cpopvar:::ui_format_key_line(kn), "1 shared")
  expect_match(cpopvar:::ui_format_key_line(kn), "1 in one species")
  arts <- ui_list_module_artifacts(root, "M03_hotspot")
  expect_true(any(arts$kind == "png"))
  expect_true(any(arts$kind == "csv"))
})

test_that("M01 key numbers are top region shares of variant counts", {
  root <- withr::local_tempdir()
  plots <- file.path(root, "results", "plots", "M01")
  dir.create(plots, recursive = TRUE)
  utils::write.csv(
    data.frame(
      region_type = c("CDS", "CDS", "IGS", "intron", "RNA"),
      variant_count = c(42, 0, 38, 15, 5),
      stringsAsFactors = FALSE
    ),
    file.path(plots, "M01_pie_data_cleaned.csv"),
    row.names = FALSE
  )
  kn <- ui_read_key_numbers(root, "M01")
  expect_match(kn$display[[1]], "CDS 42%")
  expect_match(kn$display[[1]], "IGS 38%")
  expect_match(kn$display[[1]], "intron 15%")
  expect_match(kn$display[[1]], "variant counts")
})

test_that("M02 key numbers parse p-values from the saved report", {
  root <- withr::local_tempdir()
  plots <- file.path(root, "results", "plots", "M02")
  dir.create(plots, recursive = TRUE)
  writeLines(
    c(
      "Factor Analyzed: region_type",
      "  P-value: 0.003",
      "Factor Analyzed: var_type",
      "  P-value: 0.21"
    ),
    file.path(plots, "M02_comparative_report_all_single_factor.txt")
  )
  kn <- ui_read_key_numbers(root, "M02")
  expect_true(nrow(kn) >= 1)
  expect_match(paste(kn$display, collapse = " "), "region_type p = 3e-03")
  expect_match(paste(kn$display, collapse = " "), "var_type p = 2.1e-01")
})

test_that("progress maps to running/done/failed and incomplete is not done", {
  prog <- data.frame(task = "M03_hotspot", event = "start", line = "Executing task: M03_hotspot", stringsAsFactors = FALSE)
  expect_equal(ui_module_card_status(list(status = "incomplete"), prog, "M03_hotspot"), "running")
  expect_equal(ui_module_card_status(list(status = "complete"), prog, "M03_hotspot"), "done")
  fail <- data.frame(task = "M03_hotspot", event = "failed", line = "Task M03_hotspot failed:", stringsAsFactors = FALSE)
  expect_equal(ui_module_card_status(list(status = "incomplete"), fail, "M03_hotspot"), "failed")
  expect_equal(ui_module_card_status(NULL, NULL, "M03_hotspot"), "idle")
})

test_that("a finished run's Data scope is read back from config_used.yml", {
  parent <- withr::local_tempdir()
  sess <- file.path(parent, "app_data", "sessions", "sess_m03")
  tiny_session(sess)
  yaml::write_yaml(
    list(
      analysis_tasks = list(
        filtering = list(
          enabled = TRUE,
          parameters = list(thresholds = list(snp = 3, INDEL = 3, complex = 3, mnp = 3))
        ),
        M03_hotspot = list(
          enabled = TRUE,
          parameters = list(
            data_scoping = list(target_var_types = "snp"),
            frequency_percentile = 0.75,
            min_species_number = 3
          )
        )
      )
    ),
    file.path(sess, "results", "config_used.yml")
  )
  cfg <- yaml::read_yaml(file.path(sess, "results", "config_used.yml"))
  scope <- ui_scope_from_config(cfg, "M03_hotspot")
  expect_equal(as.character(scope$var_types), "snp")
  expect_true(ui_pending_matches_run(cfg, "M03_hotspot", "snp", 3))
  expect_true(ui_pending_matches_run(cfg, "M03_hotspot", NULL, 3, use_module_defaults = TRUE))
  expect_false(ui_pending_matches_run(cfg, "M03_hotspot", c("snp", "INDEL", "complex"), 3))
})

test_that("unedited analysis persist drops widget default var_types", {
  out <- withr::local_tempdir()
  ui_state_write(out, list(
    analysis = list(
      initialized = TRUE,
      edited = TRUE,
      var_types = list("snp", "INDEL", "complex"),
      min_samples = 3
    )
  ))
  ui_state_patch(out, list(analysis = list(initialized = TRUE, edited = FALSE)))
  got <- ui_state_read(out)
  expect_false(ui_is_true(got$analysis$edited))
  expect_true(ui_is_true(got$analysis$initialized))
  expect_true(is.null(got$analysis$var_types) || length(got$analysis$var_types) == 0L)
  expect_true(is.null(got$analysis$min_samples))
})

test_that("first-paint scope uses config_used unless edited", {
  parent <- withr::local_tempdir()
  sess <- file.path(parent, "app_data", "sessions", "sess_m03")
  tiny_session(sess)
  yaml::write_yaml(
    list(
      analysis_tasks = list(
        filtering = list(
          enabled = TRUE,
          parameters = list(thresholds = list(snp = 3, INDEL = 3, complex = 3, mnp = 3))
        ),
        M03_hotspot = list(
          enabled = TRUE,
          parameters = list(
            data_scoping = list(target_var_types = "snp"),
            frequency_percentile = 0.75,
            min_species_number = 3
          )
        )
      )
    ),
    file.path(sess, "results", "config_used.yml")
  )
  ui_state_write(parent, list(
    selected_module = "M03_hotspot",
    analysis = list(
      initialized = TRUE,
      edited = FALSE,
      var_types = list("snp", "INDEL", "complex"),
      min_samples = 3
    )
  ))
  scope <- cpopvar:::ui_initial_scope_controls(parent)
  expect_equal(as.character(scope$var_types), character(0))
  expect_false(isTRUE(scope$edited))
  expect_equal(scope$min_samples, 3)
  ui_state_write(parent, list(
    selected_module = "M03_hotspot",
    analysis = list(
      initialized = TRUE,
      edited = TRUE,
      var_types = list("snp", "INDEL"),
      min_samples = 5
    )
  ))
  edited <- cpopvar:::ui_initial_scope_controls(parent)
  expect_equal(as.character(edited$var_types), c("snp", "INDEL"))
  expect_equal(edited$min_samples, 5)
})

test_that("history filter keeps the selected module", {
  parent <- withr::local_tempdir()
  s1 <- file.path(parent, "app_data", "sessions", "sess_m03")
  tiny_session(s1)
  listed <- ui_list_sessions(parent)
  filtered <- ui_filter_sessions_by_module(listed, "M03_hotspot")
  expect_gte(length(filtered), 1)
})

test_that("short module ids resolve to the same catalog and sessions as UI ids", {
  info <- cpopvar:::ui_analysis_module_info()
  expect_equal(
    length(ui_catalog_entries_for_module("M03", key_only = TRUE)),
    length(ui_catalog_entries_for_module(info$module[info$short == "M03"], key_only = TRUE))
  )
  expect_gt(length(ui_catalog_entries_for_module("M03", key_only = TRUE)), 0)
  expect_equal(length(ui_catalog_entries_for_module("M05", key_only = TRUE)), 0)
  parent <- withr::local_tempdir()
  tiny_session(file.path(parent, "app_data", "sessions", "sess_m03"))
  expect_gte(length(ui_filter_sessions_by_module(ui_list_sessions(parent), "M03")), 1)
})

test_that("mismatch banner compares pending types per selected module", {
  cfg <- list(
    analysis_tasks = list(
      filtering = list(
        enabled = TRUE,
        parameters = list(thresholds = list(snp = 3, INDEL = 3, complex = 3, mnp = 3))
      ),
      M03_hotspot = list(
        enabled = TRUE,
        parameters = list(data_scoping = list(target_var_types = "snp"))
      ),
      M04_igs_hotspot = list(
        enabled = TRUE,
        parameters = list(data_scoping = list(target_var_types = c("snp", "INDEL", "complex")))
      )
    )
  )
  expect_true(ui_pending_matches_run(cfg, "M03_hotspot", NULL, 3, use_module_defaults = TRUE))
  expect_true(ui_pending_matches_run(cfg, "M04_igs_hotspot", NULL, 3, use_module_defaults = TRUE))
  expect_false(ui_pending_matches_run(cfg, "M03_hotspot", c("snp", "INDEL"), 3, use_module_defaults = FALSE))
  expect_false(ui_pending_matches_run(cfg, "M04_igs_hotspot", "snp", 3, use_module_defaults = FALSE))
  expect_true(ui_pending_matches_run(cfg, "M04_igs_hotspot", c("snp", "INDEL", "complex"), 3, use_module_defaults = FALSE))
  old <- cfg
  old$analysis_tasks$M03_hotspot$parameters$data_scoping$target_var_types <- c("snp", "INDEL", "complex")
  expect_false(ui_pending_matches_run(old, "M03_hotspot", NULL, 3, use_module_defaults = TRUE))
})

test_that("main figure prefers PNG over SVG that lacks xmlns", {
  parent <- withr::local_tempdir()
  sess <- file.path(parent, "app_data", "sessions", "sess_m05")
  plots <- file.path(sess, "results", "plots", "M05_hotspot_ideogram")
  dir.create(plots, recursive = TRUE)
  dir.create(file.path(sess, "logs"), recursive = TRUE)
  writeLines(
    '<svg id="svg" width="100" height="80"><text x="1" y="10">1 2 3</text></svg>',
    file.path(plots, "M05_chromosome_hotspot_ideogram.svg")
  )
  writeLines("png", file.path(plots, "chromosome.png"))
  yaml::write_yaml(
    list(analysis_tasks = list(M05_hotspot_ideogram = list(enabled = TRUE))),
    file.path(sess, "results", "config_used.yml")
  )
  writeLines("Task M05_hotspot_ideogram completed successfully", file.path(sess, "logs", "run.log"))
  fig <- cpopvar:::ui_pick_main_figure(sess, "M05_hotspot_ideogram")
  expect_equal(fig$kind, "png")
  expect_equal(basename(fig$path), "chromosome.png")
  expect_false(cpopvar:::ui_svg_has_namespace(file.path(plots, "M05_chromosome_hotspot_ideogram.svg")))
  expect_equal(
    basename(cpopvar:::ui_module_figure_path(parent, "M05")),
    "chromosome.png"
  )
  unlink(file.path(plots, "chromosome.png"))
  writeLines("%PDF-1.4", file.path(plots, "chromosome.pdf"))
  fig_pdf <- cpopvar:::ui_pick_main_figure(sess, "M05")
  expect_equal(fig_pdf$kind, "pdf")
  expect_equal(basename(fig_pdf$path), "chromosome.pdf")
  unlink(file.path(plots, "chromosome.pdf"))
  expect_null(cpopvar:::ui_pick_main_figure(sess, "M05"))
})

