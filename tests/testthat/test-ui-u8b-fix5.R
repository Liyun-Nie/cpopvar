ui_fix5_synthetic_files <- function() {
  syn <- system.file("extdata", "synthetic", package = "cpopvar")
  if (!nzchar(syn)) syn <- file.path("inst", "extdata", "synthetic")
  list(
    main_data = file.path(syn, "main_data.csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv")
  )
}

ui_fix5_prep <- function() {
  list(
    thr_snp = 3, thr_indel = 3, thr_complex = 3, thr_mnp = 3,
    frequency_unit = 1000, rna_aggregation = TRUE
  )
}

ui_fix5_default_form <- function(module) {
  figs <- unlist(ui_m01_figure_keys(), use.names = FALSE)
  switch(
    ui_canonical_module(module),
    M01_distribution = list(
      m01_parts = c("A", "B", "C"),
      m01_figures = figs,
      majority_rule_threshold = 0.65,
      min_indel_length = 1,
      min_sites_per_gene = 1,
      min_pairs_per_species = 1,
      min_species_shared_indel = 3,
      window_size = 2000
    ),
    M02_comparative = list(
      pool_types = "pool",
      m02_mode = "single",
      alpha = 0.05
    ),
    M03_hotspot = list(
      top_pct = 25,
      min_species = 3,
      m03_plots = ui_m03_plot_types()
    ),
    M04_igs_hotspot = list(
      top_pct = 25,
      min_species = 3,
      m04_plots = ui_m04_optional_plots()
    ),
    M05_hotspot_ideogram = list(
      hotspot_sources = c("CDS", "IGS"),
      show_ir_boundaries = TRUE
    ),
    list()
  )
}

test_that("UI M01 config keeps genome_region_stats threshold and poigs keys", {
  built <- ui_form_to_config(
    "M01", ui_fix5_synthetic_files(), ui_fix5_default_form("M01"),
    prep = ui_fix5_prep(), settings = ui_settings_defaults()
  )
  p <- unclass(built$config)$analysis_tasks$M01_distribution$parameters
  expect_equal(p$sequence_variants$genome_region_stats$majority_rule_threshold, 0.65)
  expect_equal(p$sequence_variants$genome_region_stats$pseudocount, 1)
  expect_true(isTRUE(p$sequence_variants$genome_region_stats$enabled))
  expect_equal(p$sequence_variants$cds_snp_annotation$majority_rule_threshold, 0.65)
  expect_equal(p$structural_relational$poigs_gene_correlation$significance_level, 0.05)
  expect_true(isTRUE(p$structural_relational$poigs_gene_correlation$fdr_correction))
  built2 <- ui_form_to_config(
    "M01", ui_fix5_synthetic_files(),
    modifyList(ui_fix5_default_form("M01"), list(majority_rule_threshold = 0.8)),
    prep = ui_fix5_prep(), settings = ui_settings_defaults()
  )
  p2 <- unclass(built2$config)$analysis_tasks$M01_distribution$parameters
  expect_equal(p2$sequence_variants$cds_snp_annotation$majority_rule_threshold, 0.8)
  expect_equal(p2$sequence_variants$genome_region_stats$majority_rule_threshold, 0.8)
})

test_that("each module UI config contains all packaged default parameter keys", {
  files <- ui_fix5_synthetic_files()
  defs <- ui_load_backend_defaults()
  modules <- c(
    "M01_distribution", "M02_comparative", "M03_hotspot",
    "M04_igs_hotspot", "M05_hotspot_ideogram"
  )
  for (mod in modules) {
    built <- ui_form_to_config(
      mod, files, ui_fix5_default_form(mod),
      prep = ui_fix5_prep(), settings = ui_settings_defaults()
    )
    got <- unclass(built$config)$analysis_tasks[[mod]]$parameters
    want <- defs$analysis_tasks[[mod]]$parameters %||% list()
    want_paths <- cpopvar:::ui_named_leaf_paths(want)
    got_paths <- cpopvar:::ui_named_leaf_paths(got)
    missing <- setdiff(want_paths, got_paths)
    expect_equal(missing, character(), info = paste(mod, paste(missing, collapse = ", ")))
  }
})

ui_fix5_write_m01_log <- function(sess, extra = character()) {
  dir.create(file.path(sess, "logs"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
  writeLines(
    c(
      "[2026-12-04 14:40:01] INFO: Executing task: M01_distribution",
      "[2026-12-04 14:40:02] INFO: Ideogram: Using default track 1 colors (variant color not found in config)",
      extra,
      "[2026-12-04 14:41:00] INFO: Task M01_distribution completed successfully",
      "[2026-12-04 14:41:01] INFO: cpopvar R Package Analysis Finished"
    ),
    file.path(sess, "logs", "run.log")
  )
}

test_that("complete job with a subsection error is a warning, not Failed", {
  out <- withr::local_tempdir()
  sess <- file.path(out, "app_data", "sessions", "ui_M01_warn")
  ui_fix5_write_m01_log(
    sess,
    "[2026-12-04 14:40:30] error: M01 Part C-3 (Genome Region Statistics) encountered an error: "
  )
  yaml::write_yaml(list(analysis_tasks = list(M01_distribution = list(enabled = TRUE))), file.path(sess, "results", "config_used.yml"))
  saveRDS(list(end_time = "2026-12-04 14:41:01"), file.path(sess, "results", "run_summary.rds"))
  ui_write_run_record(sess, list(module = "M01_distribution", status = "complete"))
  st <- ui_read_session_status(sess)
  expect_equal(st$status, "complete")
  prog <- ui_parse_task_progress_from_log(st$log_path)
  expect_equal(ui_module_card_status(st, prog, "M01_distribution"), "warn")
  why <- cpopvar:::ui_fail_reason_from_log(st$log_path)
  expect_match(why, "M01 Part C-3")
  expect_false(grepl("variant color not found", why, fixed = TRUE))
  expect_false(grepl("^INFO:", cpopvar:::ui_log_line_body(why)))
  rows <- ui_recent_run_rows(out, current_fingerprint = "x")
  expect_equal(rows$status[rows$session_id == "ui_M01_warn"], "Completed with warnings")
  expect_match(rows$fail_reason[rows$session_id == "ui_M01_warn"], "M01 Part C-3")
  expect_true(cpopvar:::ui_should_jump_to_result("card", "m01", "warn", NULL, "ui_M01_warn"))
})

test_that("process failure still shows Failed from a Task failed line", {
  out <- withr::local_tempdir()
  sess <- file.path(out, "app_data", "sessions", "ui_M01_fail")
  dir.create(file.path(sess, "logs"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
  writeLines(
    c(
      "[2026-12-04 14:40:01] INFO: Executing task: M01_distribution",
      "[2026-12-04 14:40:02] INFO: Ideogram: Using default track 1 colors (variant color not found in config)",
      "[2026-12-04 14:40:30] Task M01_distribution failed: disk full"
    ),
    file.path(sess, "logs", "run.log")
  )
  yaml::write_yaml(list(analysis_tasks = list(M01_distribution = list(enabled = TRUE))), file.path(sess, "results", "config_used.yml"))
  ui_write_run_record(sess, list(module = "M01_distribution", status = "running"))
  st <- ui_read_session_status(sess)
  expect_equal(st$status, "failed")
  expect_equal(ui_module_card_status(st, ui_parse_task_progress_from_log(st$log_path), "M01"), "failed")
  why <- cpopvar:::ui_fail_reason_from_log(st$log_path)
  expect_match(why, "Task M01_distribution failed")
  expect_false(grepl("variant color not found", why, fixed = TRUE))
})

test_that("result tables stop polling after the job is finished", {
  src <- {
    p <- file.path("inst", "frontend", "R", "mod_run_result.R")
    if (!file.exists(p)) p <- system.file("frontend", "R", "mod_run_result.R", package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_match(src, "ui_session_is_finished")
  status_src <- {
    p <- file.path("inst", "frontend", "R", "mod_job_status.R")
    if (!file.exists(p)) p <- system.file("frontend", "R", "mod_job_status.R", package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_match(status_src, "isTRUE\\(cpopvar:::ui_session_is_finished\\(st\\)\\)")
  expect_match(status_src, "state\\$settled <- TRUE")
  expect_false(grepl("session_info <- shiny::reactive\\(\\{\\s*shiny::invalidateLater\\(1000\\)", src))
  out <- withr::local_tempdir()
  sess <- file.path(out, "app_data", "sessions", "ui_prep_done")
  dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(sess, "logs"), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(end_time = "2026-12-04 15:00:00"), file.path(sess, "results", "run_summary.rds"))
  writeLines("cpopvar R Package Analysis Finished", file.path(sess, "logs", "run.log"))
  ui_write_run_record(sess, list(module = "preprocessing", status = "complete"))
  st <- ui_read_session_status(sess)
  expect_true(cpopvar:::ui_session_is_finished(st))
  expect_false(cpopvar:::ui_session_is_finished(list(status = "incomplete", path = tempfile())))
})

test_that("M01 advanced sliders reuse cpop_help for majority rule and min INDEL length", {
  src <- {
    p <- file.path("inst", "frontend", "R", "mod_tools.R")
    if (!file.exists(p)) p <- system.file("frontend", "R", "mod_tools.R", package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_match(src, "cpop_help\\(\"At a CDS SNP site")
  expect_match(src, "treated as mixed")
  expect_match(src, "LSC/IR/SSC")
  expect_match(src, "cpop_help\\(\"INDELs shorter than this length")
  expect_match(src, "filtered length distribution and boxplots")
})
