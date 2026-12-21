test_that("plot stem inventory keeps every png/pdf/svg basename", {
  out <- withr::local_tempdir()
  d <- file.path(out, "results", "plots", "M02")
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  writeLines("x", file.path(d, "M02_comparative_composite_single_factor.pdf"))
  writeLines("x", file.path(d, "M02_comparative_plot_single_Status.png"))
  stems <- cpopvar:::ui_plot_stems_present(out)
  expect_true("M02_comparative_composite_single_factor" %in% stems)
  expect_true("M02_comparative_plot_single_Status" %in% stems)
})

test_that("selected catalog figures missing become Completed with warnings", {
  out <- withr::local_tempdir()
  sess <- file.path(out, "app_data", "sessions", "ui_M01_gap")
  dir.create(file.path(sess, "results", "plots"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(sess, "logs"), recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(
    list(
      analysis_tasks = list(
        M01_distribution = list(
          enabled = TRUE,
          parameters = list(
            plot_types = "histogram",
            structural_relational = list(
              chromosome_distribution = list(enabled = FALSE),
              poigs_gene_correlation = list(enabled = FALSE)
            ),
            sequence_variants = list(
              cds_snp_annotation = list(enabled = FALSE),
              igs_variant_features = list(enabled = FALSE),
              genome_region_stats = list(enabled = FALSE)
            )
          )
        )
      )
    ),
    file.path(sess, "results", "config_used.yml")
  )
  writeLines(
    c(
      "[2026-12-05 10:00:00] INFO: Executing task: M01_distribution",
      "[2026-12-05 10:00:01] INFO: Task M01_distribution completed successfully",
      "[2026-12-05 10:00:02] INFO: cpopvar R Package Analysis Finished"
    ),
    file.path(sess, "logs", "run.log")
  )
  saveRDS(list(end_time = "2026-12-05 10:00:02"), file.path(sess, "results", "run_summary.rds"))
  ui_write_run_record(sess, list(module = "M01_distribution", status = "complete"))
  gaps <- cpopvar:::ui_session_artifact_gaps(sess, "M01_distribution")
  expect_true("M01_distribution_histogram" %in% gaps$missing)
  st <- ui_read_session_status(sess)
  expect_equal(st$status, "complete")
  expect_equal(ui_module_card_status(st, ui_parse_task_progress_from_log(st$log_path), "M01"), "warn")
})

test_that("log-explained missing dual figures are not produced for this data", {
  expect_true(cpopvar:::ui_log_explains_missing_figure("No dual factor summary tables to save", "M02_dual_factor_composite"))
  expect_false(cpopvar:::ui_log_explains_missing_figure("Task completed successfully", "M01_distribution_histogram"))
})

test_that("stalled M05 rsvg SVG to PDF with a dead worker is Failed not Completed", {
  out <- withr::local_tempdir()
  sess <- file.path(out, "app_data", "sessions", "ui_M05_stall")
  dir.create(file.path(sess, "logs"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
  writeLines(
    c(
      "[2026-12-05 10:00:00] INFO: Executing task: M05_hotspot_ideogram",
      "[2026-12-05 10:00:01] INFO: Converting SVG to PDF",
      "[2026-12-05 10:00:02] INFO: Changed working directory to: C:/tmp/plots"
    ),
    file.path(sess, "logs", "run.log")
  )
  yaml::write_yaml(
    list(analysis_tasks = list(M05_hotspot_ideogram = list(enabled = TRUE))),
    file.path(sess, "results", "config_used.yml")
  )
  ui_write_run_record(sess, list(module = "M05_hotspot_ideogram", status = "running"))
  st <- ui_read_session_status(sess)
  expect_equal(st$status, "failed")
  rec <- ui_read_run_record(sess)
  expect_match(rec$interrupt_reason, "rsvg")
  expect_equal(ui_module_card_status(st, ui_parse_task_progress_from_log(st$log_path), "M05"), "failed")
})

test_that("analysis form source has no Re-run P01–P03 checkbox", {
  p <- system.file("frontend", "R", "mod_tools.R", package = "cpopvar")
  if (!nzchar(p) || !file.exists(p)) {
    p <- file.path("inst", "frontend", "R", "mod_tools.R")
  }
  if (!file.exists(p)) {
    p <- testthat::test_path("..", "..", "inst", "frontend", "R", "mod_tools.R")
  }
  src <- paste(readLines(p, warn = FALSE), collapse = "\n")
  expect_false(grepl("rerun_prep", src, fixed = TRUE))
  expect_false(grepl("Re-run P01", src, fixed = TRUE))
  expect_match(src, "Run preprocessing first")
})

test_that("copying processed_data prefers a hard link when the volume allows it", {
  out <- withr::local_tempdir()
  pre <- existing_data_fixture(out, "ui_PRE_link")
  dest <- file.path(out, "app_data", "sessions", "ui_M01_link")
  cpopvar:::ui_copy_processed_data(pre, dest)
  src <- file.path(pre, "results", "processed_data", "P03_normalized", "normalized_frequencies.csv")
  dst <- file.path(dest, "results", "processed_data", "P03_normalized", "normalized_frequencies.csv")
  expect_true(file.exists(dst))
  info <- file.info(c(src, dst))
  expect_equal(unname(info$size[1]), unname(info$size[2]))
})
