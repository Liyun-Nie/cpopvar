ui_fix7_session <- function(out, extra_log = character(), status = "running") {
  sess <- file.path(out, "app_data", "sessions", "ui_M01_race")
  dir.create(file.path(sess, "logs"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(sess, "results", "plots"), recursive = TRUE, showWarnings = FALSE)
  writeLines(
    c(
      "[2026-12-04 16:41:00] INFO: Executing task: M01_distribution",
      "[2026-12-04 16:41:15] INFO: Task M01_distribution completed successfully",
      "[2026-12-04 16:41:16] INFO: cpopvar R Package Analysis Finished",
      extra_log
    ),
    file.path(sess, "logs", "run.log")
  )
  yaml::write_yaml(
    list(analysis_tasks = list(M01_distribution = list(enabled = TRUE))),
    file.path(sess, "results", "config_used.yml")
  )
  saveRDS(list(end_time = "2026-12-04 16:41:16"), file.path(sess, "results", "run_summary.rds"))
  ui_write_run_record(sess, list(module = "M01_distribution", status = status, started = "2026-12-04 16:34:31"))
  list(out = out, sess = sess)
}

test_that("complete is not written while plot conversion is still running", {
  fx <- ui_fix7_session(withr::local_tempdir(),
    extra_log = c(
      "[2026-12-04 16:41:16] INFO: === Starting Plot Format Conversion ===",
      "[2026-12-04 16:41:16] INFO: Found 29 PDF files for format conversion"
    ),
    status = "running"
  )
  st <- ui_read_session_status(fx$sess)
  expect_false(identical(st$status, "complete"))
  expect_true(cpopvar:::ui_log_plot_conversion_pending(paste(readLines(st$log_path), collapse = "\n")))
  rec <- cpopvar:::ui_read_run_record(fx$sess)
  expect_equal(rec$status, "running")
})

test_that("complete is written after conversion finishes in the log", {
  fx <- ui_fix7_session(withr::local_tempdir(),
    extra_log = c(
      "[2026-12-04 16:41:16] INFO: === Starting Plot Format Conversion ===",
      "[2026-12-04 16:41:16] INFO: Found 29 PDF files for format conversion",
      "[2026-12-04 16:41:31] INFO: Conversion complete: 29 files converted, 0 failed"
    ),
    status = "running"
  )
  st <- ui_read_session_status(fx$sess)
  expect_equal(st$status, "complete")
  rec <- cpopvar:::ui_read_run_record(fx$sess)
  expect_equal(rec$status, "complete")
  expect_true(nzchar(rec$completed %||% ""))
})

test_that("analysis finished without a conversion start is still complete", {
  fx <- ui_fix7_session(withr::local_tempdir(), extra_log = character(), status = "running")
  st <- ui_read_session_status(fx$sess)
  expect_equal(st$status, "complete")
})

test_that("plot signature and display copies update when new PNGs appear", {
  out <- withr::local_tempdir()
  sess <- file.path(out, "app_data", "sessions", "ui_M01_pngs")
  plots <- file.path(sess, "results", "plots", "M01_distribution")
  dir.create(plots, recursive = TRUE, showWarnings = FALSE)
  writeBin(raw(8), file.path(plots, "M01_distribution_histogram.png"))
  writeBin(raw(8), file.path(plots, "M01_distribution_enhanced_pie_matrix.png"))
  sig1 <- cpopvar:::ui_result_plots_signature(sess)
  copies1 <- ui_ensure_display_copies(sess, "M01")
  expect_gte(length(copies1), 2L)
  writeBin(raw(8), file.path(plots, "M01_cds_sn_ratio_barplot.png"))
  Sys.sleep(0.05)
  sig2 <- cpopvar:::ui_result_plots_signature(sess)
  expect_false(identical(sig1, sig2))
  copies2 <- ui_ensure_display_copies(sess, "M01")
  expect_gt(length(copies2), length(copies1))
  expect_true(any(vapply(copies2, function(x) identical(x$name, "M01_cds_sn_ratio_barplot.png"), logical(1))))
})

test_that("Figures drop non-prefixed intermediates and Tables keep only catalog summaries", {
  copies <- list(
    list(name = "M01_distribution_histogram.png", display = "a", kind = "png"),
    list(name = "chromosome.svg", display = "b", kind = "svg"),
    list(name = "M01_mystery_plot.png", display = "c", kind = "png")
  )
  ordered <- cpopvar:::ui_catalog_order_copies("M01", copies)
  nms <- vapply(ordered, function(x) x$name, character(1))
  expect_false("chromosome.svg" %in% nms)
  expect_true("M01_distribution_histogram.png" %in% nms)
  expect_true("M01_mystery_plot.png" %in% nms)
  expect_equal(ordered[[match("M01_mystery_plot.png", nms)]]$section_id, "other")

  tabs <- data.frame(
    path = c("x/M01_within_species_correlation.csv", "x/M01_snp_density.csv", "x/M01_cds_snp_sample_annotations.csv"),
    kind = "csv",
    name = c("M01_within_species_correlation.csv", "M01_snp_density.csv", "M01_cds_snp_sample_annotations.csv"),
    stringsAsFactors = FALSE
  )
  ot <- cpopvar:::ui_catalog_order_tables("M01", tabs)
  got <- vapply(ot, function(x) x$name, character(1))
  expect_equal(got[[1]], "M01_within_species_correlation.csv")
  expect_false(any(got == "M01_snp_density.csv"))
  expect_false(any(vapply(ot, function(x) identical(x$section_id, "other"), logical(1))))
})

test_that("M01 catalog tables are the ten summaries; M02/M05 drop source tables", {
  cat <- cpopvar:::ui_load_figure_catalog()
  m01 <- unlist(lapply(cat$M01_distribution$sections, function(s) {
    vapply(s$tables %||% list(), function(it) it$file, character(1))
  }), use.names = FALSE)
  expect_equal(
    m01,
    c(
      "M01_region_composition",
      "M01_region_boxplot_summary",
      "M01_region_boxplot_outliers",
      "M01_density_window_summary",
      "M01_within_species_correlation",
      "M01_zero_pattern_summary",
      "M01_cds_snp_species_stats",
      "M01_igs_indel_species_stats_filtered",
      "M01_igs_snp_indel_ratio",
      "M01_genome_region_sn_ratio",
      "M01_genome_region_snp_indel_ratio",
      "M01_genome_region_variant_counts"
    )
  )
  m02 <- unlist(lapply(cat$M02_comparative$sections, function(s) {
    vapply(s$tables %||% list(), function(it) it$file, character(1))
  }), use.names = FALSE)
  expect_equal(m02, c("M02_test_results", "M02_posthoc_comparisons", "M02_species_level_summary", "M02_species_level_direction"))
  expect_false("M02_raw_data_for_plotting" %in% m02)
  expect_false("M02_single_factor_summary" %in% m02)
  m05 <- unlist(lapply(cat$M05_hotspot_ideogram$sections, function(s) {
    vapply(s$tables %||% list(), function(it) it$file, character(1))
  }), use.names = FALSE)
  expect_equal(m05, c("M05_hotspot_markers", "M05_hotspot_summary"))
})

test_that("result page defaults to Figures and omits analysis summary cards", {
  src <- {
    p <- file.path("inst", "frontend", "R", "mod_run_result.R")
    if (!file.exists(p)) p <- system.file("frontend", "R", "mod_run_result.R", package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_match(src, "sel <- if \\(isTRUE\\(is_prep\\)\\) \"Tables\" else \"Figures\"")
  status_src <- {
    p <- file.path("inst", "frontend", "R", "mod_job_status.R")
    if (!file.exists(p)) p <- system.file("frontend", "R", "mod_job_status.R", package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_match(status_src, "ui_result_plots_signature")
  expect_match(status_src, "age >= 30")
  expect_match(src, "preprocessing")
  expect_match(src, "Source tables behind each figure are in the session folder")
  expect_false(grepl("selected = \"Tables\"", src, fixed = TRUE))
})
