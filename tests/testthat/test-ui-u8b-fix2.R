test_that("new Shiny session-end does not kill or interrupt jobs", {
  expect_identical(ui_kill_running_jobs(tempdir(), "session-end"), 0L)
  app <- {
    p <- file.path("inst", "frontend", "app.R")
    if (!file.exists(p)) p <- system.file("frontend", "app.R", package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_false(grepl("ui_kill_running_jobs\\(out, \"session-end\"\\)", app))
  recent <- {
    p <- file.path("inst", "frontend", "R", "mod_pages.R")
    if (!file.exists(p)) p <- system.file("frontend", "R", "mod_pages.R", package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_false(grepl("ui_mark_orphaned_runs", recent))
})

test_that("interrupt mark is cleared when the job completed", {
  out <- withr::local_tempdir()
  sess <- file.path(out, "app_data", "sessions", "ui_preprocessing_done")
  dir.create(file.path(sess, "logs"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
  writeLines(
    "Executing task: preprocessing\ncpopvar R Package Analysis Finished",
    file.path(sess, "logs", "run.log")
  )
  yaml::write_yaml(list(analysis_tasks = list(preprocessing = list(enabled = TRUE))), file.path(sess, "results", "config_used.yml"))
  saveRDS(list(end_time = "2026-12-03 15:40:30"), file.path(sess, "results", "run_summary.rds"))
  cpopvar:::ui_write_interrupt_mark(sess, "Job was interrupted when the app stopped or the worker was killed.")
  ui_write_run_record(sess, list(status = "interrupted", module = "preprocessing"))
  st <- ui_read_session_status(sess)
  expect_equal(st$status, "complete")
  expect_false(file.exists(file.path(sess, "results", "interrupted.yml")))
  rec <- cpopvar:::ui_read_run_record(sess)
  expect_equal(rec$status, "complete")
})

test_that("live worker pid is not marked interrupted", {
  out <- withr::local_tempdir()
  sess <- file.path(out, "app_data", "sessions", "ui_preprocessing_live")
  dir.create(file.path(sess, "logs"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
  writeLines("Executing task: preprocessing\nDispatching analysis tasks", file.path(sess, "logs", "run.log"))
  yaml::write_yaml(list(analysis_tasks = list(preprocessing = list(enabled = TRUE))), file.path(sess, "results", "config_used.yml"))
  ui_write_run_record(sess, list(
    status = "running",
    module = "preprocessing",
    worker_pid = Sys.getpid()
  ))
  n <- ui_mark_orphaned_runs(out)
  expect_equal(n, 0)
  st <- ui_read_session_status(sess)
  expect_equal(st$status, "incomplete")
  rec <- cpopvar:::ui_read_run_record(sess)
  expect_equal(rec$status, "running")
})

test_that("fingerprint ignores session raw copies and qc_copy lists", {
  syn <- system.file("extdata", "synthetic", package = "cpopvar")
  if (!nzchar(syn)) syn <- file.path("inst", "extdata", "synthetic")
  files <- list(
    main_data = file.path(syn, "main_data.csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv")
  )
  prep <- list(thr_snp = 3, thr_indel = 3, thr_complex = 3, thr_mnp = 3, frequency_unit = 1000, rna_aggregation = TRUE)
  out <- withr::local_tempdir()
  ui_state_write(out, list(data = files, prep = prep))
  fp0 <- ui_current_project_fingerprint(out)
  sess_raw <- file.path(out, "app_data", "sessions", "ui_preprocessing_x", "raw", "main_data.csv")
  mixed <- files
  mixed$main_data <- sess_raw
  keep_user_raw <- "E:/Desktop/Project/A_Tool_Dev/cpopvar/app_data/sessions/workflow_test_2026_01_05_3/raw/all_combined_data.csv"
  expect_false(cpopvar:::ui_is_session_raw_path(keep_user_raw))
  expect_true(cpopvar:::ui_is_session_raw_path(sess_raw))
  expect_identical(
    ui_current_project_fingerprint(out, input_files = mixed, prep = prep),
    ui_stale_fingerprint(input_files = cpopvar:::ui_user_input_files(mixed), prep = prep, qc_copy = "")
  )
  ui_state_patch(out, list(qc_copy = list(copy_path = "", n_applied = 0L)))
  expect_identical(ui_current_project_fingerprint(out), fp0)
  sess <- file.path(out, "app_data", "sessions", "ui_preprocessing_x")
  dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
  ui_write_run_record(sess, list(module = "preprocessing", fingerprint = fp0, started = "2026-12-03 15:00:00"))
  expect_false(ui_session_is_stale(sess, ui_current_project_fingerprint(out)))
})

test_that("result-page auto-jump only from the run page once", {
  expect_true(cpopvar:::ui_should_jump_to_result("card", "m01", "done", NULL, "job1"))
  expect_true(cpopvar:::ui_should_jump_to_result("card", "home", "done", NULL, "job1"))
  expect_false(cpopvar:::ui_should_jump_to_result("card", "result", "done", NULL, "job1"))
  expect_false(cpopvar:::ui_should_jump_to_result("card", "m01", "done", "job1", "job1"))
  expect_false(cpopvar:::ui_should_jump_to_result("card", "m01", "running", NULL, "job1"))
  expect_false(cpopvar:::ui_should_jump_to_result("card", "m01", "failed", NULL, "job1"))
  q_home <- cpopvar:::ui_page_from_query(list(page = "home", job = "ui_preprocessing_x"))
  expect_equal(q_home$page, "home")
})

test_that("W2 download is a pair list and full QC export writes a zip", {
  syn <- system.file("extdata", "synthetic", package = "cpopvar")
  if (!nzchar(syn)) syn <- file.path("inst", "extdata", "synthetic")
  files <- list(
    main_data = file.path(syn, "main_data.csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv")
  )
  res <- cpopvar:::ui_run_quality_check(files)
  w2 <- cpopvar:::ui_qc_error_table(res, "W2")
  expect_true(is.data.frame(w2))
  expect_true(any(c("gene_a", "note", "check") %in% names(w2)))
  dest <- tempfile(fileext = ".zip")
  cpopvar:::ui_qc_write_full_export(res, dest)
  expect_true(file.exists(dest))
  expect_gt(file.info(dest)$size, 20)
  src <- {
    p <- file.path("inst", "frontend", "R", "mod_qc_report.R")
    if (!file.exists(p)) p <- system.file("frontend", "R", "mod_qc_report.R", package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_match(src, '"W2"')
  expect_match(src, "ui_qc_write_full_export")
})

test_that("project save writes app_data/cpopvar_project.yml", {
  out <- withr::local_tempdir()
  syn <- system.file("extdata", "synthetic", package = "cpopvar")
  if (!nzchar(syn)) syn <- file.path("inst", "extdata", "synthetic")
  files <- list(main_data = file.path(syn, "main_data.csv"))
  ui_state_write(out, list(data = files, prep = list(thr_snp = 3)))
  saved <- cpopvar:::ui_save_current_project(out, data = files)
  expect_equal(saved$relative, "app_data/cpopvar_project.yml")
  expect_true(file.exists(saved$path))
  expect_equal(cpopvar:::ui_dataset_display_name(out), basename(out))
})
