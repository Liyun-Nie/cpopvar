test_that("installed-like package dirs are not treated as source trees", {
  d <- withr::local_tempdir()
  writeLines(c("Package: cpopvar", "Version: 1.0.0"), file.path(d, "DESCRIPTION"))
  dir.create(file.path(d, "R"), recursive = TRUE, showWarnings = FALSE)
  writeBin(raw(8), file.path(d, "R", "cpopvar.rdb"))
  expect_false(cpopvar:::ui_pkg_is_source_tree(d))
  expect_false(cpopvar:::ui_worker_should_load_all(d))
  expect_false(cpopvar:::ui_pkg_is_source_tree(NA_character_))
  expect_false(cpopvar:::ui_pkg_is_source_tree(""))
})

test_that("a directory with DESCRIPTION and R/*.R is a source tree", {
  d <- withr::local_tempdir()
  writeLines(c("Package: cpopvar", "Version: 1.0.0"), file.path(d, "DESCRIPTION"))
  dir.create(file.path(d, "R"), recursive = TRUE, showWarnings = FALSE)
  writeLines("x <- 1", file.path(d, "R", "hello.R"))
  expect_true(cpopvar:::ui_pkg_is_source_tree(d))
  skip_if_not_installed("pkgload")
  expect_true(cpopvar:::ui_worker_should_load_all(d))
})

test_that("worker failure writes failed without cpopvar exports", {
  sess <- file.path(withr::local_tempdir(), "app_data", "sessions", "ui_bad")
  dir.create(sess, recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(
    list(status = "running", module = "preprocessing"),
    file.path(sess, "ui_run.yml")
  )
  cpopvar:::ui_worker_mark_failed(sess, "simulated load failure")
  rec <- yaml::read_yaml(file.path(sess, "ui_run.yml"))
  expect_equal(rec$status, "failed")
  expect_equal(rec$module, "preprocessing")
  expect_match(rec$interrupt_reason, "simulated load failure")
  expect_true(nzchar(as.character(rec$completed)[1]))
})

test_that("callr child can mark failed without loading cpopvar", {
  skip_on_cran()
  skip_if_not_installed("callr")
  sess <- file.path(withr::local_tempdir(), "app_data", "sessions", "ui_callr_fail")
  dir.create(sess, recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(list(status = "running"), file.path(sess, "ui_run.yml"))
  mark <- cpopvar:::ui_worker_mark_failed
  callr::r(
    function(sess, mark) {
      try(unloadNamespace("cpopvar"), silent = TRUE)
      mark(sess, "child without namespace")
    },
    args = list(sess = sess, mark = mark)
  )
  rec <- yaml::read_yaml(file.path(sess, "ui_run.yml"))
  expect_equal(rec$status, "failed")
  expect_match(rec$interrupt_reason, "child without namespace")
})

test_that("background analysis workers share source-tree load and export-free fail", {
  p1 <- src_tree_file("R", "ui_config_adapter.R")
  p2 <- src_tree_file("R", "ui_report.R")
  skip_if_no_src(p1)
  skip_if_no_src(p2)
  t1 <- paste(readLines(p1, warn = FALSE), collapse = "\n")
  t2 <- paste(readLines(p2, warn = FALSE), collapse = "\n")
  expect_match(t1, "ui_worker_should_load_all")
  expect_match(t2, "ui_worker_should_load_all")
  expect_match(t1, "ui_worker_mark_failed")
  expect_match(t2, "ui_worker_mark_failed")
  expect_match(t1, "mark_failed = ui_worker_mark_failed")
  expect_match(t2, "mark_failed = ui_worker_mark_failed")
  expect_false(grepl("cpopvar::ui_write_run_record\\(", t1))
  expect_false(grepl("cpopvar::ui_write_run_record\\(", t2))
})
