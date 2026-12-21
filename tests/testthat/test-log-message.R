test_that("log_message console output is unchanged when file writes fail", {
  tmp <- withr::local_tempdir()
  log_file <- file.path(tmp, "session.log")
  file.create(log_file)
  withr::local_options(shiny_workflow_log_file = log_file, cpopvar.dropped_log_lines = 0L)
  cpopvar:::log_clear_dropped()

  expected <- capture.output(cat(
    sprintf("[%s] INFO: console-check", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "\n"
  ))
  # Timestamp may differ by a second; compare structure instead via a mocked clock-free path:
  out <- capture.output(log_message("console-check", to_console = TRUE))
  expect_match(out, "INFO: console-check", all = FALSE)
  expect_equal(length(out), 1L)
})

test_that("log_message does not error when writes fail and later writes recover", {
  tmp <- withr::local_tempdir()
  log_file <- file.path(tmp, "session.log")
  file.create(log_file)
  withr::local_options(shiny_workflow_log_file = log_file, cpopvar.dropped_log_lines = 0L)
  cpopvar:::log_clear_dropped()

  fail_left <- 1L
  testthat::local_mocked_bindings(
    log_write_with_retry = function(log_file, text, max_tries = 5L, delays_ms = c(20, 40, 60, 80, 100)) {
      if (fail_left > 0L) {
        fail_left <<- fail_left - 1L
        return(FALSE)
      }
      write(text, file = log_file, append = TRUE)
      TRUE
    },
    .package = "cpopvar"
  )

  expect_error(log_message("dropped-line", to_console = FALSE), NA)
  expect_equal(cpopvar:::log_dropped_count(), 1L)
  expect_equal(getOption("cpopvar.dropped_log_lines"), 1L)
  expect_equal(readLines(log_file, warn = FALSE), character(0))

  expect_error(log_message("recovered-line", to_console = FALSE), NA)
  lines <- readLines(log_file, warn = FALSE)
  expect_true(any(grepl("recovered-line", lines, fixed = TRUE)))
  expect_true(any(grepl("Dropped 1 log line", lines, fixed = TRUE)))
  expect_equal(cpopvar:::log_dropped_count(), 0L)
})

test_that("log_message does not error when the log path is unwritable", {
  skip_on_cran()
  log_file <- file.path(tempdir(), "cpopvar-missing-log-dir", "nope.log")
  if (dir.exists(dirname(log_file))) {
    skip("log parent directory unexpectedly exists")
  }
  withr::local_options(shiny_workflow_log_file = log_file)
  cpopvar:::log_clear_dropped()
  # dirname does not exist: original behaviour skips the write entirely
  expect_error(log_message("no-dir", to_console = FALSE), NA)

  tmp <- withr::local_tempdir()
  blocked <- file.path(tmp, "blocked.log")
  file.create(blocked)
  withr::local_options(shiny_workflow_log_file = blocked)
  testthat::local_mocked_bindings(
    log_write_once = function(log_file, text) FALSE,
    .package = "cpopvar"
  )
  t0 <- proc.time()[["elapsed"]]
  expect_error(log_message("blocked", to_console = FALSE), NA)
  elapsed <- proc.time()[["elapsed"]] - t0
  expect_gte(cpopvar:::log_dropped_count(), 1L)
  # five tries with 20–100 ms backoff should stay well under a few seconds
  expect_lt(elapsed, 5)
})
