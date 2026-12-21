test_that("inherit_data_scoping passes target_species from global to B/C", {
  glob <- list(data_scoping = list(
    target_species = c("Avena", "Hordeum", "Oryza"),
    target_region_types = c("CDS", "IGS"),
    target_var_types = c("snp", "INDEL")
  ))
  sub <- list()
  got <- cpopvar:::inherit_data_scoping("chromosome_distribution", sub, glob)
  expect_equal(got$target_species, c("Avena", "Hordeum", "Oryza"))
  expl <- list(data_scoping = list(target_species = "Triticum"))
  got2 <- cpopvar:::inherit_data_scoping("genome_region_stats", expl, glob)
  expect_equal(got2$target_species, "Triticum")
})

test_that("complete sessions drop leftover interrupt_reason", {
  sess <- file.path(withr::local_tempdir(), "app_data", "sessions", "ui_done")
  dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(sess, "logs"), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(end_time = "2026-12-06 12:00:00"), file.path(sess, "results", "run_summary.rds"))
  writeLines("cpopvar R Package Analysis Finished", file.path(sess, "logs", "run.log"))
  ui_write_run_record(sess, list(
    module = "M02_comparative",
    status = "complete",
    interrupt_reason = "Cancelled from the run page."
  ))
  expect_true(cpopvar:::ui_clear_interrupt_if_complete(sess))
  rec <- cpopvar:::ui_read_run_record(sess)
  expect_equal(rec$status, "complete")
  expect_null(rec$interrupt_reason)
})

test_that("M03/M04 options renderUI does not read input$species", {
  p <- file.path("inst", "frontend", "R", "mod_tools.R")
  if (!file.exists(p)) p <- system.file("frontend", "R", "mod_tools.R", package = "cpopvar")
  src <- paste(readLines(p, warn = FALSE), collapse = "\n")
  block <- sub("^.*output\\$options <- shiny::renderUI\\(\\{", "", src)
  block <- sub("output\\$m02_settings <- shiny::renderUI\\(\\{.*$", "", block)
  expect_false(grepl("cpop_selected_species", block))
  expect_false(grepl("input\\$species", block))
  expect_match(src, "updateSliderInput\\(session, \"min_species\"")
})

test_that("species choices are sorted alphabetically", {
  tmp <- withr::local_tempdir()
  p <- file.path(tmp, "main.csv")
  write.csv(
    data.frame(species = c("Oryza", "Avena", "Hordeum"), stringsAsFactors = FALSE),
    p,
    row.names = FALSE
  )
  src <- file.path("inst", "frontend", "R", "mod_tools.R")
  if (!file.exists(src)) src <- system.file("frontend", "R", "mod_tools.R", package = "cpopvar")
  env <- new.env(parent = environment())
  sys.source(src, envir = env)
  got <- env$cpop_species_choices(p, list())
  expect_equal(got, c("Avena", "Hordeum", "Oryza"))
})

r2_synth_complete <- function(root, id, module = "M01_distribution") {
  sess <- file.path(root, "app_data", "sessions", id)
  dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(sess, "logs"), recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(
    list(analysis_tasks = setNames(list(list(enabled = TRUE)), module)),
    file.path(sess, "results", "config_used.yml")
  )
  writeLines("cpopvar R Package Analysis Finished", file.path(sess, "logs", "run.log"))
  saveRDS(list(end_time = "2026-12-06 12:00:00"), file.path(sess, "results", "run_summary.rds"))
  ui_write_run_record(sess, list(
    module = module, status = "complete",
    started = "2026-12-06 11:00:00", completed = "2026-12-06 12:00:00",
    worker_pid = 424242L,
    missing_figures = character(),
    not_produced_figures = character()
  ))
  sess
}

test_that("polling a completed session stays under 50 ms and skips tasklist", {
  root <- withr::local_tempdir()
  for (i in seq_len(30)) {
    r2_synth_complete(root, sprintf("ui_done_%02d", i))
  }
  run <- file.path(root, "app_data", "sessions", "ui_running")
  dir.create(file.path(run, "results"), recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(
    list(analysis_tasks = list(M02_comparative = list(enabled = TRUE))),
    file.path(run, "results", "config_used.yml")
  )
  ui_write_run_record(run, list(module = "M02_comparative", status = "running", worker_pid = 1L))
  done <- file.path(root, "app_data", "sessions", "ui_done_01")
  invisible(ui_read_session_status(done))
  cpopvar:::ui_reset_proc_probe_stats()
  t1 <- system.time({
    for (i in 1:5) st <- ui_read_session_status(done)
  })
  expect_equal(st$status, "complete")
  expect_lt(t1[["elapsed"]] / 5, 0.05)
  expect_equal(cpopvar:::ui_proc_probe_count(), 0L)
  cpopvar:::ui_reset_proc_probe_stats()
  for (i in seq_len(30)) {
    ui_read_session_status(file.path(root, "app_data", "sessions", sprintf("ui_done_%02d", i)))
  }
  expect_equal(cpopvar:::ui_proc_probe_count(), 0L)
})

test_that("run card and result page share one status source that stops when settled", {
  read_fe <- function(f) {
    p <- file.path("inst", "frontend", "R", f)
    if (!file.exists(p)) p <- system.file("frontend", "R", f, package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  res <- read_fe("mod_run_result.R")
  card <- read_fe("mod_run_card.R")
  status <- read_fe("mod_job_status.R")
  expect_match(status, "ui_session_poll_token")
  expect_match(status, "invalidateLater")
  expect_false(grepl("reactivePoll", paste(res, card, status)))
  expect_match(res, "job_state\\$status")
  expect_match(card, "job_state\\$status")
  expect_false(grepl("session_info <- shiny::reactive\\(\\{\\s*listed <- cpopvar::ui_list_sessions", res))
  expect_match(res, "Running — figures appear when the run finishes")
})
