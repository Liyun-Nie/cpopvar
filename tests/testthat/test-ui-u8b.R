test_that("project fingerprint follows saved prep only, not form defaults", {
  syn <- system.file("extdata", "synthetic", package = "cpopvar")
  if (!nzchar(syn)) syn <- file.path("inst", "extdata", "synthetic")
  files <- list(
    main_data = file.path(syn, "main_data.csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv")
  )
  prep_a <- list(thr_snp = 3, thr_indel = 3, thr_complex = 3, thr_mnp = 3, frequency_unit = 1000, rna_aggregation = TRUE)
  prep_b <- list(thr_snp = 8, thr_indel = 3, thr_complex = 3, thr_mnp = 3, frequency_unit = 1000, rna_aggregation = TRUE)
  out <- withr::local_tempdir()
  ui_state_write(out, list(data = files, prep = prep_a))
  sess <- file.path(out, "app_data", "sessions", "ui_M03_old")
  dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
  fp_a <- ui_current_project_fingerprint(out)
  ui_write_run_record(sess, list(module = "M03_hotspot", fingerprint = fp_a, started = "2026-12-02 09:00:00"))
  expect_false(ui_session_is_stale(sess, fp_a))
  ui_state_read(out)
  expect_identical(ui_current_project_fingerprint(out), fp_a)
  live_defaults <- list(thr_snp = 3, thr_indel = 3, thr_complex = 3, thr_mnp = 3, frequency_unit = 1000, rna_aggregation = TRUE)
  expect_identical(ui_stale_fingerprint(input_files = files, prep = live_defaults), fp_a)
  ui_state_patch(out, list(prep = prep_b))
  fp_b <- ui_current_project_fingerprint(out)
  expect_false(identical(fp_a, fp_b))
  expect_true(ui_session_is_stale(sess, fp_b))
  ui_state_patch(out, list(prep = prep_a))
  expect_false(ui_session_is_stale(sess, ui_current_project_fingerprint(out)))
  prep_src <- {
    p <- file.path("inst", "frontend", "R", "mod_prep.R")
    if (!file.exists(p)) p <- system.file("frontend", "R", "mod_prep.R", package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_match(prep_src, 'ns\\("apply"\\)')
  expect_match(prep_src, "apply_prep")
  expect_false(grepl("observe\\(\\{\\s*v <- values\\(\\)", prep_src))
})

test_that("stale fingerprint changes with prep settings and input stamps", {
  syn <- system.file("extdata", "synthetic", package = "cpopvar")
  if (!nzchar(syn)) syn <- file.path("inst", "extdata", "synthetic")
  files <- list(
    main_data = file.path(syn, "main_data.csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv")
  )
  prep_a <- list(thr_snp = 3, thr_indel = 3, thr_complex = 3, thr_mnp = 3, frequency_unit = 1000, rna_aggregation = TRUE)
  prep_b <- list(thr_snp = 5, thr_indel = 5, thr_complex = 5, thr_mnp = 5, frequency_unit = 1000, rna_aggregation = TRUE)
  fa <- ui_stale_fingerprint(input_files = files, prep = prep_a)
  fb <- ui_stale_fingerprint(input_files = files, prep = prep_b)
  expect_false(identical(fa, fb))
  expect_match(fa, "^[0-9a-f]{32}$")
  payload <- cpopvar:::ui_stale_fingerprint_payload(input_files = files, prep = prep_a)
  expect_match(payload, "snp=3")
  expect_match(payload, "frequency_unit=1000")
  expect_match(payload, "main_data=")
  expect_false(grepl("[A-Za-z]:\\\\", payload))
})

test_that("run record stores fingerprint and marks session stale", {
  out <- withr::local_tempdir()
  sess <- file.path(out, "app_data", "sessions", "ui_M03_20260101_010101")
  dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(
    list(analysis_tasks = list(
      filtering = list(parameters = list(thresholds = list(snp = 3, INDEL = 3, complex = 3, mnp = 3))),
      normalization = list(parameters = list(frequency_unit = 1000, rna_aggregation = TRUE)),
      M03_hotspot = list(enabled = TRUE, parameters = list(
        data_scoping = list(target_var_types = "snp", target_species = c("a", "b")),
        frequency_percentile = 0.75, min_species_number = 2
      ))
    )),
    file.path(sess, "results", "config_used.yml")
  )
  fp1 <- ui_stale_fingerprint(cfg = yaml::read_yaml(file.path(sess, "results", "config_used.yml")))
  ui_write_run_record(sess, list(module = "M03_hotspot", fingerprint = fp1, started = "2026-01-01 01:01:01"))
  expect_false(ui_session_is_stale(sess, fp1))
  expect_true(ui_session_is_stale(sess, "deadbeef"))
  rec <- cpopvar:::ui_read_run_record(sess)
  expect_equal(rec$module, "M03_hotspot")
})

test_that("orphaned incomplete sessions are marked interrupted", {
  out <- withr::local_tempdir()
  sess <- file.path(out, "app_data", "sessions", "ui_M03_dead")
  dir.create(file.path(sess, "logs"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
  writeLines("Executing task: preprocessing\nDispatching analysis tasks", file.path(sess, "logs", "run.log"))
  yaml::write_yaml(list(analysis_tasks = list(M03_hotspot = list(enabled = TRUE))), file.path(sess, "results", "config_used.yml"))
  n <- ui_mark_orphaned_runs(out)
  expect_gte(n, 1)
  st <- ui_read_session_status(sess)
  expect_equal(st$status, "interrupted")
  expect_equal(ui_module_card_status(st, ui_parse_task_progress_from_log(st$log_path), "M03"), "failed")
})

test_that("recent rows list history and compare highlights differences", {
  parent <- withr::local_tempdir()
  a <- file.path(parent, "app_data", "sessions", "ui_M03_a")
  b <- file.path(parent, "app_data", "sessions", "ui_M03_b")
  make <- function(root, pct, nshare, ngenes) {
    plots <- file.path(root, "results", "plots", "M03_hotspot", "M03_hotspot")
    dir.create(plots, recursive = TRUE, showWarnings = FALSE)
    dir.create(file.path(root, "logs"), recursive = TRUE, showWarnings = FALSE)
    utils::write.csv(data.frame(gene = letters[seq_len(ngenes)]), file.path(plots, "M03_candidate_hotspots.csv"), row.names = FALSE)
    writeLines("Task M03_hotspot completed successfully\ncpopvar R Package Analysis Finished", file.path(root, "logs", "run.log"))
    yaml::write_yaml(
      list(analysis_tasks = list(
        preprocessing = list(enabled = TRUE),
        filtering = list(enabled = TRUE, parameters = list(thresholds = list(snp = 3))),
        normalization = list(enabled = TRUE, parameters = list(frequency_unit = 1000, rna_aggregation = TRUE)),
        M03_hotspot = list(enabled = TRUE, parameters = list(
          data_scoping = list(target_var_types = "snp", target_species = c("sp1", "sp2")),
          frequency_percentile = pct, min_species_number = nshare
        ))
      )),
      file.path(root, "results", "config_used.yml")
    )
    saveRDS(list(end_time = "2026-12-02 10:00:00"), file.path(root, "results", "run_summary.rds"))
    ui_write_run_record(root, list(
      module = "M03_hotspot",
      fingerprint = "same",
      started = "2026-12-02 09:00:00"
    ))
  }
  make(a, 0.75, 2, 8)
  make(b, 0.90, 2, 4)
  rows <- ui_recent_run_rows(parent, current_fingerprint = "same")
  expect_gte(nrow(rows), 2)
  expect_true(all(c("tool", "session_id", "status", "settings", "key_result") %in% names(rows)))
  c <- file.path(parent, "app_data", "sessions", "ui_M01_c")
  dir.create(file.path(c, "results"), recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(
    list(analysis_tasks = list(M01_distribution = list(enabled = TRUE))),
    file.path(c, "results", "config_used.yml")
  )
  ui_write_run_record(c, list(module = "M01_distribution", fingerprint = "same", started = "2026-12-02 08:00:00"))
  rows2 <- ui_recent_run_rows(parent, current_fingerprint = "same")
  mods <- unique(rows2$module[rows2$session_id %in% c("ui_M03_a", "ui_M01_c")])
  expect_true(length(mods) >= 2)

})

test_that("zip of a session contains figures, config_used.yml, methods.md, and log", {
  skip_on_cran()
  parent <- withr::local_tempdir()
  sess <- file.path(parent, "app_data", "sessions", "sess_m03")
  plots <- file.path(sess, "results", "plots", "M03_hotspot", "M03_hotspot")
  dir.create(plots, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(sess, "logs"), recursive = TRUE, showWarnings = FALSE)
  writeLines("png", file.path(plots, "M03_candidate_upset.png"))
  writeLines("Task M03_hotspot completed successfully", file.path(sess, "logs", "run.log"))
  yaml::write_yaml(list(analysis_tasks = list(M03_hotspot = list(enabled = TRUE))), file.path(sess, "results", "config_used.yml"))
  res <- ui_zip_session_result(parent, sess, "M03_hotspot")
  expect_true(isTRUE(res$ok) || dir.exists(res$folder))
  expect_true(file.exists(file.path(res$folder, "config_used.yml")))
  expect_false(file.exists(file.path(res$folder, "reproduce.R")))
  expect_true(file.exists(file.path(res$folder, "methods.md")))
  expect_true(file.exists(file.path(res$folder, "run.log")))
  expect_true(file.exists(file.path(res$folder, "figures", "M03_candidate_upset.png")))
})

test_that("display copies add SVG xmlns/viewBox and optional PNG trim", {
  tmp <- withr::local_tempdir()
  svg <- file.path(tmp, "chrom.svg")
  writeLines('<svg width="100" height="200"><rect width="10" height="10"/></svg>', svg)
  dest <- file.path(tmp, "out.svg")
  got <- ui_prepare_svg_display_copy(svg, dest)
  expect_true(got$ok)
  txt <- paste(readLines(dest), collapse = "\n")
  expect_match(txt, "xmlns")
  expect_match(txt, "viewBox")
  orig <- paste(readLines(svg), collapse = "\n")
  expect_false(grepl("xmlns", orig))
  png <- file.path(tmp, "tiny.png")
  grDevices::png(png, width = 80, height = 80, bg = "white")
  oldpar <- graphics::par(mar = c(1, 1, 1, 1))
  graphics::plot(1:3, 1:3, pch = 16, col = "#1F7A7A", axes = FALSE, xlab = "", ylab = "")
  graphics::par(oldpar)
  grDevices::dev.off()
  pdest <- file.path(tmp, "tiny_disp.png")
  pr <- ui_prepare_png_display_copy(png, pdest)
  expect_true(pr$ok)
  expect_true(file.exists(pdest))
})

test_that("ui_state restore and query keep page/job", {
  expect_equal(cpopvar:::ui_page_from_query(list(page = "result", job = "ui_M03_x"))$job, "ui_M03_x")
  expect_match(cpopvar:::ui_query_string("result", job = "ui_M03_x"), "page=result")
  expect_match(cpopvar:::ui_query_string("result", job = "ui_M03_x"), "job=ui_M03_x")
  expect_equal(cpopvar:::ui_page_for_module("M03"), "hotspots")
  expect_equal(cpopvar:::ui_page_for_module("M01"), "m01")
  g <- ui_question_guide()
  expect_equal(cpopvar:::ui_page_for_module(g$turn_on[[1]]), "m01")
})

test_that("result and recent UI source include U8b pieces", {
  read_frontend <- function(...) {
    p <- file.path("inst", "frontend", ...)
    if (!file.exists(p)) p <- system.file("frontend", ..., package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  recent <- read_frontend("R", "mod_pages.R")
  expect_match(recent, "Recent results")
  expect_match(recent, "ui_recent_run_rows")
  expect_false(grepl("ui_compare_two_runs", recent, fixed = TRUE))
  expect_equal(
    length(gregexpr("Tick runs to download them together", recent, fixed = TRUE)[[1]]),
    1L
  )
  expect_false(grepl("action_hint", recent, fixed = TRUE))
  expect_match(recent, "data-picked-input")
  expect_match(recent, "cpop-run-ck")
  expect_match(recent, "shown_stable")
  expect_false(grepl("compare", recent, ignore.case = TRUE))
  expect_match(recent, "Download selected")
  expect_false(grepl("Export pinned", recent, fixed = TRUE))
  expect_false(grepl("paste0\\(\"ck_\"", recent))
  expect_false(grepl("Coming in the next version", recent, fixed = TRUE))
  js <- read_frontend("www", "app.js")
  expect_match(js, "syncRecentPicked")
  expect_match(js, "cpop-run-ck")
  css <- read_frontend("www", "app.css")
  expect_match(css, "shiny-html-output\\.recalculating")
  expect_match(css, "table\\.cpop-recent")
  res <- read_frontend("R", "mod_run_result.R")
  expect_false(grepl("Pin for export", res, fixed = TRUE))
  expect_match(res, "Download \\(\\.zip\\)")
  expect_match(res, "cpop-canvas")
  expect_match(res, "ui_ensure_display_copies")
  expect_match(res, "Modified")
  expect_match(res, "ui_next_steps")
  help <- read_frontend("R", "mod_help.R")
  expect_false(grepl("ui_page_for_module", help, fixed = TRUE))
  expect_false(file.exists(file.path("inst", "frontend", "R", "mod_export.R")))
  js <- read_frontend("www", "app.js")
  expect_match(js, "scale")
  expect_match(js, "requestFullscreen")
  expect_match(js, "layoutCanvas")
  expect_match(js, "s\\.fit")
  expect_match(js, "naturalWidth")
  expect_match(js, "ResizeObserver")
  expect_match(js, "fullscreenchange")
  css_c <- read_frontend("www", "app.css")
  expect_match(css_c, "object-fit: contain")
  expect_match(css_c, "cpop-canvas-full")
  tools <- read_frontend("R", "mod_tools.R")
  expect_match(tools, "来源结果已过期")
  expect_match(tools, "restore_job")
  prep <- read_frontend("R", "mod_prep.R")
  expect_match(prep, "Apply settings")
  expect_match(prep, "live_values")
  expect_match(prep, "saved_prep")
  app <- read_frontend("app.R")
  expect_match(app, "mod_recent_server\\(\"recent\", navigate, output_dir")
  expect_match(app, "mod_run_card_ui")
  expect_false(grepl("data-page = \"run\"", app, fixed = TRUE))
})

test_that("form from config round-trips M03 hotspot sliders", {
  cfg <- list(analysis_tasks = list(
    filtering = list(parameters = list(thresholds = list(snp = 3, INDEL = 3, complex = 3, mnp = 3))),
    normalization = list(parameters = list(frequency_unit = 1000, rna_aggregation = TRUE)),
    M03_hotspot = list(parameters = list(
      data_scoping = list(target_species = c("a", "b"), target_var_types = "snp"),
      frequency_percentile = 0.75,
      min_species_number = 2
    ))
  ))
  form <- ui_form_from_config(cfg, "M03")
  expect_equal(form$top_pct, 25)
  expect_equal(form$min_species, 2)
  expect_equal(form$var_types, "snp")
})
