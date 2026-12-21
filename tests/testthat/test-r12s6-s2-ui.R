read_fe <- function(...) {
  rel <- file.path(...)
  p <- system.file("frontend", ..., package = "cpopvar")
  if (!nzchar(p) || !file.exists(p)) p <- file.path("inst", "frontend", rel)
  if (!file.exists(p)) p <- file.path("..", "..", "inst", "frontend", rel)
  paste(readLines(p, warn = FALSE), collapse = "\n")
}

test_that("A1: only a job started in this session jumps to its result page", {
  card <- read_fe("R", "mod_run_card.R")
  app <- read_fe("app.R")
  expect_match(card, "isTRUE\\(j\\$fresh\\) && isTRUE\\(cpopvar:::ui_should_jump_to_result", fixed = FALSE)
  # both start paths mark the job as fresh; jobs restored from a link or Recent do not
  expect_equal(lengths(regmatches(app, gregexpr("fresh = TRUE", app, fixed = TRUE))), 2L)
  restored <- regmatches(app, regexpr("current_job\\(list\\(session_id = sid, module = mod,[^\n]*", app))
  expect_false(grepl("fresh", restored))
})

test_that("A2: every QC check has a non-empty 'What to do' text", {
  cat <- cpopvar:::ui_qc_catalog()
  adv <- cpopvar:::ui_qc_advice()
  expect_setequal(names(adv), cat$id)
  expect_true(all(nzchar(adv)))
  expect_true(all(nzchar(cpopvar:::ui_qc_advice_for(cat$id))))
  # W5: says it is usually safe to ignore and names the usual cause
  expect_match(adv[["W5"]], "safe to ignore")
  expect_match(adv[["W5"]], "truncated or duplicated copy")
  # passed checks need no action
  expect_equal(cpopvar:::ui_qc_advice_for(c("W5", "W1"), c("warning", "passed")), c(adv[["W5"]], "Nothing to do."))
  expect_equal(cpopvar:::ui_qc_advice_for("ZZ"), "")
})

test_that("A2: the exported HTML report has a 'what to do' column; the CSV is unchanged", {
  cat <- cpopvar:::ui_qc_catalog()
  chk <- data.frame(
    id = cat$id, label = cat$label, category = cat$category,
    status = ifelse(cat$id == "W5", "warning", "passed"), n = ifelse(cat$id == "W5", 1L, 0L),
    n_unit = cat$n_unit, detail = "detail", edit_distance = FALSE, stringsAsFactors = FALSE
  )
  zipf <- tempfile(fileext = ".zip")
  cpopvar:::ui_qc_write_full_export(list(checks = chk), zipf)
  d <- tempfile("qcx_"); dir.create(d)
  if (is_zip <- tryCatch({ utils::unzip(zipf, exdir = d); TRUE }, error = function(e) FALSE, warning = function(w) FALSE)) {
    html <- list.files(d, pattern = "qc_report\\.html$", recursive = TRUE, full.names = TRUE)
    csv <- list.files(d, pattern = "qc_report\\.csv$", recursive = TRUE, full.names = TRUE)
  } else {
    html <- zipf
    csv <- character()
  }
  txt <- paste(readLines(html[[1]], warn = FALSE), collapse = "\n")
  expect_match(txt, "<th>what to do</th>", fixed = TRUE)
  expect_match(txt, "safe to ignore", fixed = TRUE)
  expect_match(txt, "Nothing to do.", fixed = TRUE)
  if (length(csv)) {
    expect_equal(names(utils::read.csv(csv[[1]], nrows = 1)), names(chk))
  }
})

test_that("A2: the QC counts are filter buttons and the filter lives in the browser", {
  qc <- read_fe("R", "mod_qc_report.R")
  for (k in c("error", "warning", "fix", "note", "passed", "all")) {
    expect_match(qc, sprintf("\"%s\"", k), fixed = TRUE)
  }
  expect_match(qc, "data-qcset", fixed = TRUE)
  expect_match(qc, "cpop-qc-toggle-open", fixed = TRUE)
  expect_match(qc, "What to do: ", fixed = TRUE)
  expect_match(read_fe("app.R"), "data-qcfilter\\W+=\\W+\"issues\"")
  expect_match(read_fe("www", "app.js"), "data-qcfilter", fixed = TRUE)
  expect_match(read_fe("www", "app.css"), "[data-qcfilter=\"warning\"]", fixed = TRUE)
})

test_that("A3: the run text counts analyses and figures separately", {
  m03 <- list(m03_plots = cpopvar:::ui_m03_plot_types())
  expect_equal(cpopvar:::ui_count_form_analyses("M03_hotspot", m03), 7L)
  expect_equal(cpopvar:::ui_count_form_figures("M03_hotspot", m03), 8L)
  expect_equal(cpopvar:::ui_form_work_phrase("M03_hotspot", m03), "7 analyses · 8 figures")
  # untick PCA (2 figures) and enrichment (table only): 5 analyses, 6 figures
  fewer <- list(m03_plots = setdiff(cpopvar:::ui_m03_plot_types(), c("global_pca", "dual_enrichment")))
  expect_equal(cpopvar:::ui_form_work_phrase("M03_hotspot", fewer), "5 analyses · 6 figures")
  # untick everything but enrichment: 1 analysis, no figure
  only_enrich <- list(m03_plots = "dual_enrichment")
  expect_equal(cpopvar:::ui_form_work_phrase("M03_hotspot", only_enrich), "1 analysis · 0 figures")
  # M04: two heatmaps are always drawn
  m04 <- list(m04_plots = cpopvar:::ui_m04_optional_plots())
  expect_equal(cpopvar:::ui_form_work_phrase("M04_igs_hotspot", m04), "5 analyses · 6 figures")
  expect_equal(cpopvar:::ui_count_form_analyses("M04_igs_hotspot", list(m04_plots = character())), 2L)
  # M01 uses the same wording; analyses = ticked cards inside the included parts
  figs <- unlist(cpopvar:::ui_m01_figure_keys(), use.names = FALSE)
  all_on <- list(m01_parts = c("A", "B", "C"), m01_figures = figs)
  no_b <- list(m01_parts = c("A", "C"), m01_figures = figs)
  expect_equal(cpopvar:::ui_form_work_phrase("M01_distribution", all_on), "9 analyses · 29 figures")
  expect_equal(cpopvar:::ui_form_work_phrase("M01_distribution", no_b), "7 analyses · 20 figures")
  src <- read_fe("R", "mod_tools.R")
  expect_false(grepl("draw %s figures", src, fixed = TRUE))
  expect_match(src, "ui_form_work_phrase", fixed = TRUE)
  expect_match(src, "table_only = TRUE", fixed = TRUE)
})

test_that("A4: breadcrumbs list every level from the drive or root down", {
  bc <- cpopvar:::ui_browse_breadcrumbs("E:/Desktop/Project/inputs/annotations")
  expect_equal(bc$label, c("E:", "Desktop", "Project", "inputs", "annotations"))
  expect_equal(bc$path, c("E:/", "E:/Desktop", "E:/Desktop/Project", "E:/Desktop/Project/inputs",
                          "E:/Desktop/Project/inputs/annotations"))
  if (!identical(.Platform$OS.type, "windows")) {
    bu <- cpopvar:::ui_browse_breadcrumbs("/home/user/data")
    expect_equal(bu$label, c("/", "home", "user", "data"))
    expect_equal(bu$path, c("/", "/home", "/home/user", "/home/user/data"))
  }
  expect_equal(nrow(cpopvar:::ui_browse_breadcrumbs(NA)), 0L)
})

test_that("A4: the example paths shown under the file boxes match cpopvar_example_data()", {
  skip_if(is.na(cpopvar:::ui_tutorial_6sp_package_dir()), "example data not available")
  d <- tempfile("a4_"); dir.create(d)
  ex <- cpopvar_example_data(dest = d, quiet = TRUE)
  hints <- cpopvar:::ui_input_path_hints()
  expect_setequal(names(hints), names(ex))
  base <- normalizePath(d, winslash = "/")
  for (nm in names(hints)) {
    expect_equal(sub(paste0(base, "/"), "", ex[[nm]], fixed = TRUE), unname(hints[[nm]]))
  }
  expect_equal(unname(hints[["annotations"]]), "annotations/Annotations4.csv")
})

test_that("A4: the file dialog separates folders from files and shows where you are", {
  fb <- read_fe("R", "mod_file_browser.R")
  expect_match(fb, "paste0(name, \"/\")", fixed = TRUE)         # trailing slash on folders
  expect_match(fb, "icon_dir", fixed = TRUE)
  expect_match(fb, "icon_file", fixed = TRUE)
  expect_match(fb, "fb_crumbs", fixed = TRUE)
  expect_match(fb, "fb_crumb\\b")
  expect_match(fb, "cpop-fb-item\", kind, if (picked) \"sel\"", fixed = TRUE)
  # folders are listed before files
  expect_lt(regexpr("info$dirs$name[[i]]", fb, fixed = TRUE)[[1]], regexpr("info$files$name[[i]]", fb, fixed = TRUE)[[1]])
  dat <- read_fe("R", "mod_data.R")
  expect_match(dat, "Select a file, not a folder. Example: ", fixed = TRUE)
  expect_equal(lengths(regmatches(dat, gregexpr("hint = file_hint\\(", dat))), 6L)
})

test_that("A5: missing optional packages are explained as optional, not as a failure", {
  chk <- cpopvar:::check_plot_conversion_dependencies("png", package_available = function(p) FALSE)
  expect_false(chk$ok)
  expect_false(grepl("cannot start", chk$message, ignore.case = TRUE))
  expect_match(chk$message, "Optional package(s) not installed: magick, pdftools", fixed = TRUE)
  expect_match(chk$message, "written while the figures are drawn", fixed = TRUE)
  expect_match(chk$message, "older runs", fixed = TRUE)
  expect_match(chk$message, "install.packages(c(\"magick\", \"pdftools\"))", fixed = TRUE)
  # all previews already exist: no check, no message, nothing logged above info level
  d <- tempfile("a5_"); dir.create(d)
  file.create(file.path(d, "a.pdf")); Sys.sleep(0.05); file.create(file.path(d, "a.png"))
  cfg <- list(visualization_settings = list(output = list(export_formats = "png")))
  out <- utils::capture.output(res <- convert_plots_for_reporting(d, cfg, package_available = function(p) FALSE))
  expect_true(res$success)
  expect_false(any(grepl("warning|error", out, ignore.case = TRUE)))
})

test_that("A6: the header shows the installed package version", {
  v <- as.character(utils::packageVersion("cpopvar"))
  expect_equal(cpopvar:::ui_app_version_label(), paste0(v, " · local"))
  app <- read_fe("app.R")
  expect_false(grepl("1.0.0 · local", app, fixed = TRUE))
  expect_match(app, "class = \"cpop-ver\", cpopvar:::ui_app_version_label()", fixed = TRUE)
})

test_that("A1: the M04 next-step lands on the M04 tab of the Hotspots page", {
  steps <- cpopvar::ui_next_steps("M03_hotspot")
  m04 <- Filter(function(s) identical(s$htab, "m04"), steps)
  expect_length(m04, 1L)
  expect_equal(m04[[1]]$page, "hotspots")
  app <- read_fe("app.R")
  expect_match(app, "updateRadioButtons(session, \"hotspots-hot_tab\", selected = htab)", fixed = TRUE)
})
