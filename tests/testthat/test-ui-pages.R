test_that("page ids and query aliases resolve", {
  expect_equal(cpopvar:::ui_normalize_page("m03"), "hotspots")
  expect_equal(cpopvar:::ui_normalize_page("settings"), "prefs")
  expect_equal(cpopvar:::ui_normalize_page("Data"), "input")
  expect_equal(cpopvar:::ui_normalize_page(NULL), "home")
  expect_equal(cpopvar:::ui_normalize_page("analysis"), "home")
  expect_equal(cpopvar:::ui_normalize_page("tune"), "home")
  expect_equal(cpopvar:::ui_normalize_page("workbench"), "home")
  q <- cpopvar:::ui_page_from_query(list(page = "m04"))
  expect_equal(q$page, "hotspots")
  expect_equal(q$tab, "m04")
  q2 <- cpopvar:::ui_page_from_query(list(job = "ui_M03_1"))
  expect_equal(q2$page, "result")
  expect_equal(q2$job, "ui_M03_1")
  expect_match(cpopvar:::ui_query_string("m01"), "page=m01")
})

test_that("Home UI has layered bands and no run-status wording", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  home_path <- system.file("frontend", "R", "mod_home.R", package = "cpopvar")
  if (!nzchar(home_path) || !file.exists(home_path)) {
    home_path <- file.path("inst", "frontend", "R", "mod_home.R")
  }
  src <- paste(readLines(home_path, warn = FALSE), collapse = "\n")
  expect_match(src, "Input data and curation")
  expect_match(src, "Preprocessing")
  expect_match(src, "hloro")
  expect_match(src, "last genome")
  expect_match(src, "ulation")
  expect_match(src, "iation")
  expect_false(grepl("last run", src, ignore.case = TRUE))
  expect_false(grepl("needs re-run", src, ignore.case = TRUE))
  expect_false(grepl("Potential applications", src, fixed = TRUE))
  css_path <- system.file("frontend", "www", "app.css", package = "cpopvar")
  if (!nzchar(css_path) || !file.exists(css_path)) {
    css_path <- file.path("inst", "frontend", "www", "app.css")
  }
  css <- paste(readLines(css_path, warn = FALSE), collapse = "\n")
  expect_match(css, "--cpop-primary: #1F7A7A")
  expect_match(css, "\\.recalculating")
  expect_match(css, "opacity: 1 !important")
  expect_false(grepl("box-shadow: 0", css))
  app_path <- system.file("frontend", "app.R", package = "cpopvar")
  if (!nzchar(app_path) || !file.exists(app_path)) {
    app_path <- file.path("inst", "frontend", "app.R")
  }
  app <- paste(readLines(app_path, warn = FALSE), collapse = "\n")
  expect_match(app, "nav_home")
  expect_match(app, "ui_navigate_page")
  expect_match(app, "nav_prefs")
  expect_match(app, "nav_recent")
  expect_false(grepl("cpop-legacy-analysis", app, fixed = TRUE))
  expect_false(grepl("nav_analysis", app))
  expect_equal(cpopvar:::ui_page_from_query(list(page = "analysis"))$page, "home")
})

read_frontend <- function(...) {
  rel <- file.path(...)
  p <- system.file("frontend", ..., package = "cpopvar")
  if (!nzchar(p) || !file.exists(p)) {
    p <- file.path("inst", "frontend", rel)
  }
  if (!file.exists(p)) {
    p <- file.path("..", "..", "inst", "frontend", rel)
  }
  paste(readLines(p, warn = FALSE), collapse = "\n")
}

test_that("QC report Next is disabled until a passing check", {
  qc <- read_frontend("R", "mod_qc_report.R")
  expect_match(qc, "disabled = TRUE")
  expect_match(qc, "dl_err_")
  expect_match(qc, "F4 / F5 / W2 apply separately")
  expect_match(qc, "ui_qc_error_table")
  expect_match(qc, "withProgress")
  expect_match(qc, "cpop-qc-verdict")
  expect_match(qc, "warnings")
  expect_match(qc, "F1")
  expect_match(qc, "apply_")
  data <- read_frontend("R", "mod_data.R")
  expect_match(data, "Quality check report")
  expect_false(grepl("Help › Quality check", data, fixed = TRUE))
  expect_false(grepl("Quality check — what cpopvar will check", data, fixed = TRUE))
  help <- read_frontend("R", "mod_help.R")
  expect_match(help, "Which tool answers which question")
  expect_match(help, "Input formats")
  expect_match(help, "help-input-formats")
  expect_match(help, "Merged variant table")
  expect_match(help, "help_input_format_table\\(\"main_data\"\\)")
  expect_match(help, "help_input_format_table\\(\"annotations\"\\)")
  expect_false(grepl("variant_type", help, fixed = TRUE))
  expect_false(grepl("var_location", help, fixed = TRUE))
  expect_match(help, "Example data")
  expect_match(help, "Where results are saved")
  expect_false(grepl("help-qc", help, fixed = TRUE))
  expect_false(grepl("Manuscript section", help, fixed = TRUE))
  css <- read_frontend("www", "app.css")
  expect_match(css, "cpop-dot.review")
})

test_that("figure cards include inline SVG thumbs", {
  skip_if_not_installed("shiny")
  src <- read_frontend("R", "mod_widgets.R")
  expect_match(src, "cpop_fig_thumb")
  expect_match(src, "<svg")
  tools <- read_frontend("R", "mod_tools.R")
  expect_match(tools, "cpop_fig_thumb\\(thumb\\)")
  expect_match(tools, "cpop_selected_species")
  expect_match(tools, "cpop-fig-top")
  run <- read_frontend("R", "mod_run_result.R")
  expect_match(run, "Completed")
  expect_match(run, "Failed")
  expect_match(run, "cpop-job-meta")
  expect_match(run, "finished")
  expect_match(run, "cpop-canvas-media")
  expect_match(run, "fail_box")
  expect_false(grepl("mod_run_ui", run, fixed = TRUE))
  expect_match(run, "not found")
  expect_match(run, "ui_hide_abs_paths")
  expect_match(run, "kn\\$label")
  css2 <- read_frontend("www", "app.css")
  expect_match(css2, "cpop-qc-verdict")
  expect_match(css2, "pointer-events: none")
  expect_match(css2, "object-fit: contain")
  expect_match(css2, "overflow-x: hidden")
})

test_that("result meta line drops empty elapsed without doubled dots", {
  expect_equal(
    cpopvar:::ui_join_dot_bits("Completed", "from preprocessing x", "finished 14:07 · ", "6 species"),
    "Completed · from preprocessing x · finished 14:07 · 6 species"
  )
  expect_equal(cpopvar:::ui_join_dot_bits("finished 14:07", ""), "finished 14:07")
  expect_false(grepl("· ·", cpopvar:::ui_join_dot_bits("finished 14:07 · ", ""), fixed = TRUE))
})

test_that("Preferences UI drops P03 inputs and analysis forms exist", {
  settings <- file.path("inst", "frontend", "R", "mod_settings.R")
  if (!file.exists(settings)) {
    settings <- system.file("frontend", "R", "mod_settings.R", package = "cpopvar")
  }
  src <- paste(readLines(settings, warn = FALSE), collapse = "\n")
  expect_false(grepl("inputId.*frequency_unit|ns\\(\"frequency_unit\"\\)", src))
  expect_false(grepl("ns\\(\"rna_aggregation\"\\)", src))
  expect_false(grepl("png_preview", src, fixed = TRUE))
  expect_match(src, "Group colours")
  expect_false(grepl("Figure theme", src, fixed = TRUE))
  expect_match(src, "Base font size")
  expect_match(src, "Heatmap & density colours")
  expect_match(src, "Missing values are always grey")
  expect_match(src, "type = \"color\"")
  expect_match(src, "Applies to runs started after saving")
  tools <- file.path("inst", "frontend", "R", "mod_tools.R")
  if (!file.exists(tools)) {
    tools <- system.file("frontend", "R", "mod_tools.R", package = "cpopvar")
  }
  tsrc <- paste(readLines(tools, warn = FALSE), collapse = "\n")
  expect_match(tsrc, "selectizeInput")
  expect_match(tsrc, "m02_mode")
  expect_match(tsrc, "hotspot_sources")
  expect_match(tsrc, "Download config")
  prep <- file.path("inst", "frontend", "R", "mod_prep.R")
  if (!file.exists(prep)) {
    prep <- system.file("frontend", "R", "mod_prep.R", package = "cpopvar")
  }
  psrc <- paste(readLines(prep, warn = FALSE), collapse = "\n")
  expect_match(psrc, "thr_snp")
  expect_match(psrc, "thr_complex")
  expect_match(psrc, "freq_unit")
  expect_match(psrc, "ui_prep_summary_text")
})

test_that("preprocessing button summary lists four thresholds and omits a zero species count", {
  same <- cpopvar:::ui_prep_summary_text(
    list(thr_snp = 3, thr_indel = 3, thr_complex = 3, thr_mnp = 3, frequency_unit = 1000),
    n_species = 6
  )
  expect_match(same, "for 6 species", fixed = TRUE)
  expect_match(same, "≥3 individuals", fixed = TRUE)
  expect_false(grepl("0 species", same, fixed = TRUE))
  expect_match(same, "per kb", fixed = TRUE)
  missing_sp <- cpopvar:::ui_prep_summary_text(
    list(thr_snp = 3, thr_indel = 3, thr_complex = 3, thr_mnp = 3, frequency_unit = 100),
    n_species = 0
  )
  expect_false(grepl("0 species", missing_sp, fixed = TRUE))
  expect_match(missing_sp, "per 100 bp", fixed = TRUE)
  mixed <- cpopvar:::ui_prep_summary_text(
    list(thr_snp = 3, thr_indel = 4, thr_complex = 5, thr_mnp = 2, frequency_unit = 10000),
    n_species = NA
  )
  expect_match(mixed, "≥3 (SNP)", fixed = TRUE)
  expect_match(mixed, "≥4 (INDEL)", fixed = TRUE)
  expect_match(mixed, "≥5 (complex)", fixed = TRUE)
  expect_match(mixed, "≥2 (MNP)", fixed = TRUE)
  expect_match(mixed, "per 10 kb", fixed = TRUE)
})

test_that("M01 form defaults write min_sites 1 and drop unticked plots", {
  syn <- cpopvar:::ui_synthetic_dir()
  files <- list(
    main_data = file.path(syn, "main_data.csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv")
  )
  built <- cpopvar:::ui_form_to_config(
    "M01", files,
    list(
      species = "Demo_alpha",
      var_types = c("snp", "INDEL"),
      region_types = c("CDS", "IGS"),
      m01_parts = c("A", "C"),
      m01_figures = c("region_density", "histogram"),
      min_sites_per_gene = 1,
      min_pairs_per_species = 1
    ),
    prep = list(thr_snp = 3, thr_indel = 3, thr_complex = 3, thr_mnp = 3),
    settings = cpopvar:::ui_settings_defaults()
  )
  p <- unclass(built$config)$analysis_tasks$M01_distribution$parameters
  expect_equal(p$sequence_variants$cds_snp_annotation$min_sites_per_gene, 1)
  expect_equal(p$plot_types, c("region_density", "histogram"))
  expect_false(isTRUE(p$structural_relational$chromosome_distribution$enabled))
})
