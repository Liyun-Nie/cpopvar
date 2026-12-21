test_that("prep result tables read P01/P02/P03 summaries and name missing files", {
  sess <- withr::local_tempdir()
  p02 <- file.path(sess, "results", "processed_data", "P02_filtered")
  p01 <- file.path(sess, "results", "processed_data", "P01_preprocessed")
  p03 <- file.path(sess, "results", "processed_data", "P03_normalized")
  dir.create(p02, recursive = TRUE)
  dir.create(p01, recursive = TRUE)
  dir.create(p03, recursive = TRUE)
  utils::write.csv(
    data.frame(species = c("Sp1", "Sp2"), original_variants = c(10, 20), filtered_variants = c(7, 12)),
    file.path(p02, "filtering_species_stats.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(species = "Sp1", LSC = 12, IRa = 3, SSC = 2, IRb = 3),
    file.path(p01, "preprocessing_stats_full_genome.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(species = "Sp1", n_variants = 40, mean_freq = 1.2),
    file.path(p03, "normalization_species_stats.csv"),
    row.names = FALSE
  )
  tabs <- cpopvar:::ui_prep_result_tables(sess, preview_rows = 50L)
  ids <- vapply(tabs, `[[`, character(1), "id")
  expect_equal(ids, c("p01", "p02", "p03"))
  expect_true(all(vapply(tabs, `[[`, logical(1), "exists")))
  expect_equal(tabs[[1]]$filename, "preprocessing_stats_full_genome.csv")
  expect_match(tabs[[1]]$expected, "P01_preprocessed/preprocessing_stats_full_genome.csv", fixed = TRUE)
  expect_equal(tabs[[2]]$filename, "filtering_species_stats.csv")
  expect_equal(nrow(tabs[[2]]$data), 2L)
  expect_match(tabs[[2]]$expected, "P02_filtered/filtering_species_stats.csv", fixed = TRUE)
  expect_equal(tabs[[3]]$filename, "normalization_species_stats.csv")
  summ <- cpopvar:::ui_prep_result_summary(sess)
  expect_true(is.data.frame(summ))
  expect_equal(nrow(summ), 2L)

  empty <- withr::local_tempdir()
  miss <- cpopvar:::ui_prep_result_tables(empty)
  expect_false(any(vapply(miss, `[[`, logical(1), "exists")))
  expect_match(miss[[1]]$missing_message, "preprocessing_stats_full_genome.csv")
  expect_match(miss[[1]]$missing_message, "results/processed_data/P01_preprocessed/")
  expect_match(miss[[2]]$missing_message, "filtering_species_stats.csv")
  expect_match(miss[[3]]$missing_message, "normalization_species_stats.csv")
})

test_that("P01 form and result tables stay bound when hidden", {
  prep <- {
    p <- file.path("inst", "frontend", "R", "mod_prep.R")
    if (!file.exists(p)) p <- system.file("frontend", "R", "mod_prep.R", package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_match(prep, "suspendWhenHidden = FALSE")
  expect_match(prep, "cpop_html_table")
  res <- {
    p <- file.path("inst", "frontend", "R", "mod_run_result.R")
    if (!file.exists(p)) p <- system.file("frontend", "R", "mod_run_result.R", package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_match(res, "ui_prep_result_tables")
  expect_match(res, "ui_prep_other_outputs")
  expect_match(res, "cpop_prep_result_tables_ui")
  expect_match(res, "suspendWhenHidden = FALSE")
  expect_match(res, "dl_prep_")
  expect_match(res, "dl_other_")
  widgets <- {
    p <- file.path("inst", "frontend", "R", "mod_widgets.R")
    if (!file.exists(p)) p <- system.file("frontend", "R", "mod_widgets.R", package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_match(widgets, "Download CSV")
  expect_match(widgets, "Other outputs")
})

test_that("home illustrations follow v5 mockup blocks 1-9", {
  svg <- {
    p <- file.path("inst", "frontend", "R", "mod_home_svg.R")
    if (!file.exists(p)) p <- system.file("frontend", "R", "mod_home_svg.R", package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_match(svg, 'cx="106" cy="36"')
  expect_match(svg, 'cx="290" cy="36"')
  expect_match(svg, 'cx="474" cy="98"')
  expect_match(svg, "IRa")
  expect_match(svg, 'fill="#9DB7E0">Sp3')
  expect_match(svg, "≥ 3 individuals")
  expect_match(svg, 'cy="120" r="5" fill="#C9711E"')
  expect_match(svg, "variants/kb = n / L")
  expect_match(svg, 'fill="#1F7A7A"')
  expect_match(svg, "stroke-dasharray=\"64 150.8\"")
  expect_true(grepl(">***</text>", svg, fixed = TRUE))
  expect_match(svg, "points=\"70,30 70,24 120,24 120,30\"")
  expect_match(svg, 'x1="16" y1="58"')
  expect_match(svg, 'cx="217" cy="90"')
  expect_match(svg, 'fill="#C9B6DD"')
  expect_match(svg, 'cx="200" cy="120" r="3.5" fill="#C9711E"')
  expect_match(svg, ">E</text>")
  expect_match(svg, "Error (blocks)", fixed = TRUE)
  expect_match(svg, ">Warning</text>")
  expect_match(svg, ">Fix</text>")
  expect_match(svg, ">Note</text>")
  expect_false(grepl("错误", svg))
  expect_false(grepl("auto-fix", svg))
  expect_false(grepl("must fix", svg))
})
