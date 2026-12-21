test_that("M01 figure catalog covers the 23 display-copy stems in analysis order", {
  cat <- cpopvar:::ui_load_figure_catalog()
  figs <- unlist(lapply(cat$M01_distribution$sections, function(s) {
    vapply(s$figures %||% list(), function(it) it$file, character(1))
  }), use.names = FALSE)
  expect_true(length(figs) >= 23)
  copies <- lapply(c(
    "M01_distribution_region_density.png",
    "M01_distribution_region_boxplot_composite.png",
    "M01_distribution_histogram.png",
    "M01_distribution_enhanced_pie_matrix.png",
    "M01_distribution_snp_vs_indel.png",
    "M01_zero_distribution.png",
    "M01_site_type_composition.png"
  ), function(nm) list(name = nm, display = nm, kind = "png"))
  ordered <- cpopvar:::ui_catalog_order_copies("M01", copies)
  expect_equal(ordered[[1]]$code, "A1")
  expect_equal(ordered[[1]]$title, "Density by region")
  expect_equal(ordered[[5]]$section_id, "B")
  expect_true(any(vapply(ordered, function(x) identical(x$code, "C2"), logical(1))))
})

test_that("unknown figures land in Other", {
  copies <- list(list(name = "M01_mystery_plot.png", display = "x", kind = "png"))
  ordered <- cpopvar:::ui_catalog_order_copies("M01", copies)
  expect_equal(ordered[[1]]$section_id, "other")
  expect_match(ordered[[1]]$code, "^O")
})

test_that("table preview reads only the requested number of rows", {
  path <- tempfile(fileext = ".csv")
  on.exit(unlink(path), add = TRUE)
  write.csv(data.frame(a = 1:20, b = 21:40), path, row.names = FALSE)
  prev <- cpopvar:::ui_preview_csv_head(path, n = 5)
  expect_true(prev$ok)
  expect_equal(prev$n_shown, 5)
  expect_true(prev$truncated)
  expect_equal(nrow(prev$data), 5)
})
