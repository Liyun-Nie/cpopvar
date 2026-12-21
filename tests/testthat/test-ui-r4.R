test_that("M01 catalog has 29 files, 8 cores, and valid alt_of links", {
  items <- cpopvar:::ui_catalog_flatten("M01_distribution", "figures")
  files <- vapply(items, function(it) it$file, character(1))
  expect_equal(length(files), 29L)
  expect_equal(length(unique(files)), 29L)
  cores <- Filter(function(it) isTRUE(it$core), items)
  expect_equal(length(cores), 8L)
  expect_equal(
    vapply(cores, function(it) it$code, character(1)),
    c("A2", "A4", "B1", "B5", "B6", "C2", "C6", "C8")
  )
  alts <- Filter(function(it) !is.null(cpopvar:::ui_catalog_alt_of(it)), items)
  expect_equal(length(alts), 21L)
  core_codes <- vapply(cores, function(it) it$code, character(1))
  expect_true(all(vapply(alts, function(it) cpopvar:::ui_catalog_alt_of(it) %in% core_codes, logical(1))))
  expect_true(all(vapply(cores, function(it) nzchar(it$caption %||% ""), logical(1))))
})

test_that("M01 view groups follow the PM core order and labels", {
  items <- cpopvar:::ui_catalog_flatten("M01_distribution", "figures")
  copies <- lapply(items, function(it) {
    list(name = paste0(it$file, ".png"), display = paste0(it$file, ".png"), kind = "png")
  })
  copies <- cpopvar:::ui_catalog_order_copies("M01", copies)
  groups <- cpopvar:::ui_catalog_view_groups("M01", copies)
  expect_equal(length(groups), 8L)
  expect_equal(vapply(groups, function(g) g$core_code, character(1)),
               c("A4", "A2", "B1", "B6", "B5", "C2", "C6", "C8"))
  labels <- function(code) {
    g <- groups[[match(code, vapply(groups, function(x) x$core_code, character(1)))]]
    vapply(g$views, function(v) v$view_label, character(1))
  }
  expect_equal(labels("A2"), c("Box plots", "Density", "Histogram"))
  expect_equal(labels("A4"), "Composition pies")
  expect_equal(labels("B1"), c("SNP + INDEL", "SNP", "INDEL"))
  expect_equal(labels("B5"), c("Coefficients", "Regression"))
  expect_equal(labels("B6"), c("Classes", "Neither zero", "Gene only", "IGS only"))
  expect_equal(
    labels("C2"),
    c("Counts", "S/N ratio", "Scatter", "Counts by region", "S/N by region", "Scatter by region")
  )
  expect_equal(
    labels("C6"),
    c("Summary", "Length histogram", "Mean length", "Shared sets", "Clustering")
  )
  expect_equal(
    labels("C8"),
    c("Ratio", "Counts", "Ratio by region", "Ratio by region (line)", "Counts by region")
  )
  expect_equal(sum(vapply(groups, function(g) length(g$views), integer(1))), 29L)
})

test_that("view groups skip empty cores and default to the first present view", {
  copies <- lapply(c(
    "M01_distribution_region_density.png",
    "M01_distribution_enhanced_pie_matrix.png"
  ), function(nm) list(name = nm, display = nm, kind = "png"))
  copies <- cpopvar:::ui_catalog_order_copies("M01", copies)
  groups <- cpopvar:::ui_catalog_view_groups("M01", copies)
  expect_equal(vapply(groups, function(g) g$core_code, character(1)), c("A4", "A2"))
  a2 <- groups[[2]]
  expect_true(isTRUE(a2$views[[1]]$missing))
  expect_equal(a2$default_idx, 2L)
  expect_equal(a2$views[[2]]$code, "A1")
  expect_false(isTRUE(a2$views[[2]]$missing))
  expect_true(isTRUE(a2$views[[3]]$missing))
  expect_equal(groups[[1]]$display_code, "Figure A1")
  expect_match(a2$display_code, "^Figure A2")
})

test_that("M02-M05 catalog grouping stays one thumbnail per file", {
  copies <- list(
    list(name = "M02_comparative_plot_single_Status.png", display = "a", kind = "png"),
    list(name = "M02_comparative_plot_dual_Life_form_region_type.png", display = "b", kind = "png")
  )
  ordered <- cpopvar:::ui_catalog_order_copies("M02", copies)
  groups <- cpopvar:::ui_catalog_view_groups("M02", ordered)
  expect_equal(length(groups), 2L)
  expect_equal(length(groups[[1]]$views), 1L)
  expect_equal(groups[[1]]$views[[1]]$copy$name, ordered[[1]]$name)
  m03 <- list(list(name = "M03_global_freq_heatmap.png", display = "h", kind = "png"))
  g03 <- cpopvar:::ui_catalog_view_groups("M03", cpopvar:::ui_catalog_order_copies("M03", m03))
  expect_equal(length(g03), 1L)
  expect_equal(g03[[1]]$views[[1]]$copy$name, "M03_global_freq_heatmap.png")
})

test_that("dual-factor subtitle names simple effects of P within S", {
  src_path <- src_tree_file("R", "generate_universal_dual_factor_comparison.R")
  note_path <- src_tree_file("R", "ui_result_display.R")
  single_path <- src_tree_file("R", "generate_universal_single_factor_comparison.R")
  skip_if_no_src(src_path)
  skip_if_no_src(note_path)
  skip_if_no_src(single_path)
  src <- paste(readLines(src_path, warn = FALSE), collapse = "\n")
  expect_match(src, "Simple effects of")
  expect_match(paste(readLines(note_path, warn = FALSE), collapse = "\n"), "interaction is not tested")
  single <- paste(readLines(single_path, warn = FALSE), collapse = "\n")
  expect_false(grepl("main effect:", single, fixed = TRUE))
})
