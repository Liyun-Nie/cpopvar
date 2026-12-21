r12_png_cfg <- function(dpi = 100, formats = "png") {
  list(visualization_settings = list(output = list(
    export_formats = formats, png_dpi = dpi, png_bg = "white"
  )))
}

r12_gg_probe <- function() {
  ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_point()
}

r12_png_px <- function(path) {
  b <- readBin(path, "raw", 24L)
  c(w = sum(as.integer(b[17:20]) * 256^(3:0)), h = sum(as.integer(b[21:24]) * 256^(3:0)))
}

test_that("save_plot writes a PNG of width inches x png_dpi for ggplot and grid objects", {
  skip_if_not_installed("ggplot2")
  d <- withr::local_tempdir()
  cfg <- r12_png_cfg(dpi = 100)

  gg <- save_plot(r12_gg_probe(), file.path(d, "gg"), cfg, width = 4, height = 3)
  expect_true(file.exists(gg))
  expect_true(file.exists(file.path(d, "gg.png")))
  expect_equal(unname(r12_png_px(file.path(d, "gg.png"))), c(400, 300))

  # a non-ggplot object (grob) goes through the grid drawing path
  gr <- grid::textGrob("probe")
  save_plot(gr, file.path(d, "grob"), cfg, width = 5, height = 2)
  expect_equal(unname(r12_png_px(file.path(d, "grob.png"))), c(500, 200))

  # export_formats without png: PDF only
  save_plot(r12_gg_probe(), file.path(d, "nopng"), r12_png_cfg(formats = "svg"), width = 4, height = 3)
  expect_true(file.exists(file.path(d, "nopng.pdf")))
  expect_false(file.exists(file.path(d, "nopng.png")))
})

test_that("cpop_ggsave follows the run option and writes a thumbnail inside a session", {
  skip_if_not_installed("ggplot2")
  d <- withr::local_tempdir()
  plots <- file.path(d, "sess", "results", "plots", "M01_distribution")
  dir.create(plots, recursive = TRUE)
  old <- options(cpopvar.png_export = list(dpi = 120, bg = "white"))
  on.exit(options(old), add = TRUE)
  cpopvar:::cpop_ggsave(file.path(plots, "p.pdf"), r12_gg_probe(), width = 5, height = 4)
  expect_equal(unname(r12_png_px(file.path(plots, "p.png"))), c(600, 480))
  thumb <- file.path(d, "sess", "results", "display_copies", "thumbs", "p.png")
  expect_true(file.exists(thumb))
  expect_lt(abs(unname(r12_png_px(thumb)[["w"]]) - 320), 2)
  options(cpopvar.png_export = NULL)
  cpopvar:::cpop_ggsave(file.path(plots, "q.pdf"), r12_gg_probe(), width = 5, height = 4)
  expect_false(file.exists(file.path(plots, "q.png")))
})

test_that("rsvg figures get a PNG at png_dpi and a thumbnail", {
  skip_if_not_installed("rsvg")
  d <- withr::local_tempdir()
  plots <- file.path(d, "sess", "results", "plots", "M05_hotspot_ideogram")
  dir.create(plots, recursive = TRUE)
  svg <- file.path(plots, "m.svg")
  writeLines(paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" width="144" height="72">',
    '<rect x="0" y="0" width="50" height="20" fill="red"/></svg>'
  ), svg)
  pdf <- file.path(plots, "m.pdf")
  rsvg::rsvg_pdf(svg, pdf)
  out <- cpopvar:::cpop_rsvg_png_copy(svg, pdf, list(dpi = 150, bg = "white"))
  expect_equal(unname(r12_png_px(out)[["w"]]), 300) # 144 pt = 2 in
  expect_true(file.exists(file.path(d, "sess", "results", "display_copies", "thumbs", "m.png")))
})

test_that("converter skips PDFs that already have a current PNG without raster packages", {
  d <- withr::local_tempdir()
  writeLines("%PDF", file.path(d, "a.pdf"))
  Sys.sleep(0.05)
  writeBin(raw(8), file.path(d, "a.png"))
  cfg <- r12_png_cfg()
  none <- function(package) FALSE
  res <- convert_plots_for_reporting(d, cfg, package_available = none)
  expect_true(res$success)
  expect_equal(res$total_failed, 0)
  expect_equal(res$total_converted, 0)
  expect_length(res$unconverted_files, 0)
})

test_that("converter without raster packages warns and lists only the PDFs lacking PNG", {
  d <- withr::local_tempdir()
  writeLines("%PDF", file.path(d, "a.pdf"))
  writeLines("%PDF", file.path(d, "b.pdf"))
  Sys.sleep(0.05)
  writeBin(raw(8), file.path(d, "a.png"))
  none <- function(package) FALSE
  log <- utils::capture.output(res <- convert_plots_for_reporting(d, r12_png_cfg(), package_available = none))
  expect_true(res$success)
  expect_equal(basename(res$unconverted_files), "b.pdf")
  expect_setequal(res$missing_packages, c("magick", "pdftools"))
  expect_true(any(grepl("WARNING: .*b\\.pdf", log, ignore.case = TRUE)))
  expect_false(any(grepl("ERROR", log)))
  expect_false(file.exists(file.path(d, "b.png")))
})

test_that("display copies need no image package and write no image file", {
  out <- withr::local_tempdir()
  sess <- file.path(out, "app_data", "sessions", "ui_M01_x")
  plots <- file.path(sess, "results", "plots", "M01_distribution")
  dir.create(plots, recursive = TRUE)
  png_a <- file.path(plots, "M01_distribution_histogram.png")
  png_b <- file.path(plots, "M01_cds_sn_ratio_barplot.png")
  writeBin(raw(8), png_a)
  writeBin(raw(8), png_b)
  td <- file.path(sess, "results", "display_copies", "thumbs")
  dir.create(td, recursive = TRUE)
  writeBin(raw(8), file.path(td, basename(png_b)))
  before <- sort(list.files(sess, recursive = TRUE))
  copies <- ui_ensure_display_copies(sess, "M01")
  expect_equal(sort(list.files(sess, recursive = TRUE)), before)
  by <- stats::setNames(copies, vapply(copies, function(x) x$name, character(1)))
  expect_equal(normalizePath(by[[basename(png_a)]]$display), normalizePath(png_a))
  expect_equal(normalizePath(by[[basename(png_a)]]$thumb), normalizePath(png_a))
  expect_true(by[[basename(png_a)]]$thumb_is_source)
  expect_equal(normalizePath(by[[basename(png_b)]]$thumb), normalizePath(file.path(td, basename(png_b))))
  expect_false(by[[basename(png_b)]]$thumb_is_source)
})

test_that("the main figure path does not use ggpubr, magick or pdftools in R or the UI", {
  root <- testthat::test_path("..", "..")
  skip_if_not(dir.exists(file.path(root, "R")), "package sources not available")
  r_files <- list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE)
  scan <- function(files, pat) {
    unlist(lapply(files, function(f) {
      src <- readLines(f, warn = FALSE, encoding = "UTF-8")
      src <- src[!grepl("^\\s*#", src)]
      if (any(grepl(pat, src))) basename(f) else NULL
    }))
  }
  expect_length(scan(r_files, "ggpubr::"), 0)
  ui_files <- c(
    r_files[grepl("^ui_", basename(r_files))],
    file.path(root, "R", "summary_figure.R"),
    list.files(file.path(root, "inst", "frontend"), pattern = "\\.R$", recursive = TRUE, full.names = TRUE)
  )
  expect_length(scan(ui_files, "magick::|pdftools::"), 0)
})
test_that("a pheatmap PDF gets a PNG and a thumbnail drawn from its gtable", {
  skip_if_not_installed("pheatmap")
  skip_if_not_installed("png")
  d <- tempfile("hm"); on.exit(unlink(d, recursive = TRUE), add = TRUE)
  pdf_path <- file.path(d, "results", "plots", "M04", "h.pdf")
  dir.create(dirname(pdf_path), recursive = TRUE)
  m <- matrix(seq_len(60) / 60, 12, 5, dimnames = list(paste0("r", 1:12), paste0("s", 1:5)))
  p <- pheatmap::pheatmap(m, filename = pdf_path, width = 6, height = 5, silent = TRUE)
  cpop_save_png_copy(pdf_path, 6, 5, png = list(dpi = 100, bg = "white"), draw = function() {
    grid::grid.newpage()
    grid::grid.draw(p$gtable)
  })
  expect_equal(dim(png::readPNG(sub("pdf$", "png", pdf_path)))[2], 600L)
  expect_true(file.exists(file.path(d, "results", "display_copies", "thumbs", "h.png")))
  src_file <- src_tree_file("R", "generate_global_frequency_heatmap.R")
  skip_if_no_src(src_file)
  src <- paste(readLines(src_file, warn = FALSE), collapse = "\n")
  expect_match(src, "cpop_save_png_copy", fixed = TRUE)
})