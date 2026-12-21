r12_dual_data <- function(shift = 4) {
  set.seed(11)
  sp <- paste0("sp", 1:6)
  grid <- expand.grid(
    rep = 1:12,
    region_type = c("CDS", "IGS", "intron"),
    genome_region = c("LSC", "SSC"),
    stringsAsFactors = FALSE
  )
  base <- ifelse(grid$region_type == "IGS", 1 + shift, 1)
  data.frame(
    species = sp[(grid$rep - 1L) %% 6L + 1L],
    region_type = grid$region_type,
    genome_region = grid$genome_region,
    frequency_per_kb = abs(base + stats::rnorm(nrow(grid), sd = 0.3)) + 0.01,
    stringsAsFactors = FALSE
  )
}

r12_layer_geoms <- function(p) {
  vapply(p$layers, function(l) class(l$geom)[1], character(1))
}

test_that("m02_bracket_layers draws segments and stars with ggplot2 only", {
  layers <- cpopvar:::m02_bracket_layers(
    xmin = c(1, 2), xmax = c(3, 3), y = c(10, 11.2), label = c("*", "***"),
    colour = c("red", "blue"), tip_length = 0.5
  )
  expect_length(layers, 2L)
  expect_s3_class(layers[[1]]$geom, "GeomSegment")
  expect_s3_class(layers[[2]]$geom, "GeomText")
  seg <- layers[[1]]$data
  expect_equal(nrow(seg), 6L)
  expect_equal(seg$x, c(1, 2, 1, 2, 3, 3))
  expect_equal(seg$xend, c(3, 3, 1, 2, 3, 3))
  expect_equal(seg$yend, c(10, 11.2, 9.5, 10.7, 9.5, 10.7))
  txt <- layers[[2]]$data
  expect_equal(txt$x, c(2, 2.5))
  expect_equal(txt$label, c("*", "***"))
  expect_equal(layers[[2]]$aes_params$colour, c("red", "blue"))
  expect_equal(cpopvar:::m02_bracket_layers(numeric(), numeric(), numeric(), character()), list())

  p <- ggplot2::ggplot(data.frame(g = factor(c("A", "B", "C")), v = 1:3), ggplot2::aes(g, v)) +
    ggplot2::geom_point() + layers
  b <- ggplot2::ggplot_build(p)
  expect_equal(nrow(b$data[[2]]), 6L)
  expect_equal(as.numeric(b$data[[3]]$x), c(2, 2.5))
})

test_that("single-factor bracket spec maps groups to axis positions and stars", {
  rows <- data.frame(
    group1 = c("LSC", "IRA", "LSC"),
    group2 = c("IRA", "SSC", "SSC"),
    p_adj = c(0.0004, 0.026, 0.4),
    stringsAsFactors = FALSE
  )
  spec <- cpopvar:::m02_posthoc_bracket_spec(rows, y_max = 10, alpha = 0.05, x_levels = c("LSC", "IRA", "SSC"))
  expect_equal(spec$data$xmin, c(1, 2))
  expect_equal(spec$data$xmax, c(2, 3))
  expect_equal(spec$data$p.signif, c("***", "*"))
  expect_equal(spec$data$y.position, c(10.5, 10.5 + 1.2))
  none <- cpopvar:::m02_posthoc_bracket_spec(rows[3, ], y_max = 10, alpha = 0.05, x_levels = c("LSC", "IRA", "SSC"))
  expect_null(none$data)
  expect_equal(none$n_sig, 0L)
})

test_that("dual-factor bracket spec keeps within-level pairs, colours and tiers", {
  pairs <- data.frame(
    fixed_level = c("LSC", "LSC", "SSC", "SSC"),
    level1 = c("CDS", "CDS", "CDS", "IGS"),
    level2 = c("IGS", "intron", "IGS", "intron"),
    p_adj = c(0.001, 0.2, 0.004, 0.03),
    stringsAsFactors = FALSE
  )
  spec <- cpopvar:::m02_simple_effect_brackets(
    pairs, c("LSC", "SSC"), c("CDS", "IGS", "intron"),
    c(LSC = "navy", SSC = "darkgreen"), y_max = 10
  )
  d <- spec$data
  expect_equal(nrow(d), 3L)
  expect_equal(d$fixed_level, c("LSC", "SSC", "SSC"))
  expect_equal(d$colour, c("navy", "darkgreen", "darkgreen"))
  expect_equal(d$xmin, c(1 - 0.2, 1 + 0.2, 2 + 0.2))
  expect_equal(d$xmax, c(2 - 0.2, 2 + 0.2, 3 + 0.2))
  expect_equal(d$p.signif, c("**", "**", "*"))
  expect_false(any(duplicated(d$y.position)))
  none <- cpopvar:::m02_simple_effect_brackets(
    pairs[2, ], c("LSC", "SSC"), c("CDS", "IGS", "intron"), NULL, y_max = 10
  )
  expect_null(none$data)
})

test_that("dual-factor plot draws brackets without annotation failures", {
  df <- r12_dual_data(shift = 4)
  out <- NULL
  log <- utils::capture.output(
    out <- cpopvar:::generate_universal_dual_factor_comparison(df, "region_type", "genome_region", config = list())
  )
  expect_false(any(grepl("Plot annotation failed", log, fixed = TRUE)))
  geoms <- r12_layer_geoms(out$plot)
  expect_true("GeomSegment" %in% geoms)
  expect_true("GeomText" %in% geoms)
  b <- ggplot2::ggplot_build(out$plot)
  seg <- b$data[[which(geoms == "GeomSegment")[1]]]
  expect_true(nrow(seg) >= 3L)
  pt <- out$plot$layers[[which(geoms == "GeomPoint")[1]]]
  expect_equal(pt$position$seed, 1)
  expect_false(is.null(out$plot$scales$get_scales("y")))
})

test_that("plots without significant pairs get no brackets and no extra headroom", {
  df <- r12_dual_data(shift = 0)
  df$frequency_per_kb <- 1 + (seq_len(nrow(df)) %% 5) / 10
  out <- NULL
  log <- utils::capture.output(
    out <- cpopvar:::generate_universal_dual_factor_comparison(df, "region_type", "genome_region", config = list())
  )
  expect_false(any(grepl("Plot annotation failed", log, fixed = TRUE)))
  geoms <- r12_layer_geoms(out$plot)
  expect_false(any(c("GeomSegment", "GeomText") %in% geoms))
  expect_null(out$plot$scales$get_scales("y"))

  single <- NULL
  log2 <- utils::capture.output(
    single <- cpopvar:::generate_universal_single_factor_comparison(df, "genome_region", config = list())
  )
  expect_false(any(grepl("Plot annotation failed", log2, fixed = TRUE)))
  g1 <- r12_layer_geoms(single$plot)
  expect_false(any(c("GeomSegment", "GeomText") %in% g1))
  expect_null(single$plot$scales$get_scales("y"))
  pt <- single$plot$layers[[which(g1 == "GeomPoint")[1]]]
  expect_equal(pt$position$seed, 1)
})

test_that("single-factor plot draws brackets for significant post-hoc pairs", {
  df <- r12_dual_data(shift = 4)
  single <- NULL
  log <- utils::capture.output(
    single <- cpopvar:::generate_universal_single_factor_comparison(df, "region_type", config = list())
  )
  expect_false(any(grepl("Plot annotation failed", log, fixed = TRUE)))
  geoms <- r12_layer_geoms(single$plot)
  expect_true(all(c("GeomSegment", "GeomText") %in% geoms))
  b <- ggplot2::ggplot_build(single$plot)
  labs <- b$data[[which(geoms == "GeomText")[1]]]$label
  expect_true(all(labs %in% c("*", "**", "***")))
})

test_that("dual-factor legend explains bracket scope and stars", {
  tests <- data.frame(test_method = "Kruskal-Wallis", n_groups = 3L, secondary_level = c("LSC", "SSC"),
                      stringsAsFactors = FALSE)
  ph <- data.frame(method = "Dunn", fixed_level = "LSC", stringsAsFactors = FALSE)
  txt <- cpopvar:::ui_m02_legend_from_tables(tests, ph, dual = TRUE)
  expect_match(txt, "Brackets mark only pairs that differ significantly within one level", fixed = TRUE)
  expect_match(txt, "bracket colour = that level", fixed = TRUE)
  expect_match(txt, "* p (BH) < 0.05, ** < 0.01, *** < 0.001", fixed = TRUE)
  cat <- cpopvar:::ui_load_figure_catalog()
  expect_match(cat$M02_comparative$legend_note, "No phylogenetic correction is applied", fixed = TRUE)
  expect_match(cat$M02_comparative$legend_note, "Brackets join significantly different pairs", fixed = TRUE)
})

test_that("R sources no longer call ggpubr", {
  rdir <- testthat::test_path("..", "..", "R")
  if (!dir.exists(rdir)) {
    skip("package R sources not available")
  }
  files <- list.files(rdir, pattern = "[.]R$", full.names = TRUE)
  hits <- unlist(lapply(files, function(f) {
    l <- readLines(f, warn = FALSE)
    if (any(grepl("ggpubr::", l, fixed = TRUE))) basename(f) else NULL
  }))
  expect_equal(hits, NULL)
})
