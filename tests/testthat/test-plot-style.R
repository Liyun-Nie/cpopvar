test_that("semantic class colours are fixed and groups follow the palette", {
  expected <- c(
    CDS = "#D55E00", IGS = "#0072B2", intron = "#009E73", RNA = "#CC79A7",
    SNP = "#E69F00", INDEL = "#56B4E9", MNP = "#882255", complex = "#999933",
    LSC = "#332288", IR = "#DDCC77", SSC = "#44AA99"
  )
  npg <- cpopvar:::cpop_style(list(visualization_settings = list(palette = "npg")))
  jco <- cpopvar:::cpop_style(list(visualization_settings = list(palette = "jco")))
  keys <- names(expected)
  expect_equal(unname(npg$class[keys]), unname(expected))
  expect_equal(unname(jco$class[keys]), unname(expected))
  expect_equal(length(unique(unname(expected))), length(expected))
  expect_equal(npg$seq(), jco$seq())
  expect_false(identical(npg$groups(c("a", "b", "c")), jco$groups(c("a", "b", "c"))))
  expect_equal(unname(npg$class[["CDS"]]), cpopvar:::cpop_class_color(npg, "cds"))
  expect_equal(unname(npg$class[["IGS"]]), cpopvar:::cpop_class_color(npg, "intergenic"))
  expect_equal(unname(npg$class[["IGS"]]), cpopvar:::cpop_class_color(npg, "poIGS"))
  expect_equal(unname(npg$class[["SNP"]]), cpopvar:::cpop_class_color(npg, "snp"))
  expect_equal(unname(npg$class[["IRa"]]), unname(npg$class[["IRb"]]))
  many <- npg$groups(paste0("g", seq_len(length(npg$qual) + 3L)))
  expect_equal(length(unique(unname(many))), length(many))
})

test_that("ggplot fills follow cpop_style for npg vs jco", {
  skip_if_not_installed("ggplot2")
  make_cfg <- function(pal) {
    list(visualization_settings = list(palette = pal, theme = "classic", base_size = 11))
  }
  pie_df <- data.frame(
    region = factor(c("CDS", "IGS", "intron")),
    n = c(3, 2, 1),
    stringsAsFactors = FALSE
  )
  box_df <- data.frame(
    region = factor(rep(c("CDS", "IGS"), each = 4)),
    y = c(1, 2, 3, 4, 2, 3, 4, 5)
  )
  m02_df <- data.frame(
    grp = factor(rep(c("A", "B"), each = 5)),
    y = rnorm(10, mean = 1)
  )
  fill_from <- function(p) {
    b <- ggplot2::ggplot_build(p)
    cols <- unique(unlist(lapply(b$data, function(d) {
      c(as.character(d$fill), as.character(d$colour))
    })))
    cols[grepl("^#", cols) | cols %in% grDevices::colours()]
  }
  pie <- function(cfg) {
    st <- cpopvar:::cpop_style(cfg)
    ggplot2::ggplot(pie_df, ggplot2::aes(x = "", y = n, fill = region)) +
      ggplot2::geom_col() +
      ggplot2::scale_fill_manual(values = cpopvar:::cpop_colors_for_levels(st, pie_df$region)) +
      cpopvar:::cpop_plot_theme(cfg)
  }
  box <- function(cfg) {
    st <- cpopvar:::cpop_style(cfg)
    ggplot2::ggplot(box_df, ggplot2::aes(x = region, y = y, fill = region)) +
      ggplot2::geom_boxplot() +
      ggplot2::scale_fill_manual(values = cpopvar:::cpop_colors_for_levels(st, box_df$region)) +
      cpopvar:::cpop_plot_theme(cfg)
  }
  m02 <- function(cfg) {
    st <- cpopvar:::cpop_style(cfg)
    ggplot2::ggplot(m02_df, ggplot2::aes(x = grp, y = y, fill = grp)) +
      ggplot2::geom_boxplot() +
      ggplot2::scale_fill_manual(values = st$groups(levels(m02_df$grp))) +
      cpopvar:::cpop_plot_theme(cfg)
  }
  npg <- make_cfg("npg")
  jco <- make_cfg("jco")
  expect_identical(fill_from(pie(npg)), fill_from(pie(jco)))
  expect_identical(fill_from(box(npg)), fill_from(box(jco)))
  expect_false(identical(fill_from(m02(npg)), fill_from(m02(jco))))
  st <- cpopvar:::cpop_style(npg)
  built <- ggplot2::ggplot_build(pie(npg))
  fills <- unique(as.character(built$data[[1]]$fill))
  expect_true(st$class[["CDS"]] %in% fills)
  hm <- get_color_palette(npg, "global_heatmap")
  expect_equal(hm$gradient, st$seq())
  hm_j <- get_color_palette(jco, "global_heatmap")
  expect_identical(hm$gradient, hm_j$gradient)
  npg_gr <- get_color_palette(npg, "genome_region", c("LSC", "SSC"))
  jco_gr <- get_color_palette(jco, "genome_region", c("LSC", "SSC"))
  expect_identical(npg_gr, jco_gr)
  npg_phy <- get_color_palette(npg, "Phylogeny", c("A", "B"))
  jco_phy <- get_color_palette(jco, "Phylogeny", c("A", "B"))
  expect_false(identical(unname(npg_phy), unname(jco_phy)))
})

test_that("class colours are disjoint across concepts and never fall back to rank 1", {
  for (pal in c("npg", "jco")) {
    st <- cpopvar:::cpop_style(list(visualization_settings = list(palette = pal)))
    region <- vapply(c("CDS", "IGS", "intron", "RNA"), function(k) cpopvar:::cpop_class_color(st, k), character(1))
    vtype <- vapply(c("SNP", "INDEL", "MNP", "complex"), function(k) cpopvar:::cpop_class_color(st, k), character(1))
    expect_equal(length(unique(region)), 4L, info = pal)
    expect_equal(length(unique(vtype)), 4L, info = pal)
    expect_length(intersect(region, vtype), 0L)
    expect_false(identical(cpopvar:::cpop_class_color(st, "RNA"), cpopvar:::cpop_class_color(st, "CDS")))
    expect_equal(cpopvar:::cpop_class_color(st, "tRNA"), cpopvar:::cpop_class_color(st, "RNA"))
    expect_equal(cpopvar:::cpop_class_color(st, "nonsynonymous"), cpopvar:::cpop_class_color(st, "CDS"))
    expect_equal(cpopvar:::cpop_class_color(st, "gene_only"), cpopvar:::cpop_class_color(st, "CDS"))
    expect_equal(cpopvar:::cpop_class_color(st, "poiGS_only"), cpopvar:::cpop_class_color(st, "IGS"))
    lv <- cpopvar:::cpop_colors_for_levels(st, c("CDS", "unknown_a", "unknown_b"))
    expect_equal(length(unique(unname(lv))), 3L)
    expect_false(unname(st$class[["CDS"]]) %in% unname(lv[c("unknown_a", "unknown_b")]))
    gr <- get_color_palette(list(visualization_settings = list(palette = pal)), "genome_region")
    expect_true(all(c("LSC", "SSC", "IRA", "IRB") %in% names(gr)))
    expect_equal(unname(gr[["IRA"]]), unname(gr[["IRB"]]))
    expect_equal(st$seq()[[1]], "white")
    expect_equal(st$seq(), c("white", "#7FB8D8", "#0072B2"))
    expect_equal(st$seq(point = TRUE), c("#7FB8D8", "#0072B2"))
  }
})

test_that("custom gradients, missing colour, and collision fallback", {
  custom <- list(visualization_settings = list(
    palette = "npg",
    gradient_low = "#FFF5B1",
    gradient_mid = "#FF7F00",
    gradient_high = "#8B0000",
    diverging_low = "#0072B2",
    diverging_mid = "white",
    diverging_high = "#D55E00"
  ))
  st <- cpopvar:::cpop_style(custom)
  expect_equal(st$seq(), c("#FFF5B1", "#FF7F00", "#8B0000"))
  expect_equal(st$seq(point = TRUE), c("#FF7F00", "#8B0000"))
  hm <- get_color_palette(custom, "global_heatmap")
  expect_equal(hm$gradient[[1]], "#FFF5B1")
  expect_equal(hm$gradient[[2]], "#FF7F00")
  expect_equal(hm$gradient[[length(hm$gradient)]], "#8B0000")
  expect_equal(st$neutral$missing, "grey75")
  close_cfg <- list(visualization_settings = list(
    gradient_low = "grey70",
    gradient_mid = "#7FB8D8",
    gradient_high = "#0072B2"
  ))
  st_close <- cpopvar:::cpop_style(close_cfg)
  expect_equal(st_close$seq(), c("white", "#7FB8D8", "#0072B2"))
  expect_true(cpopvar:::cpop_colors_too_close_to_missing("grey70"))
  expect_false(cpopvar:::cpop_colors_too_close_to_missing("#0072B2"))
})

test_that("heatmap na_col stays grey75 even when old configs set na_color", {
  skip_if_not_installed("pheatmap")
  out_dir <- withr::local_tempdir()
  withr::local_options(cpopvar.output_dir = out_dir)
  nd <- expand.grid(
    gene = paste0("g", 1:3),
    species = paste0("sp", 1:3),
    stringsAsFactors = FALSE
  )
  nd$frequency_per_kb <- c(0, 0.2, NA, 1.1, NA, 0.4, 2.2, 0, 0.1)
  nd$region_type <- "CDS"
  nd$var_type <- "snp"
  cfg <- list(
    session_info = list(session_id = "na_col_unit"),
    visualization_settings = list(
      color_system = list(
        default_palette = list(selected = "npg"),
        custom_palettes = list(by_concept = list(
          global_heatmap = list(gradient = c("white", "#7FB8D8", "#0072B2"), na_color = "grey90")
        ))
      )
    )
  )
  pdf_path <- file.path(out_dir, "na_col_heatmap.pdf")
  result <- generate_global_frequency_heatmap(
    normalized_data = nd,
    config = cfg,
    filename = pdf_path,
    show_rownames = TRUE,
    feature_col = "gene"
  )
  expect_false(is.null(result))
  expect_equal(cpopvar:::cpop_style(cfg)$neutral$missing, "grey75")
})

test_that("B3 correlation rows follow the given species order", {
  skip_if_not_installed("ggplot2")
  df <- data.frame(
    species = c("spC", "spA", "spB"),
    spearman_r = c(0.2, 0.4, 0.1),
    sufficient_data = TRUE,
    spearman_p_fdr = c(0.2, 0.01, 0.4),
    stringsAsFactors = FALSE
  )
  order <- c("spB", "spA", "spC")
  ordered <- apply_species_ordering(df, order, "species")
  expect_equal(levels(ordered$species), order)
  rel <- src_tree_file("R", "generate_M01_relational_plots.R")
  skip_if_no_src(rel)
  src <- paste(readLines(rel, warn = FALSE), collapse = "\n")
  expect_false(grepl("apply_species_ordering\\(heatmap_data, config\\)", src))
  expect_match(src, "apply_species_ordering\\(\\s*heatmap_data, species_order")
})

test_that("in-figure titles are stripped and placeholders keep their message", {
  skip_if_not_installed("ggplot2")
  p <- ggplot2::ggplot(data.frame(x = 1, y = 1), ggplot2::aes(x, y)) +
    ggplot2::geom_point() +
    ggplot2::labs(title = "T", subtitle = "S", caption = "C", x = "X")
  s <- cpopvar:::cpop_strip_plot_text(p)
  expect_null(s$labels$title)
  expect_null(s$labels$caption)
  expect_equal(s$labels$x, "X")
  ph <- ggplot2::ggplot() + ggplot2::ggtitle("No Data Available")
  expect_equal(cpopvar:::cpop_strip_plot_text(ph)$labels$title, "No Data Available")
  expect_equal(cpopvar:::cpop_format_sig3(c(0.0192345, 0.38449, 1, 0.000123)), c("0.0192", "0.384", "1", "1.23e-04"))
  expect_equal(cpopvar:::cpop_hex6(c("#E64B35", "grey15", "262626")), c("E64B35", "262626", "262626"))
})

test_that("run_analysis fills missing task parameters from the app defaults", {
  cfg <- list(analysis_tasks = list(
    M01_distribution = list(enabled = TRUE, parameters = list(
      sequence_variants = list(genome_region_stats = list(pseudocount = 2))
    )),
    M02_comparative = TRUE
  ))
  out <- cpopvar:::fill_task_parameter_defaults(cfg)
  grs <- out$analysis_tasks$M01_distribution$parameters$sequence_variants$genome_region_stats
  expect_equal(grs$pseudocount, 2)
  expect_equal(grs$majority_rule_threshold, 0.65)
  expect_true(isTRUE(out$analysis_tasks$M02_comparative))
})

test_that("plotting sources have no hardcoded hex outside plot_style.R", {
  root <- system.file(package = "cpopvar")
  rdir <- if (dir.exists(file.path("R"))) "R" else file.path(root, "R")
  files <- list.files(rdir, pattern = "[.]R$", full.names = TRUE)
  keep <- basename(files)
  plot_files <- files[
    grepl("^(generate_|M01_|M05_|hotspot_|m02_simple_effects|viz_|get_visual_standards|create_standardized_pheatmap|genome_utils)", keep) &
      !grepl("generate_analysis_flowchart|generate_flowchart_text|generate_final_report", keep)
  ]
  hits <- list()
  for (f in plot_files) {
    lines <- readLines(f, warn = FALSE)
    bad <- grep("\"#[0-9A-Fa-f]{6}", lines, perl = TRUE)
    if (length(bad)) {
      hits[[basename(f)]] <- lines[bad]
    }
  }
  expect_equal(hits, list(), info = paste(names(hits), collapse = ", "))
})

test_that("rideogram_drop_overlay_legend removes only the Low/High bar", {
  svg <- tempfile(fileext = ".svg")
  writeLines(c(
    "<svg>",
    "<rect x=\"20\" y=\"50\" width=\"8\" height=\"300\" style=\"fill:#ffffff;stroke:none\"/>",
    "<rect x=\"1600\" y=\"100\" width=\"2.5\" height=\"40\" style=\"fill:#4DBBD5;stroke:none\"/>",
    "<rect x=\"1602.5\" y=\"100\" width=\"2.5\" height=\"40\" style=\"fill:#FFFFFF;stroke:none\"/>",
    "<rect x=\"1605\" y=\"100\" width=\"2.5\" height=\"40\" style=\"fill:#E64B35;stroke:none\"/>",
    "<text x=\"1600\" y=\"177\" font-size=\"12\" font-family=\"Arial\" fill=\"black\" >Low</text>",
    "<text x=\"1585\" y=\"177\" font-size=\"12\" font-family=\"Arial\" fill=\"black\" >High</text>",
    "<circle cx=\"1600\" cy=\"200\" r=\"4\" style=\"fill:#E64B35;stroke:none\"/>",
    "<text x=\"1615\" y=\"204\" font-size=\"12\" font-family=\"Arial\" fill=\"black\" >CDS_Hotspot</text>",
    "</svg>"
  ), svg)
  expect_true(rideogram_drop_overlay_legend(svg))
  out <- paste(readLines(svg, warn = FALSE), collapse = "\n")
  expect_false(grepl(">Low<|>High<|x=\"160[0-9.]*\" y=\"100\"", out))
  expect_match(out, "height=\"300\"", fixed = TRUE)
  expect_match(out, "CDS_Hotspot", fixed = TRUE)
  expect_match(out, "<circle", fixed = TRUE)
  expect_false(rideogram_drop_overlay_legend(svg))
})
