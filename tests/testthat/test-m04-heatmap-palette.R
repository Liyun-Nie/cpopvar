test_that("atomic default palettes are not indexed as named heatmap lists", {
  pal <- get_ggsci_colors("d3", 10)
  expect_type(pal, "character")
  expect_true(length(pal) >= 2)
  expect_error(pal[["gradient"]], "subscript out of bounds")
  expect_null(cpopvar:::palette_list_field(pal, "gradient"))
  expect_null(cpopvar:::palette_list_field(pal, "na_color"))

  named <- list(gradient = c("#FFFFBF", "#FF7F0E", "#EE0000"), na_color = "grey90")
  expect_equal(
    cpopvar:::palette_list_field(named, "gradient"),
    named$gradient
  )

  named_vec <- c(snp = "#CE4545", INDEL = "#3e9faf")
  expect_equal(unname(cpopvar:::palette_list_field(named_vec, "snp")), "#CE4545")
  expect_equal(
    cpopvar:::palette_field_or(pal, "scree_bar", "#4E79A7"),
    "#4E79A7"
  )
  expect_equal(
    cpopvar:::palette_field_or(pal, "sets_bar_color", "#2E86AB"),
    "#2E86AB"
  )
})

test_that("global heatmap succeeds when only default_palette is configured", {
  skip_if_not_installed("pheatmap")
  out_dir <- withr::local_tempdir()
  withr::local_options(cpopvar.output_dir = out_dir)

  nd <- expand.grid(
    poiGS_ID = paste0("poiGS_gene", 1:4, "-gene", 2:5),
    species = paste0("sp", 1:3),
    stringsAsFactors = FALSE
  )
  nd$frequency_per_kb <- c(0, 0.2, 1.5, 3.1, 0, 0.4, 2.2, 4.0, 0.1, 0.8, 1.1, 2.5)
  nd$region_type <- "IGS"
  nd$var_type <- "snp"

  cfg <- list(
    session_info = list(session_id = "m04_palette_unit"),
    visualization_settings = list(
      color_system = list(default_palette = list(selected = "d3"))
    )
  )
  pdf_path <- file.path(out_dir, "m04_test_heatmap.pdf")
  result <- generate_global_frequency_heatmap(
    normalized_data = nd,
    config = cfg,
    filename = pdf_path,
    show_rownames = TRUE,
    main = "Global Position-based Orthologous IGS Frequency Distribution",
    feature_col = "poiGS_ID"
  )
  expect_false(is.null(result))
  expect_true(is.matrix(result$data))
  expect_equal(ncol(result$data), 3)
  expect_true(file.exists(pdf_path))
})

test_that("M04 returns the real error_message instead of a silent FALSE", {
  result <- run_m04_igs_analysis(
    normalized_data = data.frame(),
    config = list(session_info = list(session_id = "m04_empty")),
    output_dir = withr::local_tempdir(),
    task_name = "M04_igs_hotspot",
    task_params = list()
  )
  expect_false(isTRUE(result$success))
  expect_true(is.character(result$error_message) && nzchar(result$error_message))
  expect_match(result$error_message, "normalized frequency data", ignore.case = TRUE)
})
