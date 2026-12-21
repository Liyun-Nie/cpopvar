test_that("file browser lists dirs first, filters extensions, and reports unreadable folders", {
  root <- withr::local_tempdir()
  dir.create(file.path(root, "b_dir"))
  dir.create(file.path(root, "a_dir"))
  writeLines("x", file.path(root, "keep.csv"))
  writeLines("x", file.path(root, "skip.bin"))
  writeLines("x", file.path(root, "also.txt"))
  listed <- cpopvar:::ui_browse_list_dir(root)
  expect_true(listed$ok)
  expect_equal(listed$dirs$name, c("a_dir", "b_dir"))
  expect_equal(sort(listed$files$name), c("also.txt", "keep.csv"))
  allf <- cpopvar:::ui_browse_list_dir(root, show_all = TRUE)
  expect_true("skip.bin" %in% allf$files$name)
  dirs_only <- cpopvar:::ui_browse_list_dir(root, directories_only = TRUE)
  expect_equal(nrow(dirs_only$files), 0L)
  expect_gt(nrow(dirs_only$dirs), 0L)
  only_dir <- file.path(root, "only_dirs")
  dir.create(file.path(only_dir, "child"), recursive = TRUE)
  listed_empty_files <- cpopvar:::ui_browse_list_dir(only_dir)
  expect_true(listed_empty_files$ok)
  expect_equal(nrow(listed_empty_files$files), 0L)
  expect_equal(listed_empty_files$dirs$name, "child")
  start <- cpopvar:::ui_browse_start_dir(file.path(root, "keep.csv"), output_dir = tempdir())
  expect_equal(normalizePath(start, winslash = "/", mustWork = FALSE),
               normalizePath(root, winslash = "/", mustWork = FALSE))
  missing <- cpopvar:::ui_browse_list_dir(file.path(root, "no_such_dir"))
  expect_false(missing$ok)
  expect_match(missing$error, "Cannot read")
  if (identical(.Platform$OS.type, "windows")) {
    expect_true(length(cpopvar:::ui_browse_windows_drives()) >= 1L)
  }
  expect_equal(
    cpopvar:::ui_browse_parent(file.path(root, "a_dir")),
    normalizePath(root, winslash = "/", mustWork = FALSE)
  )
})

test_that("cpopvar_example_data copies without overwriting unless asked", {
  dest <- withr::local_tempdir()
  paths <- cpopvar_example_data(dest = dest, quiet = TRUE)
  expect_true(file.exists(paths$main_data))
  expect_true(file.exists(paths$annotations))
  expect_equal(names(paths), c(
    "main_data", "annotations", "genome_regions", "group_info",
    "species_order", "gene_function_mapping"
  ))
  stamp <- "KEEP"
  writeLines(stamp, paths$group_info)
  again <- cpopvar_example_data(dest = dest, overwrite = FALSE, quiet = TRUE)
  expect_equal(readLines(again$group_info), stamp)
  cpopvar_example_data(dest = dest, overwrite = TRUE, quiet = TRUE)
  expect_false(identical(readLines(again$group_info), stamp))
  tut <- cpopvar:::ui_tutorial_6sp_inputs()
  expect_true(file.exists(tut$input_files$main_data))
  expect_equal(tut$column_mappings$main_data$species, "V2")
})

test_that("CI display labels do not force one-decimal percent formatting", {
  df <- data.frame(
    species = "x",
    spearman_r = 0.4567,
    spearman_ci_low = 0.1234,
    spearman_ci_high = 0.7891,
    synonymous_pct = 40.91,
    stringsAsFactors = FALSE
  )
  shown <- cpopvar:::ui_format_table_display(df)
  expect_equal(shown$spearman_r, "0.46")
  expect_equal(shown$spearman_ci_low, "0.12")
  expect_equal(shown$spearman_ci_high, "0.79")
  expect_equal(shown$synonymous_pct, "40.9")
  spec <- list(columns = list(
    species = "species",
    spearman_r = "Spearman r",
    spearman_ci_low = "95% CI low",
    spearman_ci_high = "95% CI high"
  ))
  prep <- cpopvar:::ui_prepare_figure_table(df, spec)
  expect_equal(names(prep$data)[3], "95% CI low")
  expect_equal(prep$data[["95% CI low"]], "0.12")
})

test_that("home markup drops example buttons and extra p highlight", {
  home_file <- system.file("frontend", "R", "mod_home.R", package = "cpopvar")
  svg_file <- system.file("frontend", "R", "mod_home_svg.R", package = "cpopvar")
  if (!nzchar(home_file)) home_file <- file.path("..", "..", "inst", "frontend", "R", "mod_home.R")
  if (!nzchar(svg_file)) svg_file <- file.path("..", "..", "inst", "frontend", "R", "mod_home_svg.R")
  home <- paste(readLines(home_file, warn = FALSE), collapse = "\n")
  svg <- paste(readLines(svg_file, warn = FALSE), collapse = "\n")
  expect_false(grepl("Load example", home, fixed = TRUE))
  expect_false(grepl("Open project folder", home, fixed = TRUE))
  expect_false(grepl("chloro<b>p</b>last", home, fixed = TRUE))
  expect_match(home, "<b>c</b>hloroplast")
  expect_match(svg, "M179 28")
  expect_match(svg, "237 28")
})
