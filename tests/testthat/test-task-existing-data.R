test_that("load_existing_data_for_visualization fills P01/P02/P03 cache keys", {
  out <- withr::local_tempdir()
  sid <- "sess_exist"
  existing_data_fixture(out, sid)
  withr::local_options(cpopvar.output_dir = out)
  paths <- get_session_paths(sid, create_dirs = FALSE, output_dir = out)
  ctx <- list(
    data_cache = list(
      preprocessing_results = NULL,
      filtering_results = NULL,
      normalization_results = NULL
    ),
    metadata = list(session_id = sid),
    session_paths = paths
  )
  got <- load_existing_data_for_visualization(list(), ctx, list(use_existing_data = TRUE))
  expect_equal(nrow(got$frequencies), 2)
  expect_true(is.numeric(got$frequencies$frequency_per_kb))
  expect_true(is.numeric(got$frequencies$variant_count))
  expect_true(all(c("species", "gene", "frequency_per_kb") %in% names(got$frequencies_summary)))
  expect_equal(nrow(got$filtering_results$data), 2)
  expect_true(is.numeric(got$filtering_results$data$position))
  expect_equal(nrow(got$preprocessing_results$data_ira_only), 2)
  expect_equal(nrow(got$preprocessing_results$data_full_genome), 2)
  expect_true("data" %in% names(got$preprocessing_results))

  marker <- data.frame(
    species = "kept", frequency_per_kb = 9, variant_count = 1,
    region_type = "CDS", gene = "g", region_length = 1,
    stringsAsFactors = FALSE
  )
  ctx$data_cache$normalization_results <- list(
    frequencies = marker,
    frequencies_summary = marker,
    metadata = list(kept = TRUE)
  )
  got2 <- load_existing_data_for_visualization(list(), ctx, list(use_existing_data = TRUE))
  expect_equal(got2$frequencies$species, "kept")
  expect_equal(got2$metadata$kept, TRUE)
  expect_equal(nrow(got2$filtering_results$data), 2)
})

test_that("package sources no longer assignInNamespace from the UI layer", {
  rdir <- testthat::test_path("..", "..", "R")
  if (!dir.exists(rdir)) {
    rdir <- "R"
  }
  skip_if_not(dir.exists(rdir), "package R sources are not available (installed package)")
  files <- list.files(rdir, pattern = "[.]R$", full.names = TRUE)
  expect_gt(length(files), 0L)
  text <- paste(vapply(files, function(p) paste(readLines(p, warn = FALSE), collapse = "\n"), character(1)), collapse = "\n")
  expect_false(grepl("assignInNamespace", text, fixed = TRUE))
  expect_false(grepl("ui_ensure_m04_existing_data_hook", text, fixed = TRUE))
  expect_false(grepl("ui_hydrate_reused_pre_cache", text, fixed = TRUE))
})
