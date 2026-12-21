test_that("prep summaries keep all species rows and drop write.csv index columns", {
  sess <- withr::local_tempdir()
  p01 <- file.path(sess, "results", "processed_data", "P01_preprocessed")
  p02 <- file.path(sess, "results", "processed_data", "P02_filtered")
  p03 <- file.path(sess, "results", "processed_data", "P03_normalized")
  dir.create(p01, recursive = TRUE)
  dir.create(p02, recursive = TRUE)
  dir.create(p03, recursive = TRUE)
  sp <- paste0("Sp", seq_len(17L))
  utils::write.csv(
    data.frame(species = sp, LSC = seq_len(17L), IRa = 2L, SSC = 3L, IRb = 2L),
    file.path(p01, "preprocessing_stats_full_genome.csv"),
    row.names = TRUE
  )
  utils::write.csv(
    data.frame(species = sp, original_variants = seq_len(17L), filtered_variants = seq_len(17L) - 1L),
    file.path(p02, "filtering_species_stats.csv"),
    row.names = TRUE
  )
  utils::write.csv(
    data.frame(species = sp, n_variants = seq_len(17L)),
    file.path(p03, "normalization_species_stats.csv"),
    row.names = FALSE
  )
  tabs <- cpopvar:::ui_prep_result_tables(sess, preview_rows = 5L)
  expect_equal(vapply(tabs, `[[`, character(1), "id"), c("p01", "p02", "p03"))
  expect_equal(nrow(tabs[[1]]$data), 17L)
  expect_equal(nrow(tabs[[2]]$data), 17L)
  expect_equal(nrow(tabs[[3]]$data), 17L)
  expect_false("" %in% names(tabs[[1]]$data))
  expect_false("X" %in% names(tabs[[1]]$data))
  expect_equal(names(tabs[[1]]$data)[1], "species")
  expect_false("" %in% names(tabs[[2]]$data))
  expect_false("X" %in% names(tabs[[2]]$data))
  expect_equal(tabs[[1]]$filename, "preprocessing_stats_full_genome.csv")
  expect_equal(tabs[[3]]$filename, "normalization_species_stats.csv")
})

test_that("large prep CSVs are listed without being read", {
  sess <- withr::local_tempdir()
  p01 <- file.path(sess, "results", "processed_data", "P01_preprocessed")
  p02 <- file.path(sess, "results", "processed_data", "P02_filtered")
  p03 <- file.path(sess, "results", "processed_data", "P03_normalized")
  dir.create(p01, recursive = TRUE)
  dir.create(p02, recursive = TRUE)
  dir.create(p03, recursive = TRUE)
  utils::write.csv(
    data.frame(species = "Sp1", LSC = 1L),
    file.path(p01, "preprocessing_stats_full_genome.csv"),
    row.names = FALSE
  )
  sentinel <- "THIS_MUST_NOT_BE_READ_AS_A_PREVIEW_TABLE"
  writeLines(
    c("col_a,col_b", paste0(sentinel, ",", paste(rep("x", 200L), collapse = ""))),
    file.path(p01, "annotated_variants_full_genome.csv")
  )
  writeLines("gene,freq\npsbA,1.2", file.path(p03, "normalized_frequencies.csv"))
  writeLines("region,len\nLSC,80000", file.path(p01, "region_info_complete.csv"))
  writeLines("pos,ref\n1,A", file.path(p02, "variants_filtered.csv"))

  tabs <- cpopvar:::ui_prep_result_tables(sess)
  others <- cpopvar:::ui_prep_other_outputs(sess)
  names_shown <- unique(unlist(lapply(tabs, function(t) names(t$data))))
  expect_false(sentinel %in% unlist(lapply(tabs, function(t) {
    if (is.null(t$data)) character() else as.character(unlist(t$data))
  })))
  expect_false("normalized_frequencies.csv" %in% vapply(tabs, `[[`, character(1), "filename"))
  expect_false("region_info_complete.csv" %in% vapply(tabs, `[[`, character(1), "filename"))
  expect_false("col_a" %in% names_shown)
  other_names <- vapply(others, `[[`, character(1), "filename")
  expect_true("annotated_variants_full_genome.csv" %in% other_names)
  expect_true("normalized_frequencies.csv" %in% other_names)
  expect_true("region_info_complete.csv" %in% other_names)
  expect_true("variants_filtered.csv" %in% other_names)
  expect_equal(nrow(tabs[[1]]$data), 1L)
  expect_equal(tabs[[1]]$filename, "preprocessing_stats_full_genome.csv")

  empty <- withr::local_tempdir()
  expect_equal(length(cpopvar:::ui_prep_other_outputs(empty)), 0L)
})

test_that("P03 does not fall back to the frequency detail table", {
  sess <- withr::local_tempdir()
  p03 <- file.path(sess, "results", "processed_data", "P03_normalized")
  dir.create(p03, recursive = TRUE)
  utils::write.csv(
    data.frame(species = "Sp1", gene = "psbA", variants_per_kb = 1.2),
    file.path(p03, "normalized_frequencies.csv"),
    row.names = FALSE
  )
  tabs <- cpopvar:::ui_prep_result_tables(sess)
  p03t <- Filter(function(t) identical(t$id, "p03"), tabs)[[1]]
  expect_false(isTRUE(p03t$exists))
  expect_match(p03t$missing_message, "normalization_species_stats.csv")
  expect_match(p03t$missing_message, "results/processed_data/P03_normalized/")
})
