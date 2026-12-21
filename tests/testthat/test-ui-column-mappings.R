test_that("17-species V-column headers infer V5/V6/V12 and genome_regions", {
  md <- tempfile(fileext = ".csv")
  gr <- tempfile(fileext = ".csv")
  on.exit(unlink(c(md, gr)), add = TRUE)
  writeLines(
    "sample_id,V2,V3,V4,V5,V6,V7,V8,V9,V10,V11,V12,V13,V14,V15",
    md
  )
  writeLines(
    "species,lsc_start,lsc_end,ir_start,ir_end,ssc_start,ssc_end,total_length,special_handling",
    gr
  )
  guess <- ui_guess_column_mappings(md, gr)
  expect_true(guess$ok)
  expect_equal(guess$mappings$ref_allele, "V5")
  expect_equal(guess$mappings$alt_allele, "V6")
  expect_equal(guess$mappings$functional_annotation, "V12")
  expect_equal(guess$mappings$species, "V2")
  expect_equal(guess$mappings$gene, "V14")
  expect_equal(guess$column_mappings$main_data$alt_allele, "V6")
  expect_equal(guess$genome_regions$lsc_start, "lsc_start")
  expect_equal(guess$genome_regions$special_handling, "special_handling")
  expect_equal(guess$column_mappings$genome_regions$total_length, "total_length")
})

test_that("named headers map ref/alt/functional_annotation by name", {
  md <- tempfile(fileext = ".csv")
  on.exit(unlink(md), add = TRUE)
  writeLines(
    "sample_id,species,position,var_type,ref_allele,alt_allele,region_type,gene,functional_annotation",
    md
  )
  guess <- ui_guess_column_mappings(md)
  expect_true(guess$ok)
  expect_equal(guess$mappings$ref_allele, "ref_allele")
  expect_equal(guess$mappings$alt_allele, "alt_allele")
  expect_equal(guess$mappings$functional_annotation, "functional_annotation")
  expect_equal(length(guess$notices), 0L)
})

test_that("missing optional columns produce an explicit preflight notice", {
  md <- tempfile(fileext = ".csv")
  on.exit(unlink(md), add = TRUE)
  writeLines("sample_id,species,position,var_type,region_type,gene", md)
  guess <- ui_guess_column_mappings(md)
  expect_true(guess$ok)
  expect_true("functional_annotation" %in% guess$missing)
  expect_true("alt_allele" %in% guess$missing)
  expect_true(any(grepl("C-3|Genome Region", guess$notices)))
  expect_false("functional_annotation" %in% names(guess$column_mappings$main_data))
})

test_that("ui_form_to_config keeps inferred 17-species mappings", {
  syn <- system.file("extdata", "synthetic", package = "cpopvar")
  if (!nzchar(syn)) syn <- file.path("inst", "extdata", "synthetic")
  md <- tempfile(fileext = ".csv")
  on.exit(unlink(md), add = TRUE)
  writeLines("sample_id,V2,V3,V4,V5,V6,V7,V8,V9,V10,V11,V12,V13,V14,V15", md)
  guess <- ui_guess_column_mappings(md, file.path(syn, "genome_regions.csv"))
  files <- list(
    main_data = file.path(syn, "main_data.csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv")
  )
  form <- list(
    m01_parts = c("A", "B", "C"),
    m01_figures = unlist(ui_m01_figure_keys(), use.names = FALSE)
  )
  built <- ui_form_to_config(
    "M01", files, form,
    prep = list(thr_snp = 3, thr_indel = 3, thr_complex = 3, thr_mnp = 3,
                frequency_unit = 1000, rna_aggregation = TRUE),
    settings = ui_settings_defaults(),
    column_mappings = guess$column_mappings
  )
  maps <- unclass(built$config)$column_mappings
  expect_equal(maps$main_data$ref_allele, "V5")
  expect_equal(maps$main_data$alt_allele, "V6")
  expect_equal(maps$main_data$functional_annotation, "V12")
  expect_equal(maps$genome_regions$ir_end, "ir_end")
})
