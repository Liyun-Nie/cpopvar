test_that("scope_file_by_species leaves path unchanged when empty or covering all species", {
  tmp <- withr::local_tempdir()
  p <- file.path(tmp, "variants.csv")
  df <- data.frame(
    species = c("Glycine_max", "Glycine_soja", "Oryza_sativa"),
    position = 1:3,
    stringsAsFactors = FALSE
  )
  readr::write_csv(df, p)
  expect_identical(cpopvar:::scope_file_by_species(p, NULL), p)
  expect_identical(cpopvar:::scope_file_by_species(p, character()), p)
  expect_identical(
    cpopvar:::scope_file_by_species(p, c("Glycine_max", "Glycine_soja", "Oryza_sativa")),
    p
  )
  expect_identical(
    cpopvar:::scope_file_by_species(p, c("Glycine_max", "Glycine_soja", "Oryza_sativa", "extra_sp")),
    p
  )
})

test_that("scope_file_by_species writes a temp copy for a species subset", {
  tmp <- withr::local_tempdir()
  p <- file.path(tmp, "variants.csv")
  df <- data.frame(
    species = c("Glycine_max", "Glycine_soja", "Oryza_sativa", "Oryza_sativa"),
    position = 10:13,
    stringsAsFactors = FALSE
  )
  readr::write_csv(df, p)
  got <- cpopvar:::scope_file_by_species(p, c("Glycine_max", "Oryza_sativa"))
  expect_false(identical(got, p))
  expect_equal(normalizePath(dirname(got), winslash = "/"), normalizePath(tempdir(), winslash = "/"))
  out <- readr::read_csv(got, show_col_types = FALSE)
  expect_equal(sort(unique(out$species)), c("Glycine_max", "Oryza_sativa"))
  expect_equal(nrow(out), 3L)
  expect_false(grepl("processed_data|results", got, perl = TRUE))
})

test_that("condition_text is non-empty when conditionMessage is blank", {
  e <- simpleError("")
  txt <- cpopvar:::condition_text(e)
  expect_true(nzchar(txt))
  expect_match(txt, "simpleError")
  e2 <- simpleError("real message")
  expect_equal(cpopvar:::condition_text(e2), "real message")
})

test_that("B1 karyotype boxes keep selected species only and preserve order", {
  src_path <- src_tree_file("R", "M01_helpers_structural.R")
  skip_if_no_src(src_path)
  src <- readLines(src_path, warn = FALSE)
  expect_true(any(grepl("intersect(ordering_result$species_order, species_list)", src, fixed = TRUE)))
  expect_false(any(grepl("m01_karyotype_species_list", src, fixed = TRUE)))
  scoped <- c("Glycine_max", "Oryza_sativa", "Glycine_soja")
  full <- c(
    "Gossypium_barbadense", "Glycine_max", "Gossypium_hirsutum",
    "Glycine_soja", "Oryza_rufipogon", "Oryza_sativa"
  )
  kept <- intersect(full, scoped)
  if (!length(kept)) kept <- unique(scoped)
  expect_equal(kept, c("Glycine_max", "Glycine_soja", "Oryza_sativa"))
  mapping <- setNames(as.character(seq_along(kept)), kept)
  expect_equal(unname(mapping), c("1", "2", "3"))
})

test_that("the hidden legacy analysis module is gone (it polled and held state nobody could change)", {
  root <- file.path("inst", "frontend")
  if (!dir.exists(root)) root <- system.file("frontend", package = "cpopvar")
  expect_false(file.exists(file.path(root, "R", "mod_analysis.R")))
  app <- paste(readLines(file.path(root, "app.R"), warn = FALSE), collapse = "\n")
  expect_false(grepl("mod_analysis|cpop-legacy-analysis|analysis_mod", app))
})
