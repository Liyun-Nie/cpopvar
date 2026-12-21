load_frontend_env <- function() {
  root <- system.file("frontend", "R", package = "cpopvar")
  if (!nzchar(root) || !dir.exists(root)) {
    root <- file.path("inst", "frontend", "R")
  }
  env <- new.env(parent = globalenv())
  for (f in list.files(root, pattern = "[.]R$", full.names = TRUE)) {
    sys.source(f, envir = env)
  }
  env
}

test_that("Data module load example produces a preflight line", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  env <- load_frontend_env()
  shiny::testServer(env$mod_data_server, {
    session$setInputs(
      main_data = file.path(cpopvar:::ui_synthetic_dir(), "main_data.csv"),
      annotations = file.path(cpopvar:::ui_synthetic_dir(), "annotations.csv"),
      genome_regions = file.path(cpopvar:::ui_synthetic_dir(), "genome_regions.csv"),
      group_info = file.path(cpopvar:::ui_synthetic_dir(), "group_info.csv"),
      species_order = file.path(cpopvar:::ui_synthetic_dir(), "species_order.csv"),
      gene_function_mapping = file.path(cpopvar:::ui_synthetic_dir(), "gene_function_map.csv"),
      map_sample_id = "sample_id",
      map_species = "species",
      map_position = "position",
      map_var_type = "var_type",
      map_region_type = "region_type",
      map_gene = "gene"
    )
    pf <- preflight()
    expect_true(grepl("Preflight:", pf$line))
    expect_true(grepl("samples with", pf$line) || grepl("error", pf$line))
    expect_match(pf$line, "ready")
    expect_false(grepl("not ready", pf$line, fixed = TRUE))
  })
})

test_that("UI state preflight converts before backend validation", {
  syn <- cpopvar:::ui_synthetic_dir()
  st <- list(
    input_files = list(
      main_data = file.path(syn, "main_data.csv"),
      annotations = file.path(syn, "annotations.csv"),
      genome_regions = file.path(syn, "genome_regions.csv"),
      group_info = file.path(syn, "group_info.csv"),
      species_order = file.path(syn, "species_order.csv"),
      gene_function_mapping = file.path(syn, "gene_function_map.csv")
    ),
    column_mappings = list(
      main_data = list(
        sample_id = "sample_id", species = "species", position = "position",
        var_type = "var_type", region_type = "region_type", gene = "gene"
      )
    ),
    tasks = c("preprocessing", "filtering", "normalization")
  )
  raw <- validate_cpopvar_config(st, error = FALSE)
  expect_false(isTRUE(raw$valid))
  expect_true(any(grepl("session_info, analysis_tasks", vapply(raw$errors, function(e) e$message, character(1)))))
  disp <- ui_validate_for_display(st)
  expect_true(disp$valid)
  expect_equal(disp$error_count, 0)
})

test_that("Snippy module check reports three counts and can use variants", {
  skip_if_not_installed("shiny")
  env <- load_frontend_env()
  root <- withr::local_tempdir()
  dir.create(file.path(root, "SpA", "s01"), recursive = TRUE)
  hdr <- paste(
    c(
      "CHROM", "POS", "TYPE", "REF", "ALT", "EVIDENCE", "FTYPE", "STRAND",
      "NT_POS", "AA_POS", "EFFECT", "LOCUS_TAG", "GENE", "PRODUCT"
    ),
    collapse = "\t"
  )
  writeLines(
    c(hdr, paste(c("SpA", "10", "snp", "A", "G", "A:10 G:2", "CDS", "+", "", "", "", "", "psbA", ""), collapse = "\t")),
    file.path(root, "SpA", "s01", "snps.tab")
  )
  shiny::testServer(env$mod_snippy_server, {
    session$setInputs(root = root, accept_suggestions = FALSE, run_check = 1)
    qc <- qc_result()
    expect_false(is.null(qc))
    expect_true(all(c("auto_fixed", "gene_names_to_confirm", "must_fix") %in% names(qc$summary)))
    session$setInputs(use_variants = 1)
    path <- use_path()
    if (isTRUE(qc$summary$can_use_as_main_data)) {
      expect_true(!is.null(path) && file.exists(path))
    }
  })
})

test_that("auto_snippy_check runs Check when the fixture root is prefilled", {
  skip_if_not_installed("shiny")
  env <- load_frontend_env()
  root <- withr::local_tempdir()
  dir.create(file.path(root, "SpA", "s01"), recursive = TRUE)
  hdr <- paste(
    c(
      "CHROM", "POS", "TYPE", "REF", "ALT", "EVIDENCE", "FTYPE", "STRAND",
      "NT_POS", "AA_POS", "EFFECT", "LOCUS_TAG", "GENE", "PRODUCT"
    ),
    collapse = "\t"
  )
  writeLines(
    c(hdr, paste(c("SpA", "10", "snp", "A", "G", "A:10 G:2", "CDS", "+", "", "", "", "", "psbA", ""), collapse = "\t")),
    file.path(root, "SpA", "s01", "snps.tab")
  )
  withr::local_options(cpopvar.auto_snippy_check = TRUE, cpopvar.snippy_root = root)
  shiny::testServer(env$mod_snippy_server, {
    session$setInputs(root = root, accept_suggestions = FALSE)
    session$flushReact()
    qc <- qc_result()
    expect_false(is.null(qc))
    expect_true("auto_fixed" %in% names(qc$summary))
  })
})

test_that("mixed synthetic leftover paths are detected and cleared", {
  syn <- cpopvar:::ui_synthetic_dir()
  real_main <- tempfile(fileext = ".csv")
  file.copy(file.path(syn, "main_data.csv"), real_main)
  files <- list(
    main_data = real_main,
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv"),
    species_order = file.path(syn, "species_order.csv"),
    gene_function_mapping = file.path(syn, "gene_function_map.csv")
  )
  mixed <- cpopvar:::ui_mixed_synthetic_input_keys(files)
  expect_true("species_order" %in% mixed)
  expect_true("gene_function_mapping" %in% mixed)
  expect_true("annotations" %in% mixed)
  expect_false("main_data" %in% mixed)

  rec <- cpopvar:::ui_reconcile_example_paths(files)
  expect_true("species_order" %in% rec$cleared)
  expect_true("gene_function_mapping" %in% rec$cleared)
  expect_equal(rec$input_files$species_order, "")
  expect_false(cpopvar:::ui_path_in_synthetic_dir(rec$input_files$gene_function_mapping))
  expect_match(basename(rec$input_files$gene_function_mapping), "gene_function_map.csv")
  expect_true(cpopvar:::ui_path_in_synthetic_dir(rec$input_files$annotations))

  all_syn <- files
  all_syn$main_data <- file.path(syn, "main_data.csv")
  rec2 <- cpopvar:::ui_reconcile_example_paths(all_syn)
  expect_equal(rec2$cleared, character(0))
})

test_that("preflight warns when example paths mix with real Variants", {
  syn <- cpopvar:::ui_synthetic_dir()
  real_main <- tempfile(fileext = ".csv")
  file.copy(file.path(syn, "main_data.csv"), real_main)
  st <- list(
    input_files = list(
      main_data = real_main,
      annotations = file.path(syn, "annotations.csv"),
      genome_regions = file.path(syn, "genome_regions.csv"),
      group_info = file.path(syn, "group_info.csv"),
      species_order = file.path(syn, "species_order.csv"),
      gene_function_mapping = file.path(syn, "gene_function_map.csv")
    ),
    column_mappings = list(
      main_data = list(
        sample_id = "sample_id", species = "species", position = "position",
        var_type = "var_type", region_type = "region_type", gene = "gene"
      )
    ),
    tasks = c("preprocessing", "filtering", "normalization")
  )
  disp <- ui_validate_for_display(st)
  expect_gte(disp$warning_count, 1)
  msgs <- vapply(disp$issues, function(x) x$message %||% "", character(1))
  expect_true(any(grepl("packaged example", msgs)))
  expect_true(any(vapply(disp$issues, function(x) identical(x$code, "mixed_example_paths"), logical(1))))

  st_ok <- st
  st_ok$input_files$main_data <- file.path(syn, "main_data.csv")
  disp_ok <- ui_validate_for_display(st_ok)
  codes <- vapply(disp_ok$issues, function(x) x$code %||% "", character(1))
  expect_false("mixed_example_paths" %in% codes)
})

test_that("input source cards default to merged in the UI markup", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  env <- load_frontend_env()
  html <- paste(as.character(env$mod_data_ui("data")), collapse = " ")
  expect_false(grepl("Load example", html, fixed = TRUE))
  expect_false(grepl("Open project", html, fixed = TRUE))
  expect_false(grepl("Save project", html, fixed = TRUE))
  expect_match(html, "From a merged variant table")
  expect_true(grepl("cpop-ch on", html, fixed = TRUE))
  expect_false(grepl('id="data-src_snippy"[^>]*class="cpop-ch on"', html))
})

