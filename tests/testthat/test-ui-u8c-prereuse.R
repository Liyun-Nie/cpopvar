u8c_write_pre_session <- function(root, sid = "ui_PRE_fake",
                                  var_types = c("snp", "INDEL", "complex", "mnp"),
                                  region_types = c("CDS", "IGS", "intron", "RNA"),
                                  species = c("spA", "spB"),
                                  extra_var = character(), extra_region = character(),
                                  complete = TRUE) {
  sess <- file.path(root, "app_data", "sessions", sid)
  p01 <- file.path(sess, "results", "processed_data", "P01_preprocessed")
  p02 <- file.path(sess, "results", "processed_data", "P02_filtered")
  p03 <- file.path(sess, "results", "processed_data", "P03_normalized")
  dir.create(p01, recursive = TRUE, showWarnings = FALSE)
  dir.create(p02, recursive = TRUE, showWarnings = FALSE)
  dir.create(p03, recursive = TRUE, showWarnings = FALSE)
  vt <- c(var_types, extra_var)
  rt <- c(region_types, extra_region)
  n <- max(length(species), length(vt), length(rt), 1L)
  sp <- rep(species, length.out = n)
  vtc <- rep(vt, length.out = n)
  rtc <- rep(rt, length.out = n)
  ira <- data.frame(
    sample_id = paste0("s", seq_len(n)),
    species = sp,
    position = seq_len(n),
    var_type = vtc,
    gene = "psbA",
    region_type = rtc,
    genome_region = "LSC",
    stringsAsFactors = FALSE
  )
  utils::write.csv(ira, file.path(p01, "annotated_variants_ira_only.csv"), row.names = FALSE)
  utils::write.csv(ira, file.path(p01, "annotated_variants_full_genome.csv"), row.names = FALSE)
  utils::write.csv(
    data.frame(species = species, region_name = "psbA", region_type = "CDS",
               start_pos = 1, end_pos = 10, stringsAsFactors = FALSE),
    file.path(p01, "region_info_complete.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(species = species, lsc_start = 1, lsc_end = 10, stringsAsFactors = FALSE),
    file.path(p01, "processed_genome_regions.csv"),
    row.names = FALSE
  )
  utils::write.csv(ira, file.path(p02, "variants_filtered.csv"), row.names = FALSE)
  freq <- data.frame(
    species = sp,
    var_type = vtc,
    region_type = rtc,
    genome_region = "LSC",
    region_name = "psbA",
    gene = "psbA",
    variant_count = 1,
    region_length = 1000,
    frequency_per_kb = 1,
    stringsAsFactors = FALSE
  )
  utils::write.csv(freq, file.path(p03, "normalized_frequencies.csv"), row.names = FALSE)
  yaml::write_yaml(
    list(
      session_info = list(session_id = sid),
      input_files = list(main_data = "main.csv"),
      analysis_tasks = list(
        preprocessing = list(enabled = TRUE),
        filtering = list(enabled = TRUE, parameters = list(thresholds = list(snp = 3, INDEL = 3, complex = 3, mnp = 3))),
        normalization = list(enabled = TRUE, parameters = list(frequency_unit = 1000, rna_aggregation = TRUE))
      )
    ),
    file.path(sess, "results", "config_used.yml")
  )
  if (isTRUE(complete)) {
    ui_write_run_record(sess, list(
      module = "preprocessing",
      status = "complete",
      fingerprint = "pre-fp-aaa",
      started = "2026-12-04 10:00:00",
      completed = "2026-12-04 10:01:00"
    ))
  } else {
    ui_write_run_record(sess, list(module = "preprocessing", status = "running", fingerprint = "pre-fp-aaa"))
  }
  sess
}

test_that("complete PRE sessions are listed newest first and incomplete ones are rejected", {
  out <- withr::local_tempdir()
  a <- u8c_write_pre_session(out, "ui_PRE_old", complete = TRUE)
  ui_write_run_record(a, list(completed = "2026-12-04 09:00:00"))
  b <- u8c_write_pre_session(out, "ui_PRE_new", complete = TRUE)
  ui_write_run_record(b, list(completed = "2026-12-04 11:00:00"))
  u8c_write_pre_session(out, "ui_PRE_running", complete = FALSE)
  listed <- ui_list_complete_pre_sessions(out)
  ids <- vapply(listed, function(s) s$session_id, character(1))
  expect_equal(ids[[1]], "ui_PRE_new")
  expect_true("ui_PRE_old" %in% ids)
  expect_false("ui_PRE_running" %in% ids)
  bad <- ui_validate_pre_session(file.path(out, "app_data", "sessions", "ui_PRE_running"))
  expect_false(bad$ok)
  expect_match(bad$message, "not complete")
  missing <- ui_validate_pre_session(withr::local_tempdir())
  expect_false(missing$ok)
})

test_that("analysis config skips P01–P03 and records the PRE session id", {
  syn <- system.file("extdata", "synthetic", package = "cpopvar")
  if (!nzchar(syn)) syn <- file.path("inst", "extdata", "synthetic")
  files <- list(
    main_data = file.path(syn, "main_data.csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv")
  )
  out <- withr::local_tempdir()
  pre <- u8c_write_pre_session(out, "ui_PRE_src")
  form <- list(
    species = c("spA", "spB"),
    var_types = c("snp", "INDEL", "complex", "mnp"),
    skip_preprocess = TRUE,
    pre_session_id = "ui_PRE_src",
    pre_session_path = pre,
    m01_parts = c("A"),
    m01_figures = "histogram"
  )
  built <- ui_form_to_config("M01", files, form, prep = list(thr_snp = 9), session_id = "ui_M01_reuse")
  cfg <- unclass(built$config)
  expect_false(isTRUE(cfg$analysis_tasks$preprocessing$enabled))
  expect_false(isTRUE(cfg$analysis_tasks$filtering$enabled))
  expect_false(isTRUE(cfg$analysis_tasks$normalization$enabled))
  expect_true(isTRUE(cfg$analysis_tasks$M01_distribution$enabled))
  expect_true(isTRUE(cfg$analysis_tasks$M01_distribution$parameters$use_existing_data))
  expect_equal(cfg$session_info$pre_session_id, "ui_PRE_src")
  expect_true(isTRUE(cfg$session_info$skip_preprocessing))
  expect_equal(cfg$analysis_tasks$filtering$parameters$thresholds$snp, 3)
})

test_that("analysis fingerprint follows the reused PRE fingerprint for Stale", {
  out <- withr::local_tempdir()
  pre <- u8c_write_pre_session(out, "ui_PRE_fp")
  analysis <- file.path(out, "app_data", "sessions", "ui_M01_frompre")
  dir.create(file.path(analysis, "results"), recursive = TRUE, showWarnings = FALSE)
  rec <- ui_read_run_record(pre)
  ui_write_run_record(analysis, list(
    module = "M01_distribution",
    fingerprint = rec$fingerprint,
    pre_session_id = "ui_PRE_fp",
    pre_fingerprint = rec$fingerprint,
    skip_preprocessing = TRUE,
    status = "complete"
  ))
  expect_false(ui_session_is_stale(analysis, "unrelated-project-fp"))
  ui_write_run_record(pre, list(fingerprint = "pre-fp-changed"))
  expect_true(ui_session_is_stale(analysis, "unrelated-project-fp"))
  expect_true(ui_session_is_stale(pre, "other-fp"))
})

test_that("selecting every species is equivalent to the previous all-species form", {
  all_sp <- c("A", "B", "C")
  expect_true(cpopvar:::ui_species_selection_equivalent(all_sp, all_sp))
  expect_true(cpopvar:::ui_species_selection_equivalent(rev(all_sp), all_sp))
  expect_false(cpopvar:::ui_species_selection_equivalent(c("A", "B"), all_sp))
  expect_equal(cpopvar:::ui_form_species_for_backend(all_sp, all_sp), all_sp)
  expect_equal(cpopvar:::ui_form_species_for_backend(c("A"), all_sp), "A")
})

test_that("unknown variant and region types produce the PRE-flow hint", {
  out <- withr::local_tempdir()
  pre <- u8c_write_pre_session(
    out, "ui_PRE_unknown",
    extra_var = "sv", extra_region = "others"
  )
  obs <- ui_pre_observed_types(pre)
  expect_true("sv" %in% obs$var_types)
  expect_true("others" %in% obs$region_types)
  hint <- ui_unknown_type_hint(obs$var_types, obs$region_types)
  expect_match(hint, "others")
  expect_match(hint, "INDEL")
  expect_match(hint, "threshold of 1")
  expect_equal(ui_unknown_type_hint(c("snp"), c("CDS")), "")
})

test_that("copying processed_data fills a new session and catalog has no empty Other requirement for registered prefixes", {
  out <- withr::local_tempdir()
  pre <- u8c_write_pre_session(out, "ui_PRE_copy")
  dest <- file.path(out, "app_data", "sessions", "ui_M01_copy")
  cpopvar:::ui_copy_processed_data(pre, dest)
  expect_true(file.exists(file.path(dest, "results", "processed_data", "P03_normalized", "normalized_frequencies.csv")))
  cat <- cpopvar:::ui_load_figure_catalog()
  expect_true("M02_comparative" %in% names(cat))
  expect_true("M03_hotspot" %in% names(cat))
  expect_true("M04_igs_hotspot" %in% names(cat))
  expect_true("M05_hotspot_ideogram" %in% names(cat))
})

test_that("M02–M05 catalog stems cover tutorial session PNGs without Other", {
  stems <- list(
    M02_comparative = c(
      "M02_comparative_plot_single_region_type",
      "M02_comparative_plot_single_genome_region",
      "M02_comparative_plot_single_Phylogeny",
      "M02_comparative_plot_single_Life_form",
      "M02_comparative_plot_single_Status",
      "M02_comparative_plot_dual_region_type_genome_region"
    ),
    M03_hotspot = c(
      "M03_global_freq_heatmap",
      "M03_global_pca_loadings_composite",
      "M03_global_pca_scree",
      "M03_candidate_upset",
      "M03_core_shared_correlation_binary_correlation"
    ),
    M04_igs_hotspot = c(
      "M04_global_poigs_heatmap",
      "M04_core_igs_heatmap",
      "M04_candidate_upset"
    ),
    M05_hotspot_ideogram = "M05_chromosome_hotspot_ideogram"
  )
  for (mod in names(stems)) {
    other <- character()
    for (stem in stems[[mod]]) {
      hit <- cpopvar:::ui_catalog_match_one(mod, paste0(stem, ".png"), "figures")
      if (identical(hit$section_id, "other")) other <- c(other, stem)
    }
    expect_equal(other, character(), label = paste(mod, "other"))
  }
  copies <- list(
    list(name = "M05_chromosome_hotspot_ideogram.svg", kind = "svg"),
    list(name = "M05_chromosome_hotspot_ideogram.png", kind = "png")
  )
  pref <- cpopvar:::ui_catalog_prefer_png_preview(copies)
  expect_equal(length(pref), 1L)
  expect_true(grepl("\\.png$", pref[[1]]$name, ignore.case = TRUE))
})
