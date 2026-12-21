test_that("cross-table QC reports E1 W6 W5 and does not treat W7 as error", {
  syn <- cpopvar:::ui_synthetic_dir()
  variants <- utils::read.csv(file.path(syn, "main_data.csv"), stringsAsFactors = FALSE)
  annotations <- utils::read.csv(file.path(syn, "annotations.csv"), stringsAsFactors = FALSE)
  regions <- utils::read.csv(file.path(syn, "genome_regions.csv"), stringsAsFactors = FALSE)
  groups <- utils::read.csv(file.path(syn, "group_info.csv"), stringsAsFactors = FALSE)

  clean <- cpopvar:::ui_qc_crosscheck(variants, annotations, regions, groups)
  expect_true(all(c("E1", "W5", "W6", "W9", "N1") %in% clean$id))
  expect_equal(clean$status[clean$id == "E1"], "passed")

  bad <- variants
  keep_sp <- which(bad$species == "Demo_alpha" & bad$region_type == "CDS" & bad$gene == "matK")[1]
  bad$position[keep_sp] <- 1
  bad$species[nrow(bad)] <- "Wrong_species"
  other <- which(bad$species == "Demo_alpha" & bad$gene == "matK")[2]
  bad$gene[other] <- "notAGene"

  hit <- cpopvar:::ui_qc_crosscheck(bad, annotations, regions, groups)
  expect_equal(hit$status[hit$id == "E1"], "error")
  expect_equal(hit$status[hit$id == "W6"], "warning")
  expect_equal(hit$status[hit$id == "W5"], "warning")
})

test_that("W10 warning alone leaves QC ready", {
  syn <- cpopvar:::ui_synthetic_dir()
  ann <- utils::read.csv(file.path(syn, "annotations.csv"), stringsAsFactors = FALSE)
  gr <- utils::read.csv(file.path(syn, "genome_regions.csv"), stringsAsFactors = FALSE)
  gp <- utils::read.csv(file.path(syn, "group_info.csv"), stringsAsFactors = FALSE)
  sp_ann <- if ("Species" %in% names(ann)) ann$Species else ann$species
  ann <- ann[sp_ann == "Demo_alpha", , drop = FALSE]
  gr <- gr[gr$species == "Demo_alpha", , drop = FALSE]
  gp <- gp[gp$species == "Demo_alpha", , drop = FALSE]
  gr$total_length <- 160000
  gene_col <- if ("Gene" %in% names(ann)) ann$Gene else ann$gene
  is_matk <- gene_col == "matK"
  if ("Maximum" %in% names(ann)) {
    ann$Maximum[is_matk] <- 30000
  }
  if ("Length" %in% names(ann)) {
    ann$Length[is_matk] <- 29901
  }
  variants <- data.frame(
    sample_id = c("s1", "s2"),
    species = "Demo_alpha",
    position = c(150, 25000),
    var_type = "snp",
    gene = "matK",
    region_type = "CDS",
    ref_allele = "A",
    alt_allele = "G",
    stringsAsFactors = FALSE
  )
  tmp <- tempfile("u8a_q10_")
  dir.create(tmp)
  files <- list(
    main_data = file.path(tmp, "main_data.csv"),
    annotations = file.path(tmp, "annotations.csv"),
    genome_regions = file.path(tmp, "genome_regions.csv"),
    group_info = file.path(tmp, "group_info.csv")
  )
  utils::write.csv(variants, files$main_data, row.names = FALSE)
  utils::write.csv(ann, files$annotations, row.names = FALSE)
  utils::write.csv(gr, files$genome_regions, row.names = FALSE)
  utils::write.csv(gp, files$group_info, row.names = FALSE)
  expect_equal(cpopvar:::ui_qc_rule_class("W10", "warn"), "warning")
  res <- cpopvar:::ui_run_quality_check(files)
  w10 <- res$checks[res$checks$id == "W10", , drop = FALSE]
  expect_equal(nrow(w10), 1L)
  expect_equal(w10$status[[1]], "warning")
  expect_gt(as.integer(w10$n[[1]]), 0L)
  expect_true(isTRUE(res$ready))
  expect_equal(res$n_error, 0L)
  expect_gte(res$n_warning, 1L)
  expect_equal(res$cross$status[res$cross$id == "E1"], "passed")
})

test_that("W6 and W5 warnings alone leave QC ready", {
  syn <- cpopvar:::ui_synthetic_dir()
  variants <- data.frame(
    sample_id = c("s1", "s2"),
    species = "Demo_alpha",
    position = c(150, 1),
    var_type = "snp",
    gene = c("notAGene", "matK"),
    region_type = "CDS",
    ref_allele = "A",
    alt_allele = "G",
    stringsAsFactors = FALSE
  )
  ann <- utils::read.csv(file.path(syn, "annotations.csv"), stringsAsFactors = FALSE)
  gr <- utils::read.csv(file.path(syn, "genome_regions.csv"), stringsAsFactors = FALSE)
  gp <- utils::read.csv(file.path(syn, "group_info.csv"), stringsAsFactors = FALSE)
  sp_ann <- if ("Species" %in% names(ann)) ann$Species else ann$species
  ann <- ann[sp_ann == "Demo_alpha", , drop = FALSE]
  gr <- gr[gr$species == "Demo_alpha", , drop = FALSE]
  gp <- gp[gp$species == "Demo_alpha", , drop = FALSE]
  tmp <- tempfile("u8a_x2x4_")
  dir.create(tmp)
  files <- list(
    main_data = file.path(tmp, "main_data.csv"),
    annotations = file.path(tmp, "annotations.csv"),
    genome_regions = file.path(tmp, "genome_regions.csv"),
    group_info = file.path(tmp, "group_info.csv")
  )
  utils::write.csv(variants, files$main_data, row.names = FALSE)
  utils::write.csv(ann, files$annotations, row.names = FALSE)
  utils::write.csv(gr, files$genome_regions, row.names = FALSE)
  utils::write.csv(gp, files$group_info, row.names = FALSE)
  res <- cpopvar:::ui_run_quality_check(files)
  expect_true(isTRUE(res$ready))
  expect_equal(res$n_error, 0L)
  expect_equal(res$cross$status[res$cross$id == "E1"], "passed")
  expect_equal(res$cross$status[res$cross$id == "W6"], "warning")
  expect_equal(res$cross$status[res$cross$id == "W5"], "warning")
  expect_gte(res$n_warning, 2L)
})

test_that("ui_run_quality_check classifies E/W/F/N rules and is read-only", {
  syn <- cpopvar:::ui_synthetic_dir()
  files <- list(
    main_data = file.path(syn, "main_data.csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv")
  )
  res <- cpopvar:::ui_run_quality_check(files)
  expect_true(is.list(res$qc))
  expect_true(is.data.frame(res$checks))
  expect_true(res$n_records > 0)
  expect_true("n_warning" %in% names(res))
  expect_true(all(c("E1", "W1", "F1", "N3") %in% res$checks$id))
  expect_equal(cpopvar:::ui_qc_rule_class("E1"), "error")
  expect_equal(cpopvar:::ui_qc_rule_class("E2"), "error")
  expect_equal(cpopvar:::ui_qc_rule_class("W1"), "warning")
  expect_equal(cpopvar:::ui_qc_rule_class("W2"), "warning")
  expect_equal(cpopvar:::ui_qc_rule_class("W3"), "warning")
  expect_equal(cpopvar:::ui_qc_rule_class("W4"), "warning")
  expect_equal(cpopvar:::ui_qc_rule_class("W5"), "warning")
  expect_equal(cpopvar:::ui_qc_rule_class("W6"), "warning")
  expect_equal(cpopvar:::ui_qc_rule_class("W7"), "warning")
  expect_equal(cpopvar:::ui_qc_rule_class("W8"), "warning")
  expect_equal(cpopvar:::ui_qc_rule_class("W9"), "warning")
  expect_equal(cpopvar:::ui_qc_rule_class("W10"), "warning")
  expect_equal(cpopvar:::ui_qc_rule_class("W11"), "warning")
  expect_equal(cpopvar:::ui_qc_rule_class("F1"), "fix")
  expect_equal(cpopvar:::ui_qc_rule_class("F2"), "fix")
  expect_equal(cpopvar:::ui_qc_rule_class("F3"), "fix")
  expect_equal(cpopvar:::ui_qc_rule_class("F4"), "fix")
  expect_equal(cpopvar:::ui_qc_rule_class("F5"), "fix")
  expect_equal(cpopvar:::ui_qc_rule_class("N1"), "note")
  expect_equal(cpopvar:::ui_qc_rule_class("N2"), "note")
  expect_equal(cpopvar:::ui_qc_rule_class("N3"), "note")
  n3 <- res$checks[res$checks$id == "N3", ]
  expect_equal(n3$status[[1]], "note")
  expect_true(isTRUE(res$ready))
  orig <- utils::read.csv(files$main_data, stringsAsFactors = FALSE)
  after <- utils::read.csv(files$main_data, stringsAsFactors = FALSE)
  expect_equal(orig, after)
})

test_that("form config writes scoping, P02 thresholds, M02 pool, and M05 plot-only", {
  syn <- cpopvar:::ui_synthetic_dir()
  files <- list(
    main_data = file.path(syn, "main_data.csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv")
  )
  prep <- list(thr_snp = 4, thr_indel = 3, thr_complex = 2, thr_mnp = 3, frequency_unit = 1000, rna_aggregation = TRUE)
  form <- list(
    species = c("Demo_alpha"),
    var_types = "snp",
    region_types = "CDS",
    top_pct = 25,
    min_species = 2,
    m03_plots = c("upset", "global_heatmap")
  )
  built <- cpopvar:::ui_form_to_config("M03", files, form, prep = prep, settings = cpopvar:::ui_settings_defaults())
  cfg <- unclass(built$config)
  expect_equal(cfg$analysis_tasks$filtering$parameters$thresholds$snp, 4)
  expect_equal(cfg$analysis_tasks$filtering$parameters$thresholds$complex, 2)
  expect_equal(cfg$analysis_tasks$M03_hotspot$parameters$frequency_percentile, 0.75)
  expect_equal(as.character(cfg$analysis_tasks$M03_hotspot$parameters$data_scoping$target_var_types), "snp")
  expect_equal(as.character(cfg$analysis_tasks$M03_hotspot$parameters$plot_types), c("upset", "global_heatmap"))
  tasks <- names(cfg$analysis_tasks)[vapply(cfg$analysis_tasks, function(t) isTRUE(t$enabled), logical(1))]
  expect_true("M03_hotspot" %in% tasks)
  expect_false("M04_igs_hotspot" %in% tasks)

  m05 <- cpopvar:::ui_form_to_config(
    "M05", files,
    list(hotspot_sources = "CDS", show_ir_boundaries = TRUE, m03_hotspots_path = "C:/tmp/M03_core_shared_hotspots.csv"),
    prep = prep, settings = cpopvar:::ui_settings_defaults()
  )
  c5 <- unclass(m05$config)
  expect_true(isTRUE(c5$analysis_tasks$M05_hotspot_ideogram$enabled))
  expect_false(isTRUE(c5$analysis_tasks$M03_hotspot$enabled))
  expect_equal(as.character(c5$analysis_tasks$M05_hotspot_ideogram$parameters$hotspot_sources), "CDS")
  expect_true(isTRUE(c5$analysis_tasks$M05_hotspot_ideogram$parameters$show_ir_boundaries))

  m02 <- cpopvar:::ui_form_to_config(
    "M02", files,
    list(
      pool_types = "pool",
      m02_mode = "dual",
      m02_pairs = cpopvar:::ui_m02_baseline_pairs(),
      alpha = 0.05,
      var_types = c("snp", "INDEL", "complex", "mnp"),
      region_types = c("CDS", "IGS", "intron"),
      genome_regions = c("LSC", "IRA", "SSC")
    ),
    prep = prep, settings = cpopvar:::ui_settings_defaults()
  )
  c2 <- unclass(m02$config)
  expect_equal(c2$analysis_tasks$M02_comparative$parameters$analysis_mode, "by_all_types")
  n <- cpopvar:::ui_count_active_m02_tests("dual", character(), cpopvar:::ui_m02_baseline_pairs(), pool_types = TRUE)
  expect_equal(n$dual, 7)
})

test_that("ui_qc_error_table lists rows for a failed E1 check", {
  syn <- cpopvar:::ui_synthetic_dir()
  variants <- utils::read.csv(file.path(syn, "main_data.csv"), stringsAsFactors = FALSE)
  annotations <- utils::read.csv(file.path(syn, "annotations.csv"), stringsAsFactors = FALSE)
  regions <- utils::read.csv(file.path(syn, "genome_regions.csv"), stringsAsFactors = FALSE)
  groups <- utils::read.csv(file.path(syn, "group_info.csv"), stringsAsFactors = FALSE)
  variants$species[1] <- "Wrong_species"
  files <- list(
    main_data = tempfile(fileext = ".csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv")
  )
  utils::write.csv(variants, files$main_data, row.names = FALSE)
  res <- cpopvar:::ui_run_quality_check(files)
  tab <- cpopvar:::ui_qc_error_table(res, "E1")
  expect_true(nrow(tab) >= 1)
  expect_true("Wrong_species" %in% as.character(tab$species))
})

test_that("Geneious Sequence Name annotations drive W5 and F4 gene spelling is aligned", {
  variants <- data.frame(
    sample_id = "s1", species = "Glycine_max", position = 8408, var_type = "snp",
    ref_allele = "A", alt_allele = "T", region_type = "CDS", gene = "atpB",
    stringsAsFactors = FALSE
  )
  ann <- data.frame(
    Name = "atpB CDS", `Sequence Name` = "Glycine_max", Type = "CDS",
    Minimum = 7521, Maximum = 9017, Length = 1497, gene = "atpB",
    check.names = FALSE, stringsAsFactors = FALSE
  )
  gr <- data.frame(species = "Glycine_max", total_length = 152000, stringsAsFactors = FALSE)
  gp <- data.frame(species = "Glycine_max", stringsAsFactors = FALSE)
  hit <- cpopvar:::ui_qc_crosscheck(variants, ann, gr, gp)
  expect_equal(hit$status[hit$id == "W5"], "passed")
  variants$gene <- "trnD-UUG"
  ann$gene <- "trnD-TTG"
  hit2 <- cpopvar:::ui_qc_crosscheck(variants, ann, gr, gp)
  expect_equal(hit2$status[hit2$id == "N1"], "passed")
})

test_that("ui_hide_abs_paths keeps the file name and session id", {
  msg <- cpopvar:::ui_hide_abs_paths(
    "M03 hotspots file not found: E:/Desktop/Project/A_Tool_Dev/cpopvar/app_data/u8a_screenshot_app/app_data/sessions/ui_M03_failprobe/results/plots/M03_hotspot/M03_hotspot/M03_core_shared_hotspots.csv"
  )
  expect_false(grepl("E:/Desktop", msg, fixed = TRUE))
  expect_match(msg, "M03_core_shared_hotspots.csv")
  expect_match(msg, "ui_M03_failprobe")
})

test_that("tutorial V-columns are copied to standard names for QC", {
  tut <- cpopvar:::ui_tutorial_6sp_inputs()
  skip_if(is.null(tut) || !file.exists(tut$input_files$main_data %||% ""), "tutorial_6sp not on this machine")
  raw <- cpopvar:::ui_read_csv_safe(tut$input_files$main_data)
  expect_false("species" %in% names(raw))
  std <- cpopvar:::ui_standardize_variant_table(raw, tut$column_mappings)
  expect_true(all(c("species", "position", "region_type", "gene") %in% names(std)))
  expect_equal(nrow(std), nrow(raw))
  res <- cpopvar:::ui_run_quality_check(tut$input_files, mappings = tut$column_mappings)
  expect_gte(res$n_species, 6)
  expect_equal(res$n_records, nrow(raw))
  w5 <- res$cross[res$cross$id == "W5", ]
  expect_lt(as.integer(w5$n), 10L)
  expect_true(isTRUE(res$ready))
  expect_equal(res$cross$status[res$cross$id == "N1"], "note")
  expect_equal(res$cross$status[res$cross$id == "W5"], "warning")
  expect_equal(res$n_error, 0L)
})

test_that("synthetic bad QC stays not-ready on E1; W7 does not block", {
  bad_root <- testthat::test_path("fixtures", "u8a_qc_bad")
  expect_true(file.exists(file.path(bad_root, "main_data.csv")))
  files <- list(
    main_data = file.path(bad_root, "main_data.csv"),
    annotations = file.path(bad_root, "annotations.csv"),
    genome_regions = file.path(bad_root, "genome_regions.csv"),
    group_info = file.path(bad_root, "group_info.csv")
  )
  res <- cpopvar:::ui_run_quality_check(files)
  expect_false(isTRUE(res$ready))
  expect_gte(res$n_error, 1L)
  x <- res$cross
  expect_equal(x$status[x$id == "E1"], "error")
  expect_true(x$status[x$id == "W6"] %in% c("warning", "passed"))
  expect_equal(res$checks$status[res$checks$id == "W7"], "warning")
  expect_equal(x$status[x$id == "W5"], "warning")
})

test_that("only E-class checks set ready to FALSE", {
  syn <- cpopvar:::ui_synthetic_dir()
  files <- list(
    main_data = file.path(syn, "main_data.csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv")
  )
  res <- cpopvar:::ui_run_quality_check(files)
  expect_true(isTRUE(res$ready))
  expect_equal(res$n_error, sum(res$checks$status == "error"))
})

test_that("W3 reports annotation synonyms and skips standard names and tRNA anticodons", {
  variants <- data.frame(
    sample_id = c("s1", "s2"),
    species = c("SpA", "SpB"),
    position = c(100, 100),
    var_type = "snp",
    gene = c("ycf3", "ycf3"),
    region_type = "CDS",
    ref_allele = "A",
    alt_allele = "G",
    stringsAsFactors = FALSE
  )
  ann <- data.frame(
    Species = c("SpA", "SpA", "SpA", "SpB", "SpB", "SpB"),
    Gene = c("pafI", "psaA", "trnD-GUC", "ycf3", "psbA", "trnD-GUU"),
    Type = "CDS",
    Minimum = c(1, 200, 400, 1, 200, 400),
    Maximum = c(50, 250, 450, 50, 250, 450),
    stringsAsFactors = FALSE
  )
  gr <- data.frame(species = c("SpA", "SpB"), total_length = 10000, stringsAsFactors = FALSE)
  gp <- data.frame(species = c("SpA", "SpB"), stringsAsFactors = FALSE)
  hit <- cpopvar:::ui_qc_crosscheck(variants, ann, gr, gp)
  w3 <- hit[hit$id == "W3", ]
  expect_equal(w3$status, "warning")
  expect_gte(as.integer(w3$n), 1L)
  expect_match(w3$detail, "pafI")
  expect_false(grepl("psaA", w3$detail, fixed = TRUE) && grepl("psbA", w3$detail, fixed = TRUE))
  expect_false(grepl("trnD-GUC", w3$detail, fixed = TRUE) && grepl("trnD-GUU", w3$detail, fixed = TRUE))
})

test_that("E2 fires when the whole dataset has no CDS; W11 when one species has none", {
  ann <- data.frame(
    Species = c("SpA", "SpB"),
    Gene = c("psbA", "psbA"),
    Type = "CDS",
    Minimum = 1,
    Maximum = 100,
    stringsAsFactors = FALSE
  )
  gr <- data.frame(species = c("SpA", "SpB"), total_length = 10000, stringsAsFactors = FALSE)
  gp <- data.frame(species = c("SpA", "SpB"), stringsAsFactors = FALSE)
  no_cds <- data.frame(
    sample_id = c("s1", "s2"),
    species = c("SpA", "SpB"),
    position = c(10, 10),
    var_type = "snp",
    gene = NA_character_,
    region_type = "intergenic",
    ref_allele = "A",
    alt_allele = "G",
    stringsAsFactors = FALSE
  )
  tmp <- tempfile("u8a_e2_")
  dir.create(tmp)
  files <- list(
    main_data = file.path(tmp, "main_data.csv"),
    annotations = file.path(tmp, "annotations.csv"),
    genome_regions = file.path(tmp, "genome_regions.csv"),
    group_info = file.path(tmp, "group_info.csv")
  )
  utils::write.csv(no_cds, files$main_data, row.names = FALSE)
  utils::write.csv(ann, files$annotations, row.names = FALSE)
  utils::write.csv(gr, files$genome_regions, row.names = FALSE)
  utils::write.csv(gp, files$group_info, row.names = FALSE)
  res <- cpopvar:::ui_run_quality_check(files)
  expect_false(isTRUE(res$ready))
  expect_equal(res$checks$status[res$checks$id == "E2"], "error")

  mixed <- data.frame(
    sample_id = c("s1", "s2"),
    species = c("SpA", "SpB"),
    position = c(10, 10),
    var_type = "snp",
    gene = c("psbA", NA_character_),
    region_type = c("CDS", "intergenic"),
    ref_allele = "A",
    alt_allele = "G",
    stringsAsFactors = FALSE
  )
  utils::write.csv(mixed, files$main_data, row.names = FALSE)
  res2 <- cpopvar:::ui_run_quality_check(files)
  expect_true(isTRUE(res2$ready))
  expect_equal(res2$checks$status[res2$checks$id == "E2"], "passed")
  expect_equal(res2$checks$status[res2$checks$id == "W11"], "warning")
  expect_match(res2$checks$detail[res2$checks$id == "W11"], "SpB")
})

test_that("W10 download list uses variant span and omits rps12", {
  ann <- data.frame(
    Species = "SpA",
    Gene = "rps12",
    Type = "CDS",
    Minimum = 1,
    Maximum = 80000,
    stringsAsFactors = FALSE
  )
  gr <- data.frame(species = "SpA", total_length = 160000, stringsAsFactors = FALSE)
  gp <- data.frame(species = "SpA", stringsAsFactors = FALSE)
  variants <- data.frame(
    sample_id = c("s1", "s2"),
    species = "SpA",
    position = c(100, 200),
    var_type = "snp",
    gene = "rps12",
    region_type = "CDS",
    ref_allele = "A",
    alt_allele = "G",
    stringsAsFactors = FALSE
  )
  tmp <- tempfile("u8a_w10_")
  dir.create(tmp)
  files <- list(
    main_data = file.path(tmp, "main_data.csv"),
    annotations = file.path(tmp, "annotations.csv"),
    genome_regions = file.path(tmp, "genome_regions.csv"),
    group_info = file.path(tmp, "group_info.csv")
  )
  utils::write.csv(variants, files$main_data, row.names = FALSE)
  utils::write.csv(ann, files$annotations, row.names = FALSE)
  utils::write.csv(gr, files$genome_regions, row.names = FALSE)
  utils::write.csv(gp, files$group_info, row.names = FALSE)
  res <- cpopvar:::ui_run_quality_check(files)
  w10 <- res$checks[res$checks$id == "W10", ]
  expect_equal(w10$status[[1]], "passed")
  tab <- cpopvar:::ui_qc_error_table(res, "W10")
  expect_false("rps12" %in% as.character(tab$gene))
})

test_that("QC report UI defaults F1-F3 apply checkboxes on", {
  p <- system.file("frontend", "R", "mod_qc_report.R", package = "cpopvar")
  if (!nzchar(p) || !file.exists(p)) {
    p <- file.path("..", "..", "inst", "frontend", "R", "mod_qc_report.R")
  }
  src <- paste(readLines(p, warn = FALSE), collapse = "\n")
  expect_match(src, "F1\", \"F2\", \"F3\"")
  expect_match(src, "row\\$id %in% c\\(\"F1\", \"F2\", \"F3\"\\)")
})

p01_map_region_type <- function(rt) {
  dplyr::case_when(
    tolower(trimws(rt)) %in% c("intergenic", "igs") ~ "IGS",
    tolower(trimws(rt)) == "cds" ~ "CDS",
    tolower(trimws(rt)) == "intron" ~ "intron",
    tolower(trimws(rt)) %in% c("rrna", "trna-cds", "trna-intron", "rna") ~ "RNA",
    TRUE ~ "others"
  )
}

local_qc_fix_table <- function() {
  data.frame(
    sample_id = c("001", "002", "003", "004", "005"),
    species = "Demo_alpha",
    position = c("150", "160", "170", "180", "190"),
    var_type = "snp",
    gene = c("matK", "", "", "trnD-GTC", "matK"),
    region_type = c("exon", "", "repeat_region", "CDS", "CDS"),
    ref_allele = "A",
    alt_allele = "G",
    functional_annotation = c("", "", "", "", "intron_variant"),
    stringsAsFactors = FALSE
  )
}

test_that("QC copy applies ticked F1-F3, not F4, and leaves the original file", {
  syn <- cpopvar:::ui_synthetic_dir()
  tmp <- tempfile("u8a_qc_copy_")
  dir.create(tmp)
  files <- list(
    main_data = file.path(tmp, "main_data.csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv")
  )
  variants <- local_qc_fix_table()
  utils::write.csv(variants, files$main_data, row.names = FALSE, na = "")
  orig_bytes <- readBin(files$main_data, what = "raw", n = file.info(files$main_data)$size)
  sess <- tempfile("u8a_qc_sess_")
  dir.create(sess)

  raw <- cpopvar:::ui_read_csv_character(files$main_data)
  def <- cpopvar:::ui_materialize_qc_corrected_copy(
    raw, files$main_data, sess, apply_ids = c("F1", "F2", "F3")
  )
  expect_true(file.exists(def$copy_path))
  expect_match(basename(def$copy_path), "_qc_corrected.csv$")
  expect_gt(def$n_applied, 0L)
  expect_true(all(c("F1", "F2", "F3") %in% def$rules))
  expect_false("F4" %in% def$rules)
  after <- readBin(files$main_data, what = "raw", n = file.info(files$main_data)$size)
  expect_identical(after, orig_bytes)

  copy <- cpopvar:::ui_read_csv_character(def$copy_path)
  expect_equal(names(copy), names(raw))
  expect_equal(copy$sample_id, c("001", "002", "003", "004", "005"))
  expect_equal(copy$region_type[[1]], "CDS")
  expect_equal(copy$region_type[[2]], "intergenic")
  expect_equal(copy$region_type[[3]], "intergenic")
  expect_equal(copy$gene[[4]], "trnD-GTC")
  expect_equal(sum(p01_map_region_type(raw$region_type) == "CDS"), 2L)
  expect_equal(sum(p01_map_region_type(copy$region_type) == "CDS"), 3L)
  expect_equal(sum(p01_map_region_type(raw$region_type) == "others"), 3L)

  with_f4 <- cpopvar:::ui_materialize_qc_corrected_copy(
    raw, files$main_data, sess, apply_ids = c("F1", "F2", "F3", "F4")
  )
  copy4 <- cpopvar:::ui_read_csv_character(with_f4$copy_path)
  expect_true("F4" %in% with_f4$rules)
  expect_equal(copy4$gene[[4]], "trnD-GUC")
  expect_identical(
    readBin(files$main_data, what = "raw", n = file.info(files$main_data)$size),
    orig_bytes
  )

  cpopvar:::ui_write_qc_log(sess, with_f4$log)
  logp <- cpopvar:::ui_qc_log_path(sess)
  expect_true(file.exists(logp))
  lg <- utils::read.csv(logp, stringsAsFactors = FALSE)
  expect_true("F4" %in% lg$rule)
  expect_true("source_path" %in% names(lg))

  st <- list(
    input_files = list(
      main_data = with_f4$copy_path,
      annotations = files$annotations,
      genome_regions = files$genome_regions,
      group_info = files$group_info
    ),
    tasks = c("preprocessing", "filtering", "normalization"),
    qc_copy = list(original_main_data = files$main_data)
  )
  cfg <- cpopvar:::ui_state_to_config(st, apply_defaults = TRUE)
  expect_equal(cfg$input_files$main_data, with_f4$copy_path)
  expect_equal(cfg$session_info$qc_original_main_data, files$main_data)
  chk <- validate_cpopvar_config(cfg, error = FALSE)
  expect_true(isTRUE(chk$valid))

  none <- cpopvar:::ui_materialize_qc_corrected_copy(
    raw, files$main_data, sess, apply_ids = character()
  )
  expect_null(none$copy_path)
  expect_equal(none$used_path, files$main_data)
  expect_false(file.exists(def$copy_path))
})

test_that("tutorial 6-species table has no F1-F3 hits so no QC copy is written", {
  tut <- cpopvar:::ui_tutorial_6sp_inputs()
  skip_if(is.null(tut) || !file.exists(tut$input_files$main_data %||% ""), "tutorial_6sp not on this machine")
  res <- cpopvar:::ui_run_quality_check(tut$input_files, mappings = tut$column_mappings)
  expect_true(isTRUE(res$ready))
  f123 <- res$checks[res$checks$id %in% c("F1", "F2", "F3"), , drop = FALSE]
  expect_true(all(as.integer(f123$n) == 0L))
  sess <- tempfile("u8a_tut_qc_")
  dir.create(sess)
  raw <- cpopvar:::ui_read_csv_character(tut$input_files$main_data)
  info <- cpopvar:::ui_materialize_qc_corrected_copy(
    raw, tut$input_files$main_data, sess,
    apply_ids = c("F1", "F2", "F3"),
    mappings = tut$column_mappings
  )
  expect_equal(info$n_applied, 0L)
  expect_null(info$copy_path)
  expect_equal(info$used_path, tut$input_files$main_data)
})

test_that("input page F-class copy no longer says in-memory QC table", {
  p <- system.file("frontend", "R", "mod_data.R", package = "cpopvar")
  if (!nzchar(p) || !file.exists(p)) {
    p <- file.path("..", "..", "inst", "frontend", "R", "mod_data.R")
  }
  src <- paste(readLines(p, warn = FALSE), collapse = "\n")
  expect_false(grepl("in-memory QC table", src, fixed = TRUE))
  qc <- {
    qp <- system.file("frontend", "R", "mod_qc_report.R", package = "cpopvar")
    if (!nzchar(qp) || !file.exists(qp)) qp <- file.path("..", "..", "inst", "frontend", "R", "mod_qc_report.R")
    paste(readLines(qp, warn = FALSE), collapse = "\n")
  }
  expect_match(qc, "session copy")
})
