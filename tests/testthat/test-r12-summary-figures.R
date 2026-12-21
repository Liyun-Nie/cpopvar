# Synthetic M01-M05 result tables in either session layout.
r12_sp <- c("Alpha_one", "Alpha_two", "Beta_three")

r12_write <- function(df, path, tab = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (tab) {
    utils::write.table(df, path, sep = "\t", row.names = FALSE, quote = FALSE)
  } else {
    utils::write.csv(df, path, row.names = FALSE)
  }
}

r12_common <- function(dir) {
  r12_write(data.frame(species = r12_sp, custom_label = c("A.one", "", "B.thr")),
            file.path(dir, "raw", "species_label_order.csv"))
  cfg <- list(analysis_tasks = list(
    filtering = list(parameters = list(thresholds = list(snp = 3, INDEL = 3, complex = 3, mnp = 3))),
    M01_distribution = list(parameters = list(sequence_variants = list(genome_region_stats = list(pseudocount = 1)))),
    M02_comparative = list(parameters = list(data_scoping = list(target_region_types = c("CDS", "IGS", "intron")))),
    M03_hotspot = list(parameters = list(frequency_percentile = 0.75, threshold_mode = "absolute",
                                         min_species_number = 2, min_species_ratio = 0.25)),
    M04_igs_hotspot = list(parameters = list(hotspot_parameters = list(
      frequency_percentile = 0.75, threshold_mode = "absolute", min_species_number = 2, min_species_ratio = 0.25)))
  ))
  dir.create(file.path(dir, "results"), recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(cfg, file.path(dir, "results", "config_used.yml"))
  r12_write(data.frame(species = r12_sp, filtered_snp = c(30, 20, 10), filtered_INDEL = c(8, 6, 4),
                       filtered_complex = c(2, 1, 0), filtered_mnp = c(0, 1, 0),
                       filtered_variants_IRA_only = c(40, 28, 14)),
            file.path(dir, "results", "processed_data", "P02_filtered", "filtering_species_stats.csv"))
}

r12_m01 <- function(dir) {
  b <- file.path(dir, "results", "plots", "M01_distribution")
  comp <- expand.grid(species = r12_sp, region_type = c("CDS", "IGS", "intron", "RNA"),
                      var_type = c("snp", "INDEL", "complex", "mnp"), stringsAsFactors = FALSE)
  comp$n <- (seq_len(nrow(comp)) %% 4)
  comp$pct <- 0
  r12_write(comp, file.path(b, "M01_distribution_standard", "M01_region_composition.csv"))
  cd <- file.path(b, "structural_relational", "chromosome_distribution")
  win <- expand.grid(Chr = 1:3, Start = seq(0, 8000, by = 2000))
  win$End <- win$Start + 1999
  win$Value <- (win$Start / 2000 + win$Chr) %% 3 / 1000
  win$Variant_Count <- win$Value * 1000
  r12_write(win, file.path(cd, "M01_snp_density.csv"))
  r12_write(transform(win, Value = Value / 2), file.path(cd, "M01_indel_density.csv"))
  r12_write(data.frame(Type = "IR", Shape = "triangle", Chr = rep(1:3, each = 2), Start = rep(c(6000, 8000), 3),
                       End = rep(c(6000, 8000), 3), color = "262626"),
            file.path(cd, "M01_region_markers.csv"))
  r12_write(data.frame(Chr = 1:3, Species_Name = r12_sp, Short_label = c("A.one", "A.two", "B.thr"),
                       Karyotype_Length = 10000, Display_Mode = "IRA_only"),
            file.path(cd, "M01_species_chromosome_mapping.txt"), tab = TRUE)
  sv <- file.path(b, "sequence_variants")
  r12_write(data.frame(species = r12_sp, nonsynonymous = c(5, 4, 3), synonymous = c(6, 2, 1), mixed = 0),
            file.path(sv, "cds_snp_annotation", "M01_cds_snp_species_stats.csv"))
  r12_write(data.frame(species = rep(r12_sp, each = 3), genome_region = rep(c("LSC", "IRA", "SSC"), 3),
                       INDEL = 2, snp = 1:9, snp_indel_ratio = (1:9 + 1) / 3),
            file.path(sv, "genome_region_stats", "M01_genome_region_snp_indel_ratio.csv"))
  r12_write(data.frame(species = r12_sp, min_length = 1, median_length = c(2, 3, 4), max_length = c(9, 12, 20)),
            file.path(sv, "igs_variant_features", "M01_igs_indel_species_stats_all.csv"))
  pg <- file.path(b, "structural_relational", "poigs_gene_correlation")
  r12_write(data.frame(species = rep(r12_sp, each = 4),
                       zero_pattern = rep(c("both_zero", "gene_only", "poiGS_only", "neither_zero"), 3),
                       count = 1:12),
            file.path(pg, "M01_zero_pattern_summary.csv"))
  r12_write(data.frame(species = r12_sp, n_pairs = c(10, 12, 14), spearman_r = c(0.1, -0.2, 0.3),
                       spearman_ci_low = c(-0.4, -0.6, -0.1), spearman_ci_high = c(0.5, 0.3, 0.6)),
            file.path(pg, "M01_within_species_correlation.csv"))
}

r12_m02 <- function(dir) {
  b <- file.path(dir, "results", "plots", "M02_comparative", "M02_comparative")
  raw <- expand.grid(rep = 1:4, species = r12_sp, region_type = c("CDS", "IGS", "intron"),
                     genome_region = c("LSC", "IRA", "SSC"), stringsAsFactors = FALSE)
  raw$frequency_per_kb <- ifelse(raw$region_type == "IGS", 6, 1) + raw$rep / 4
  raw$Phylogeny <- ifelse(startsWith(raw$species, "Alpha"), "A", "B")
  r12_write(raw[, c("species", "region_type", "genome_region", "Phylogeny", "frequency_per_kb")],
            file.path(b, "M02_raw_data_for_plotting.csv"))
  r12_write(data.frame(analysis_id = c("single_region_type", "single_genome_region", "single_Phylogeny",
                                       "dual_genome_region_region_type", "dual_region_type_genome_region"),
                       alpha = 0.05),
            file.path(b, "M02_test_results.csv"))
  ph <- data.frame(
    analysis_id = c("single_region_type", "single_region_type", "single_genome_region",
                    "dual_region_type_genome_region", "dual_region_type_genome_region"),
    method = "Dunn",
    group1 = c("CDS", "IGS", "LSC", "CDS", "CDS"),
    group2 = c("IGS", "intron", "SSC", "IGS", "IGS"),
    p_adj = c(0.0001, 0.002, 0.6, 0.001, 0.03),
    fixed_level = c("pooled", "pooled", "pooled", "LSC", "SSC"),
    level1 = c("CDS", "IGS", "LSC", "CDS", "CDS"),
    level2 = c("IGS", "intron", "SSC", "IGS", "IGS")
  )
  r12_write(ph, file.path(b, "M02_posthoc_comparisons.csv"))
}

r12_m03 <- function(dir) {
  b <- file.path(dir, "results", "plots", "M03_hotspot", "M03_hotspot")
  cand <- data.frame(species = c(r12_sp, r12_sp[1:2], r12_sp[3]),
                     gene = c("rps16", "rps16", "rps16", "psbK", "psbK", "ycf1"),
                     genome_region = "LSC", frequency_per_kb = c(9, 8, 7, 6, 5, 4), is_potential_hotspot = TRUE)
  r12_write(cand, file.path(b, "M03_candidate_hotspots.csv"))
  fr <- expand.grid(species = r12_sp, gene = c("rps16", "psbK", "ycf1", "matK"), stringsAsFactors = FALSE)
  fr$genome_region <- "LSC"
  fr$frequency_per_kb <- seq_len(nrow(fr)) / 2
  r12_write(fr, file.path(b, "M03_hotspot_data_cleaned.csv"))
  r12_write(data.frame(gene = c("rps16", "psbK"), num_species = c(3, 2)), file.path(b, "M03_core_shared_hotspots.csv"))
}

r12_m04 <- function(dir) {
  b <- file.path(dir, "results", "plots", "M04_poigs_hotspot_engine", "M04_igs_hotspot")
  cand <- data.frame(species = c(r12_sp[1:2], r12_sp, r12_sp[3]),
                     poiGS_ID = c("poiGS_psaI-accD", "poiGS_psaI-accD", rep("poiGS_rpl22-rps19", 3), "poiGS_ndhC-ndhK"),
                     frequency_per_kb = c(20, 18, 9, 8, 7, 5), is_potential_hotspot = TRUE)
  r12_write(cand, file.path(b, "M04_candidate_poigs_hotspots.csv"))
  fr <- expand.grid(species = r12_sp, poiGS_ID = c("poiGS_psaI-accD", "poiGS_rpl22-rps19", "poiGS_ndhC-ndhK"),
                    stringsAsFactors = FALSE)
  fr$frequency_per_kb <- seq_len(nrow(fr))
  r12_write(fr, file.path(b, "M04_poigs_frequencies.csv"))
  r12_write(data.frame(poiGS_ID = c("poiGS_psaI-accD", "poiGS_rpl22-rps19"), num_species = c(2, 3)),
            file.path(b, "M04_core_shared_poigs_hotspots.csv"))
}

r12_m05 <- function(dir, igs = c("IGS_accD-psaI", "IGS_rps19-rpl22")) {
  b <- file.path(dir, "results", "plots", "M05_hotspot_ideogram")
  mk <- data.frame(
    Chr = c(1, 2, 3, 1, 2, 1, 2, 1, 2, 3),
    position = c(1000, 1100, 1200, 3000, 3100, 5000, 5100, 7000, 7100, 7200),
    species = r12_sp[c(1, 2, 3, 1, 2, 1, 2, 1, 2, 3)],
    hotspot_type = c("CDS", "CDS", "CDS", "CDS", "CDS", "poiGS", "poiGS", "poiGS", "poiGS", "poiGS"),
    genome_region = "x",
    gene_or_region = c("rps16", "rps16", "rps16", "psbK", "psbK", igs[1], igs[1], igs[2], igs[2], igs[2]),
    num_species_shared = 3, color = "D55E00"
  )
  r12_write(mk, file.path(b, "M05_hotspot_markers_sorted.csv"))
  r12_write(data.frame(Type = "IR", Shape = "triangle", Chr = rep(1:3, each = 2), Start = rep(c(6000, 8000), 3),
                       End = rep(c(6000, 8000), 3), color = "262626"),
            file.path(b, "M05_hotspot_markers.csv"))
  r12_write(data.frame(Chr = 1:3, Species_Name = r12_sp, Short_label = "x", Karyotype_Length = 10000,
                       Display_Mode = "IRA_only"),
            file.path(b, "M05_species_chromosome_mapping.txt"), tab = TRUE)
}

r12_writers <- list(M01_distribution = r12_m01, M02_comparative = r12_m02, M03_hotspot = r12_m03,
                    M04_igs_hotspot = r12_m04, M05_hotspot_ideogram = r12_m05)

r12_cli_session <- function(root = tempfile("r12cli_")) {
  sess <- file.path(root, "app_data", "sessions", "cli_all")
  r12_common(sess)
  for (w in r12_writers) w(sess)
  sess
}

r12_ui_jobs <- function(root = tempfile("r12ui_"), modules = names(r12_writers), fp = NULL, status = NULL,
                        extra = NULL) {
  jobs <- character()
  all <- c("preprocessing", modules, extra)
  for (i in seq_along(all)) {
    m <- all[[i]]
    id <- sprintf("ui_%s_%02d", sub("_.*$", "", m), i)
    dir <- file.path(root, id)
    r12_common(dir)
    if (m %in% names(r12_writers)) r12_writers[[m]](dir)
    run <- list(session_id = id, module = m, status = status[[m]] %||% "complete")
    f <- fp[[m]] %||% "fp1"
    if (m == "preprocessing") run$fingerprint <- f else run$pre_fingerprint <- f
    yaml::write_yaml(run, file.path(dir, "ui_run.yml"))
    jobs <- c(jobs, dir)
  }
  jobs
}

r12_png_size <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con))
  b <- readBin(con, "raw", 24L)
  c(width = sum(as.integer(b[17:20]) * 256^(3:0)), height = sum(as.integer(b[21:24]) * 256^(3:0)))
}

# First-page size in points, c(width, height). pdftools is used when it is
# installed; otherwise the MediaBox is searched in the plain file and in the
# deflated object streams that cairo writes (base R only).
r12_pdf_page_pt <- function(path) {
  if (requireNamespace("pdftools", quietly = TRUE)) {
    sz <- pdftools::pdf_pagesize(path)
    return(c(sz$width[[1]], sz$height[[1]]))
  }
  raw <- readBin(path, "raw", file.size(path))
  find_box <- function(r) {
    txt <- iconv(rawToChar(r[r != as.raw(0)]), "latin1", "ASCII", sub = " ")
    m <- regmatches(txt, regexpr("/MediaBox *\\[[^]]*\\]", txt))
    if (!length(m)) {
      return(NULL)
    }
    v <- as.numeric(strsplit(trimws(gsub("/MediaBox|\\[|\\]", "", m)), "\\s+")[[1]])
    c(v[3] - v[1], v[4] - v[2])
  }
  box <- find_box(raw)
  if (!is.null(box)) {
    return(box)
  }
  scan <- raw
  scan[scan == as.raw(0)] <- as.raw(32)
  lat <- rawToChar(scan)
  Encoding(lat) <- "bytes"
  pos <- gregexpr("stream\r?\n", lat, useBytes = TRUE)[[1]]
  lens <- attr(pos, "match.length")
  ends <- gregexpr("endstream", lat, useBytes = TRUE)[[1]]
  for (i in seq_along(pos)) {
    p <- pos[[i]]
    if (p < 1L) next
    e <- ends[ends > p][1]
    if (is.na(e)) next
    chunk <- raw[(p + lens[[i]]):(e - 1L)]
    dec <- tryCatch(memDecompress(chunk, type = "gzip"), error = function(err) NULL)
    if (!is.null(dec)) {
      box <- find_box(dec)
      if (!is.null(box)) {
        return(box)
      }
    }
  }
  NULL
}

r12_quiet <- function(expr) {
  out <- NULL
  utils::capture.output(out <- force(expr))
  out
}

test_that("command-line session layout yields one figure and companion files", {
  sess <- r12_cli_session()
  out_dir <- tempfile("r12out_")
  res <- r12_quiet(build_summary_figures(sess, out_dir, highlight_loci = c("rps16", "accD-psaI")))
  expected <- c("summary_figure.pdf", "summary_figure.png",
                "summary_figure_sources.csv", "summary_figure_legend.txt", "summary_config_used.yml")
  expect_true(all(file.exists(file.path(out_dir, expected))))
  expect_true(all(file.exists(unlist(res))))
  info <- attr(res, "figure_info")
  expect_equal(nrow(info), 1L)
  expect_true(all(info$width_mm == 210))
  expect_true(all(info$height_mm == 297))
  expect_true(all(info$content_mm <= 291))
  expect_false(any(file.exists(file.path(out_dir, c("summary_Q1Q2.pdf", "summary_Q3Q4.pdf")))))
  px <- r12_png_size(res$figure_png)
  expect_lt(abs(unname(px[["width"]]) - 210 / 25.4 * 300), 1.5)
  expect_lt(abs(unname(px[["height"]]) - 297 / 25.4 * 300), 1.5)
  box <- r12_pdf_page_pt(res$figure_pdf)
  expect_length(box, 2L)
  expect_lt(abs(box[[1]] / 72 * 25.4 - 210), 0.5)
  expect_lt(abs(box[[2]] / 72 * 25.4 - 297), 0.5)

  src <- utils::read.csv(res$sources, stringsAsFactors = FALSE)
  expect_true(all(src$figure == "summary"))
  expect_setequal(unique(src$panel), sprintf("(%s)", letters[1:14]))
  used <- src[src$status == "used", ]
  expect_true(nrow(used) > 0L)
  expect_true(all(file.exists(file.path(used$source_session_dir, used$source_file))))
  expect_true(all(src$status == "used"))

  leg <- readLines(res$legend, encoding = "UTF-8")
  expect_true(any(grepl("^\\(k\\) M02 dual-factor", leg)))
  expect_true(any(grepl("^\\(a\\) Variants retained", leg)))
  expect_true(any(grepl("accD\u2013psaI", leg)))
  expect_false(any(grepl("p = |p-value|P = ", leg)))
  cfg <- yaml::read_yaml(res$config)
  expect_equal(cfg$parameters$m02_dual, "genome_region x region_type")
  expect_equal(unlist(cfg$parameters$m02_single), c("region_type", "genome_region"))
  expect_equal(unlist(cfg$species_labels), c("A. one", "A. two", "B. thr"))
})

test_that("app job layout finds every table and reads P02 from the M01 job", {
  jobs <- r12_ui_jobs()
  out_dir <- tempfile("r12out_")
  res <- r12_quiet(build_summary_figures(jobs, out_dir, m02_dual = "region_type x genome_region"))
  src <- utils::read.csv(res$sources, stringsAsFactors = FALSE)
  expect_true(all(src$status == "used"))
  expect_true(all(file.exists(file.path(src$source_session_dir, src$source_file))))
  p02 <- src[src$module == "P02", ]
  expect_true(all(grepl("^ui_M01_", p02$source_job)))
  for (m in c("M02", "M03", "M04", "M05")) {
    expect_true(all(grepl(sprintf("^ui_%s_", m), src$source_job[src$module == m])))
  }
  cfg <- yaml::read_yaml(res$config)
  expect_equal(unlist(cfg$pre_fingerprint), "fp1")
})

test_that("inconsistent jobs are refused with the jobs named", {
  root <- tempfile("r12bad_")
  jobs <- r12_ui_jobs(root, fp = list(M03_hotspot = "fp2"))
  expect_error(build_summary_figures(jobs, tempfile()), "pre_fingerprint.*ui_M03_04 = fp2")

  jobs <- r12_ui_jobs(tempfile("r12dup_"), extra = "M02_comparative")
  expect_error(build_summary_figures(jobs, tempfile()), "More than one job for M02: ui_M02_03, ui_M02_07")

  jobs <- r12_ui_jobs(tempfile("r12run_"), status = list(M01_distribution = "running"))
  expect_error(build_summary_figures(jobs, tempfile()), "not complete: ui_M01_02 \\(status: running\\)")

  sess <- r12_cli_session()
  r12_m05(sess, igs = c("IGS_accD-psaI", "IGS_ndhC-ndhK"))
  expect_error(build_summary_figures(sess, tempfile()), "Re-run M05 with the same hotspot settings")
  expect_error(build_summary_figures(sess, tempfile()), "IGS missing in M05: rpl22-rps19")
})

test_that("a missing module is refused with the missing modules listed, and nothing is drawn", {
  jobs <- r12_ui_jobs(modules = c("M01_distribution", "M02_comparative", "M03_hotspot", "M05_hotspot_ideogram"))
  out_dir <- tempfile("r12miss_")
  expect_error(build_summary_figures(jobs, out_dir), "Missing module\\(s\\): M04")
  expect_false(dir.exists(out_dir))
  jobs2 <- r12_ui_jobs(tempfile("r12miss2_"), modules = c("M01_distribution", "M02_comparative", "M05_hotspot_ideogram"))
  expect_error(build_summary_figures(jobs2, tempfile()), "Missing module\\(s\\): M03, M04")
  # a command-line session without M04 results
  sess <- r12_cli_session()
  unlink(file.path(sess, "results", "plots", "M04_poigs_hotspot_engine"), recursive = TRUE)
  expect_error(build_summary_figures(sess, tempfile()), "Missing module\\(s\\): M04")
})

test_that("highlight loci accept either gene order and species-level M02 factors are refused", {
  key <- cpopvar:::summary_highlight_match
  expect_true(key("poiGS_accD-psaI", "psaI-accD", interval = TRUE))
  expect_true(key("IGS_psaI-accD", "accD-psaI", interval = TRUE))
  expect_false(key("poiGS_accD-psbA", "accD-psaI", interval = TRUE))
  expect_equal(key(c("rps16", "psbK"), "rps16"), c(TRUE, FALSE))

  sess <- r12_cli_session()
  a <- r12_quiet(build_summary_figures(sess, tempfile("r12h1_"), highlight_loci = "accD-psaI"))
  b <- r12_quiet(build_summary_figures(sess, tempfile("r12h2_"), highlight_loci = "psaI-accD"))
  la <- readLines(a$legend, encoding = "UTF-8")
  lb <- readLines(b$legend, encoding = "UTF-8")
  expect_equal(la[grepl("highlighted", la)], lb[grepl("highlighted", lb)])
  expect_true(any(grepl("Ringed: highlighted loci \\(accD\u2013psaI\\)", la)))

  expect_error(build_summary_figures(sess, tempfile(), m02_single = "Phylogeny"), "does not vary within species")
  expect_error(build_summary_figures(sess, tempfile(), m02_dual = c("region_type", "Phylogeny")),
               "does not vary within species")
  expect_error(build_summary_figures(sess, tempfile(), m02_single = "Life_form"), "does not vary within species")
})

test_that("reporting task writes summary figures and only warns on failure", {
  sess <- r12_cli_session()
  paths <- list(base = sess, results = file.path(sess, "results"), plots = file.path(sess, "results", "plots"))
  out <- r12_quiet(cpopvar:::reporting_summary_figures(paths, NULL))
  expect_true(file.exists(file.path(paths$plots, "summary_report", "summary_figure.pdf")))
  expect_true(file.exists(out$figure_png))

  r12_m05(sess, igs = c("IGS_accD-psaI", "IGS_ndhC-ndhK"))
  log <- utils::capture.output(bad <- cpopvar:::reporting_summary_figures(paths, NULL))
  expect_null(bad)
  expect_true(any(grepl("Summary figures not generated", log)))
})

test_that("reporting skips the summary figure without a warning when M01-M05 are not all there", {
  sess <- r12_cli_session()
  unlink(file.path(sess, "results", "plots", "M04_poigs_hotspot_engine"), recursive = TRUE)
  paths <- list(base = sess, results = file.path(sess, "results"), plots = file.path(sess, "results", "plots"))
  warned <- FALSE
  log <- utils::capture.output(withCallingHandlers(
    res <- cpopvar:::reporting_summary_figures(paths, NULL),
    warning = function(w) {
      warned <<- TRUE
      invokeRestart("muffleWarning")
    }
  ))
  expect_null(res)
  expect_false(warned)
  expect_false(dir.exists(file.path(paths$plots, "summary_report")))
  expect_true(any(grepl("skipped", log) & grepl("M04", log)))
  expect_false(any(grepl("warning|WARN", log, ignore.case = TRUE)))
  # only M01 and M03 present
  unlink(file.path(sess, "results", "plots", "M02_comparative"), recursive = TRUE)
  unlink(file.path(sess, "results", "plots", "M05_hotspot_ideogram"), recursive = TRUE)
  log <- utils::capture.output(res <- cpopvar:::reporting_summary_figures(paths, NULL))
  expect_null(res)
  expect_true(any(grepl("no results for M02, M04, M05", log)))
})

test_that("the reporting task with only some modules skips the figure and still succeeds", {
  sess <- r12_cli_session()
  unlink(file.path(sess, "results", "plots", c("M02_comparative", "M04_poigs_hotspot_engine", "M05_hotspot_ideogram")),
         recursive = TRUE)
  ctx <- list(
    metadata = list(session_id = "partial", config_data = list()),
    session_paths = list(base = sess, results = file.path(sess, "results"), plots = file.path(sess, "results", "plots"))
  )
  testthat::local_mocked_bindings(
    convert_plots_for_reporting = function(...) list(success = TRUE, total_converted = 0L),
    generate_final_report = function(...) list(success = TRUE, output_path = "Final_Analysis_Report.md")
  )
  log <- utils::capture.output(res <- cpopvar:::execute_generate_report_task(list(), ctx, list(summary_figure = list())))
  expect_true(res$success)
  expect_null(res$summary_figures)
  expect_false(dir.exists(file.path(sess, "results", "plots", "summary_report")))
  expect_true(any(grepl("Summary figure skipped", log)))
})

test_that("summary figure source has no hex colour literals or image packages", {
  p <- testthat::test_path("..", "..", "R", "summary_figure.R")
  if (!file.exists(p)) {
    skip("package R sources not available")
  }
  src <- readLines(p, warn = FALSE, encoding = "UTF-8")
  expect_false(any(grepl("\"#[0-9A-Fa-f]{6}", src)))
  expect_false(any(grepl("magick::|pdftools::|ggforce|ggnewscale|ragg::", src)))
  expect_true(any(grepl("Composition of variants (%)", src, fixed = TRUE)))
})

test_that("summary figure theme: 12 / 7 / 6 pt, never bold, one family", {
  st <- cpopvar:::cpop_style(NULL)
  fam <- cpopvar:::summary_font_family()
  expect_true(fam %in% c("Arial", "Liberation Sans", "Helvetica", "sans"))
  th <- cpopvar:::summary_theme(st, fam)
  expect_equal(th$plot.tag$size, 12)
  expect_equal(th$axis.title$size, 7)
  for (nm in c("axis.text", "legend.text", "legend.title", "strip.text", "text")) {
    expect_equal(th[[nm]]$size, 6, info = nm)
  }
  texts <- Filter(function(el) inherits(el, "ggplot2::element_text"), as.list(th))
  expect_true(length(texts) > 5)
  for (nm in names(texts)) {
    face <- texts[[nm]]$face
    expect_false(!is.null(face) && grepl("bold", face), info = nm)
    expect_true(is.null(texts[[nm]]$family) || identical(texts[[nm]]$family, fam), info = nm)
  }
  expect_identical(cpopvar:::summary_text_size(6), 6 / ggplot2::.pt)
})

test_that("panel letters are (a), (b), ... in one sequence and pages split by row height", {
  sess <- r12_cli_session()
  res <- r12_quiet(build_summary_figures(sess, tempfile("r12lt_")))
  leg <- readLines(res$legend, encoding = "UTF-8")
  letters_found <- sub("^(\\([a-z]+\\)) .*$", "\\1", leg[grepl("^\\([a-z]+\\) ", leg)])
  expect_equal(letters_found, sprintf("(%s)", letters[1:14]))

  rows <- list(list(height = 150), list(height = 100), list(height = 100))
  pages <- cpopvar:::summary_paginate(rows)
  expect_length(pages, 2L)
  expect_equal(vapply(pages, function(p) p$height, numeric(1)), c(250, 100))
  expect_length(cpopvar:::summary_paginate(rows[2:3]), 1L)
})

test_that("summary figure text in the PDF is not bold", {
  sess <- r12_cli_session()
  res <- r12_quiet(build_summary_figures(sess, tempfile("r12pf_")))
  raw <- readBin(res$figure_pdf, "raw", file.size(res$figure_pdf))
  txt <- iconv(rawToChar(raw[raw != as.raw(0)]), "latin1", "ASCII", sub = " ")
  fonts <- unique(regmatches(txt, gregexpr("/(BaseFont|FontName) */[A-Za-z+-]+", txt))[[1]])
  expect_true(length(fonts) > 0L)
  expect_false(any(grepl("Bold", fonts)))
})

# ---------------------------------------------------------------------------
# B3: output_settings.generate_report and the summary_figure parameters
# ---------------------------------------------------------------------------

r12_b3_config <- function(generate_report, tasks = list(), reporting = NULL) {
  at <- list(
    preprocessing = list(enabled = TRUE),
    M01_distribution = list(enabled = TRUE)
  )
  if (!is.null(reporting)) {
    at$reporting <- reporting
  }
  list(
    session_info = list(session_id = "b3"),
    input_files = list(main_data = "x.csv"),
    column_mappings = list(main_data = list(species = "species")),
    analysis_tasks = at,
    output_settings = list(generate_report = generate_report)
  )
}

test_that("generate_report = true appends reporting at the end of the task list", {
  cfg <- cpopvar:::apply_generate_report_switch(r12_b3_config(TRUE))
  expect_identical(names(cfg$analysis_tasks), c("preprocessing", "M01_distribution", "reporting"))
  expect_true(cfg$analysis_tasks$reporting$enabled)
  off <- cpopvar:::apply_generate_report_switch(r12_b3_config(FALSE))
  expect_false("reporting" %in% names(off$analysis_tasks))
  unset <- r12_b3_config(TRUE)
  unset$output_settings <- NULL
  expect_false("reporting" %in% names(cpopvar:::apply_generate_report_switch(unset)$analysis_tasks))
})

test_that("an explicit reporting entry is left as written", {
  listed <- r12_b3_config(TRUE, reporting = list(enabled = TRUE, parameters = list(summary_figure = list(max_loci = 10))))
  out <- cpopvar:::apply_generate_report_switch(listed)
  expect_identical(out$analysis_tasks, listed$analysis_tasks)
  off <- r12_b3_config(TRUE, reporting = list(enabled = FALSE))
  expect_false(cpopvar:::apply_generate_report_switch(off)$analysis_tasks$reporting$enabled)
})

test_that("cpopvar_config enables reporting from generate_report and passes summary_figure", {
  cfg <- cpopvar_config("x.csv", tasks = "M01_distribution",
                        output_settings = list(generate_report = TRUE),
                        task_options = list(reporting = list(summary_figure = list(
                          highlight_loci = c("rps16", "accD-psaI"), m02_dual = c("genome_region", "region_type"),
                          max_loci = 20))))
  expect_true(cfg$analysis_tasks$reporting$enabled)
  expect_identical(cfg$analysis_tasks$reporting$parameters$summary_figure$max_loci, 20)
  none <- cpopvar_config("x.csv", tasks = "M01_distribution")
  expect_false(none$analysis_tasks$reporting$enabled)
})

test_that("the configuration check rejects unknown summary_figure keys and species-level factors", {
  bad <- function(sf) {
    cfg <- r12_b3_config(FALSE, reporting = list(enabled = TRUE, parameters = list(summary_figure = sf)))
    validate_cpopvar_config(cfg)
  }
  expect_true(bad(list(enabled = TRUE, max_loci = 20, m02_single = "region_type"))$valid)
  r <- bad(list(highlight = "rps16"))
  expect_false(r$valid)
  expect_match(r$errors[[1]]$message, "unknown key\\(s\\): highlight")
  expect_match(bad(list(m02_single = "Phylogeny"))$errors[[1]]$message, "not a within-species factor")
  expect_match(bad(list(m02_dual = c("region_type", "Life_form")))$errors[[1]]$message, "Life_form")
  expect_false(bad(list(max_loci = 0))$valid)
  expect_false(bad(list(enabled = "yes"))$valid)
  expect_error(cpopvar_config("x.csv", tasks = "M01_distribution",
                              task_options = list(reporting = list(summary_figure = list(foo = 1)))),
               "unknown key")
})

test_that("summary_figure parameters reach build_summary_figures; enabled = false skips", {
  sess <- r12_cli_session()
  paths <- list(base = sess, results = file.path(sess, "results"), plots = file.path(sess, "results", "plots"))
  seen <- NULL
  testthat::local_mocked_bindings(build_summary_figures = function(...) {
    seen <<- list(...)
    stop("stop here")
  })
  log <- utils::capture.output(res <- cpopvar:::reporting_summary_figures(
    paths, NULL, params = list(highlight_loci = c("rps16"), m02_dual = c("region_type", "genome_region"), max_loci = 12)))
  expect_null(res)
  expect_identical(seen$highlight_loci, "rps16")
  expect_identical(seen$m02_dual, c("region_type", "genome_region"))
  expect_identical(seen$max_loci, 12)
  expect_null(seen$m02_single)
  seen <- NULL
  log <- utils::capture.output(res <- cpopvar:::reporting_summary_figures(paths, NULL, params = list(enabled = FALSE)))
  expect_null(seen)
  expect_true(any(grepl("enabled is false", log)))
})

# ---------------------------------------------------------------------------
# B2: Report page and the ui_reporting_<time> job
# ---------------------------------------------------------------------------

r12rep_project <- function(fp = NULL, status = NULL, started = TRUE) {
  proj <- withr::local_tempdir(.local_envir = parent.frame())
  jobs <- r12_ui_jobs(file.path(proj, "app_data", "sessions"), fp = fp, status = status)
  if (isTRUE(started)) {
    for (i in seq_along(jobs)) {
      cpopvar::ui_write_run_record(jobs[[i]], list(started = format(as.POSIXct("2026-12-15 10:00:00") + 60 * i,
                                                                    "%Y-%m-%d %H:%M:%S")))
    }
  }
  list(proj = proj, jobs = jobs, ids = basename(jobs))
}

test_that("Report candidates and plan: newest finished run per question on the same preprocessing", {
  x <- r12rep_project(fp = list(M03_hotspot = "fpOLD"), status = list(M02_comparative = "running"))
  cands <- cpopvar:::ui_report_candidates(x$proj)
  expect_setequal(cands$key, c("PRE", "M01", "M03", "M04", "M05"))
  expect_false("M02" %in% cands$key)
  plan <- cpopvar:::ui_report_plan(cands)
  st <- stats::setNames(plan$state, plan$key)
  expect_equal(st[["M01"]], "ready")
  expect_equal(st[["M03"]], "changed")
  expect_equal(st[["M02"]], "missing")
  expect_true(is.na(plan$selected[plan$key == "M02"]))
  expect_equal(attr(plan, "reference_fingerprint"), "fp1")
  # a newer run with the same preprocessing wins; an older compatible run is kept as a choice
  dir <- file.path(x$proj, "app_data", "sessions", "ui_M01_newer")
  dir.create(dir)
  yaml::write_yaml(list(session_id = "ui_M01_newer", module = "M01", status = "complete", pre_fingerprint = "fp1",
                        started = "2026-12-16 08:00:00"), file.path(dir, "ui_run.yml"))
  plan2 <- cpopvar:::ui_report_plan(cpopvar:::ui_report_candidates(x$proj))
  expect_equal(plan2$selected[plan2$key == "M01"], "ui_M01_newer")
  expect_equal(plan2$n_choices[plan2$key == "M01"], 2L)
  # a project without finished runs
  empty <- cpopvar:::ui_report_plan(cpopvar:::ui_report_candidates(withr::local_tempdir()))
  expect_true(all(empty$state == "missing"))
})

test_that("Report check: same preprocessing, complete runs, M05 matching M03/M04", {
  x <- r12rep_project()
  cands <- cpopvar:::ui_report_candidates(x$proj)
  sel <- stats::setNames(x$ids[c(1, 2, 3, 4, 5, 6)], c("PRE", "M01", "M02", "M03", "M04", "M05"))
  expect_true(cpopvar:::ui_report_check(sel, cands)$ok)
  expect_false(cpopvar:::ui_report_check(character(), cands)$ok)
  # an incomplete choice is refused with the missing modules named
  part <- cpopvar:::ui_report_check(sel[c("PRE", "M01", "M02", "M03", "M05")], cands)
  expect_false(part$ok)
  expect_match(paste(part$problems, collapse = " "), "Run M04 first: the summary figure needs all of M01")
  none4 <- cpopvar:::ui_report_check(sel[c("M01", "M02")], cands)
  expect_match(paste(none4$problems, collapse = " "), "Run M03, M04, M05 first")
  # a run built on other preprocessing
  y <- r12rep_project(fp = list(M03_hotspot = "fp2"))
  sel_y <- stats::setNames(y$ids[c(2, 3, 4)], c("M01", "M02", "M03"))
  chk <- cpopvar:::ui_report_check(sel_y, cpopvar:::ui_report_candidates(y$proj))
  expect_false(chk$ok)
  expect_match(chk$problems[[1]], "different preprocessing")
  expect_match(chk$problems[[1]], "ui_M03_04")
  # M05 drawn from other hotspots than the chosen M03/M04
  z <- r12rep_project()
  r12_m05(z$jobs[[6]], igs = c("IGS_accD-psaI", "IGS_ndhC-ndhK"))
  chk_z <- cpopvar:::ui_report_check(stats::setNames(z$ids[2:6], c("M01", "M02", "M03", "M04", "M05")),
                                     cpopvar:::ui_report_candidates(z$proj))
  expect_false(chk_z$ok)
  expect_match(paste(chk_z$problems, collapse = " "), "Re-run M05")
})

test_that("Report options: within-species M02 factors keep the genome_region x region_type default", {
  x <- r12rep_project()
  m02 <- x$jobs[[3]]
  opts <- cpopvar:::ui_report_m02_options(m02)
  expect_true(all(opts$single %in% c("region_type", "genome_region", "var_type")))
  expect_false(any(c("Phylogeny", "Life_form") %in% opts$single))
  def <- cpopvar:::ui_report_m02_defaults(opts)
  expect_identical(def$dual, c("genome_region", "region_type"))
  def2 <- cpopvar:::ui_report_m02_defaults(list(single = "region_type", dual = list(c("region_type", "genome_region"))))
  expect_identical(def2$dual, c("region_type", "genome_region"))
  expect_null(cpopvar:::ui_report_m02_defaults(list(single = character(), dual = list()))$dual)
  hl <- cpopvar:::ui_report_highlight_choices(x$jobs[[4]], x$jobs[[5]])
  expect_true(length(hl) > 0L)
  expect_false(any(grepl("^(IGS|poiGS)_", hl)))
  expect_length(cpopvar:::ui_report_highlight_choices(NULL, NULL), 0L)
})

test_that("a summary job writes figure, thumbnail, sources and legend inside its own folder", {
  x <- r12rep_project()
  src_before <- unlist(lapply(x$jobs, function(d) tools::md5sum(list.files(d, recursive = TRUE, full.names = TRUE))))
  sel <- stats::setNames(x$ids[2:6], c("M01", "M02", "M03", "M04", "M05"))
  res <- r12_quiet(cpopvar::ui_start_summary_job(
    x$proj, sel, list(m02_dual = c("region_type", "genome_region"), highlight_loci = "rps16"),
    session_id = "ui_reporting_20261216_090000", background = FALSE))
  sess <- res$session_path
  expect_equal(basename(sess), "ui_reporting_20261216_090000")
  rec <- cpopvar:::ui_read_run_record(sess)
  expect_equal(rec$module, "reporting")
  expect_equal(rec$status, "complete")
  expect_equal(unlist(rec$source_jobs)[["M03"]], x$ids[[4]])
  expect_equal(rec$pre_fingerprint, "fp1")
  sm <- file.path(sess, "results", "plots", "summary_report")
  expect_true(all(file.exists(file.path(sm, c("summary_figure.pdf", "summary_figure.png", "summary_figure_sources.csv",
                                             "summary_figure_legend.txt", "summary_config_used.yml")))))
  thumb <- file.path(sess, "results", "display_copies", "thumbs", "summary_figure.png")
  expect_true(file.exists(thumb))
  expect_equal(unname(r12_png_size(thumb)["width"]), cpopvar:::cpop_thumb_width_px())
  cfg <- yaml::read_yaml(file.path(sm, "summary_config_used.yml"))
  expect_equal(unlist(cfg$parameters$highlight_loci), "rps16")
  expect_match(cfg$parameters$m02_dual, "region_type x genome_region")
  # the source jobs were only read
  src_after <- unlist(lapply(x$jobs, function(d) tools::md5sum(list.files(d, recursive = TRUE, full.names = TRUE))))
  expect_identical(src_after, src_before)
  # status, progress markers, Recent row
  st <- cpopvar::ui_read_session_status(sess)
  expect_equal(st$status, "complete")
  prog <- cpopvar::ui_parse_task_progress_from_log(st$log_path)
  expect_true(all(c("start", "complete") %in% prog$event) || nrow(prog) >= 1L)
  rows <- cpopvar::ui_recent_run_rows(x$proj, current_fingerprint = "fp1", cache = new.env())
  row <- rows[rows$session_id == "ui_reporting_20261216_090000", ]
  expect_equal(row$module, "reporting")
  expect_equal(row$tool, "REP Summary figure")
  expect_equal(row$status, "Done")
  expect_match(row$settings, "5 source runs")
  # result page resources: main figure with thumbnail, legend draft, panel sources table
  copies <- cpopvar::ui_ensure_display_copies(sess, "reporting")
  expect_equal(vapply(copies, function(c) c$name, ""), "summary_figure.png")
  expect_false(copies[[1]]$thumb_is_source)
  groups <- cpopvar:::ui_catalog_view_groups("reporting", cpopvar:::ui_catalog_order_copies("reporting", copies))
  expect_length(groups, 1L)
  expect_match(cpopvar:::ui_legend_note_text("reporting", sess), "\\(a\\)")
  arts <- cpopvar::ui_list_module_artifacts(sess, "reporting")
  expect_true(all(c("summary_figure.pdf", "summary_figure.png", "summary_figure_sources.csv",
                    "summary_figure_legend.txt") %in% arts$name))
  # the export package recognises the job
  pkg <- cpopvar::ui_build_export_package(x$proj, rows[rows$session_id == "ui_reporting_20261216_090000", ],
                                          dest = file.path(x$proj, "exports", "t"), zip = FALSE)
  files <- pkg$manifest$file
  expect_true(any(grepl("ui_reporting_20261216_090000_REP/figures/summary_figure.pdf", files, fixed = TRUE)))
  expect_true(any(grepl("/tables/summary_figure_sources.csv", files, fixed = TRUE)))
  expect_true(any(grepl("/tables/summary_config_used.yml", files, fixed = TRUE)))
  expect_match(readLines(file.path(pkg$dest, "ui_reporting_20261216_090000_REP", "methods.md"), warn = FALSE)[1], "Methods record")
  expect_match(paste(readLines(file.path(pkg$dest, "ui_reporting_20261216_090000_REP", "methods.md"), warn = FALSE),
                     collapse = "\n"), "no test or statistic was computed")
})

test_that("a summary job refuses an incomplete choice; bad choices stop before any job exists", {
  x <- r12rep_project()
  sel <- stats::setNames(x$ids[c(2, 3, 4, 6)], c("M01", "M02", "M03", "M05"))
  expect_error(cpopvar::ui_start_summary_job(x$proj, sel, session_id = "ui_reporting_gap", background = FALSE),
               "Run M04 first")
  expect_false(any(grepl("^ui_reporting", list.files(file.path(x$proj, "app_data", "sessions")))))
  y <- r12rep_project(fp = list(M03_hotspot = "fp2"))
  bad <- stats::setNames(y$ids[c(2, 4)], c("M01", "M03"))
  expect_error(cpopvar::ui_start_summary_job(y$proj, bad, background = FALSE), "different preprocessing")
  expect_false(any(grepl("^ui_reporting", list.files(file.path(y$proj, "app_data", "sessions")))))
  expect_error(cpopvar::ui_start_summary_job(y$proj, character(), background = FALSE), "at least one")
})

test_that("reporting module aliases, Recent filter and page ids", {
  expect_equal(cpopvar:::ui_canonical_module("REP"), "reporting")
  expect_equal(cpopvar:::ui_canonical_module("reporting"), "reporting")
  expect_equal(cpopvar:::ui_pretty_tool_name("reporting"), "REP Summary figure")
  expect_equal(cpopvar:::ui_page_for_module("reporting"), "report")
  expect_equal(cpopvar:::ui_normalize_page("report"), "report")
  expect_equal(cpopvar:::ui_normalize_page("qc_report"), "qc")
  expect_equal(cpopvar:::ui_module_short_id("reporting"), "REP")
  pages_file <- src_tree_file("inst", "frontend", "R", "mod_pages.R")
  skip_if_no_src(pages_file)
  rec <- paste(readLines(pages_file, warn = FALSE), collapse = "\n")
  expect_match(rec, "\"Report\" = \"reporting\"", fixed = TRUE)
})

test_that("Report page: automatic choice, state per question, compatibility and the job request", {
  root <- system.file("frontend", "R", package = "cpopvar")
  if (!nzchar(root) || !dir.exists(root)) root <- file.path("inst", "frontend", "R")
  env <- new.env(parent = globalenv())
  for (f in list.files(root, pattern = "[.]R$", full.names = TRUE)) sys.source(f, envir = env)
  x <- r12rep_project(fp = list(M03_hotspot = "fp2"))
  started <- NULL
  shiny::testServer(
    env$mod_report_server,
    args = list(start_summary = function(sources, options) started <<- list(sources = sources, options = options),
                output_dir = x$proj),
    {
      session$flushReact()
      cd <- cands()
      pl <- plan()
      expect_equal(pl$state[pl$key == "M03"], "changed")
      sel <- stats::setNames(pl$selected, pl$key)
      sel <- sel[!is.na(sel)]
      do.call(session$setInputs, stats::setNames(as.list(unname(sel)), paste0("src_", names(sel))))
      session$flushReact()
      expect_equal(state_of("M01"), "ready")
      expect_equal(state_of("M03"), "changed")
      expect_false(check()$ok)
      expect_match(paste(check()$problems, collapse = " "), "different preprocessing")
      expect_match(as.character(output$check$html), "Cannot build yet")
      expect_match(as.character(output$go_button$html), "disabled")
      # drop the incompatible run: M03 is missing, so the button stays disabled and says what to run
      do.call(session$setInputs, list(src_M03 = ""))
      session$flushReact()
      expect_false(isTRUE(check()$ok))
      expect_match(paste(check()$problems, collapse = " "), "Run M03 first: the summary figure needs all of M01")
      expect_match(as.character(output$check$html), "Run M03 first")
      expect_match(as.character(output$go_button$html), "disabled")
      session$setInputs(go = 1)
      expect_null(started)
    }
  )
  # a complete, compatible choice: Ready, the button works
  y <- r12rep_project()
  shiny::testServer(
    env$mod_report_server,
    args = list(start_summary = function(sources, options) started <<- list(sources = sources, options = options),
                output_dir = y$proj),
    {
      session$flushReact()
      pl <- plan()
      sel <- stats::setNames(pl$selected, pl$key)
      sel <- sel[!is.na(sel)]
      do.call(session$setInputs, stats::setNames(as.list(unname(sel)), paste0("src_", names(sel))))
      session$flushReact()
      expect_true(isTRUE(check()$ok))
      expect_match(as.character(output$check$html), "Ready")
      expect_false(grepl("disabled", as.character(output$go_button$html)))
      session$setInputs(m02_single = "genome_region", m02_dual = "none", highlight = "rps16")
      session$setInputs(go = 1)
      expect_false(is.null(started))
      expect_setequal(names(started$sources), c("PRE", "M01", "M02", "M03", "M04", "M05"))
      expect_equal(started$options$m02_single, "genome_region")
      expect_false(started$options$m02_dual)
      expect_equal(started$options$highlight_loci, "rps16")
    }
  )
})