test_that("catalog has no retired findings fields and result_tables are registered", {
  cat <- cpopvar:::ui_load_figure_catalog()
  banned <- c("findings", "bind", "basis", "hint", "summary_order", "test_caveat")
  walk <- function(x, loc) {
    if (is.list(x)) {
      nms <- names(x)
      if (!is.null(nms)) {
        expect_false(any(nms %in% banned), info = loc)
      }
      for (i in seq_along(x)) {
        walk(x[[i]], paste(loc, nms[[i]] %||% i))
      }
    }
  }
  walk(cat, "root")
  for (mod_nm in names(cat)) {
    mod <- cat[[mod_nm]]
    if (!is.list(mod) || is.null(mod$sections)) next
    registered <- unlist(lapply(mod$sections, function(sec) {
      vapply(sec$tables %||% list(), function(it) cpopvar:::ui_catalog_stem(it$file), character(1))
    }), use.names = FALSE)
    for (sec in mod$sections) {
      expect_false(grepl("Source:", paste(unlist(sec$question), collapse = " ")))
      figs <- sec$figures
      if (is.null(figs)) figs <- list()
      for (it in figs) {
        expect_false(grepl("Source:", as.character(it$caption %||% "")))
        if (!isTRUE(it$core)) next
        stems <- unique(c(
          vapply(cpopvar:::ui_catalog_result_tables(it), function(ft) cpopvar:::ui_catalog_stem(ft$file), character(1)),
          cpopvar:::ui_catalog_data_tables(it)
        ))
        stems <- stems[nzchar(stems)]
        extra <- cpopvar:::ui_catalog_data_tables(sec)
        extra <- extra[nzchar(extra)]
        sec_rt <- vapply(cpopvar:::ui_catalog_result_tables(sec), function(ft) cpopvar:::ui_catalog_stem(ft$file), character(1))
        pool <- unique(c(registered, extra, sec_rt))
        expect_true(all(stems %in% pool), info = paste(mod_nm, it$code, paste(setdiff(stems, pool), collapse = ",")))
      }
    }
  }
})

test_that("filter and top_n take a union then sort and truncate", {
  df <- data.frame(
    id = letters[1:8],
    significant = c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE),
    x_obs = c(1, 9, 8, 2, 7, 3, 4, 5),
    stringsAsFactors = FALSE
  )
  spec <- list(
    filter = list(significant = TRUE),
    top_n = list(by = "x_obs", n = 3L, decreasing = TRUE),
    sort = list(columns = "id"),
    max_rows = 10L
  )
  got <- cpopvar:::ui_prepare_figure_table(df, spec)
  ids <- got$data$id
  expect_true(all(c("a", "d") %in% ids))
  expect_true(all(c("b", "c", "e") %in% ids))
  expect_equal(length(ids), 5L)
  expect_equal(ids, sort(ids))
})

test_that("run_details four rules skip missing tables without error", {
  sess <- tempfile("r5c_rd_")
  dir.create(file.path(sess, "results", "plots"), recursive = TRUE)
  on.exit(unlink(sess, recursive = TRUE), add = TRUE)
  utils::write.csv(
    data.frame(species = c("sp1", "sp1", "sp2"), status = c("validated", "drop", "validated"), x = 1:3),
    file.path(sess, "results", "plots", "M01_toy.csv"),
    row.names = FALSE
  )
  cfg <- list(analysis_tasks = list(M01_distribution = list(parameters = list(outlier_rule = "IQR_1.5"))))
  lines <- suppressWarnings(cpopvar:::ui_run_details_text(
    list(
      list(label = "Outlier rule", rule = "param", path = "outlier_rule"),
      list(label = "Species", rule = "n_distinct", table = "M01_toy", column = "species"),
      list(label = "Validated rows", rule = "n_rows", table = "M01_toy", filter = list(status = "validated")),
      list(label = "Species numbering", rule = "species_key", table = "M01_toy", column = "species"),
      list(label = "Missing table", rule = "n_rows", table = "no_such_table"),
      list(label = "Missing column", rule = "n_distinct", table = "M01_toy", column = "nope")
    ),
    sess,
    cfg
  ))
  expect_true(any(grepl("^Outlier rule: IQR_1.5$", lines)))
  expect_true(any(grepl("^Species: 2$", lines)))
  expect_true(any(grepl("^Validated rows: 2$", lines)))
  expect_true(any(grepl("1 = sp1; 2 = sp2", lines)))
  expect_false(any(grepl("Missing table", lines)))
  expect_false(any(grepl("Missing column", lines)))
})

test_that("table numbers are catalog order then Other, same CSV one number", {
  sess <- tempfile("r5c_tn_")
  plots <- file.path(sess, "results", "plots")
  dir.create(plots, recursive = TRUE)
  on.exit(unlink(sess, recursive = TRUE), add = TRUE)
  for (st in c("M01_region_composition", "M01_region_boxplot_outliers", "M01_mystery_extra")) {
    utils::write.csv(data.frame(x = 1), file.path(plots, paste0(st, ".csv")), row.names = FALSE)
  }
  idx <- cpopvar:::ui_module_table_index("M01_distribution", sess)
  expect_equal(unname(idx[["M01_region_composition"]]), 1L)
  expect_equal(unname(idx[["M01_region_boxplot_outliers"]]), 2L)
  expect_false("M01_mystery_extra" %in% names(idx))
  expect_equal(
    cpopvar:::ui_table_number("M01_distribution", sess, "M01_region_composition"),
    cpopvar:::ui_table_number("M01_distribution", sess, "M01_region_composition.csv")
  )
})

test_that("M02 legend_note fills n_obs and n_species", {
  cat <- cpopvar:::ui_load_figure_catalog()
  expect_match(cat$M02_comparative$legend_note, "No phylogenetic correction is applied")
  expect_false(grepl("Source:", cat$M02_comparative$legend_note))
  sess <- tempfile("r5c_m02_")
  dir.create(file.path(sess, "results"), recursive = TRUE)
  on.exit(unlink(sess, recursive = TRUE), add = TRUE)
  dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(
    data.frame(
      analysis_id = c("single_region_type", "dual_region_type_x_phylogeny"),
      plot_file = c("M02_comparative_plot_single_region_type.png", "M02_comparative_plot_dual_region_type_x_phylogeny.png"),
      test_method = c("Kruskal-Wallis", "ANOVA"),
      n_obs = c(12L, 20L),
      n_species = 4L,
      n_groups = c(3L, 3L),
      significant = c(TRUE, TRUE),
      stringsAsFactors = FALSE
    ),
    file.path(sess, "results", "M02_test_results.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(
      analysis_id = c("single_region_type", "dual_region_type_x_phylogeny"),
      method = c("Dunn", "Tukey HSD"),
      stringsAsFactors = FALSE
    ),
    file.path(sess, "results", "M02_posthoc_comparisons.csv"),
    row.names = FALSE
  )
  expect_true(nzchar(cpopvar:::ui_m02_find_csv(sess, "M02_test_results")))
  txt <- cpopvar:::ui_legend_note_text("M02_comparative", sess, "M02_comparative_plot_single_region_type.png")
  expect_match(txt, "n = 12 records from 4 species")
  expect_match(txt, "Overall test: Kruskal-Wallis", fixed = TRUE)
  expect_match(txt, "Dunn's test, BH-adjusted within this factor", fixed = TRUE)
  expect_match(txt, "Sig.: * p (adj.) < 0.05", fixed = TRUE)
  expect_false(grepl("{test}", txt, fixed = TRUE))
  dual <- cpopvar:::ui_legend_note_text("M02_comparative", sess, "M02_comparative_plot_dual_region_type_x_phylogeny.png")
  expect_match(dual, "interaction is not tested", fixed = TRUE)
  expect_match(dual, "Overall test per level: ANOVA", fixed = TRUE)
  expect_match(dual, "Tukey HSD", fixed = TRUE)
})

test_that("M02 report caveat uses the section 132 wording", {
  src <- paste(readLines(system.file("..", "R", "generate_statistical_report_text.R", package = "cpopvar"), warn = FALSE), collapse = "\n")
  if (!nzchar(src) || !grepl("No phylogenetic", src)) {
    p <- file.path(getwd(), "R", "generate_statistical_report_text.R")
    if (!file.exists(p)) p <- "E:/Desktop/Project/A_Tool_Dev/cpopvar-package/R/generate_statistical_report_text.R"
    src <- paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  expect_match(src, "No phylogenetic correction is applied")
  expect_false(grepl("A phylogeny-aware test is planned", src, fixed = TRUE))
})

test_that("every result_tables item has a non-empty columns map", {
  cat <- cpopvar:::ui_load_figure_catalog()
  n_checked <- 0L
  for (mod_nm in names(cat)) {
    mod <- cat[[mod_nm]]
    if (!is.list(mod) || is.null(mod$sections)) next
    for (sec in mod$sections) {
      items <- c(sec$figures %||% list(), list(sec))
      for (it in items) {
        for (ft in cpopvar:::ui_catalog_result_tables(it)) {
          n_checked <- n_checked + 1L
          cols <- ft$columns
          expect_true(is.list(cols) && length(cols) > 0L, info = paste(mod_nm, ft$file))
          expect_true(!is.null(names(cols)) && all(nzchar(names(cols))), info = paste(mod_nm, ft$file, "names"))
        }
      }
    }
  }
  expect_gt(n_checked, 0L)
})

test_that("M03/M04 result-table columns are a subset of builder output headers", {
  catalog_cols <- function(mod, stem) {
    cat <- cpopvar:::ui_load_figure_catalog()
    found <- character()
    walk <- function(it) {
      for (ft in cpopvar:::ui_catalog_result_tables(it)) {
        if (identical(cpopvar:::ui_catalog_stem(ft$file), stem)) {
          found <<- names(ft$columns)
        }
      }
    }
    for (sec in cat[[mod]]$sections) {
      walk(sec)
      for (fig in sec$figures %||% list()) walk(fig)
    }
    unique(found)
  }
  ann <- data.frame(
    species = rep(c("S1", "S2", "S3"), each = 3),
    locus_id = rep(c("L1", "L2", "L3"), 3),
    locus_display = rep(c("L1", "L2", "L3"), 3),
    region_type = "CDS",
    frequency_per_kb = 1,
    is_hotspot = TRUE,
    stringsAsFactors = FALSE
  )
  perm_meta <- list(
    analysis_id = "t", module = "M03_hotspot", figure_ref = "M03_locus_observed_vs_null",
    region_type = "CDS", n_permutations = 10L, seed = 1L, alpha = 0.05,
    skip_test = TRUE, top_percent = 25, quantile_prob = 0.75
  )
  perm_hdr <- names(build_locus_sharing_permutation_tests(ann, NULL, perm_meta))
  expect_true(all(catalog_cols("M03_hotspot", "M03_locus_sharing_permutation_tests") %in% perm_hdr))
  expect_true(all(catalog_cols("M04_igs_hotspot", "M04_locus_sharing_permutation_tests") %in% perm_hdr))

  toy <- data.frame(
    species = rep(c("S1", "S2", "S3", "S4"), each = 5),
    gene = rep(c("g1", "g2", "g3", "g4", "g5"), 4),
    region_type = "CDS",
    variant_count = c(5, 3, 0, 1, 0, 6, 2, 1, 0, 0, 4, 4, 0, 1, 2, 7, 1, 0, 2, 0),
    region_length = rep(c(1000, 800, 600, 900, 500), 4),
    stringsAsFactors = FALSE
  )
  toy$frequency_per_kb <- toy$variant_count * 1000 / toy$region_length
  mats <- rank_concordance_matrices(toy, "gene", "CDS")
  rank_meta <- list(
    analysis_id = "t", module = "M03_hotspot", figure_ref = "M03_rank_locus_scores",
    region_type = "CDS", n_species = 4L, n_permutations = 10L, seed = 1L,
    k_min = 2L, min_overlap = 3L, alpha = 0.05, skip_test = TRUE, n_loci_tested = 5L
  )
  glob_hdr <- names(build_rank_global_tests(NULL, rank_meta))
  locus_hdr <- names(build_rank_locus_tests(mats, NULL, rank_meta))
  expect_true(all(catalog_cols("M03_hotspot", "M03_rank_global_tests") %in% glob_hdr))
  expect_true(all(catalog_cols("M04_igs_hotspot", "M04_rank_global_tests") %in% glob_hdr))
  expect_true(all(catalog_cols("M03_hotspot", "M03_rank_locus_tests") %in% locus_hdr))
  expect_true(all(catalog_cols("M04_igs_hotspot", "M04_rank_locus_tests") %in% locus_hdr))

  corr <- expand.grid(Species1 = c("S1", "S2"), Species2 = c("S1", "S2"), stringsAsFactors = FALSE)
  corr$Correlation <- 0
  corr$R_squared <- 0
  corr$P_value <- NA_real_
  corr$P_adj <- NA_real_
  corr$Analysis_Type <- "Binary_Presence_Absence"
  corr$Significant <- FALSE
  corr_hdr <- names(corr)
  expect_true(all(catalog_cols("M03_hotspot", "M03_core_shared_correlation_details") %in% corr_hdr))
})

test_that("view groups keep figure run_details when result_tables are empty", {
  copies <- list(list(
    name = "M01_distribution_snp_vs_indel.png",
    display = tempfile(),
    kind = "png"
  ))
  groups <- cpopvar:::ui_catalog_view_groups("M01_distribution", copies)
  b1 <- Filter(function(g) identical(g$core_code, "B1"), groups)
  expect_length(b1, 1L)
  rd <- cpopvar:::ui_as_item_list(b1[[1]]$run_details)
  rules <- vapply(rd, function(it) as.character(it$rule %||% "")[1], character(1))
  expect_false("species_key" %in% rules)
  expect_true("param" %in% rules)
})

test_that("catalog top_n n is not eaten by YAML 1.1 boolean keys", {
  cat <- cpopvar:::ui_load_figure_catalog()
  fig <- NULL
  for (sec in cat$M03_hotspot$sections) {
    for (it in sec$figures %||% list()) {
      if (identical(it$code, "H8")) fig <- it
    }
  }
  spec <- cpopvar:::ui_catalog_result_tables(fig)[[1]]
  n <- cpopvar:::ui_top_n_count_spec(spec$top_n)
  expect_true(is.list(n) && identical(as.character(n$param)[1], "rank_n_label_loci"))
})

test_that("post-hoc card and test table show the same p string", {
  p <- 0.0112
  card <- cpopvar:::ui_format_pvalue(p)
  shown <- cpopvar:::ui_format_table_display(data.frame(
    p_adj = p,
    p_value = p,
    p = p,
    `p (BH)` = p,
    p_maxT = p,
    P_value = p,
    P_adj = p,
    check.names = FALSE,
    stringsAsFactors = FALSE
  ))
  expect_equal(shown$p_adj, card)
  expect_equal(shown$p_value, card)
  expect_equal(shown$p, card)
  expect_equal(shown[["p (BH)"]], card)
  expect_equal(shown$p_maxT, card)
  expect_equal(shown$P_value, card)
  expect_equal(shown$P_adj, card)
  spec <- list(columns = list(p_value = "p", p_adj = "p (BH)", statistic = "statistic"))
  got <- cpopvar:::ui_prepare_figure_table(
    data.frame(p_value = 0.0143, p_adj = 0.0112, statistic = 8.49, stringsAsFactors = FALSE),
    spec
  )$data
  expect_equal(got$p, cpopvar:::ui_format_pvalue(0.0143))
  expect_equal(got[["p (BH)"]], cpopvar:::ui_format_pvalue(0.0112))
  expect_false(grepl("e\\+", got$statistic, ignore.case = TRUE))
})

test_that("frequency percentile Run details uses the form label", {
  cfg <- list(analysis_tasks = list(M03_hotspot = list(parameters = list(frequency_percentile = 0.75))))
  lines <- cpopvar:::ui_run_details_text(
    list(list(
      label = "Candidate = top % in each species",
      rule = "param",
      path = "frequency_percentile",
      format = "percent_from_quantile"
    )),
    tempfile("r5c_empty_"),
    cfg
  )
  expect_equal(lines, "Candidate = top % in each species: 25%")
})

test_that("param rule joins vector values with a comma", {
  cfg <- list(analysis_tasks = list(
    M05_hotspot_ideogram = list(parameters = list(hotspot_sources = c("CDS", "IGS")))
  ))
  lines <- cpopvar:::ui_run_details_text(
    list(list(label = "Hotspot sources", rule = "param", path = "hotspot_sources")),
    tempfile("r5c_empty_"),
    cfg
  )
  expect_equal(lines, "Hotspot sources: CDS, IGS")
})

test_that("M01 outlier result table shows region_name for IGS rows", {
  df <- data.frame(
    species = c("S1", "S1"),
    region_type = c("CDS", "IGS"),
    gene = c("psbA", NA_character_),
    region_name = c("psbA", "IGS_psbA-matK"),
    frequency_per_kb = c(1.2, 3.4),
    stringsAsFactors = FALSE
  )
  spec <- list(columns = list(
    species = "species",
    region_type = "region type",
    region_name = "region",
    frequency_per_kb = "density"
  ))
  got <- cpopvar:::ui_prepare_figure_table(df, spec)$data
  expect_equal(names(got), c("species", "region type", "region", "density"))
  expect_equal(got$region, c("psbA", "IGS_psbA-matK"))
  expect_false("gene" %in% names(got))
})

test_that("B1 result-table subset matches select_observed_vs_null_loci", {
  df <- data.frame(
    locus_id = paste0("L", 1:8),
    locus_display = paste0("g", 1:8),
    x_obs = as.integer(c(5, 5, 4, 9, 3, 8, 2, 1)),
    p = c(0.04, 0.01, 0.20, 0.50, 0.02, 0.30, 0.10, 0.90),
    p_adj = c(0.10, 0.04, 0.40, 0.80, 0.06, 0.50, 0.20, 0.90),
    significant = c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  n_top <- 3L
  spec <- list(
    filter = list(significant = TRUE),
    top_n = list(
      by = c("x_obs", "p", "locus_id"),
      n = n_top,
      decreasing = c(TRUE, FALSE, FALSE)
    )
  )
  ui_ids <- sort(cpopvar:::ui_apply_result_table_subset(df, spec)$locus_id)
  plot_ids <- sort(select_observed_vs_null_loci(df, n_top = n_top)$locus_id)
  expect_equal(ui_ids, plot_ids)
})

test_that("param format plain does not add thousands separators", {
  cfg <- list(analysis_tasks = list(M03_hotspot = list(parameters = list(permutation_seed = 20260915L))))
  lines <- cpopvar:::ui_run_details_text(
    list(
      list(label = "Seed", rule = "param", path = "permutation_seed", format = "plain"),
      list(label = "Seed comma", rule = "param", path = "permutation_seed")
    ),
    tempfile("unused_sess_"),
    cfg
  )
  expect_true(any(grepl("^Seed: 20260915$", lines)))
  expect_true(any(grepl("^Seed comma: 20,260,915$", lines)))
})

test_that("global heatmaps omit hotspot-rule run_details; M04 core keeps them", {
  paths_of <- function(module, file) {
    items <- cpopvar:::ui_catalog_flatten(module, "figures")
    hit <- Filter(function(it) identical(it$file, file), items)
    expect_true(length(hit) >= 1L)
    rd <- cpopvar:::ui_as_item_list(hit[[1]]$run_details)
    vapply(rd, function(it) as.character(it$path %||% "")[1], character(1))
  }
  hotspot <- c("frequency_percentile", "min_species_number", "threshold_mode")
  expect_false(any(hotspot %in% paths_of("M03_hotspot", "M03_global_freq_heatmap")))
  expect_false(any(hotspot %in% paths_of("M04_igs_hotspot", "M04_global_poigs_heatmap")))
  core_paths <- paths_of("M04_igs_hotspot", "M04_core_igs_heatmap")
  expect_true(all(hotspot %in% core_paths))
})

test_that("M04 C2 catalog has run_details", {
  cat <- cpopvar:::ui_load_figure_catalog()
  fig <- NULL
  for (sec in cat$M04_igs_hotspot$sections) {
    for (it in sec$figures %||% list()) {
      if (identical(it$code, "H6")) fig <- it
    }
  }
  expect_true(is.list(fig$run_details) && length(fig$run_details) >= 1L)
  labels <- vapply(cpopvar:::ui_as_item_list(fig$run_details), function(it) as.character(it$label %||% "")[1], character(1))
  expect_true("Rank-test seed" %in% labels)
})


