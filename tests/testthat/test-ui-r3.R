test_that("extract_m02_test_tables shares one path for single and dual results", {
  set.seed(1)
  x <- data.frame(
    y = c(rnorm(8, 0), rnorm(8, 1), rnorm(8, 2)),
    g = factor(rep(c("A", "B", "C"), each = 8))
  )
  kw <- stats::kruskal.test(y ~ g, data = x)
  dunn <- list(res = data.frame(
    Comparison = c("A - B", "A - C"),
    Z = c(1.2, 2.3),
    P.unadj = c(0.2, 0.01),
    P.adj = c(0.3, 0.02),
    stringsAsFactors = FALSE
  ))
  shap_a <- stats::shapiro.test(x$y[x$g == "A"])
  shap_b <- stats::shapiro.test(x$y[x$g == "B"])
  shap_c <- stats::shapiro.test(x$y[x$g == "C"])
  single <- list(
    statistical_results = list(
      pathway = "non-parametric",
      overall_test = kw,
      pairwise_tests = dunn,
      diagnostic = list(
        levene_test = data.frame(`Pr(>F)` = 1e-20, check.names = FALSE),
        normality_tests = list(A = shap_a, B = shap_b, C = shap_c)
      )
    ),
    metadata = list(
      factor_analyzed = "region_type",
      n_categories = 3,
      total_observations = 24,
      significance_level = 0.05
    )
  )
  dual <- list(
    statistical_results = list(
      pathway = "simple_effects",
      simple_effects = list(
        overall = data.frame(
          fixed_level = c("LSC", "SSC"),
          n_obs = c(12, 12),
          n_groups = c(3, 3),
          pathway = c("non-parametric", "non-parametric"),
          test_method = c("Kruskal-Wallis", "Kruskal-Wallis"),
          statistic = c(1, 2),
          df = c(2, 2),
          p_value = c(0.2, 0.01),
          p_adj = c(0.2, 0.02),
          stringsAsFactors = FALSE
        ),
        pairs = data.frame(
          level1 = "A",
          level2 = "B",
          statistic = 1.2,
          p_unadj = 0.04,
          method = "Dunn",
          fixed_level = "LSC",
          p_adj = 0.04,
          significant = TRUE,
          compared_factor = "region_type",
          fixed_factor = "genome_region",
          stringsAsFactors = FALSE
        )
      ),
      diagnostic = list(
        levene_test = data.frame(`Pr(>F)` = 0.4, check.names = FALSE),
        normality_tests = list(g1 = shap_a, g2 = shap_b)
      )
    ),
    metadata = list(
      factors_analyzed = c("region_type", "genome_region"),
      n_factor1_categories = 3,
      n_factor2_categories = 3,
      total_observations = 24,
      significance_level = 0.05
    )
  )
  got <- cpopvar:::extract_m02_test_tables(
    list(single_region_type = single, dual_region_type_genome_region = dual)
  )
  expect_true(all(names(cpopvar:::m02_empty_test_results()) %in% names(got$test_results)))
  expect_true(all(names(cpopvar:::m02_empty_posthoc()) %in% names(got$posthoc)))
  expect_equal(unique(got$test_results$design[got$test_results$analysis_id == "single_region_type"]), "single")
  expect_equal(sort(unique(got$test_results$effect[got$test_results$analysis_id == "dual_region_type_genome_region"])),
               "simple_primary")
  expect_equal(got$test_results$p_value[got$test_results$analysis_id == "single_region_type"], kw$p.value)
  expect_true(any(got$posthoc$method == "Dunn"))
  expect_true(any(got$posthoc$effect == "simple_primary"))
  dual_rows <- got$test_results[got$test_results$design == "dual", ]
  expect_equal(sort(dual_rows$secondary_level), c("LSC", "SSC"))
  expect_true(all(is.na(got$test_results$secondary_level[got$test_results$design == "single"])))
})

test_that("M02 catalog uses prefixes A/B and readable titles, not hardcoded factors", {
  yml_path <- src_tree_file("inst", "config", "ui_figure_catalog.yml")
  skip_if_no_src(yml_path)
  yml <- paste(readLines(yml_path, warn = FALSE), collapse = "\n")
  expect_false(grepl("Phylogeny", yml))
  expect_false(grepl("Life_form", yml))
  single <- cpopvar:::ui_catalog_match_one("M02", "M02_comparative_plot_single_region_type.png", "figures")
  expect_equal(single$section_id, "A")
  expect_equal(single$title, "Region type")
  dual <- cpopvar:::ui_catalog_match_one("M02", "M02_comparative_plot_dual_region_type_genome_region.png", "figures")
  expect_equal(dual$section_id, "B")
  expect_equal(dual$title, "Region type \u00d7 Genome region")
  copies <- list(
    list(name = "M02_comparative_plot_single_Status.png", display = "a", kind = "png"),
    list(name = "M02_comparative_plot_dual_Life_form_region_type.png", display = "b", kind = "png"),
    list(name = "M02_comparative_composite_single_factor.png", display = "c", kind = "png")
  )
  ordered <- cpopvar:::ui_catalog_order_copies("M02", copies)
  nms <- vapply(ordered, function(x) x$name, character(1))
  expect_false(any(grepl("composite", nms)))
  expect_equal(ordered[[match("M02_comparative_plot_single_Status.png", nms)]]$code, "A1")
  expect_equal(ordered[[match("M02_comparative_plot_dual_Life_form_region_type.png", nms)]]$code, "B1")
  groups <- cpopvar:::ui_catalog_view_groups("M02", ordered)
  codes <- vapply(groups, function(g) g$display_code, character(1))
  expect_equal(sort(codes), c("Figure A1", "Figure B1"))
})

test_that("M02 expected stems follow selected factors and pairs, not the full catalog list", {
  cfg <- list(analysis_tasks = list(M02_comparative = list(parameters = list(
    analysis_mode = "by_all_types",
    single_factor = c("region_type", "var_type", "Status"),
    dual_factor = list(c("region_type", "genome_region"), c("Phylogeny", "var_type"))
  ))))
  stems <- cpopvar:::ui_expected_catalog_stems(cfg, "M02_comparative")
  expect_true("M02_comparative_plot_single_region_type" %in% stems)
  expect_true("M02_comparative_plot_single_Status" %in% stems)
  expect_false("M02_comparative_plot_single_var_type" %in% stems)
  expect_true("M02_comparative_plot_dual_region_type_genome_region" %in% stems)
  expect_false("M02_comparative_plot_dual_Phylogeny_var_type" %in% stems)
  expect_false(any(grepl("composite", stems)))
})

test_that("dual-factor pair helpers add, skip same factor, and remove by index", {
  ch <- c("region_type", "genome_region", "Phylogeny")
  pr <- cpopvar:::ui_m02_baseline_pairs()
  added <- cpopvar:::ui_m02_add_pair(list(), "genome_region", "region_type", ch)
  expect_equal(added[[1]], c("genome_region", "region_type"))
  swapped <- cpopvar:::ui_m02_add_pair(added, "region_type", "genome_region", ch)
  expect_equal(length(swapped), 2L)
  expect_equal(cpopvar:::ui_m02_add_pair(added, "region_type", "region_type", ch), added)
  expect_equal(cpopvar:::ui_m02_remove_pair(swapped, 1L), list(c("region_type", "genome_region")))
  allp <- cpopvar:::ui_m02_all_valid_pairs(ch)
  expect_true(length(allp) >= 3L)
  expect_true(all(vapply(allp, function(p) p[[1]] != p[[2]], logical(1))))
})

test_that("A×B and B×A stay distinct pair tokens", {
  a <- cpopvar:::ui_normalize_dual_factor_pairs(list(c("region_type", "var_type"), c("var_type", "region_type")))
  expect_equal(length(a), 2L)
  expect_equal(cpopvar:::ui_dual_factor_pair_token("region_type", "var_type"), "region_type|var_type")
  expect_false(identical(
    cpopvar:::ui_dual_factor_pair_token("region_type", "var_type"),
    cpopvar:::ui_dual_factor_pair_token("var_type", "region_type")
  ))
})

test_that("old sessions without M02 CSVs get a fallback card line", {
  out <- withr::local_tempdir()
  card <- cpopvar:::ui_m02_card_for_plot(out, "M02_comparative_plot_single_region_type.png")
  expect_true(card$missing)
  expect_match(card$path_line, "statistics report")
})

test_that("M03 expected_categories is assigned before core and private branches", {
  src_path <- src_tree_file("R", "generate_M03_hotspot_plots.R")
  skip_if_no_src(src_path)
  src <- readLines(src_path, warn = FALSE)
  assign_idx <- grep("expected_categories <- get_task_parameter", src)
  core_idx <- grep("Performing functional enrichment for %d core shared genes", src, fixed = TRUE)
  priv_idx <- grep("Performing functional enrichment for %d private genes", src, fixed = TRUE)
  expect_equal(length(assign_idx), 1L)
  expect_equal(length(core_idx), 1L)
  expect_equal(length(priv_idx), 1L)
  expect_lt(assign_idx, core_idx)
  expect_lt(assign_idx, priv_idx)
})

test_that("empty core gene list still allows private enrichment to be called", {
  gene_function_data <- data.frame(
    gene = c("g1", "g2", "g3", "g4"),
    gene_category = c(
      "Photosynthesis Related", "Photosynthesis Related",
      "Self-Replication Related", "Unknown Function Genes"
    ),
    stringsAsFactors = FALSE
  )
  core_genes_list <- character()
  private_genes_list <- c("g1", "g2")
  all_candidate_genes <- gene_function_data$gene
  expected_categories <- c(
    "Other Functional Genes", "Unknown Function Genes",
    "Photosynthesis Related", "Self-Replication Related"
  )
  expect_error(
    if (length(private_genes_list) > 0) {
      perform_functional_enrichment(
        target_genes = private_genes_list,
        gene_function_data = gene_function_data,
        background_genes = all_candidate_genes,
        expected_categories = expected_categories
      )
    },
    NA
  )
})

test_that("M02 plot brackets use adjusted p and skip overflow or empty rows", {
  rows <- data.frame(
    analysis_id = "a",
    effect = "overall",
    method = "Dunn",
    p_adjust_method = "BH",
    group1 = c("LSC", "IRA", "LSC"),
    group2 = c("IRA", "SSC", "SSC"),
    statistic = c(1, 1, 1),
    p_unadj = c(0.005, 0.01, 0.4),
    p_adj = c(0.011, 0.026, 0.4),
    significant = c(TRUE, TRUE, FALSE),
    stringsAsFactors = FALSE
  )
  spec <- cpopvar:::m02_posthoc_bracket_spec(rows, y_max = 1, alpha = 0.05)
  expect_equal(nrow(spec$data), 2L)
  expect_equal(as.character(spec$data$group1), c("LSC", "IRA"))
  expect_equal(as.character(spec$data$group2), c("IRA", "SSC"))
  expect_equal(spec$data$p.signif, c("*", "*"))
  expect_null(spec$overflow_note)

  stars <- cpopvar:::m02_adj_p_stars(c(0.0004, 0.009, 0.03, 0.2), alpha = 0.05)
  expect_equal(stars, c("***", "**", "*", NA_character_))

  many <- rows[rep(1, 7), ]
  many$p_adj <- 0.01
  overflow <- cpopvar:::m02_posthoc_bracket_spec(many, y_max = 1, alpha = 0.05)
  expect_null(overflow$data)
  expect_match(overflow$overflow_note, "7 of 7 pairs significant")

  empty <- cpopvar:::m02_posthoc_bracket_spec(rows[FALSE, ], y_max = 1, alpha = 0.05)
  expect_null(empty$data)
  expect_equal(empty$n_sig, 0L)
})

test_that("M02 test-card posthoc lists every pair and path line has one arrow to post-hoc", {
  rows <- data.frame(
    analysis_id = "dual_x_y",
    effect = "overall",
    method = "Dunn",
    p_adjust_method = "BH",
    group1 = paste0("g", 1:9),
    group2 = paste0("h", 1:9),
    statistic = 1,
    p_unadj = 0.01,
    p_adj = c(rep(0.01, 3), rep(0.4, 6)),
    significant = c(rep(TRUE, 3), rep(FALSE, 6)),
    stringsAsFactors = FALSE
  )
  view <- cpopvar:::ui_m02_posthoc_for_card(rows)
  expect_false(view$truncated)
  expect_equal(nrow(view$rows), 9L)
  short <- cpopvar:::ui_m02_posthoc_for_card(rows[1:8, ])
  expect_false(short$truncated)
  expect_equal(nrow(short$rows), 8L)

  path_rows <- data.frame(
    alpha = 0.05,
    levene_p = 1e-20,
    shapiro_groups_failed = "3/3",
    pathway = "non-parametric",
    test_method = "Kruskal-Wallis",
    statistic = 199.1,
    p_value = 5.9e-44,
    effect = "overall",
    stringsAsFactors = FALSE
  )
  line <- cpopvar:::ui_m02_path_line(path_rows)
  expect_equal(length(gregexpr("\u2192", line, fixed = TRUE)[[1]]), 2L)
  expect_false(grepl("\u2192 \u2192", line, fixed = TRUE))
})

test_that("Tables display formats p and statistic columns without changing source values", {
  df <- data.frame(
    analysis_id = "single_region_type",
    p_value = 1.028726960222e-19,
    statistic = 88.12,
    n_obs = 120L,
    stringsAsFactors = FALSE
  )
  shown <- cpopvar:::ui_format_table_display(df)
  expect_true(grepl("e-", shown$p_value, ignore.case = TRUE))
  expect_false(grepl("1.028726960222", shown$p_value, fixed = TRUE))
  expect_equal(df$p_value, 1.028726960222e-19)
  expect_equal(shown$n_obs, 120L)
  pct <- data.frame(species = "x", synonymous_pct = 40.91, mean_density = 12.3456, n = 8L, stringsAsFactors = FALSE)
  shown_pct <- cpopvar:::ui_format_table_display(pct)
  expect_equal(shown_pct$synonymous_pct, "40.9")
  expect_equal(shown_pct$mean_density, "12.3")
  expect_equal(shown_pct$n, 8L)
})

test_that("M02 legend notes follow the executed test path", {
  write_case <- function(n_groups, significant, method = NA_character_, dual = FALSE) {
    sess <- tempfile("m02leg")
    dir.create(file.path(sess, "results"), recursive = TRUE, showWarnings = FALSE)
    aid <- if (dual) "dual_region_type_x_phylogeny" else "single_region_type"
    png <- sprintf("M02_comparative_plot_%s.png", aid)
    utils::write.csv(
      data.frame(
        analysis_id = aid,
        plot_file = png,
        test_method = if (dual) "ANOVA" else "Kruskal-Wallis",
        n_obs = 12L,
        n_species = 4L,
        n_groups = n_groups,
        significant = significant,
        stringsAsFactors = FALSE
      ),
      file.path(sess, "results", "M02_test_results.csv"),
      row.names = FALSE
    )
    if (!is.na(method)) {
      utils::write.csv(
        data.frame(analysis_id = aid, method = method, stringsAsFactors = FALSE),
        file.path(sess, "results", "M02_posthoc_comparisons.csv"),
        row.names = FALSE
      )
    }
    list(sess = sess, plot = png)
  }
  two <- write_case(2L, TRUE)
  txt <- cpopvar:::ui_legend_note_text("M02_comparative", two$sess, two$plot)
  expect_match(txt, "Two levels; no post-hoc comparison", fixed = TRUE)
  expect_false(grepl("Sig\\.:", txt))

  ns <- write_case(3L, FALSE)
  txt <- cpopvar:::ui_legend_note_text("M02_comparative", ns$sess, ns$plot)
  expect_match(txt, "Overall test not significant; no post-hoc comparison", fixed = TRUE)
  expect_false(grepl("Sig\\.:", txt))

  dunn <- write_case(3L, TRUE, "Dunn")
  txt <- cpopvar:::ui_legend_note_text("M02_comparative", dunn$sess, dunn$plot)
  expect_match(txt, "Post-hoc: Dunn's test, BH-adjusted within this factor", fixed = TRUE)
  expect_match(txt, "Sig.:", fixed = TRUE)

  tukey <- write_case(3L, TRUE, "Tukey HSD")
  txt <- cpopvar:::ui_legend_note_text("M02_comparative", tukey$sess, tukey$plot)
  expect_match(txt, "Post-hoc: Tukey HSD.", fixed = TRUE)

  dual2 <- write_case(2L, TRUE, "Dunn", dual = TRUE)
  txt <- cpopvar:::ui_legend_note_text("M02_comparative", dual2$sess, dual2$plot)
  expect_match(txt, "Two levels; no post-hoc comparison", fixed = TRUE)
  expect_false(grepl("Post-hoc:", txt, fixed = TRUE))
  groups <- list(list(
    title = "region_type within phylogeny = A",
    compared_factor = "region_type",
    rows = data.frame(fixed_level = "A", level1 = "CDS", level2 = "IGS", stringsAsFactors = FALSE)
  ))
  tests2 <- data.frame(n_groups = 2L, secondary_level = "A", stringsAsFactors = FALSE)
  expect_equal(length(cpopvar:::ui_m02_drop_two_level_posthoc_groups(groups, tests2)), 0L)
  tests3 <- data.frame(n_groups = 3L, secondary_level = "A", stringsAsFactors = FALSE)
  expect_equal(length(cpopvar:::ui_m02_drop_two_level_posthoc_groups(groups, tests3)), 1L)
})
