#' Build a run config from BLAST-style form values (UI layer only)

ui_form_var_types <- function() c("snp", "INDEL", "complex", "mnp")
ui_form_region_types <- function() c("CDS", "IGS", "intron", "RNA")
ui_form_genome_regions <- function() c("LSC", "IRA", "SSC")

ui_m01_figure_keys <- function() {
  list(
    A = c("region_density", "region_boxplot_composite", "histogram", "enhanced_pie_matrix"),
    B_map = "chromosome_distribution",
    B_corr = "poigs_gene_correlation",
    C_sn = "cds_snp_annotation",
    C_indel = "igs_variant_features",
    C_region = "genome_region_stats"
  )
}

ui_m03_plot_types <- function() {
  c("global_heatmap", "global_pca", "upset", "hotspot_correlation", "dual_enrichment", "statistical_test", "rank_concordance")
}

ui_m04_optional_plots <- function() c("upset", "statistical_test", "rank_concordance")
ui_m04_locked_plots <- function() c("global_heatmap", "core_heatmap")

ui_m02_baseline_pairs <- function() {
  list(
    c("region_type", "var_type"),
    c("genome_region", "var_type"),
    c("genome_region", "region_type"),
    c("Phylogeny", "var_type"),
    c("Life_form", "var_type"),
    c("Status", "var_type"),
    c("var_type", "region_type"),
    c("Phylogeny", "region_type"),
    c("Life_form", "region_type"),
    c("Status", "region_type"),
    c("Phylogeny", "genome_region"),
    c("Life_form", "genome_region"),
    c("Status", "genome_region")
  )
}

ui_pair_uses_var_type <- function(pair) {
  "var_type" %in% as.character(pair)
}

ui_m02_add_pair <- function(pairs, a, b, choices = NULL) {
  ui_normalize_dual_factor_pairs(c(pairs %||% list(), list(c(a, b))), choices)
}

ui_m02_remove_pair <- function(pairs, index) {
  pr <- pairs %||% list()
  i <- as.integer(index)[1]
  if (is.na(i) || i < 1L || i > length(pr)) {
    return(pr)
  }
  pr[-i]
}

ui_m02_all_valid_pairs <- function(choices) {
  ch <- unique(as.character(choices %||% character()))
  ch <- ch[nzchar(ch)]
  if (length(ch) < 2L) {
    return(list())
  }
  ui_normalize_dual_factor_pairs(utils::combn(ch, 2, simplify = FALSE), ch)
}

ui_count_active_m02_tests <- function(mode, factors, pairs, pool_types = TRUE) {
  n_single <- 0L
  n_dual <- 0L
  if (mode %in% c("single", "both")) {
    fac <- as.character(factors %||% character())
    if (isTRUE(pool_types)) {
      fac <- setdiff(fac, "var_type")
    }
    n_single <- length(fac)
  }
  if (mode %in% c("dual", "both")) {
    pr <- pairs %||% list()
    if (isTRUE(pool_types)) {
      pr <- Filter(function(p) !ui_pair_uses_var_type(p), pr)
    }
    n_dual <- length(pr)
  }
  list(single = n_single, dual = n_dual, total = n_single + n_dual)
}

#' Count the analyses (ticked cards) that the current M01 / M03 / M04 form would run
#'
#' An analysis is one card on the form. It is not the same as a figure: one
#' analysis can draw several figures (PCA draws two) or none (functional
#' enrichment writes a table and draws a figure only when a category is
#' enriched). Figures are counted by `ui_count_form_figures()`.
#'
#' @keywords internal
ui_count_form_analyses <- function(module, form = list()) {
  module <- ui_canonical_module(module)
  if (identical(module, "M01_distribution")) {
    parts <- form$m01_parts %||% c("A", "B", "C")
    figs <- form$m01_figures %||% character()
    keys <- ui_m01_figure_keys()
    part_keys <- c(
      if ("A" %in% parts) keys$A,
      if ("B" %in% parts) c(keys$B_map, keys$B_corr),
      if ("C" %in% parts) c(keys$C_sn, keys$C_indel, keys$C_region)
    )
    return(length(intersect(part_keys, figs)))
  }
  if (identical(module, "M03_hotspot")) {
    return(length(intersect(form$m03_plots %||% ui_m03_plot_types(), ui_m03_plot_types())))
  }
  if (identical(module, "M04_igs_hotspot")) {
    return(length(ui_m04_locked_plots()) +
      length(intersect(form$m04_plots %||% ui_m04_optional_plots(), ui_m04_optional_plots())))
  }
  NA_integer_
}

#' "7 analyses - 8 figures": what a run will produce, in the form's own units
#'
#' @keywords internal
ui_form_work_phrase <- function(module, form = list()) {
  n_an <- ui_count_form_analyses(module, form)
  n_fig <- ui_count_form_figures(module, form)
  sprintf(
    "%d %s \u00b7 %d %s",
    n_an, if (identical(n_an, 1L)) "analysis" else "analyses",
    n_fig, if (identical(n_fig, 1L)) "figure" else "figures"
  )
}

#' Overlay form options onto packaged defaults for one module run
#'
#' @keywords internal
ui_form_to_task_options <- function(module, form, prep = list(), settings = list()) {
  module <- ui_canonical_module(module)
  defaults <- ui_load_backend_defaults()
  tasks <- ui_tasks_for_module_run(module)
  opts <- list()
  for (tn in tasks) {
    opts[[tn]] <- defaults$analysis_tasks[[tn]]$parameters %||% list()
  }
  thr <- list(
    snp = as.integer(prep$thr_snp %||% 3),
    INDEL = as.integer(prep$thr_indel %||% 3),
    complex = as.integer(prep$thr_complex %||% 3),
    mnp = as.integer(prep$thr_mnp %||% 3)
  )
  if (is.null(opts$filtering)) opts$filtering <- list()
  opts$filtering$thresholds <- thr
  if (is.null(opts$normalization)) opts$normalization <- list()
  opts$normalization$frequency_unit <- as.numeric(prep$frequency_unit %||% settings$frequency_unit %||% 1000)
  opts$normalization$rna_aggregation <- isTRUE(prep$rna_aggregation %||% settings$rna_aggregation %||% TRUE)

  scoping <- list(
    target_species = as.character(form$species %||% character()),
    target_var_types = as.character(form$var_types %||% character()),
    target_region_types = as.character(form$region_types %||% character()),
    target_genome_regions = as.character(form$genome_regions %||% character())
  )
  scoping <- scoping[vapply(scoping, function(x) length(x) > 0L && any(nzchar(x)), logical(1))]

  apply_scope <- function(tn) {
    if (is.null(opts[[tn]])) return()
    if (length(scoping) == 0L) return()
    opts[[tn]]$data_scoping <<- ui_deep_merge(opts[[tn]]$data_scoping %||% list(), scoping)
  }

  if (identical(module, "M01_distribution")) {
    apply_scope("M01_distribution")
    parts <- form$m01_parts %||% c("A", "B", "C")
    subs <- character(0)
    if ("A" %in% parts) subs <- c(subs, "foundational")
    if ("B" %in% parts) subs <- c(subs, "structural_relational")
    if ("C" %in% parts) subs <- c(subs, "sequence_variants")
    opts$M01_distribution$enabled_submodules <- subs
    figs <- form$m01_figures %||% character()
    if ("A" %in% parts) {
      opts$M01_distribution$plot_types <- intersect(ui_m01_figure_keys()$A, figs)
    }
    opts$M01_distribution$outlier_rule <- as.character(form$outlier_rule %||% "IQR_1.5")[1]
    opts$M01_distribution$outlier_detection <- isTRUE(form$outlier_detection %||% TRUE)
    if (is.null(opts$M01_distribution$structural_relational)) {
      opts$M01_distribution$structural_relational <- list()
    }
    majority <- as.numeric(form$majority_rule_threshold %||% 0.65)
    chr <- opts$M01_distribution$structural_relational$chromosome_distribution %||% list()
    chr$enabled <- "B" %in% parts && "chromosome_distribution" %in% figs
    chr$plot_modes <- form$m01_plot_modes %||% chr$plot_modes %||%
      c("snp_vs_indel", "snp_vs_regions", "indel_vs_regions")
    chr$window_size <- as.integer(form$window_size %||% chr$window_size %||% 2000)
    opts$M01_distribution$structural_relational$chromosome_distribution <- chr
    opts$M01_distribution$structural_relational$poigs_gene_correlation$enabled <-
      "B" %in% parts && "poigs_gene_correlation" %in% figs
    opts$M01_distribution$structural_relational$poigs_gene_correlation$min_pairs_per_species <-
      as.integer(form$min_pairs_per_species %||% 1)
    if (is.null(opts$M01_distribution$sequence_variants)) {
      opts$M01_distribution$sequence_variants <- list()
    }
    opts$M01_distribution$sequence_variants$cds_snp_annotation$enabled <-
      "C" %in% parts && "cds_snp_annotation" %in% figs
    opts$M01_distribution$sequence_variants$cds_snp_annotation$min_sites_per_gene <-
      as.integer(form$min_sites_per_gene %||% 1)
    opts$M01_distribution$sequence_variants$cds_snp_annotation$majority_rule_threshold <- majority
    opts$M01_distribution$sequence_variants$igs_variant_features$enabled <-
      "C" %in% parts && "igs_variant_features" %in% figs
    opts$M01_distribution$sequence_variants$igs_variant_features$min_indel_length <-
      as.integer(form$min_indel_length %||% 1)
    opts$M01_distribution$sequence_variants$igs_variant_features$min_species_for_sharing <-
      as.integer(form$min_species_shared_indel %||% 3)
    opts$M01_distribution$sequence_variants$genome_region_stats$enabled <-
      "C" %in% parts && "genome_region_stats" %in% figs
    opts$M01_distribution$sequence_variants$genome_region_stats$majority_rule_threshold <- majority
  }

  if (identical(module, "M02_comparative")) {
    apply_scope("M02_comparative")
    pool <- identical(form$pool_types %||% "pool", "pool")
    opts$M02_comparative$analysis_mode <- if (pool) "by_all_types" else "by_variant_type"
    mode <- form$m02_mode %||% "single"
    opts$M02_comparative$single_factor <- if (mode %in% c("single", "both")) {
      as.character(form$m02_factors %||% c("region_type", "genome_region", "Phylogeny", "Life_form", "Status"))
    } else {
      list()
    }
    opts$M02_comparative$dual_factor <- if (mode %in% c("dual", "both")) {
      form$m02_pairs %||% ui_m02_baseline_pairs()
    } else {
      list()
    }
    opts$M02_comparative$significance_level <- as.numeric(form$alpha %||% 0.05)
    tf <- as.character(form$test_framework %||% "standard")[1]
    if (!identical(tf, "standard")) {
      stop("Test framework other than 'standard' is not implemented (PGLS is a coming-soon placeholder).")
    }
    opts$M02_comparative$test_framework <- tf
  }

  if (identical(module, "M03_hotspot")) {
    apply_scope("M03_hotspot")
    top_pct <- as.numeric(form$top_pct %||% 25)
    opts$M03_hotspot$frequency_percentile <- 1 - top_pct / 100
    opts$M03_hotspot$min_species_number <- as.integer(form$min_species %||% 3)
    opts$M03_hotspot$threshold_mode <- form$threshold_mode %||% "absolute"
    opts$M03_hotspot$min_species_ratio <- as.numeric(form$min_species_ratio %||% 0.25)
    opts$M03_hotspot$n_permutations <- as.integer(form$n_permutations %||% 9999)
    opts$M03_hotspot$permutation_seed <- as.integer(form$permutation_seed %||% 20251104)
    opts$M03_hotspot$rank_permutation_seed <- as.integer(form$rank_permutation_seed %||% 20260915)
    opts$M03_hotspot$plot_types <- as.character(form$m03_plots %||% ui_m03_plot_types())
    opts$M03_hotspot$data_scoping$target_region_types <- "CDS"
  }

  if (identical(module, "M04_igs_hotspot")) {
    apply_scope("M04_igs_hotspot")
    top_pct <- as.numeric(form$top_pct %||% 25)
    hp <- opts$M04_igs_hotspot$hotspot_parameters %||% list()
    hp$frequency_percentile <- 1 - top_pct / 100
    hp$min_species_number <- as.integer(form$min_species %||% 3)
    hp$threshold_mode <- form$threshold_mode %||% "absolute"
    hp$min_species_ratio <- as.numeric(form$min_species_ratio %||% 0.25)
    hp$n_permutations <- as.integer(form$n_permutations %||% 9999)
    hp$permutation_seed <- as.integer(form$permutation_seed %||% 20251104)
    hp$rank_permutation_seed <- as.integer(form$rank_permutation_seed %||% 20260915)
    hp$alpha_level <- as.numeric(hp$alpha_level %||% 0.05)
    opts$M04_igs_hotspot$hotspot_parameters <- hp
    extra <- as.character(form$m04_plots %||% ui_m04_optional_plots())
    opts$M04_igs_hotspot$plot_types <- unique(c(ui_m04_locked_plots(), extra))
    opts$M04_igs_hotspot$data_scoping$target_region_types <- "IGS"
  }

  if (identical(module, "M05_hotspot_ideogram")) {
    apply_scope("M05_hotspot_ideogram")
    src <- form$hotspot_sources %||% c("CDS", "IGS")
    if (identical(src, "CDS")) src <- "CDS"
    if (identical(src, "IGS")) src <- "IGS"
    if (identical(src, "both")) src <- c("CDS", "IGS")
    opts$M05_hotspot_ideogram$hotspot_sources <- as.character(src)
    if (!is.null(form$m03_hotspots_path) && nzchar(form$m03_hotspots_path)) {
      opts$M05_hotspot_ideogram$m03_hotspots_path <- form$m03_hotspots_path
    }
    if (!is.null(form$m04_hotspots_path) && nzchar(form$m04_hotspots_path)) {
      opts$M05_hotspot_ideogram$m04_hotspots_path <- form$m04_hotspots_path
    }
    opts$M05_hotspot_ideogram$show_ir_boundaries <- isTRUE(form$show_ir_boundaries %||% TRUE)
  }
  opts
}

ui_form_to_config <- function(module, input_files, form, prep = list(), settings = list(),
                              column_mappings = NULL, session_id = NULL,
                              qc_copy = NULL) {
  module <- ui_canonical_module(module)
  skip <- isTRUE(form$skip_preprocess %||% FALSE)
  pre_path <- form$pre_session_path %||% ""
  if (isTRUE(skip) && nzchar(as.character(pre_path)[1])) {
    pre_cfg <- ui_session_config(pre_path)
    pre_prep <- ui_prep_from_pre_config(pre_cfg)
    if (length(pre_prep)) {
      prep <- ui_deep_merge(prep, pre_prep)
    }
  }
  opts <- ui_form_to_task_options(module, form, prep, settings)
  tasks <- ui_tasks_for_module_run(module, skip_preprocess = skip)
  state <- list(
    input_files = input_files,
    tasks = tasks,
    task_options = opts,
    column_mappings = column_mappings,
    visualization_settings = ui_settings_to_visualization(settings),
    session_id = session_id %||% paste0("ui_", ui_module_short_id(module), "_", format(Sys.time(), "%Y%m%d_%H%M%S")),
    qc_copy = qc_copy
  )
  built <- ui_state_to_config(state, apply_defaults = TRUE)
  if (isTRUE(skip) && nzchar(as.character(pre_path)[1])) {
    built <- ui_apply_pre_reuse(built, pre_path, form$pre_session_id %||% basename(pre_path))
  }
  list(state = state, config = built)
}

ui_local_run_command <- function(session_id = NULL) {
  sprintf(
    'cpopvar::run_analysis(config_file = "cpopvar_%s.yml", output_dir = ".")',
    session_id %||% "config"
  )
}

#' One-line P02/P03 summary beside the preprocessing Run button
#'
#' @param values Named list of prep sliders (`thr_snp`, `thr_indel`, `thr_complex`, `thr_mnp`, `frequency_unit`).
#' @param n_species Distinct species count, or `NA` when the column is missing/empty.
#' @keywords internal
ui_prep_summary_text <- function(values, n_species = NA_integer_) {
  nsp <- suppressWarnings(as.numeric(n_species)[1])
  if (!is.finite(nsp) || nsp < 1) {
    nsp <- NA_real_
  }
  unit <- if (identical(values$frequency_unit, 100) || identical(as.character(values$frequency_unit), "100")) {
    "100 bp"
  } else if (identical(values$frequency_unit, 10000) || identical(as.character(values$frequency_unit), "10000")) {
    "10 kb"
  } else {
    "kb"
  }
  snp <- values$thr_snp %||% values$snp
  indel <- values$thr_indel %||% values$INDEL %||% values$indel
  complex <- values$thr_complex %||% values$complex
  mnp <- values$thr_mnp %||% values$MNP %||% values$mnp
  nums <- suppressWarnings(as.numeric(c(snp, indel, complex, mnp)))
  keep <- if (length(nums) == 4L && all(is.finite(nums)) && length(unique(nums)) == 1L) {
    sprintf("keep sites carried by \u2265%s individuals", nums[[1]])
  } else {
    sprintf(
      "keep sites carried by \u2265%s (SNP), \u2265%s (INDEL), \u2265%s (complex), \u2265%s (MNP) individuals",
      snp, indel, complex, mnp
    )
  }
  head <- if (is.na(nsp)) {
    "Assign variants to LSC / IR / SSC"
  } else {
    sprintf("Assign variants to LSC / IR / SSC for %s species", as.integer(nsp))
  }
  sprintf("%s; %s; report density per %s.", head, keep, unit)
}
