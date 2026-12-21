#' Species-stratified permutation tests for hotspot sharing.
#'
#' Pure statistics (no path I/O in the core loop). Random-number order matches
#' `project_analysis/scripts/hotspot_threshold_sensitivity/hotspot_sensitivity_helpers.R`.
#' Hotspot flags come from [identify_candidate_hotspots()]; this file does not
#' define hotspots.

#' Sharing counts by locus among hotspot calls.
#'
#' @param hotspot_df Annotated table with `is_hotspot` and a locus column.
#' @param locus_col Locus identifier column.
#' @return Data frame of `locus_id`, `n_species`, `species_list`.
#' @keywords internal
sharing_by_locus <- function(hotspot_df, locus_col = "locus_id") {
  hs <- hotspot_df[hotspot_df$is_hotspot, , drop = FALSE]
  if (nrow(hs) == 0) {
    return(data.frame(
      locus_id = character(), n_species = integer(), species_list = character(),
      stringsAsFactors = FALSE
    ))
  }
  split_sp <- split(as.character(hs$species), hs[[locus_col]])
  data.frame(
    locus_id = names(split_sp),
    n_species = vapply(split_sp, function(z) length(unique(z)), integer(1)),
    species_list = vapply(split_sp, function(z) paste(sort(unique(z)), collapse = ","), character(1)),
    stringsAsFactors = FALSE
  )
}

#' Species-stratified permutation p-values for hotspot recurrence.
#'
#' Each species keeps its eligible (nonzero) locus set and hotspot count.
#' Hotspot labels are redrawn without replacement within the species; species
#' do not exchange data. Upper-tail p = (1 + b) / (1 + B) (Phipson & Smyth 2010);
#' `p_mc_se` is the Monte Carlo standard error sqrt(p (1 - p) / B).
#' `x_expected` is the exact null mean, the sum over species whose eligible set
#' contains the locus of h_s / |E_s|.
#' Random draws use `set.seed(seed)` then, for each permutation, species in
#' sorted order and `sample.int(length(cand), nh, replace = FALSE)`. The caller's
#' random-number state is restored on exit.
#'
#' @param annotated_df Table with `species`, `locus_id`, `frequency_per_kb`,
#'   `is_hotspot`.
#' @param n_perm Number of permutations B.
#' @param seed Integer seed.
#' @param eligible_nonzero If TRUE, only frequency > 0 loci are eligible.
#' @param return_null_distribution If TRUE, also return per-locus null counts.
#' @return A data frame of p-values, or a list with `pvalues` and
#'   `null_distribution` when `return_null_distribution` is TRUE.
#' @export
stratified_permutation_pvalues <- function(annotated_df,
                                           n_perm = 99999L,
                                           seed = 20251104L,
                                           eligible_nonzero = TRUE,
                                           return_null_distribution = FALSE) {
  n_perm <- suppressWarnings(as.integer(n_perm))
  seed <- suppressWarnings(as.integer(seed))
  if (length(n_perm) != 1L || is.na(n_perm) || n_perm < 1L) {
    stop("n_perm must be a positive integer")
  }
  if (length(seed) != 1L || is.na(seed)) {
    stop("seed must be an integer")
  }
  species <- sort(unique(as.character(annotated_df$species)))
  loci <- sort(unique(as.character(annotated_df$locus_id)))
  obs_x <- setNames(integer(length(loci)), loci)
  tab <- tapply(annotated_df$is_hotspot, annotated_df$locus_id, sum)
  obs_x[names(tab)] <- as.integer(tab)

  eligible <- vector("list", length(species))
  names(eligible) <- species
  n_hot <- setNames(integer(length(species)), species)
  for (sp in species) {
    sub <- annotated_df[annotated_df$species == sp, , drop = FALSE]
    if (anyDuplicated(as.character(sub$locus_id))) {
      stop("Species ", sp, " has duplicated locus_id rows")
    }
    keep <- if (eligible_nonzero) is.finite(sub$frequency_per_kb) & sub$frequency_per_kb > 0 else rep(TRUE, nrow(sub))
    if (any(sub$is_hotspot & !keep)) {
      stop("Species ", sp, " has a hotspot outside the eligible (nonzero) locus set")
    }
    eligible[[sp]] <- as.character(sub$locus_id[keep])
    n_hot[[sp]] <- as.integer(sum(sub$is_hotspot))
  }

  x_expected <- setNames(numeric(length(loci)), loci)
  for (sp in species) {
    cand <- eligible[[sp]]
    if (n_hot[[sp]] > 0L && length(cand) > 0L) {
      x_expected[cand] <- x_expected[cand] + n_hot[[sp]] / length(cand)
    }
  }

  ge_count <- setNames(integer(length(loci)), loci)
  null_counts <- if (isTRUE(return_null_distribution)) {
    matrix(
      0L,
      nrow = length(species) + 1L,
      ncol = length(loci),
      dimnames = list(as.character(0:length(species)), loci)
    )
  } else {
    NULL
  }
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  for (b in seq_len(as.integer(n_perm))) {
    perm_x <- setNames(integer(length(loci)), loci)
    for (sp in species) {
      cand <- eligible[[sp]]
      nh <- n_hot[[sp]]
      if (nh <= 0L || length(cand) == 0L) {
        next
      }
      picked <- cand[sample.int(length(cand), nh, replace = FALSE)]
      perm_x[picked] <- perm_x[picked] + 1L
    }
    ge_count <- ge_count + as.integer(perm_x >= obs_x)
    if (isTRUE(return_null_distribution)) {
      idx <- cbind(as.integer(perm_x) + 1L, seq_along(loci))
      null_counts[idx] <- null_counts[idx] + 1L
    }
  }
  p_perm <- (ge_count + 1) / (as.integer(n_perm) + 1)
  pvalues <- data.frame(
    locus_id = loci,
    x_obs = as.integer(obs_x[loci]),
    x_expected = as.numeric(x_expected[loci]),
    p_perm_raw = as.numeric(p_perm[loci]),
    p_mc_se = sqrt(as.numeric(p_perm[loci]) * (1 - as.numeric(p_perm[loci])) / as.integer(n_perm)),
    n_perm = as.integer(n_perm),
    perm_seed = as.integer(seed),
    perm_eligible = if (eligible_nonzero) "nonzero_frequency" else "all_analyzable_pairs",
    stringsAsFactors = FALSE
  )
  if (!isTRUE(return_null_distribution)) {
    return(pvalues)
  }
  null_rows <- lapply(seq_along(loci), function(j) {
    data.frame(
      locus_id = loci[j],
      x_null = 0:length(species),
      n_permutations = as.integer(null_counts[, j]),
      probability = as.numeric(null_counts[, j]) / as.integer(n_perm),
      stringsAsFactors = FALSE
    )
  })
  list(
    pvalues = pvalues,
    null_distribution = do.call(rbind, null_rows)
  )
}

#' Locus identifiers shared by the hotspot permutation and rank tests.
#'
#' The test unit is the row on which the hotspot call was made: a locus with
#' several rows in one species (e.g. trans-spliced rps12 in LSC and IR) is split
#' into `locus|split_col` loci for every species.
#'
#' @param ranked_df Ranked frequency table.
#' @param locus_col Locus identifier column (`gene` or `poiGS_ID`).
#' @param display_col Optional display-name column.
#' @param split_col Column that separates repeated rows of one locus.
#' @return List with `locus_id` and `locus_display`, one entry per row.
#' @keywords internal
hotspot_locus_key <- function(ranked_df,
                              locus_col,
                              display_col = NULL,
                              split_col = "genome_region") {
  if (!locus_col %in% names(ranked_df)) {
    stop("Missing locus column: ", locus_col)
  }
  display <- if (!is.null(display_col) && display_col %in% names(ranked_df)) {
    as.character(ranked_df[[display_col]])
  } else if (identical(locus_col, "poiGS_ID")) {
    sub("^poiGS_", "", as.character(ranked_df[[locus_col]]))
  } else {
    as.character(ranked_df[[locus_col]])
  }
  species <- as.character(ranked_df$species)
  locus <- as.character(ranked_df[[locus_col]])
  key <- paste(species, locus, sep = "\r")
  repeated <- unique(locus[duplicated(key)])
  if (length(repeated)) {
    if (!split_col %in% names(ranked_df)) {
      stop("Repeated species x locus rows and no ", split_col, " column to separate them")
    }
    hit <- locus %in% repeated
    part <- as.character(ranked_df[[split_col]])[hit]
    locus[hit] <- paste(locus[hit], part, sep = "|")
    display[hit] <- sprintf("%s (%s)", display[hit], part)
  }
  list(locus_id = locus, locus_display = display)
}

#' Build an annotated permutation table from a ranked M03/M04 frequency table.
#'
#' Reuses stored hotspot flags (`is_potential_hotspot` or `is_hotspot`). Locus
#' identifiers come from [hotspot_locus_key()].
#'
#' @param ranked_df Ranked frequency table.
#' @param locus_col Locus identifier column (`gene` or `poiGS_ID`).
#' @param display_col Optional display-name column.
#' @param region_type Region type label.
#' @param split_col Column that separates repeated rows of one locus.
#' @return Annotated data frame for [stratified_permutation_pvalues()].
#' @export
hotspot_permutation_annotated_table <- function(ranked_df,
                                                locus_col,
                                                display_col = NULL,
                                                region_type,
                                                split_col = "genome_region") {
  if (is.null(ranked_df) || nrow(ranked_df) == 0) {
    stop("ranked_df is empty")
  }
  if (!locus_col %in% names(ranked_df)) {
    stop("Missing locus column: ", locus_col)
  }
  flag <- if ("is_hotspot" %in% names(ranked_df)) {
    ranked_df$is_hotspot
  } else if ("is_potential_hotspot" %in% names(ranked_df)) {
    ranked_df$is_potential_hotspot
  } else {
    stop("ranked_df must contain is_hotspot or is_potential_hotspot")
  }
  if (is.character(flag) || is.factor(flag)) {
    flag <- toupper(trimws(as.character(flag))) %in% c("TRUE", "T", "1", "YES")
  }
  flag <- as.logical(flag)
  if (anyNA(flag)) {
    stop("Hotspot flags contain NA")
  }
  freq <- as.numeric(ranked_df$frequency_per_kb)
  region <- if ("region_type" %in% names(ranked_df)) {
    as.character(ranked_df$region_type)
  } else {
    rep(as.character(region_type), nrow(ranked_df))
  }
  key <- hotspot_locus_key(ranked_df, locus_col, display_col, split_col)
  data.frame(
    species = as.character(ranked_df$species),
    locus_id = key$locus_id,
    locus_display = key$locus_display,
    region_type = region,
    frequency_per_kb = freq,
    is_hotspot = flag,
    stringsAsFactors = FALSE
  )
}

n_positive_species_by_locus <- function(annotated_df) {
  elig <- annotated_df[is.finite(annotated_df$frequency_per_kb) &
                         annotated_df$frequency_per_kb > 0, , drop = FALSE]
  if (nrow(elig) == 0) {
    return(setNames(integer(), character()))
  }
  tapply(as.character(elig$species), as.character(elig$locus_id),
         function(z) length(unique(z)))
}

#' Assemble the per-locus sharing permutation test table.
#'
#' @param annotated_df Output of [hotspot_permutation_annotated_table()].
#' @param perm_result List from [stratified_permutation_pvalues()] with null
#'   distribution, or NULL when the test is skipped.
#' @param meta Named list of analysis metadata (module, analysis_id, ...).
#' @return Data frame with unified test fields.
#' @export
build_locus_sharing_permutation_tests <- function(annotated_df, perm_result, meta) {
  sharing <- sharing_by_locus(annotated_df)
  loci <- sort(unique(as.character(annotated_df$locus_id)))
  display_map <- tapply(as.character(annotated_df$locus_display),
                        as.character(annotated_df$locus_id), function(z) z[[1]])
  region_map <- tapply(as.character(annotated_df$region_type),
                       as.character(annotated_df$locus_id), function(z) z[[1]])
  n_pos <- n_positive_species_by_locus(annotated_df)
  share_n <- setNames(sharing$n_species, sharing$locus_id)
  share_sp <- setNames(sharing$species_list, sharing$locus_id)
  n_species <- length(unique(annotated_df$species))
  skip <- isTRUE(meta$skip_test)
  family <- paste(meta$region_type, meta$top_percent, sep = "|")
  if (skip || is.null(perm_result)) {
    p_raw <- rep(NA_real_, length(loci))
    p_adj <- rep(NA_real_, length(loci))
    x_obs <- if (nrow(sharing)) {
      as.integer(unname(share_n[loci]))
    } else {
      integer(length(loci))
    }
    x_obs[is.na(x_obs)] <- 0L
    x_expected <- rep(NA_real_, length(loci))
    p_mc_se <- rep(NA_real_, length(loci))
    n_perm <- as.integer(meta$n_permutations)
    seed <- as.integer(meta$seed)
    status <- rep("not tested (n_species < 3)", length(loci))
    family_size <- 0L
  } else {
    pv <- perm_result$pvalues
    pv <- pv[match(loci, pv$locus_id), , drop = FALSE]
    x_obs <- as.integer(pv$x_obs)
    x_expected <- as.numeric(pv$x_expected)
    p_raw <- as.numeric(pv$p_perm_raw)
    p_mc_se <- as.numeric(pv$p_mc_se)
    p_adj <- adjust_p_family(p_raw, method = "BH")
    n_perm <- as.integer(pv$n_perm[[1]])
    seed <- as.integer(pv$perm_seed[[1]])
    status <- rep("validated", length(loci))
    family_size <- length(loci)
  }
  alpha <- as.numeric(meta$alpha)
  significant <- ifelse(is.na(p_adj), NA, p_adj < alpha)
  n_pos_vec <- as.integer(unname(n_pos[loci]))
  n_pos_vec[is.na(n_pos_vec)] <- 0L
  sp_list <- unname(share_sp[loci])
  sp_list[is.na(sp_list)] <- ""
  data.frame(
    analysis_id = meta$analysis_id,
    module = meta$module,
    figure_ref = meta$figure_ref,
    question = "Is a locus a hotspot in more species than expected under species-stratified random assignment?",
    h0 = "Within each species, hotspot labels are randomly reassigned among nonzero-frequency loci while keeping that species' hotspot count fixed; species do not exchange data.",
    unit = "species \u00d7 locus",
    n_independent = as.integer(n_species),
    n_rows = as.integer(length(loci)),
    method = "species_stratified_permutation",
    alternative = "greater",
    statistic = as.numeric(x_obs),
    df = NA_real_,
    effect_size = ifelse(is.finite(x_expected) & x_expected > 0, x_obs / x_expected, NA_real_),
    effect_size_type = "observed_to_expected_recurrence_ratio",
    effect_ci_low = NA_real_,
    effect_ci_high = NA_real_,
    p = p_raw,
    p_mc_se = p_mc_se,
    p_adj = p_adj,
    p_adjust_method = "BH",
    family = family,
    family_size = as.integer(family_size),
    alpha = alpha,
    significant = significant,
    assumptions_note = "Eligible loci have frequency_per_kb > 0. Ties at the quantile threshold are retained. p = (1+b)/(1+B).",
    status = status,
    region_type = unname(region_map[loci]),
    top_percent = meta$top_percent,
    quantile_prob = meta$quantile_prob,
    locus_id = loci,
    locus_display = unname(display_map[loci]),
    n_positive_species = n_pos_vec,
    x_obs = as.integer(x_obs),
    x_expected = x_expected,
    species_list = sp_list,
    n_permutations = as.integer(n_perm),
    seed = as.integer(seed),
    stringsAsFactors = FALSE
  )
}

#' Expand permutation null counts to a reconstructable table.
#'
#' @param perm_result List with `pvalues` and `null_distribution`.
#' @param tests_df Output of [build_locus_sharing_permutation_tests()].
#' @return Null-distribution data frame, or empty if the test was skipped.
#' @export
build_locus_permutation_null_distribution <- function(perm_result, tests_df) {
  if (is.null(perm_result) || is.null(perm_result$null_distribution)) {
    return(tests_df[0, intersect(names(tests_df), c(
      "analysis_id", "module", "region_type", "top_percent", "quantile_prob",
      "locus_id", "locus_display", "x_obs", "x_null", "n_permutations",
      "probability", "p", "p_adj", "significant"
    )), drop = FALSE])
  }
  nd <- perm_result$null_distribution
  keep <- tests_df[, c(
    "analysis_id", "module", "region_type", "top_percent", "quantile_prob",
    "locus_id", "locus_display", "x_obs", "p", "p_adj", "significant",
    "n_permutations", "seed"
  )]
  names(keep)[names(keep) == "n_permutations"] <- "n_perm_total"
  out <- merge(nd, keep, by = "locus_id", all.x = TRUE, sort = FALSE)
  out <- out[order(out$locus_id, out$x_null), , drop = FALSE]
  out[, c(
    "analysis_id", "module", "region_type", "top_percent", "quantile_prob",
    "locus_id", "locus_display", "x_obs", "x_null", "n_permutations",
    "probability", "p", "p_adj", "significant", "seed"
  ), drop = FALSE]
}

#' Choose loci for the observed-vs-null panel.
#'
#' Includes BH-significant loci and the `n_top` loci with largest `x_obs`.
#'
#' @param tests_df Per-locus test table.
#' @param n_top Number of highest-`x_obs` loci to include (default 6).
#' @return Subset of `tests_df`.
#' @export
select_observed_vs_null_loci <- function(tests_df, n_top = 6L) {
  if (is.null(tests_df) || nrow(tests_df) == 0) {
    return(tests_df)
  }
  n_top <- as.integer(n_top)
  sig <- tests_df[!is.na(tests_df$significant) & tests_df$significant, , drop = FALSE]
  ord <- order(-as.integer(tests_df$x_obs), tests_df$p, tests_df$locus_id, na.last = TRUE)
  top <- tests_df[ord, , drop = FALSE]
  if (nrow(top) > n_top) {
    top <- top[seq_len(n_top), , drop = FALSE]
  }
  key <- unique(c(sig$locus_id, top$locus_id))
  out <- tests_df[tests_df$locus_id %in% key, , drop = FALSE]
  out[order(out$p_adj, -out$x_obs, out$locus_id, na.last = TRUE), , drop = FALSE]
}

#' Observed-versus-permutation-null bar plot.
#'
#' @param null_df Null-distribution table.
#' @param tests_df Rows to plot (already selected).
#' @param fill_color Bar fill (from [get_color_palette()]).
#' @param line_color Observed-value line colour.
#' @param n_perm Number of permutations (for the title).
#' @return A ggplot object, or NULL if there is nothing to plot.
#' @export
plot_locus_observed_vs_null <- function(null_df,
                                        tests_df,
                                        fill_color,
                                        line_color,
                                        n_perm) {
  if (is.null(tests_df) || nrow(tests_df) == 0 || is.null(null_df) || nrow(null_df) == 0) {
    return(NULL)
  }
  sub_null <- null_df[null_df$locus_id %in% tests_df$locus_id, c("locus_id", "x_null", "probability"), drop = FALSE]
  lab <- tests_df[, c("locus_id", "locus_display", "x_obs", "p", "p_adj"), drop = FALSE]
  panel_text <- sprintf("%s\nraw P=%s; BH P=%s", lab$locus_display, cpop_format_sig3(lab$p), cpop_format_sig3(lab$p_adj))
  lab$panel_label <- factor(panel_text, levels = unique(panel_text))
  plot_df <- merge(sub_null, lab[, c("locus_id", "panel_label")], by = "locus_id", all.x = TRUE, sort = FALSE)
  ggplot2::ggplot(plot_df, ggplot2::aes(x = x_null, y = probability)) +
    ggplot2::geom_col(fill = fill_color, colour = NA, width = 0.9) +
    ggplot2::geom_vline(
      data = lab,
      ggplot2::aes(xintercept = x_obs),
      colour = line_color,
      linewidth = 0.9
    ) +
    ggplot2::facet_wrap(~panel_label, scales = "free_y") +
    ggplot2::labs(
      x = "Cross-species hotspot recurrence count",
      y = "Permutation probability",
      title = sprintf(
        "Observed vs permutation null (B=%s)",
        format(as.integer(n_perm), big.mark = ",", scientific = FALSE)
      )
    ) +
    cpop_plot_theme(config = NULL) +
    ggplot2::theme(strip.text = ggplot2::element_text(size = 9))
}

hotspot_permutation_plot_colors <- function(config) {
  st <- cpop_style(config)
  list(fill = st$neutral$missing, line = st$observe)
}

hotspot_permutation_report_lines <- function(tests_df, meta) {
  n_sig <- sum(!is.na(tests_df$significant) & tests_df$significant)
  n_tested <- sum(tests_df$status == "validated")
  c(
    "=== Species-stratified permutation test of hotspot sharing ===",
    sprintf("Module: %s", meta$module),
    sprintf("Analysis id: %s", meta$analysis_id),
    sprintf("Region type: %s", meta$region_type),
    sprintf("Operational threshold: top %s%% (quantile_prob=%s, type=7)",
            meta$top_percent, meta$quantile_prob),
    sprintf("Permutations B=%s; seed=%s", meta$n_permutations, meta$seed),
    sprintf("Independent units: %s species (unit = species \u00d7 locus)",
            if (nrow(tests_df)) tests_df$n_independent[[1]] else 0L),
    sprintf("Correction: BH within family %s (family_size=%s, alpha=%s)",
            if (nrow(tests_df)) tests_df$family[[1]] else "NA",
            if (nrow(tests_df)) tests_df$family_size[[1]] else 0L,
            meta$alpha),
    sprintf("Loci tested: %s; BH-significant: %s", n_tested, n_sig),
    "",
    "Method",
    "Each species keeps its nonzero-frequency candidate set and its observed",
    "hotspot count. Hotspot labels are reassigned at random within the species;",
    "species do not exchange data. The statistic is the number of species that",
    "call a locus a hotspot (X_l). Upper-tail p = (1+b)/(1+B); p_mc_se is the",
    "Monte Carlo standard error sqrt(p(1-p)/B). x_expected is the exact null mean",
    "of X_l; effect_size is x_obs / x_expected.",
    "",
    "Scope",
    "- The frequency percentile is an operational choice, not a natural cut.",
    "- The core shared filter (min_species_number) is descriptive; it is not used",
    "  to define significance.",
    "- The test is of conditional random recurrence in these species. It is not",
    "  equivalent to independent evolutionary replicates.",
    "- This test does not assess physical clustering or causal mechanisms."
  )
}

#' Run the sharing permutation test and write module outputs.
#'
#' Task-controller: reads `n_permutations`, `permutation_seed`, and `alpha_level`
#' from `task_params` / `config`.
#'
#' @param ranked_df Ranked hotspot table from M03 or M04.
#' @param config Configuration object.
#' @param task_params Task parameters.
#' @param output_dir Directory for CSV/PNG/PDF/report.
#' @param locus_col Locus column name.
#' @param region_type `CDS` or `IGS`.
#' @param module Module id.
#' @param output_prefix File prefix (`M03` or `M04`).
#' @param display_col Optional display column.
#' @return List with tables, plot, and file paths.
#' @export
run_hotspot_sharing_permutation <- function(ranked_df,
                                            config,
                                            task_params,
                                            output_dir,
                                            locus_col,
                                            region_type,
                                            module,
                                            output_prefix,
                                            display_col = NULL) {
  n_perm <- as.integer(get_task_parameter(task_params, config, "n_permutations", 9999L, log_default = TRUE))
  seed <- as.integer(get_task_parameter(task_params, config, "permutation_seed", 20251104L, log_default = TRUE))
  alpha <- as.numeric(get_task_parameter(task_params, config, "alpha_level", 0.05, log_default = TRUE))
  n_top <- as.integer(get_task_parameter(task_params, config, "n_null_plot_loci", 6L, log_default = FALSE))
  quantile_prob <- as.numeric(get_task_parameter(task_params, config, "frequency_percentile", 0.75, log_default = TRUE))
  top_percent <- as.integer(round((1 - quantile_prob) * 100))
  analysis_id <- config$session_info$session_id %||% "unknown"
  annotated <- hotspot_permutation_annotated_table(
    ranked_df, locus_col = locus_col, display_col = display_col,
    region_type = region_type
  )
  n_species <- length(unique(annotated$species))
  skip <- n_species < 3L
  meta <- list(
    analysis_id = as.character(analysis_id),
    module = module,
    region_type = region_type,
    top_percent = top_percent,
    quantile_prob = quantile_prob,
    n_permutations = n_perm,
    seed = seed,
    alpha = alpha,
    skip_test = skip,
    figure_ref = paste0(output_prefix, "_locus_observed_vs_null")
  )
  perm_result <- NULL
  if (!skip) {
    log_message(sprintf(
      "%s: species-stratified permutation B=%s seed=%s n_species=%s n_loci=%s",
      output_prefix, n_perm, seed, n_species, length(unique(annotated$locus_id))
    ))
    perm_result <- stratified_permutation_pvalues(
      annotated,
      n_perm = n_perm,
      seed = seed,
      eligible_nonzero = TRUE,
      return_null_distribution = TRUE
    )
  } else {
    log_message(sprintf(
      "%s: skipping permutation test (n_species=%s < 3)",
      output_prefix, n_species
    ), level = "warning")
  }
  tests_df <- build_locus_sharing_permutation_tests(annotated, perm_result, meta)
  null_df <- build_locus_permutation_null_distribution(perm_result, tests_df)
  tests_path <- file.path(output_dir, sprintf("%s_locus_sharing_permutation_tests.csv", output_prefix))
  null_path <- file.path(output_dir, sprintf("%s_locus_permutation_null_distribution.csv", output_prefix))
  utils::write.csv(tests_df, tests_path, row.names = FALSE)
  utils::write.csv(null_df, null_path, row.names = FALSE)
  report_path <- file.path(output_dir, sprintf("%s_locus_sharing_permutation_report.txt", output_prefix))
  writeLines(hotspot_permutation_report_lines(tests_df, meta), report_path)
  plot_obj <- NULL
  plot_path <- NULL
  if (!skip) {
    plot_rows <- select_observed_vs_null_loci(tests_df, n_top = n_top)
    cols <- hotspot_permutation_plot_colors(config)
    plot_obj <- plot_locus_observed_vs_null(
      null_df, plot_rows, cols$fill, cols$line, n_perm
    )
    if (!is.null(plot_obj)) {
      plot_base <- file.path(output_dir, sprintf("%s_locus_observed_vs_null", output_prefix))
      plot_path <- save_plot(plot_obj, plot_base, config, width = 11, height = 9)
    }
  }
  list(
    tests = tests_df,
    null_distribution = null_df,
    plot = plot_obj,
    files = list(
      tests = tests_path,
      null_distribution = null_path,
      report = report_path,
      plot = plot_path
    ),
    meta = meta
  )
}
