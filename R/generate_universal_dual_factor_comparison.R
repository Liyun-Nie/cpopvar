#' Intelligent Adaptive Dual Factor Statistical Engine
#' 
#' @title Generate universal dual factor comparison
#' @description An intelligent statistical engine that automatically selects the most appropriate
#' statistical approach based on data characteristics (normality, homogeneity of variance).
#' Implements both parametric (ANOVA + TukeyHSD) and non-parametric (Kruskal-Wallis + Dunn's test)
#' pathways with complete diagnostic transparency.
#' @importFrom magrittr %>%
#' @importFrom ggplot2 ggplot aes geom_violin geom_boxplot geom_point scale_fill_manual scale_color_manual labs theme element_text ggtitle position_dodge position_jitterdodge
#' @param plot_data Pre-processed plot data (already cleaned, ordered, and merged with group_info by orchestrator)
#' @param factor1 Name of the first factor (X-axis grouping, e.g., "region_type", "var_type", "Phylogeny")
#' @param factor2 Name of the second factor (fill/color grouping, e.g., "var_type", "Phylogeny", "Life_form")
#' @param config Configuration object 
#' @param task_params Task-specific parameters
#' @param output_dir Optional output directory for saving statistical report TXT file
#' @param generate_plots Whether to generate plot objects in addition to statistics
#' @return List containing plot, data, summary statistics, statistical results (including diagnostic info), statistical report text, and metadata
#' generate_universal_dual_factor_comparison
#' @export
generate_universal_dual_factor_comparison <- function(plot_data,
                                                    factor1,
                                                    factor2,
                                                    config,
                                                    task_params = NULL,
                                                    output_dir = NULL,
                                                    generate_plots = TRUE) {
  
  tryCatch({
    log_message(sprintf("Generating universal dual-factor comparison: %s x %s", factor1, factor2))
    
    # Validate that both factors exist in the data
    if (!factor1 %in% names(plot_data)) {
      available_factors <- names(plot_data)
      stop(sprintf("Factor1 '%s' not found in plot data. Available factors: %s", 
                  factor1, paste(available_factors, collapse = ", ")))
    }
    
    if (!factor2 %in% names(plot_data)) {
      available_factors <- names(plot_data)
      stop(sprintf("Factor2 '%s' not found in plot data. Available factors: %s", 
                  factor2, paste(available_factors, collapse = ", ")))
    }
    
    # Get plot configuration - statistical_test no longer needed (intelligent auto-selection)
    plot_type <- get_task_parameter(task_params, config, "plot_type", "boxplot")
    significance_level <- get_task_parameter(task_params, config, "significance_level", 0.05)
    
    # Get alpha scheme for consistent transparency
    alpha_scheme <- get_alpha_scheme()
    
    # Use internal standard column names (Rule #9 - Data Boundary Principle)
    freq_col <- "frequency_per_kb"
    species_col <- "species"
    
    # Validate required columns
    required_cols <- c(freq_col, species_col, factor1, factor2)
    if (!all(required_cols %in% names(plot_data))) {
      missing_cols <- setdiff(required_cols, names(plot_data))
      stop(sprintf("Missing required columns: %s", paste(missing_cols, collapse = ", ")))
    }
    
    # Drop NA values for both factors being analysed
    # Architecture principle: NA filtering should be per-analysis, not global
    # This ensures species with NA in one factor can still be used in other analyses
    filtered_data <- plot_data %>%
      dplyr::filter(!is.na(.data[[factor1]]) & !is.na(.data[[factor2]]))
    
    na_count <- nrow(plot_data) - nrow(filtered_data)
    if (na_count > 0) {
      log_message(sprintf("Filtered out %d rows with NA values in factors '%s' or '%s'", 
                         na_count, factor1, factor2))
    }
    
    # Filter out zero frequencies for meaningful comparisons
    filtered_data <- filtered_data[filtered_data[[freq_col]] > 0, ]
    
    if (nrow(filtered_data) == 0) {
      warning("No non-zero frequency data available for dual-factor comparison")
      return(list(
        plot = ggplot2::ggplot() + 
          ggplot2::ggtitle("No Data Available") +
          ggplot2::labs(subtitle = sprintf("No valid data for factors: %s x %s", factor1, factor2)),
        data = plot_data, 
        summary_statistics = data.frame(),
        summary_table_gt = NULL,
        species_summary_table_gt = NULL,
        statistical_results = list(),
        statistical_report_text = NULL,
        metadata = list(factors_analyzed = c(factor1, factor2), n_observations = 0)
      ))
    }
    
    # Auto-detect factor types for appropriate ordering
    factor1_type <- if (factor1 %in% c("region_type", "var_type", "genome_region")) "data_factor" else "group_factor"
    factor2_type <- if (factor2 %in% c("region_type", "var_type", "genome_region")) "data_factor" else "group_factor"
    
    # Get factor1 (x-axis) level order from data_scoping
    factor1_preferred_order <- NULL
    if (factor1 == "region_type" && !is.null(task_params$data_scoping$target_region_types)) {
      factor1_preferred_order <- task_params$data_scoping$target_region_types
    } else if (factor1 == "var_type" && !is.null(task_params$data_scoping$target_var_types)) {
      factor1_preferred_order <- task_params$data_scoping$target_var_types
    } else if (factor1 == "genome_region" && !is.null(task_params$data_scoping$target_genome_regions)) {
      factor1_preferred_order <- task_params$data_scoping$target_genome_regions
    }
    
    # Apply ordering logic for factor1
    factor1_values <- unique(filtered_data[[factor1]])
    if (!is.null(factor1_preferred_order)) {
      ordered_values1 <- intersect(factor1_preferred_order, factor1_values)
      remaining_values1 <- setdiff(factor1_values, ordered_values1)
      factor1_levels <- c(ordered_values1, sort(remaining_values1))
    } else {
      factor1_levels <- sort(factor1_values)
    }
    
    # Get factor2 (legend/fill) level order from data_scoping
    factor2_values <- unique(filtered_data[[factor2]])
    factor2_preferred_order <- NULL
    if (factor2 == "region_type" && !is.null(task_params$data_scoping$target_region_types)) {
      factor2_preferred_order <- task_params$data_scoping$target_region_types
    } else if (factor2 == "var_type" && !is.null(task_params$data_scoping$target_var_types)) {
      factor2_preferred_order <- task_params$data_scoping$target_var_types
    } else if (factor2 == "genome_region" && !is.null(task_params$data_scoping$target_genome_regions)) {
      factor2_preferred_order <- task_params$data_scoping$target_genome_regions
    }
    
    # Apply ordering logic for factor2
    if (!is.null(factor2_preferred_order)) {
      ordered_values2 <- intersect(factor2_preferred_order, factor2_values)
      remaining_values2 <- setdiff(factor2_values, ordered_values2)
      factor2_levels <- c(ordered_values2, sort(remaining_values2))
    } else {
      factor2_levels <- sort(factor2_values)
    }
    
    # Apply factor levels to data
    filtered_data[[factor1]] <- factor(filtered_data[[factor1]], levels = factor1_levels)
    filtered_data[[factor2]] <- factor(filtered_data[[factor2]], levels = factor2_levels)
    
    # Get colors using V4.1 unified color system (Rule #12)
    # Priority: factor2 (fill/color aesthetic) gets the primary color mapping
    colors <- get_color_palette(config, factor2, factor2_levels)
    
    # Create base plot with architect-approved strategy: position_dodge instead of facet_wrap
    p <- ggplot2::ggplot(filtered_data, ggplot2::aes(x = .data[[factor1]], y = .data[[freq_col]], 
                                                     fill = .data[[factor2]], color = .data[[factor2]]))
    
    # Add main plot layer based on plot_type with position_dodge
    if (plot_type == "violin") {
      p <- p + 
        ggplot2::geom_violin(alpha = alpha_scheme$fill_main, position = ggplot2::position_dodge(0.8), scale = "width") +
        ggplot2::geom_boxplot(width = 0.3, alpha = alpha_scheme$fill_main, 
                             outlier.shape = NA, position = ggplot2::position_dodge(0.8))
    } else {
      # Default to boxplot with architect's recommended position_dodge strategy
      p <- p + ggplot2::geom_boxplot(alpha = alpha_scheme$fill_main, 
                                     outlier.shape = NA, 
                                     position = ggplot2::position_dodge(0.8))
    }
    
    # Add scatter points with position_jitterdodge for better visibility
    p <- p + 
      ggplot2::geom_point(alpha = alpha_scheme$point_main, 
                          size = 1.0, 
                          position = ggplot2::position_jitterdodge(dodge.width = 0.8, jitter.width = 0.2, seed = 1)) +
      ggplot2::scale_fill_manual(values = colors) +
      ggplot2::scale_color_manual(values = colors)
    
    statistical_results <- list()
    log_message("=== DUAL-FACTOR SIMPLE EFFECTS: P within each S level ===")
    se <- m02_dual_simple_effects(
      filtered_data, factor1, factor2, freq_col, significance_level
    )
    statistical_results$pathway <- "simple_effects"
    statistical_results$simple_effects <- se
    statistical_results$diagnostic <- se$diagnostic
    if (nrow(se$overall) > 0L) {
      log_message(sprintf(
        "Simple effects: %d S levels tested; %d pairwise comparisons (BH across figure)",
        nrow(se$overall), nrow(se$pairs)
      ))
    } else {
      log_message("Insufficient P levels within S strata for simple-effect tests", level = "warning")
      statistical_results$insufficient_factors <- TRUE
    }

    plot_subtitle <- NULL
    if (nrow(se$pairs) > 0L || nrow(se$overall) > 0L) {
      tryCatch({
        y_max <- max(filtered_data[[freq_col]], na.rm = TRUE)
        spec <- m02_simple_effect_brackets(
          se$pairs, se$s_levels, factor1_levels, colors, y_max,
          alpha = significance_level
        )
        if (!is.null(spec$data) && nrow(spec$data) > 0L) {
          p <- p +
            m02_bracket_layers(
              spec$data$xmin, spec$data$xmax, spec$data$y.position, spec$data$p.signif,
              colour = spec$data$colour, text_size = 3.2, linewidth = 0.55
            ) +
            ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.10)))
        }
        n_sig <- spec$n_sig %||% 0L
        plot_subtitle <- sprintf(
          "Simple effects of %s within %s \u00b7 %d significant pair(s) (BH)",
          factor1, factor2, n_sig
        )
      }, error = function(e) {
        log_message(sprintf("Plot annotation failed: %s", e$message), level = "warning")
      })
    }
    
    # Apply unified theme (Rule #12 - Unified Color System)
    theme_settings <- cpop_plot_theme(config)
    
    # Create informative labels (using base R)
    factor1_display <- tools::toTitleCase(gsub("_", " ", factor1))
    factor2_display <- tools::toTitleCase(gsub("_", " ", factor2))
    
    statistical_method <- "simple effects (P within S)"
    
    # Sample sizes for factor1 levels (x-axis labels)
    factor1_counts <- filtered_data %>%
      dplyr::group_by(.data[[factor1]]) %>%
      dplyr::summarise(n = dplyr::n(), .groups = "drop")
    
    factor1_levels <- unique(filtered_data[[factor1]])
    enhanced_x_labels <- sapply(factor1_levels, function(level) {
      count <- factor1_counts$n[factor1_counts[[factor1]] == level]
      if (length(count) == 0) count <- 0
      sprintf("%s\n(n=%d)", level, count)
    })
    names(enhanced_x_labels) <- factor1_levels
    
    # Title format: Factor1 x Factor2 | Statistical Method (N=total)
    plot_title <- sprintf("%s x %s | %s (N=%d)", 
                         factor1_display, 
                         factor2_display, 
                         statistical_method, 
                         nrow(filtered_data))
    
    p <- p + 
      theme_settings +
      ggplot2::labs(
        title = plot_title,
        subtitle = plot_subtitle,
        x = factor1_display,
        y = "Frequency per Kilobase", 
        fill = factor2_display,
        color = factor2_display
      ) +
      ggplot2::scale_x_discrete(labels = enhanced_x_labels) +
      ggplot2::theme(
        axis.text.x = m02_axis_text_x(factor1_levels),
        legend.position = "right"
      )
    
    # Calculate comprehensive summary statistics by both factors
    summary_stats <- filtered_data %>%
      dplyr::group_by(.data[[factor1]], .data[[factor2]]) %>%
      dplyr::summarise(
        n = dplyr::n(),
        mean_freq = mean(.data[[freq_col]], na.rm = TRUE),
        median_freq = stats::median(.data[[freq_col]], na.rm = TRUE),
        sd_freq = stats::sd(.data[[freq_col]], na.rm = TRUE),
        q25 = stats::quantile(.data[[freq_col]], 0.25, na.rm = TRUE),
        q75 = stats::quantile(.data[[freq_col]], 0.75, na.rm = TRUE),
        min_freq = min(.data[[freq_col]], na.rm = TRUE),
        max_freq = max(.data[[freq_col]], na.rm = TRUE),
        .groups = "drop"
      )
    
    # Generate professional summary table using gt package if available
    summary_table_gt <- NULL
    if (requireNamespace("gt", quietly = TRUE) && nrow(summary_stats) > 0) {
      tryCatch({
        factor1_display <- tools::toTitleCase(gsub("_", " ", factor1))
        factor2_display <- tools::toTitleCase(gsub("_", " ", factor2))
        summary_table_gt <- summary_stats %>%
          gt::gt() %>%
          gt::tab_header(
            title = paste("Dual Factor Analysis Summary:", factor1_display, "x", factor2_display)
          ) %>%
          gt::cols_label(
            !!factor1 := factor1_display,
            !!factor2 := factor2_display,
            n = "Sample Size (n)",
            mean_freq = "Mean Frequency",
            median_freq = "Median Frequency", 
            sd_freq = "Standard Deviation",
            q25 = "Q1 (25th percentile)",
            q75 = "Q3 (75th percentile)",
            min_freq = "Minimum",
            max_freq = "Maximum"
          ) %>%
          gt::fmt_number(
            columns = c("mean_freq", "median_freq", "sd_freq", "q25", "q75", "min_freq", "max_freq"),
            decimals = 2
          )
        
        log_message(sprintf("Generated professional summary table for factors '%s' x '%s' with %d rows", factor1, factor2, nrow(summary_stats)))
      }, error = function(e) {
        log_message(sprintf("Failed to generate gt summary table for factors '%s' x '%s': %s", factor1, factor2, e$message), level = "warning")
        summary_table_gt <- NULL
      })
    } else if (!requireNamespace("gt", quietly = TRUE)) {
      log_message("gt package not available. Summary table generation skipped.", level = "warning")
    }
    
    # Calculate species-level detailed summary statistics by both factors
    species_summary_stats <- filtered_data %>%
      dplyr::group_by(.data[[factor1]], .data[[factor2]], species) %>%
      dplyr::summarise(
        n = dplyr::n(),
        mean_freq = mean(.data[[freq_col]], na.rm = TRUE),
        median_freq = stats::median(.data[[freq_col]], na.rm = TRUE),
        sd_freq = stats::sd(.data[[freq_col]], na.rm = TRUE),
        q25 = stats::quantile(.data[[freq_col]], 0.25, na.rm = TRUE),
        q75 = stats::quantile(.data[[freq_col]], 0.75, na.rm = TRUE),
        min_freq = min(.data[[freq_col]], na.rm = TRUE),
        max_freq = max(.data[[freq_col]], na.rm = TRUE),
        .groups = "drop"
      )
    
    # Generate professional species-level summary table using gt package if available
    species_summary_table_gt <- NULL
    if (requireNamespace("gt", quietly = TRUE) && nrow(species_summary_stats) > 0) {
      tryCatch({
        factor1_display <- tools::toTitleCase(gsub("_", " ", factor1))
        factor2_display <- tools::toTitleCase(gsub("_", " ", factor2))
        species_summary_table_gt <- species_summary_stats %>%
          gt::gt() %>%
          gt::tab_header(
            title = paste("Dual Factor Species-Level Details:", factor1_display, "x", factor2_display)
          ) %>%
          gt::cols_label(
            !!factor1 := factor1_display,
            !!factor2 := factor2_display,
            species = "Species",
            n = "Sample Size (n)",
            mean_freq = "Mean Frequency",
            median_freq = "Median Frequency", 
            sd_freq = "Standard Deviation",
            q25 = "Q1 (25th percentile)",
            q75 = "Q3 (75th percentile)",
            min_freq = "Minimum",
            max_freq = "Maximum"
          ) %>%
          gt::fmt_number(
            columns = c("mean_freq", "median_freq", "sd_freq", "q25", "q75", "min_freq", "max_freq"),
            decimals = 2
          )
        
        log_message(sprintf("Generated professional species-level summary table for factors '%s' x '%s' with %d rows", factor1, factor2, nrow(species_summary_stats)))
      }, error = function(e) {
        log_message(sprintf("Failed to generate gt species-level summary table for factors '%s' x '%s': %s", factor1, factor2, e$message), level = "warning")
        species_summary_table_gt <- NULL
      })
    } else if (!requireNamespace("gt", quietly = TRUE)) {
      log_message("gt package not available. Species-level summary table generation skipped.", level = "warning")
    }
    
    # Prepare metadata for statistical report (including diagnostic information)
    analysis_metadata <- list(
      factors_analyzed = c(factor1, factor2),
      factor1_type = factor1_type,
      factor2_type = factor2_type,
      plot_type = plot_type,
      statistical_pathway = if (!is.null(statistical_results$pathway)) statistical_results$pathway else "unknown",
      intelligent_engine = TRUE,  # Flag indicating this uses the new adaptive engine
      diagnostic_results = if (!is.null(statistical_results$diagnostic)) statistical_results$diagnostic else NULL,
      n_factor1_categories = length(factor1_levels),
      n_factor2_categories = length(factor2_levels),
      factor1_levels = factor1_levels,
      factor2_levels = factor2_levels,
      total_observations = nrow(filtered_data),
      n_species = length(unique(as.character(filtered_data$species))),
      original_observations = nrow(plot_data),
      factorial_design = paste0(length(factor1_levels), "x", length(factor2_levels)),
      significance_level = significance_level
    )
    
    # Generate statistical report text for aggregation (no file output here)
    statistical_report_text <- NULL
    if (!is.null(statistical_results) && length(statistical_results) > 0) {
      tryCatch({
        # Generate the statistical report using unified helper (no file output)
        statistical_report_text <- generate_statistical_report_text(
          analysis_results = statistical_results,
          analysis_metadata = analysis_metadata,
          output_file = NULL  # Return text only, no file output
        )
        
      }, error = function(e) {
        log_message(sprintf("Failed to generate statistical report for %s x %s: %s", 
                           factor1, factor2, e$message), level = "warning")
      })
    }
    
    # Return comprehensive results
    return(list(
      plot = p,
      data = filtered_data,
      summary_statistics = summary_stats,
      summary_table_gt = summary_table_gt,
      species_summary_table_gt = species_summary_table_gt,
      statistical_results = statistical_results,
      statistical_report_text = statistical_report_text,
      metadata = analysis_metadata
    ))
    
  }, error = function(e) {
    log_message(sprintf("Universal dual-factor comparison failed for factors '%s' x '%s': %s", 
                       factor1, factor2, e$message), level = "error")
    return(list(
      plot = ggplot2::ggplot() + 
        ggplot2::ggtitle("Universal Dual-Factor Analysis Failed") + 
        ggplot2::labs(subtitle = sprintf("Factors: %s x %s | Error: %s", factor1, factor2, e$message)),
      data = if(exists("plot_data")) plot_data else data.frame(),
      summary_statistics = data.frame(),
      summary_table_gt = NULL,
      species_summary_table_gt = NULL,
      statistical_results = list(error = e$message),
      statistical_report_text = NULL,
      metadata = list(
        factors_analyzed = c(factor1, factor2),
        error = e$message,
        n_observations = 0
      )
    ))
  })
}