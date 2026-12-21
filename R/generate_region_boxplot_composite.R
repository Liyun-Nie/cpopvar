#' Generate region boxplot composite visualization
#' 
#' @title Generate region boxplot composite visualization
#' @description Creates composite boxplot with scatter overlay for region-based analysis
#' @param data Dataset for visualization
#' @param config Configuration object
#' @param task_params Task-specific parameters
#' @return List containing composite plot and data
#' @export
generate_region_boxplot_composite <- function(data, config, task_params) {
  
  log_message("Generating composite boxplot + scatter plot")
  
  tryCatch({
    # Get alpha scheme and color configuration
    alpha_scheme <- get_alpha_scheme()
    outlier_color <- get_task_parameter(task_params, config, "outlier_color", default = cpop_style(config)$observe)
    normal_point_color <- get_task_parameter(task_params, config, "normal_point_color", default = "black")
    boxplot_border_color <- get_task_parameter(task_params, config, "boxplot_border_color", default = "black")
    
    # Validate input data
    if (is.null(data) || nrow(data) == 0) {
      stop("No data provided for composite boxplot")
    }
    
    # Check for required columns
    freq_col <- "frequency_per_kb"
    if (!freq_col %in% names(data)) {
      stop("Required frequency_per_kb column not found")
    }
    
    region_col <- "region_type"
    if (!region_col %in% names(data)) {
      stop("Required region_type column not found")
    }
    
    if (!"species" %in% names(data)) {
      stop("Species column required for boxplot")
    }
    
    # Trust upstream data preparation, no internal filtering
    boxplot_data <- data
    
    if (nrow(boxplot_data) == 0) {
      warning("No data available for composite boxplot")
      return(list(plot =ggplot2::ggplot() +ggplot2::ggtitle("No Data Available"), 
                 data = data, metadata = list()))
    }
    
    # Discover regions from the actual data (implicit ordering from data_scoping)
    actual_regions <- unique(boxplot_data[[region_col]])
    
    # Rename columns for consistency
    boxplot_data$frequency <- boxplot_data[[freq_col]]
    boxplot_data$region <- boxplot_data[[region_col]]
    
    # Apply species ordering using configuration
    species_order <- get_task_parameter(task_params, config, "species_order", NULL)
    if (!is.null(species_order)) {
      boxplot_data <- apply_species_ordering(boxplot_data, species_order_vector = species_order, species_col = "species")
    }
    
    # Calculate global y-axis limit for consistent comparison across panels
    global_y_max <- max(boxplot_data$frequency, na.rm = TRUE) * 1.05 # Add 5% buffer
    
    # Get color palette from the central manager using actual regions
    region_colors <- get_color_palette(config, "region_type", actual_regions)
    
    outlier_detection <- isTRUE(get_task_parameter(task_params, config, "outlier_detection", default = TRUE))
    outlier_rule <- get_task_parameter(task_params, config, "outlier_rule", default = "IQR_1.5")
    rule <- parse_outlier_rule(outlier_rule)

    # Create list to store individual plots
    plot_list <- list()
    all_outliers <- data.frame()
    summary_rows <- list()
    detail_rows <- list()

    tukey_whiskers <- function(x) {
      x <- x[is.finite(x)]
      if (!length(x)) {
        return(list(q1 = NA_real_, q3 = NA_real_, whisker_low = NA_real_, whisker_high = NA_real_))
      }
      q1 <- unname(stats::quantile(x, 0.25, names = FALSE))
      q3 <- unname(stats::quantile(x, 0.75, names = FALSE))
      iqr <- q3 - q1
      lo <- q1 - 1.5 * iqr
      hi <- q3 + 1.5 * iqr
      in_fence <- x[x >= lo & x <= hi]
      list(
        q1 = q1,
        q3 = q3,
        whisker_low = if (length(in_fence)) min(in_fence) else lo,
        whisker_high = if (length(in_fence)) max(in_fence) else hi
      )
    }
    
    # Generate panel for each region (discovered from data)
    for (region in actual_regions) {
      region_data <- boxplot_data[boxplot_data$region == region, ]
      
      if (nrow(region_data) == 0) {
        # Create empty plot for missing regions
        plot_list[[region]] <- ggplot2::ggplot() + 
          ggplot2::ggtitle(paste("No", region, "Data")) + 
          theme_void()
        next
      }

      region_data$is_outlier <- FALSE
      region_data$assessment_status <- "assessed"
      region_data$outlier_score <- NA_real_
      region_data$fence_low <- NA_real_
      region_data$fence_high <- NA_real_

      if (isTRUE(outlier_detection)) {
        det <- detect_outliers(
          data = region_data,
          value_col = "frequency",
          group_col = "species",
          method = rule$method,
          iqr_multiplier = rule$iqr_multiplier,
          z_threshold = rule$z_threshold,
          modified_z_threshold = rule$modified_z_threshold,
          return_type = "full_analysis"
        )
        if (!is.null(det$data) && nrow(det$data) == nrow(region_data)) {
          region_data$is_outlier <- det$data$is_outlier
          if ("assessment_status" %in% names(det$data)) {
            region_data$assessment_status <- det$data$assessment_status
          }
          if ("outlier_score" %in% names(det$data)) {
            region_data$outlier_score <- det$data$outlier_score
          }
          if ("fence_low" %in% names(det$data)) {
            region_data$fence_low <- det$data$fence_low
            region_data$fence_high <- det$data$fence_high
          }
        }
      }
      
      outliers <- region_data[which(region_data$is_outlier %in% TRUE), , drop = FALSE]
      if (nrow(outliers) > 0) {
        outliers$region <- region
        all_outliers <- rbind(all_outliers, outliers)
      }

      for (sp in unique(as.character(region_data$species))) {
        sp_rows <- region_data[as.character(region_data$species) == sp, , drop = FALSE]
        tw <- tukey_whiskers(sp_rows$frequency)
        n_out <- sum(sp_rows$is_outlier, na.rm = TRUE)
        summary_rows[[length(summary_rows) + 1L]] <- data.frame(
          species = sp,
          region_type = region,
          n = nrow(sp_rows),
          mean = mean(sp_rows$frequency, na.rm = TRUE),
          median = stats::median(sp_rows$frequency, na.rm = TRUE),
          Q1 = tw$q1,
          Q3 = tw$q3,
          whisker_low = tw$whisker_low,
          whisker_high = tw$whisker_high,
          n_outliers = n_out,
          method = rule$method,
          threshold = rule$threshold,
          stringsAsFactors = FALSE
        )
      }
      if (nrow(outliers) > 0) {
        gene_col <- if ("gene" %in% names(outliers)) outliers$gene else NA_character_
        region_name_col <- if ("region_name" %in% names(outliers)) outliers$region_name else gene_col
        detail_rows[[length(detail_rows) + 1L]] <- data.frame(
          species = outliers$species,
          region_type = region,
          region_name = region_name_col,
          gene = gene_col,
          frequency_per_kb = outliers$frequency,
          method = rule$method,
          threshold = rule$threshold,
          fence_low = outliers$fence_low,
          fence_high = outliers$fence_high,
          score = outliers$outlier_score,
          stringsAsFactors = FALSE
        )
      }
      
      # Get color for this region
      fill_color <- region_colors[[region]]
      
      # Create individual boxplot + scatter plot
      panel_plot <-ggplot2::ggplot(region_data,ggplot2::aes(x = species, y = frequency)) +
        # Boxplot without default outliers (we'll add custom ones)
        geom_boxplot(fill = fill_color, alpha = alpha_scheme$fill_main, outlier.shape = NA, 
                    color = boxplot_border_color, linewidth = 0.5) +
        # Add all points as scatter
        geom_point(data = region_data[!region_data$is_outlier, ],
                   ggplot2::aes(x = species, y = frequency), 
                   color = normal_point_color, size = 1.0, alpha = alpha_scheme$point_main, 
                   position = position_jitter(width = 0.25, height = 0)) +
        # Highlight outliers in configured color
        geom_point(data = region_data[region_data$is_outlier, ],
                   ggplot2::aes(x = species, y = frequency), 
                   color = outlier_color, shape = 1, size = 1.8, stroke = 0.7,
                   position = position_jitter(width = 0.25, height = 0)) +
        # Set a consistent y-axis limit across all panels for direct comparison
        ggplot2::coord_cartesian(ylim = c(0, global_y_max)) +
          ggplot2::labs(
          title = paste0(region, " Region"),
          subtitle = NULL,
          x = if(region == "intron") "Species" else "",  # Only show x-label on bottom plot
          y = "Frequency (per kb)"
        ) +
        cpop_plot_theme(config) +
        ggplot2::theme(
          axis.text.x =ggplot2::element_text(angle = 45, hjust = 1, vjust = 1),
          panel.grid.major.x = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background =ggplot2::element_rect(fill = "white", color = NA)
        )
      
      # Add statistical annotations
      region_stats <- region_data %>%
        dplyr::summarise(
          mean_freq = mean(frequency, na.rm = TRUE),
          median_freq = median(frequency, na.rm = TRUE),
          .groups = "drop"
        )
      
      # Add mean line
      panel_plot <- panel_plot +
        geom_hline(yintercept = region_stats$mean_freq, 
                   color = fill_color, linetype = "dashed", alpha = 0.7, linewidth = 0.5) +
        annotate("text", x = 1, y = region_stats$mean_freq,
                label = sprintf("mean=%.2f", region_stats$mean_freq),
                vjust = -0.5, size = 3, color = fill_color, fontface = "bold")
      
      plot_list[[region]] <- panel_plot
    }
    
    # Build a grob without drawing to the ambient device. save_plot() owns the
    # cross-platform PDF device and renders this object later.
    fill_vals <- vapply(as.character(actual_regions), function(r) {
      as.character(region_colors[[r]])[1]
    }, character(1))
    names(fill_vals) <- as.character(actual_regions)
    fill_vals <- fill_vals[!is.na(fill_vals) & nzchar(fill_vals)]
    legend_grob <- NULL
    if (length(fill_vals)) {
      leg_df <- data.frame(
        region = factor(names(fill_vals), levels = names(fill_vals)),
        y = 1,
        stringsAsFactors = FALSE
      )
      legend_plot <- ggplot2::ggplot(leg_df, ggplot2::aes(x = 1, y = y, fill = region)) +
        ggplot2::geom_point(shape = 22, size = 4) +
        ggplot2::scale_fill_manual(values = fill_vals, name = "Region type") +
        ggplot2::theme_void() +
        ggplot2::theme(legend.position = "right")
      legend_grob <- tryCatch(
        suppressWarnings(cowplot::get_legend(legend_plot)),
        error = function(e) NULL
      )
      if (is.null(legend_grob)) {
        legend_grob <- ggplot2::ggplotGrob(legend_plot)
      }
    }
    if (is.null(legend_grob)) {
      combined_plot <- do.call(gridExtra::arrangeGrob, c(plot_list, list(nrow = 1)))
    } else {
      combined_plot <- gridExtra::arrangeGrob(
        grobs = c(unname(plot_list), list(legend_grob)),
        nrow = 1,
        widths = grid::unit(c(rep(1, length(plot_list)), 0.28), "null")
      )
    }
    
    # Calculate summary statistics
    summary_stats <- boxplot_data %>%
      dplyr::group_by(region) %>%
      dplyr::summarise(
        count = dplyr::n(),
        species_count = dplyr::n_distinct(.data$species),
        mean_freq = mean(frequency, na.rm = TRUE),
        median_freq = median(frequency, na.rm = TRUE),
        sd_freq = sd(frequency, na.rm = TRUE),
        outliers = NA_integer_,
        .groups = "drop"
      )
    
    # Prepare metadata
    metadata <- list(
      total_points = nrow(boxplot_data),
      regions_analyzed = actual_regions,
      total_outliers = nrow(all_outliers),
      outliers_by_region = table(all_outliers$region),
      summary_statistics = summary_stats,
      color_scheme = region_colors,
      plot_type = "region_boxplot_composite",
      data_source = "gene_level_frequencies",
      outlier_method = rule$method,
      outlier_rule = outlier_rule,
      outlier_threshold = rule$threshold
    )
    summary_table <- if (length(summary_rows)) dplyr::bind_rows(summary_rows) else data.frame()
    outlier_table <- if (length(detail_rows)) dplyr::bind_rows(detail_rows) else data.frame()
    if (nrow(summary_stats) > 0 && nrow(summary_table) > 0) {
      by_region <- summary_table %>%
        dplyr::group_by(region_type) %>%
        dplyr::summarise(n_outliers = sum(n_outliers, na.rm = TRUE), .groups = "drop")
      summary_stats$outliers <- by_region$n_outliers[match(summary_stats$region, by_region$region_type)]
    }
    
    log_message(sprintf("Composite boxplot generated: %d regions, %d total outliers", 
                       length(actual_regions), nrow(all_outliers)))
    
    return(list(
      plot = combined_plot,
      individual_plots = plot_list,
      data = boxplot_data,
      outliers = all_outliers,
      summary_table = summary_table,
      outlier_table = outlier_table,
      metadata = metadata
    ))
    
  }, error = function(e) {
    log_message(sprintf("Composite boxplot generation failed: %s", e$message), level = "error")
    return(list(
      plot =ggplot2::ggplot() + 
        ggplot2::ggtitle("Composite Boxplot Generation Failed") +
        theme_void(),
      data = data,
      summary_table = data.frame(),
      outlier_table = data.frame(),
      metadata = list(error = e$message)
    ))
  })
}