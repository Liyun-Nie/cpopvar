############################################################
#### visualization_utils.R - Visualization Utilities ####
############################################################
#
# Provides themes, color schemes, and other helpers for
# creating plots. Migrated from src/utils and made compliant.
#
############################################################

# Load required libraries

#' Professional scientific publication theme (mytheme)
#' @param x_angle Angle for x-axis text labels
#' @param legend_position Position of the legend
#' @return ggplot2 theme object
#' @export
mytheme <- function(x_angle = 0, legend_position = "right") {
  theme_classic() +
    ggplot2::theme(
      text =ggplot2::element_text(colour = "black", size = 8),
      legend.text =ggplot2::element_text(colour = "black", size = 8),
      legend.title =ggplot2::element_text(colour = "black", size = 10),
      axis.line = element_line(size = 0.4, colour = "black"),
      axis.ticks = element_line(size = 0.4, colour = "black"),
      axis.text.x =ggplot2::element_text(angle = x_angle, hjust = if(x_angle > 0) 1 else 0.5, vjust = 0.5)
    )
}

#' Alternative theme for special cases (mytheme2)
mytheme2 <- function() {
  theme_minimal() +
    ggplot2::theme(
      axis.title.x = element_blank(),
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )
}

#' Get standardized color palette for region types
#' @param config Run configuration list, or `NULL` for the defaults.
get_region_type_colors <- function(config = NULL) {
  st <- cpop_style(config)
  c("CDS" = unname(st$class[["CDS"]]), "IGS" = unname(st$class[["IGS"]]),
    "intron" = unname(st$class[["intron"]]))
}

#' Get standardized color palette for variant types
#' @param config Run configuration list, or `NULL` for the defaults.
get_variant_type_colors <- function(config = NULL) {
  st <- cpop_style(config)
  c("SNP" = unname(st$class[["SNP"]]), "INDEL" = unname(st$class[["INDEL"]]),
    "complex" = unname(st$class[["complex"]]), "MNP" = unname(st$class[["MNP"]]))
}

#' Get frequency-based color palette
#' @param config Run configuration list, or `NULL` for the defaults.
get_frequency_colors <- function(config = NULL) {
  st <- cpop_style(config)
  c("CDS_frequency" = unname(st$class[["CDS"]]),
    "intergenic_frequency" = unname(st$class[["IGS"]]),
    "intron_frequency" = unname(st$class[["intron"]]))
}

#' Create heatmap color gradient
#' @param type Type of heatmap colors to generate
#' @return Vector of color values
#' @export
#' @param config Run configuration list, or `NULL` for the defaults.
get_heatmap_colors <- function(type = "hotspot", config = NULL) {
  st <- cpop_style(config)
  if (type == "hotspot") return(st$seq())
  st$div
}

#' Create explanatory subtitle for different plot types (Refactored for Compliance)
#' Rule #6 Compliant: No longer takes config object. Receives a simple list of parameters.
#' @param plot_type Type of plot for which to create subtitle
#' @param params_list List of parameters for subtitle generation
#' @return Character string with explanatory subtitle
#' @export
create_explanatory_subtitle <- function(plot_type, params_list = list()) {
    default_params <- list(
        frequency_unit = 1000,
        significance_level = 0.05,
        multiple_correction = "BH",
        correlation_method = "spearman",
        upset_min_degree = 3,
        outlier_method = "IQR",
        stat_method = "wilcox.test",
        version = "unknown"
    )
    params <- c(params_list, default_params[!names(default_params) %in% names(params_list)])

    switch(plot_type,
        "heatmap" = paste("Normalized frequency per", params$frequency_unit, "bp"),
        "correlation" = paste("Correlation method:", params$correlation_method),
        "upset" = paste("Minimum degree:", params$upset_min_degree, "species"),
        "distribution" = paste("Outlier detection method:", params$outlier_method),
        "boxplot" = paste("Stat method:", params$stat_method, "; Sig. level:", params$significance_level),
        "stacked_bar" = "Variant count distribution by category and species",
        paste("Analysis based on", params$version, "workflow configuration")
  )
}
