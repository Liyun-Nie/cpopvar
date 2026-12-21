#' Get a color palette from the run style, with optional YAML overrides.
#'
#' Custom `by_variable` / `by_concept` palettes still win when present.
#' Otherwise colours come from [cpop_style()].
#'
#' @param config The full configuration object for the current run.
#' @param concept_or_variable Plot concept or grouping variable name.
#' @param variable_values Unique values to map when grouping a variable.
#' @return A named vector or named list of colours.
#' @export
get_color_palette <- function(config, concept_or_variable, variable_values = NULL) {
  if (!is.null(config$visualization_settings$color_system$custom_palettes)) {
    custom_palettes <- config$visualization_settings$color_system$custom_palettes
    if (!is.null(custom_palettes$by_variable) &&
        concept_or_variable %in% names(custom_palettes$by_variable)) {
      palette_def <- custom_palettes$by_variable[[concept_or_variable]]
      if (identical(palette_def$type, "manual")) {
        defined_colors <- palette_def$values
        if (is.list(defined_colors)) {
          defined_colors <- unlist(defined_colors)
        }
        if (!is.null(variable_values)) {
          missing_keys <- setdiff(unique(variable_values), names(defined_colors))
          if (length(missing_keys) > 0) {
            st <- cpop_style(config)
            extra <- st$groups(missing_keys)
            defined_colors <- c(defined_colors, extra)
          }
        }
        return(defined_colors)
      }
    }
    if (!is.null(custom_palettes$by_concept) &&
        concept_or_variable %in% names(custom_palettes$by_concept)) {
      return(custom_palettes$by_concept[[concept_or_variable]])
    }
  }

  st <- cpop_style(config)
  concept_key <- tolower(gsub("[^A-Za-z0-9]+", "", as.character(concept_or_variable)[1]))
  semantic_concepts <- c("regiontype", "vartype", "genomeregion", "genomestructure")
  if (!is.null(variable_values)) {
    if (concept_key %in% semantic_concepts) {
      return(cpop_colors_for_levels(st, variable_values))
    }
    return(st$groups(variable_values))
  }
  cpop_concept_palette(st, concept_or_variable)
}

#' Read a named colour field from a [get_color_palette()] result
#'
#' @param plot_colors Palette object.
#' @param name Field such as `gradient`, `scree_bar`, or `snp`.
#' @return The field, or `NULL` when it cannot be read.
#' @keywords internal
palette_list_field <- function(plot_colors, name) {
  if (is.null(plot_colors) || length(plot_colors) == 0L) {
    return(NULL)
  }
  nms <- names(plot_colors)
  if (is.null(nms) || !name %in% nms) {
    return(NULL)
  }
  val <- plot_colors[[name]]
  if (is.null(val) || (length(val) == 1L && is.na(val))) {
    return(NULL)
  }
  val
}

palette_field_or <- function(plot_colors, name, default) {
  val <- palette_list_field(plot_colors, name)
  if (is.null(val)) default else val
}
