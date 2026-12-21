############################################################
#### detect_outliers.R - Unified Outlier Detection System ####
############################################################
#
# Comprehensive outlier detection using multiple statistical methods
# This function unifies and replaces:
# - M01_functions/enhanced_outlier_detection.R (archived)
# - common_helpers/detect_outliers_by_species.R (archived)  
# - src/utils/outlier_detection.R (reference implementation)
#
# Design: Pure utility function with complete dependency injection
############################################################

#' Unified outlier detection function
#' 
#' Detects outliers using multiple statistical methods with full configurability
#' through dependency injection. Supports both single-group and grouped analysis.
#' 
#' @param data Data frame containing the data to analyze
#' @param value_col Column name for values to analyze (default: "frequency_per_kb")
#' @param group_col Column name for grouping (NULL for global analysis, default: NULL)
#' @param method Detection method ("IQR", "Z_score", "modified_Z", default: "IQR")
#' @param iqr_multiplier Multiplier for IQR method (default: 1.5)
#' @param z_threshold Threshold for Z-score method (default: 3.0)
#' @param modified_z_threshold Threshold for modified Z-score method (default: 3.5)
#' @param min_group_size Minimum group size for outlier detection (default: 4)
#' @param return_type Return format ("outliers_only", "full_analysis", default: "outliers_only")
#' @return Data frame with outliers or list with full analysis results
#' @importFrom magrittr %>%
#' @export
detect_outliers <- function(data,
                           value_col = "frequency_per_kb",
                           group_col = NULL,
                           method = "IQR",
                           iqr_multiplier = 1.5,
                           z_threshold = 3.0,
                           modified_z_threshold = 3.5,
                           min_group_size = 4,
                           return_type = "outliers_only") {
  
  tryCatch({
    # Input validation
    if (is.null(data) || nrow(data) == 0) {
      log_message("No data provided for outlier detection", level = "warning")
      return(if (return_type == "outliers_only") data.frame() else create_empty_outlier_result())
    }
    
    if (!value_col %in% names(data)) {
      stop(sprintf("Value column '%s' not found in data", value_col))
    }
    
    if (!is.null(group_col) && !group_col %in% names(data)) {
      stop(sprintf("Group column '%s' not found in data", group_col))
    }
    
    if (all(is.na(data[[value_col]]))) {
      log_message("No non-NA values found for outlier detection", level = "warning")
      return(if (return_type == "outliers_only") data.frame() else create_empty_outlier_result())
    }
    
    log_message(sprintf("Starting outlier detection: method=%s, groups=%s, n=%d", 
                       method, ifelse(is.null(group_col), "none", "grouped"), nrow(data)))
    
    # Perform outlier detection (row-aligned with input)
    if (is.null(group_col)) {
      outlier_results <- detect_outliers_single_group(
        data, value_col, method, iqr_multiplier, z_threshold, modified_z_threshold
      )
    } else {
      outlier_results <- detect_outliers_by_group(
        data, value_col, group_col, method, iqr_multiplier, 
        z_threshold, modified_z_threshold, min_group_size
      )
    }
    
    # Return results based on requested format
    if (return_type == "outliers_only") {
      outlier_mask <- outlier_results$is_outlier
      outlier_mask[is.na(outlier_mask)] <- FALSE
      outliers <- data[outlier_mask, , drop = FALSE]
      
      # Add metadata columns
      if (nrow(outliers) > 0) {
        outliers$outlier_method <- method
        outliers$detection_timestamp <- Sys.time()
      }
      
      log_message(sprintf("Outlier detection completed: %d outliers detected using %s method", 
                         nrow(outliers), method))
      return(outliers)
      
    } else {
      # Return full analysis results
      log_message(sprintf("Outlier detection completed: %d outliers from %d total points", 
                         sum(outlier_results$is_outlier, na.rm = TRUE), nrow(data)))
      return(outlier_results)
    }
    
  }, error = function(e) {
    log_message(sprintf("Outlier detection failed: %s", e$message), level = "error")
    return(if (return_type == "outliers_only") data.frame() else list(error = e$message))
  })
}

#' Detect outliers for single group (global analysis)
#' 
#' @param data Data frame
#' @param value_col Value column name
#' @param method Detection method
#' @param iqr_multiplier IQR multiplier
#' @param z_threshold Z-score threshold
#' @param modified_z_threshold Modified Z-score threshold
#' @return List with outlier analysis results
detect_outliers_single_group <- function(data, value_col, method, iqr_multiplier, 
                                        z_threshold, modified_z_threshold) {
  
  values <- data[[value_col]]
  n_total <- length(values)
  
  # Calculate outliers by method
  outlier_info <- calculate_outliers_by_method(values, method, iqr_multiplier, 
                                              z_threshold, modified_z_threshold)
  
  result <- list(
    data = data,
    is_outlier = outlier_info$is_outlier,
    outlier_info = outlier_info,
    method = method,
    summary = create_outlier_summary(values, outlier_info$is_outlier),
    n_total = n_total,
    n_outliers = sum(outlier_info$is_outlier, na.rm = TRUE)
  )
  
  return(result)
}

#' Detect outliers by group
#' 
#' @param data Data frame
#' @param value_col Value column name
#' @param group_col Group column name
#' @param method Detection method
#' @param iqr_multiplier IQR multiplier
#' @param z_threshold Z-score threshold
#' @param modified_z_threshold Modified Z-score threshold
#' @param min_group_size Minimum group size for analysis
#' @return List with outlier analysis results
detect_outliers_by_group <- function(data, value_col, group_col, method, iqr_multiplier,
                                    z_threshold, modified_z_threshold, min_group_size) {
  n <- nrow(data)
  is_outlier <- rep(FALSE, n)
  status <- rep("assessed", n)
  score <- rep(NA_real_, n)
  fence_low <- rep(NA_real_, n)
  fence_high <- rep(NA_real_, n)
  skip_label <- sprintf("not assessed (n < %d)", min_group_size)

  unique_groups <- unique(data[[group_col]])
  for (group in unique_groups) {
    idx <- which(data[[group_col]] == group)
    values <- data[[value_col]][idx]
    n_ok <- sum(!is.na(values))
    if (n_ok < min_group_size) {
      status[idx] <- skip_label
      next
    }
    ok <- !is.na(values)
    outlier_info <- calculate_outliers_by_method(
      values[ok], method, iqr_multiplier, z_threshold, modified_z_threshold
    )
    is_outlier[idx[ok]] <- outlier_info$is_outlier
    status[idx[!ok]] <- "not assessed (NA)"
    if (!is.null(outlier_info$lower_bound)) {
      fence_low[idx] <- outlier_info$lower_bound
      fence_high[idx] <- outlier_info$upper_bound
    }
    if (!is.null(outlier_info$z_scores)) {
      score[idx[ok]] <- outlier_info$z_scores
    }
    if (!is.null(outlier_info$modified_z_scores)) {
      score[idx[ok]] <- outlier_info$modified_z_scores
    }
  }

  data_with_flags <- data
  data_with_flags$is_outlier <- is_outlier
  data_with_flags$assessment_status <- status
  data_with_flags$outlier_score <- score
  data_with_flags$fence_low <- fence_low
  data_with_flags$fence_high <- fence_high

  group_summary <- data.frame(
    group = unique_groups,
    n_total = vapply(unique_groups, function(g) sum(data[[group_col]] == g), integer(1)),
    n_outliers = vapply(unique_groups, function(g) sum(is_outlier[data[[group_col]] == g], na.rm = TRUE), integer(1)),
    stringsAsFactors = FALSE
  )
  names(group_summary)[1] <- group_col
  group_summary$outlier_percentage <- round(100 * group_summary$n_outliers / group_summary$n_total, 2)

  list(
    data = data_with_flags,
    is_outlier = is_outlier,
    method = method,
    group_summary = group_summary,
    overall_summary = list(
      n_total = n,
      n_outliers = sum(is_outlier, na.rm = TRUE),
      outlier_percentage = round(100 * sum(is_outlier, na.rm = TRUE) / n, 2)
    )
  )
}

#' Calculate outliers using specific method
#' 
#' @param values Numeric vector
#' @param method Detection method
#' @param iqr_multiplier IQR multiplier
#' @param z_threshold Z-score threshold
#' @param modified_z_threshold Modified Z-score threshold
#' @return List with outlier information
calculate_outliers_by_method <- function(values, method, iqr_multiplier, 
                                       z_threshold, modified_z_threshold) {
  
  n <- length(values)
  is_outlier <- rep(FALSE, n)
  outlier_info <- list()
  
  if (method == "IQR") {
    # Interquartile range method
    q1 <- stats::quantile(values, 0.25, na.rm = TRUE)
    q3 <- stats::quantile(values, 0.75, na.rm = TRUE)
    iqr <- q3 - q1
    
    lower_bound <- q1 - iqr_multiplier * iqr
    upper_bound <- q3 + iqr_multiplier * iqr
    
    is_outlier <- !is.na(values) & (values < lower_bound | values > upper_bound)
    
    outlier_info <- list(
      method = "IQR",
      q1 = q1,
      q3 = q3,
      iqr = iqr,
      multiplier = iqr_multiplier,
      lower_bound = lower_bound,
      upper_bound = upper_bound,
      is_outlier = is_outlier
    )
    
  } else if (method == "Z_score") {
    # Z-score method
    mean_val <- mean(values, na.rm = TRUE)
    sd_val <- stats::sd(values, na.rm = TRUE)
    
    if (sd_val == 0) {
      z_scores <- rep(0, n)
    } else {
      z_scores <- abs(values - mean_val) / sd_val
    }
    
    is_outlier <- !is.na(z_scores) & z_scores > z_threshold
    
    outlier_info <- list(
      method = "Z_score",
      mean = mean_val,
      sd = sd_val,
      threshold = z_threshold,
      z_scores = z_scores,
      is_outlier = is_outlier
    )
    
  } else if (method == "modified_Z") {
    # Modified Z-score method (using median)
    median_val <- stats::median(values, na.rm = TRUE)
    mad_val <- stats::mad(values, na.rm = TRUE)
    
    if (mad_val == 0) {
      modified_z_scores <- rep(0, n)
    } else {
      modified_z_scores <- 0.6745 * (values - median_val) / mad_val
    }
    
    is_outlier <- !is.na(modified_z_scores) & abs(modified_z_scores) > modified_z_threshold
    
    outlier_info <- list(
      method = "modified_Z",
      median = median_val,
      mad = mad_val,
      threshold = modified_z_threshold,
      modified_z_scores = modified_z_scores,
      is_outlier = is_outlier
    )
    
  } else {
    stop("Unknown outlier detection method: ", method)
  }
  
  return(outlier_info)
}

#' Create outlier summary statistics
#' 
#' @param values Numeric vector
#' @param is_outlier Logical vector indicating outliers
#' @return List with summary statistics
create_outlier_summary <- function(values, is_outlier) {
  
  n_total <- length(values)
  n_outliers <- sum(is_outlier, na.rm = TRUE)
  
  summary_stats <- list(
    n_total = n_total,
    n_outliers = n_outliers,
    outlier_percentage = round(100 * n_outliers / n_total, 2),
    
    # Overall statistics
    overall = list(
      mean = mean(values, na.rm = TRUE),
      median = stats::median(values, na.rm = TRUE),
      sd = stats::sd(values, na.rm = TRUE),
      min = min(values, na.rm = TRUE),
      max = max(values, na.rm = TRUE),
      q1 = stats::quantile(values, 0.25, na.rm = TRUE),
      q3 = stats::quantile(values, 0.75, na.rm = TRUE)
    ),
    
    # Non-outlier statistics
    non_outliers = if (n_outliers < n_total) {
      clean_values <- values[!is_outlier]
      list(
        mean = mean(clean_values, na.rm = TRUE),
        median = stats::median(clean_values, na.rm = TRUE),
        sd = stats::sd(clean_values, na.rm = TRUE),
        min = min(clean_values, na.rm = TRUE),
        max = max(clean_values, na.rm = TRUE)
      )
    } else {
      NULL
    },
    
    # Outlier statistics
    outliers = if (n_outliers > 0) {
      outlier_values <- values[is_outlier]
      list(
        mean = mean(outlier_values, na.rm = TRUE),
        median = stats::median(outlier_values, na.rm = TRUE),
        sd = stats::sd(outlier_values, na.rm = TRUE),
        min = min(outlier_values, na.rm = TRUE),
        max = max(outlier_values, na.rm = TRUE),
        values = outlier_values
      )
    } else {
      NULL
    }
  )
  
  return(summary_stats)
}

#' Create empty outlier result for edge cases
#' 
#' @return Empty outlier result list
create_empty_outlier_result <- function() {
  return(list(
    data = data.frame(),
    is_outlier = logical(0),
    method = "none",
    summary = list(n_total = 0, n_outliers = 0, outlier_percentage = 0),
    n_total = 0,
    n_outliers = 0
  ))
}

#' Parse the UI outlier-rule token into method and thresholds
#'
#' @param rule Character token such as `"IQR_1.5"`, `"modified_Z_3.5"`, `"Z_3"`.
#' @return List with method and numeric thresholds.
#' @keywords internal
parse_outlier_rule <- function(rule) {
  rule <- as.character(rule %||% "IQR_1.5")[1]
  if (is.na(rule) || !nzchar(rule) || grepl("^IQR", rule, ignore.case = TRUE)) {
    return(list(method = "IQR", iqr_multiplier = 1.5, z_threshold = 3, modified_z_threshold = 3.5, threshold = 1.5))
  }
  if (grepl("modified", rule, ignore.case = TRUE)) {
    return(list(method = "modified_Z", iqr_multiplier = 1.5, z_threshold = 3, modified_z_threshold = 3.5, threshold = 3.5))
  }
  list(method = "Z_score", iqr_multiplier = 1.5, z_threshold = 3, modified_z_threshold = 3.5, threshold = 3)
}