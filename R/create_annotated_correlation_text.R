#' Create annotated correlation text matrix
#' 
#' @title Create annotated correlation text matrix  
#' @description Creates text annotations combining correlation values with significance stars
#' @param cor_matrix Matrix of correlation coefficients
#' @param pvalue_matrix Matrix of p-values corresponding to correlations
#' @return Matrix of formatted text combining correlations and significance
#' @export
#' @param no_variation Text to show when a correlation cannot be computed.
create_annotated_correlation_text <- function(cor_matrix, pvalue_matrix, no_variation = NULL) {
  if (is.null(pvalue_matrix)) {
    log_message("Warning: P-value matrix is NULL, showing correlations without significance", level = "warning")
    return(sprintf("%.2f", cor_matrix))
  }

  stars <- generate_significance_stars(pvalue_matrix)
  n_significant <- sum(pvalue_matrix <= 0.05, na.rm = TRUE)
  log_message(sprintf("Correlation significance: %d out of %d pairs significant (adjusted p <= 0.05)",
                     n_significant, length(pvalue_matrix)))

  if (is.null(no_variation)) {
    no_variation <- rep(FALSE, nrow(cor_matrix))
  }
  no_variation <- as.logical(no_variation)
  if (length(no_variation) != nrow(cor_matrix)) {
    no_variation <- rep(FALSE, nrow(cor_matrix))
  }

  annotated_matrix <- matrix("", nrow = nrow(cor_matrix), ncol = ncol(cor_matrix))
  rownames(annotated_matrix) <- rownames(cor_matrix)
  colnames(annotated_matrix) <- colnames(cor_matrix)

  for (i in 1:nrow(cor_matrix)) {
    for (j in 1:ncol(cor_matrix)) {
      if (i == j) {
        annotated_matrix[i, j] <- "1.00"
      } else if (isTRUE(no_variation[i]) || isTRUE(no_variation[j]) || is.na(cor_matrix[i, j])) {
        annotated_matrix[i, j] <- "no variation"
      } else {
        star <- stars[i, j]
        if (is.na(star)) star <- ""
        annotated_matrix[i, j] <- sprintf("%.2f%s", cor_matrix[i, j], star)
      }
    }
  }

  annotated_matrix
}
