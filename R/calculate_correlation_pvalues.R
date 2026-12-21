#' Calculate correlation p-values for data matrix
#'
#' @title Calculate correlation p-values for data matrix
#' @description Pairwise correlation p-values between rows. Diagonal is NA.
#' Zero-variance rows and pairs with |r| = 1 receive NA. Returns the raw
#' `cor.test` p-value; BH adjustment of the upper triangle is applied by
#' callers via [adjust_p_matrix_upper()].
#' @param data_matrix Numeric matrix for correlation analysis
#' @param method Correlation method to use (default: "spearman")
#' @return Matrix of raw p-values for pairwise correlations
#' @export
calculate_correlation_pvalues <- function(data_matrix, method = "spearman") {
  tryCatch({
    n_vars <- nrow(data_matrix)
    pvalue_matrix <- matrix(NA_real_, nrow = n_vars, ncol = n_vars)
    rownames(pvalue_matrix) <- rownames(data_matrix)
    colnames(pvalue_matrix) <- rownames(data_matrix)
    if (n_vars < 2L) {
      return(pvalue_matrix)
    }

    row_var <- apply(data_matrix, 1, function(x) {
      v <- stats::var(x, na.rm = TRUE)
      is.finite(v) && v > 0
    })

    for (i in 1:(n_vars - 1)) {
      for (j in (i + 1):n_vars) {
        if (!isTRUE(row_var[i]) || !isTRUE(row_var[j])) {
          next
        }
        x <- data_matrix[i, ]
        y <- data_matrix[j, ]
        valid_pairs <- !is.na(x) & !is.na(y) & !is.infinite(x) & !is.infinite(y)
        if (sum(valid_pairs) < 3) {
          next
        }
        xv <- x[valid_pairs]
        yv <- y[valid_pairs]
        if (stats::var(xv) == 0 || stats::var(yv) == 0) {
          next
        }
        test_result <- tryCatch({
          stats::cor.test(xv, yv, method = method)
        }, error = function(e) {
          NULL
        })
        if (is.null(test_result)) {
          next
        }
        r_hat <- suppressWarnings(as.numeric(test_result$estimate)[1])
        p_hat <- suppressWarnings(as.numeric(test_result$p.value)[1])
        if (is.finite(r_hat) && abs(r_hat) >= (1 - 1e-12)) {
          p_hat <- NA_real_
        }
        pvalue_matrix[i, j] <- p_hat
        pvalue_matrix[j, i] <- p_hat
      }
    }

    pvalue_matrix
  }, error = function(e) {
    log_message(sprintf("Failed to calculate correlation p-values: %s", e$message), level = "warning")
    return(NULL)
  })
}
