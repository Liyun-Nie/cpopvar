#' Generate significance star notation
#' 
#' @title Generate significance star notation
#' @description Converts p-value matrix to significance star notation
#' @param pvalue_matrix Matrix of p-values to convert
#' @param significance_levels Named list defining star levels and thresholds
#' @param show_nonsignificant Whether to show non-significant values (default: FALSE)
#' @return Matrix of significance stars
#' @export
generate_significance_stars <- function(pvalue_matrix, 
                                     significance_levels = list(
                                       "***" = 0.001,
                                       "**" = 0.01, 
                                       "*" = 0.05
                                     ),
                                     show_nonsignificant = FALSE) {
  alpha <- 0.05
  if (!is.null(significance_levels[["*"]])) {
    alpha <- as.numeric(significance_levels[["*"]])
  }
  ns_label <- if (isTRUE(show_nonsignificant)) "ns" else ""
  stars_vec <- p_to_stars(as.vector(pvalue_matrix), alpha = alpha, nonsignificant = ns_label)
  stars_matrix <- matrix(
    stars_vec,
    nrow = nrow(pvalue_matrix),
    ncol = ncol(pvalue_matrix),
    dimnames = dimnames(pvalue_matrix)
  )
  if (nrow(stars_matrix) >= 1L && ncol(stars_matrix) >= 1L &&
      nrow(stars_matrix) == ncol(stars_matrix)) {
    diag(stars_matrix) <- ""
  }
  stars_matrix
}
