#' Adjust a family of p-values
#'
#' Pure helper. One implementation of family-wise p-adjustment for display
#' (stars, summary counts). Does not change the stored raw p-values.
#'
#' @param p Numeric vector of p-values.
#' @param method Adjustment method passed to [stats::p.adjust()] (default `"BH"`).
#' @return Numeric vector the same length as `p`.
#' @keywords internal
adjust_p_family <- function(p, method = "BH") {
  p <- as.numeric(p)
  if (!length(p)) {
    return(p)
  }
  stats::p.adjust(p, method = method)
}

#' Convert adjusted p-values to star labels
#'
#' Shared star rule: `***` if p < 0.001, `**` if p < 0.01, `*` if p < `alpha`.
#' Non-significant and non-finite p use `nonsignificant` (empty string by
#' default; M02 brackets pass `NA_character_`).
#'
#' @param p_adj Numeric vector of (usually adjusted) p-values.
#' @param alpha Significance threshold for a single star (default 0.05).
#' @param nonsignificant Label for non-significant / non-finite values.
#' @return Character vector the same length as `p_adj`.
#' @keywords internal
p_to_stars <- function(p_adj, alpha = 0.05, nonsignificant = "") {
  p <- as.numeric(p_adj)
  n <- length(p)
  if (is.na(nonsignificant)) {
    out <- rep(NA_character_, n)
  } else {
    out <- rep(as.character(nonsignificant), n)
  }
  ok <- is.finite(p)
  out[ok & p < 0.001] <- "***"
  out[ok & p >= 0.001 & p < 0.01] <- "**"
  out[ok & p >= 0.01 & p < alpha] <- "*"
  out
}

#' BH-adjust the upper triangle of a p-value matrix (symmetric copy)
#'
#' Correction family = finite upper-triangle entries. Diagonal is left NA.
#'
#' @param pvalue_matrix Square numeric matrix.
#' @param method Passed to [adjust_p_family()].
#' @return Matrix of the same dimension.
#' @keywords internal
adjust_p_matrix_upper <- function(pvalue_matrix, method = "BH") {
  if (is.null(pvalue_matrix) || !is.matrix(pvalue_matrix)) {
    return(pvalue_matrix)
  }
  n <- nrow(pvalue_matrix)
  if (n < 2L) {
    if (n >= 1L) {
      diag(pvalue_matrix) <- NA_real_
    }
    return(pvalue_matrix)
  }
  upper <- upper.tri(pvalue_matrix)
  pvalue_matrix[upper] <- adjust_p_family(pvalue_matrix[upper], method = method)
  pvalue_matrix[lower.tri(pvalue_matrix)] <- t(pvalue_matrix)[lower.tri(pvalue_matrix)]
  diag(pvalue_matrix) <- NA_real_
  pvalue_matrix
}
