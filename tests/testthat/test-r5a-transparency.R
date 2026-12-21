test_that("adjust_p_family applies BH within the supplied family", {
  p <- c(0.01, 0.04, 0.20, NA_real_)
  adj <- cpopvar:::adjust_p_family(p, method = "BH")
  expect_equal(adj[!is.na(p)], stats::p.adjust(p[!is.na(p)], method = "BH"))
  expect_true(is.na(adj[4]))
})

test_that("p_to_stars uses the shared star rule", {
  expect_equal(
    cpopvar:::p_to_stars(c(0.0004, 0.009, 0.03, 0.2), alpha = 0.05),
    c("***", "**", "*", "")
  )
  expect_equal(
    cpopvar:::m02_adj_p_stars(c(0.0004, 0.009, 0.03, 0.2), alpha = 0.05),
    c("***", "**", "*", NA_character_)
  )
})

test_that("detect_outliers marks rows, not duplicate values, and skips small groups", {
  df <- data.frame(
    species = c("a", "a", "a", "a", "a", "b", "b"),
    frequency_per_kb = c(1, 1, 1, 1, 10, 2, 20),
    gene = paste0("g", 1:7)
  )
  full <- detect_outliers(
    df,
    value_col = "frequency_per_kb",
    group_col = "species",
    method = "IQR",
    iqr_multiplier = 1.5,
    min_group_size = 4,
    return_type = "full_analysis"
  )
  expect_equal(length(full$is_outlier), nrow(df))
  expect_equal(full$is_outlier, c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_match(full$data$assessment_status[6], "not assessed")
  expect_false(isTRUE(full$is_outlier[2]))
})

test_that("identical frequencies are not all marked when only one row is extreme in another group", {
  df <- data.frame(
    species = c(rep("big", 5), "tiny", "tiny"),
    frequency_per_kb = c(1, 1, 1, 1, 8, 8, 8)
  )
  full <- detect_outliers(
    df,
    value_col = "frequency_per_kb",
    group_col = "species",
    method = "IQR",
    min_group_size = 4,
    return_type = "full_analysis"
  )
  expect_true(full$is_outlier[5])
  expect_false(any(full$is_outlier[6:7]))
})

test_that("M03 correlation p matrix has NA diagonal and NA for zero-variance rows", {
  mat <- rbind(
    a = c(1, 0, 1, 0),
    b = c(0, 1, 0, 1),
    c = c(1, 1, 1, 1)
  )
  pmat <- calculate_correlation_pvalues(mat, method = "pearson")
  expect_true(is.na(diag(pmat)[1]))
  expect_true(all(is.na(pmat["c", ])))
  expect_true(all(is.na(pmat[, "c"])))
  expect_true(is.na(pmat["a", "b"]) || is.finite(pmat["a", "b"]))
})

test_that("perfect anti-correlation does not receive a p-value", {
  mat <- rbind(
    a = c(1, 0, 1, 0, 1),
    b = c(0, 1, 0, 1, 0)
  )
  pmat <- calculate_correlation_pvalues(mat, method = "pearson")
  expect_true(is.na(pmat["a", "b"]))
})

test_that("M03 detail table stores raw cor.test p and BH-adjusted P_adj", {
  set.seed(7)
  mat <- rbind(
    a = rbinom(12, 1, 0.5),
    b = rbinom(12, 1, 0.5),
    c = rbinom(12, 1, 0.5)
  )
  p_raw <- calculate_correlation_pvalues(mat, method = "pearson")
  p_adj <- cpopvar:::adjust_p_matrix_upper(p_raw, method = "BH")
  expected_ab <- stats::cor.test(mat["a", ], mat["b", ], method = "pearson")$p.value
  expect_equal(p_raw["a", "b"], expected_ab)
  expect_equal(p_raw["b", "a"], expected_ab)
  upper <- upper.tri(p_raw)
  expect_equal(p_adj[upper], stats::p.adjust(p_raw[upper], method = "BH"))
  expect_true(is.na(diag(p_adj)[1]))
})
