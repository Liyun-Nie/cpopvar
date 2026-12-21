rank_toy_cds <- function() {
  d <- data.frame(
    species = rep(c("S1", "S2", "S3", "S4"), each = 5),
    gene = rep(c("g1", "g2", "g3", "g4", "g5"), 4),
    region_type = "CDS",
    variant_count = c(5, 3, 0, 1, 0, 6, 2, 1, 0, 0, 4, 4, 0, 1, 2, 7, 1, 0, 2, 0),
    region_length = rep(c(1000, 800, 600, 900, 500), 4),
    stringsAsFactors = FALSE
  )
  d$frequency_per_kb <- d$variant_count * 1000 / d$region_length
  d
}

test_that("within-species scores use midranks with zeros ranked and missing excluded", {
  m <- matrix(c(0, 0, 2, 5, NA,
                1, 3, 3, NA, NA), nrow = 2, byrow = TRUE,
              dimnames = list(c("S1", "S2"), paste0("L", 1:5)))
  sc <- rank_scores_by_species(m)
  expect_equal(unname(sc$rank[1, 1:4]), c(1.5, 1.5, 3, 4))
  expect_equal(unname(sc$n_analyzable), c(4L, 3L))
  expect_equal(unname(sc$u[1, 1:4]), (c(1.5, 1.5, 3, 4) - 0.5) / 4)
  expect_equal(unname(sc$z[2, 1:3]), stats::qnorm((c(1, 2.5, 2.5) - 0.5) / 3))
  expect_true(all(is.na(sc$z[1, 5])))
  expect_true(all(is.na(sc$z[2, 4:5])))
})

test_that("T_l excludes loci covered by fewer than k_min species; Q_high and M_max follow", {
  z <- matrix(c(1, -1, 0.5,
                2, NA, -0.5), nrow = 2, byrow = TRUE,
              dimnames = list(c("S1", "S2"), c("A", "B", "C")))
  t <- rank_locus_T(z, k_min = 2L)
  expect_equal(unname(t$K), c(2L, 1L, 2L))
  expect_equal(unname(t$T[c("A", "C")]), c(3, 0) / sqrt(2))
  expect_true(is.na(t$T[["B"]]))
  expect_equal(rank_Q_high(t$T), (3 / sqrt(2))^2)
  expect_equal(rank_M_max(t$T), 3 / sqrt(2))
})

test_that("tiny complete case matches the exhaustive permutation distribution", {
  m <- matrix(c(3, 2, 1,
                5, 1, 0,
                2, 4, 0), nrow = 3, byrow = TRUE,
              dimnames = list(c("S1", "S2", "S3"), c("A", "B", "C")))
  sc <- rank_scores_by_species(m)
  obs <- rank_locus_T(sc$z)
  q_obs <- rank_Q_high(obs$T)
  perms <- list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
  ge_T <- setNames(numeric(3), colnames(m))
  ge_Q <- 0
  ge_max <- setNames(numeric(3), colnames(m))
  for (p1 in perms) for (p2 in perms) for (p3 in perms) {
    zp <- rbind(sc$z[1, p1], sc$z[2, p2], sc$z[3, p3])
    tp <- colSums(zp) / sqrt(3)
    ge_T <- ge_T + (tp >= obs$T - 1e-12)
    ge_Q <- ge_Q + (rank_Q_high(tp) >= q_obs - 1e-12)
    ge_max <- ge_max + (max(tp) >= obs$T - 1e-12)
  }
  exact_T <- ge_T / 216
  exact_Q <- ge_Q / 216
  exact_max <- ge_max / 216
  B <- 4000L
  got <- rank_concordance_permutation(sc$z, sc$u, n_perm = B, seed = 20260915L, chunk_size = 250L)
  tol <- function(p) 5 * sqrt(p * (1 - p) / B) + 2 / (B + 1)
  for (l in colnames(m)) {
    expect_lt(abs(got$p_T[[l]] - exact_T[[l]]), tol(exact_T[[l]]))
    expect_lt(abs(got$p_maxT[[l]] - exact_max[[l]]), tol(exact_max[[l]]))
  }
  expect_lt(abs(got$p_Q - exact_Q), tol(exact_Q))
})

test_that("missing cells stay out of the permutation and K_l < 2 loci are not tested", {
  m <- matrix(c(3, 2, 1, 0, NA,
                5, 1, 0, 0, 2,
                2, NA, 4, 0, NA), nrow = 3, byrow = TRUE,
              dimnames = list(c("S1", "S2", "S3"), paste0("L", 1:5)))
  sc <- rank_scores_by_species(m)
  got <- rank_concordance_permutation(sc$z, sc$u, n_perm = 300L, seed = 5L, chunk_size = 7L)
  expect_equal(unname(got$K), c(3L, 2L, 3L, 3L, 1L))
  expect_true(is.na(got$p_T[["L5"]]))
  expect_true(is.na(got$p_maxT[["L5"]]))
  expect_true(all(is.finite(got$p_T[c("L1", "L2", "L3", "L4")])))
  expect_equal(length(got$Q_null), 300L)
  expect_true(all(is.finite(got$Q_null)))
})

test_that("the same seed and chunk size reproduce results; p stays in (0, 1]", {
  mats <- rank_concordance_matrices(rank_toy_cds(), "gene", "CDS")
  sc <- rank_scores_by_species(mats$frequency)
  a <- rank_concordance_permutation(sc$z, sc$u, n_perm = 199L, seed = 1L, chunk_size = 50L)
  b <- rank_concordance_permutation(sc$z, sc$u, n_perm = 199L, seed = 1L, chunk_size = 50L)
  other <- rank_concordance_permutation(sc$z, sc$u, n_perm = 199L, seed = 2L, chunk_size = 50L)
  expect_identical(a$Q_null, b$Q_null)
  expect_identical(a$p_T, b$p_T)
  expect_false(identical(a$Q_null, other$Q_null))
  ps <- c(a$p_Q, a$p_C, a$p_M, a$p_T[is.finite(a$p_T)], a$p_pair[is.finite(a$p_pair)])
  expect_true(all(ps > 0 & ps <= 1))
  expect_true(all(a$p_maxT[is.finite(a$p_maxT)] >= a$p_T[is.finite(a$p_T)]))
  expect_error(rank_concordance_permutation(sc$z, sc$u, n_perm = 0L, seed = 1L), "n_perm")
  expect_error(rank_concordance_permutation(sc$z, sc$u, n_perm = 5L, seed = NA), "seed")
})

test_that("the caller's random-number state is not changed", {
  mats <- rank_concordance_matrices(rank_toy_cds(), "gene", "CDS")
  sc <- rank_scores_by_species(mats$frequency)
  set.seed(123L)
  before <- .Random.seed
  rank_concordance_permutation(sc$z, sc$u, n_perm = 20L, seed = 1L)
  expect_identical(.Random.seed, before)
})

test_that("input checks reject inconsistent zeros, NA frequencies and flank-order aliases", {
  d <- rank_toy_cds()
  bad <- d
  bad$variant_count[3] <- 1
  expect_error(rank_concordance_matrices(bad, "gene", "CDS"), "disagree")
  bad <- d
  bad$frequency_per_kb[1] <- NA
  expect_error(rank_concordance_matrices(bad, "gene", "CDS"), "non-finite")
  igs <- data.frame(
    species = c("S1", "S1", "S2", "S2"),
    poiGS_ID = c("poiGS_atpA-trnR", "poiGS_psbA-trnH", "poiGS_trnR-atpA", "poiGS_psbA-trnH"),
    region_type = "IGS", frequency_per_kb = c(2, 1, 3, 0), variant_count = c(1, 1, 2, 0),
    stringsAsFactors = FALSE
  )
  expect_error(rank_concordance_matrices(igs, "poiGS_ID", "IGS"), "flank order")
})

test_that("repeated rows of a locus are split by genome region; IGS length is recovered", {
  d <- rank_toy_cds()
  extra <- d[d$gene == "g1", ]
  extra$gene <- "rps12"
  extra$genome_region <- "IRA"
  d$genome_region <- "LSC"
  d$gene[d$gene == "g1"] <- "rps12"
  mats <- rank_concordance_matrices(rbind(d, extra), "gene", "CDS")
  expect_setequal(mats$loci, c("rps12|IRA", "rps12|LSC", "g2", "g3", "g4", "g5"))
  igs <- data.frame(
    species = rep(c("S1", "S2", "S3"), each = 2),
    poiGS_ID = rep(c("poiGS_a-b", "poiGS_c-d"), 3),
    region_type = "IGS", frequency_per_kb = c(10, 0, 5, 2, 4, 1), variant_count = c(2, 0, 1, 1, 2, 1),
    stringsAsFactors = FALSE
  )
  m <- rank_concordance_matrices(igs, "poiGS_ID", "IGS")
  expect_equal(m$region_length["S1", "poiGS_a-b"], 200)
  expect_true(is.na(m$region_length["S1", "poiGS_c-d"]))
  expect_equal(m$display, c("a-b", "c-d"))
  sens <- rank_sensitivity_matrices(m)
  expect_true(is.na(sens$length_pearson_residual["S1", "poiGS_c-d"]))
  expect_true(is.na(sens$positive_intensity_nonzero_only["S1", "poiGS_c-d"]))
  expect_equal(sens$zero_prevalence_binary["S1", ], c(`poiGS_a-b` = 1, `poiGS_c-d` = 0))
})

test_that("result tables carry unified fields, BH within the locus family and sensitivity rows", {
  mats <- rank_concordance_matrices(rank_toy_cds(), "gene", "CDS")
  an <- rank_concordance_analysis(mats, n_perm = 99L, seed = 3L, chunk_size = 25L)
  meta <- list(analysis_id = "t", module = "M03_hotspot", figure_ref = "M03_rank_locus_scores",
               region_type = "CDS", n_species = 4L, n_permutations = 99L, seed = 3L,
               k_min = 2L, min_overlap = 3L, alpha = 0.05, skip_test = FALSE, n_loci_tested = 5L)
  locus <- build_rank_locus_tests(mats, an, meta)
  tested <- locus$status == "validated"
  expect_equal(locus$p_adj[tested], stats::p.adjust(locus$p[tested], method = "BH"))
  expect_true(all(locus$family == "CDS|rank_locus"))
  expect_true(all(locus$family_size == sum(tested)))
  expect_equal(locus$p_mc_se, sqrt(locus$p * (1 - locus$p) / 99))
  expect_true(all(c("p_maxT", "significant_maxT", "K_l", "T_l", "mean_percentile_u") %in% names(locus)))
  glob <- build_rank_global_tests(an, meta)
  expect_equal(nrow(glob), 16L)
  expect_equal(glob$p_adj, glob$p)
  expect_equal(glob$role[1:3], c("primary", "auxiliary", "auxiliary"))
  expect_equal(sum(glob$role == "robustness"), 13L)
  q_row <- glob[glob$statistic_name == "Q_high" & glob$analysis == "main_frequency_midrank_normal", ]
  expect_equal(q_row$effect_size, (an$main$Q_obs - mean(an$main$Q_null)) / stats::sd(an$main$Q_null))
  pairs <- build_rank_pairwise_tests(an, meta)
  expect_equal(nrow(pairs), 6L)
  expect_true(all(pairs$role == "exploratory_post_hoc"))
  q <- build_rank_Q_contributions(locus, an$scores$z)
  expect_equal(sum(q$Q_contribution_fraction), 1)
  expect_equal(sum(q$Q_component), an$main$Q_obs)
})

test_that("the task controller writes outputs and skips the test below 3 species", {
  tmp <- tempfile()
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  cfg <- list(session_info = list(session_id = "t"), visualization_settings = list())
  params <- list(n_permutations = 49L, rank_permutation_seed = 1L, rank_chunk_size = 25L,
                 alpha_level = 0.05)
  res <- run_hotspot_rank_concordance(rank_toy_cds(), cfg, params, tmp, locus_col = "gene",
                                      region_type = "CDS", module = "M03_hotspot",
                                      output_prefix = "M03")
  for (f in c("global_tests", "global_null", "locus_tests", "q_contributions", "pairwise",
              "rank_matrix", "report")) {
    expect_true(file.exists(res$files[[f]]), info = f)
  }
  expect_equal(nrow(res$null_distribution), 49L)
  expect_false(is.null(res$plots$global))
  expect_false(is.null(res$plots$locus))
  expect_true(file.exists(file.path(tmp, "M03_rank_global_observed_vs_null.pdf")))
  expect_true(file.exists(file.path(tmp, "M03_rank_locus_scores.pdf")))
  two <- rank_toy_cds()
  two <- two[two$species %in% c("S1", "S2"), ]
  res2 <- run_hotspot_rank_concordance(two, cfg, params, tmp, locus_col = "gene",
                                       region_type = "CDS", module = "M03_hotspot",
                                       output_prefix = "M03")
  expect_equal(nrow(res2$global_tests), 0L)
  expect_true(all(grepl("^not tested", res2$locus_tests$status)))
  expect_true(all(is.na(res2$locus_tests$p)))
})
