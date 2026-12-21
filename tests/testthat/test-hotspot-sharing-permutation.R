test_that("each permutation preserves per-species hotspot counts", {
  toy <- data.frame(
    species = c(rep("S1", 4), rep("S2", 3), rep("S3", 4)),
    locus_id = c("L1", "L2", "L3", "L4", "L1", "L2", "L3", "L1", "L2", "L3", "L4"),
    frequency_per_kb = c(4, 3, 2, 1, 5, 2, 1, 4, 3, 2, 1),
    is_hotspot = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  species <- sort(unique(toy$species))
  n_hot <- tapply(toy$is_hotspot, toy$species, sum)
  eligible <- lapply(species, function(sp) {
    sub <- toy[toy$species == sp, , drop = FALSE]
    as.character(sub$locus_id[sub$frequency_per_kb > 0])
  })
  names(eligible) <- species
  set.seed(20251104L)
  for (b in seq_len(40L)) {
    for (sp in species) {
      cand <- eligible[[sp]]
      nh <- as.integer(n_hot[[sp]])
      picked <- cand[sample.int(length(cand), nh, replace = FALSE)]
      expect_equal(length(picked), nh)
      expect_equal(length(unique(picked)), nh)
    }
  }
})

test_that("the same seed reproduces permutation p-values and a different seed can differ", {
  toy <- data.frame(
    species = c(rep("S1", 4), rep("S2", 4), rep("S3", 4)),
    locus_id = rep(c("L1", "L2", "L3", "L4"), 3),
    frequency_per_kb = c(4, 3, 2, 1, 5, 1, 1, 1, 6, 2, 1, 1),
    is_hotspot = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  a <- stratified_permutation_pvalues(toy, n_perm = 200L, seed = 20251104L)
  b <- stratified_permutation_pvalues(toy, n_perm = 200L, seed = 20251104L)
  c <- stratified_permutation_pvalues(toy, n_perm = 200L, seed = 99L)
  expect_equal(a$p_perm_raw, b$p_perm_raw)
  expect_false(isTRUE(all.equal(a$p_perm_raw, c$p_perm_raw)))
})

test_that("permutation p-values are never zero and stay in (0, 1]", {
  toy <- data.frame(
    species = c(rep("S1", 3), rep("S2", 3), rep("S3", 3)),
    locus_id = rep(c("L1", "L2", "L3"), 3),
    frequency_per_kb = c(3, 2, 1, 4, 1, 1, 5, 2, 1),
    is_hotspot = c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  got <- stratified_permutation_pvalues(toy, n_perm = 50L, seed = 1L)
  expect_true(all(got$p_perm_raw > 0))
  expect_true(all(got$p_perm_raw <= 1))
})

test_that("tiny 3-species permutation p-values match exhaustive probabilities", {
  toy <- data.frame(
    species = c(rep("S1", 3), rep("S2", 3), rep("S3", 2)),
    locus_id = c("A", "B", "C", "A", "B", "C", "A", "B"),
    frequency_per_kb = c(4, 3, 2, 5, 2, 1, 6, 1),
    is_hotspot = c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE),
    stringsAsFactors = FALSE
  )
  species <- sort(unique(toy$species))
  loci <- sort(unique(toy$locus_id))
  obs_x <- setNames(integer(length(loci)), loci)
  tab <- tapply(toy$is_hotspot, toy$locus_id, sum)
  obs_x[names(tab)] <- as.integer(tab)
  eligible <- lapply(species, function(sp) {
    sub <- toy[toy$species == sp, , drop = FALSE]
    as.character(sub$locus_id[sub$frequency_per_kb > 0])
  })
  names(eligible) <- species
  n_hot <- tapply(toy$is_hotspot, toy$species, sum)
  combos <- list()
  for (sp in species) {
    cand <- eligible[[sp]]
    nh <- as.integer(n_hot[[sp]])
    idx <- utils::combn(length(cand), nh)
    combos[[sp]] <- apply(idx, 2, function(i) cand[i], simplify = FALSE)
  }
  ge <- setNames(integer(length(loci)), loci)
  n_total <- 0L
  for (p1 in combos[["S1"]]) {
    for (p2 in combos[["S2"]]) {
      for (p3 in combos[["S3"]]) {
        n_total <- n_total + 1L
        picked <- c(p1, p2, p3)
        perm_x <- setNames(integer(length(loci)), loci)
        for (loc in picked) {
          perm_x[[loc]] <- perm_x[[loc]] + 1L
        }
        ge <- ge + as.integer(perm_x >= obs_x)
      }
    }
  }
  exact_p <- ge / n_total
  B <- 4000L
  got <- stratified_permutation_pvalues(toy, n_perm = B, seed = 20251104L)
  expect_equal(n_total, 3L * 3L * 2L)
  for (loc in loci) {
    se <- sqrt(exact_p[[loc]] * (1 - exact_p[[loc]]) / B) + 1 / (B + 1)
    expect_lt(abs(got$p_perm_raw[got$locus_id == loc] - exact_p[[loc]]), 5 * se + 0.02)
  }
})

test_that("fewer than 3 species is marked not tested", {
  ranked <- data.frame(
    species = c("S1", "S1", "S2", "S2"),
    gene = c("g1", "g2", "g1", "g2"),
    region_type = "CDS",
    frequency_per_kb = c(4, 1, 3, 1),
    is_potential_hotspot = c(TRUE, FALSE, TRUE, FALSE),
    stringsAsFactors = FALSE
  )
  tmp <- tempfile()
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  cfg <- list(session_info = list(session_id = "t"), visualization_settings = list())
  res <- run_hotspot_sharing_permutation(
    ranked_df = ranked,
    config = cfg,
    task_params = list(n_permutations = 20L, permutation_seed = 1L,
                       frequency_percentile = 0.75, alpha_level = 0.05),
    output_dir = tmp,
    locus_col = "gene",
    region_type = "CDS",
    module = "M03_hotspot",
    output_prefix = "M03"
  )
  expect_true(all(res$tests$status == "not tested (n_species < 3)"))
  expect_true(all(is.na(res$tests$p)))
})

test_that("x_expected equals the exact null mean and the permutation mean", {
  toy <- data.frame(
    species = c(rep("S1", 4), rep("S2", 4), rep("S3", 4)),
    locus_id = rep(c("L1", "L2", "L3", "L4"), 3),
    frequency_per_kb = c(4, 3, 2, 0, 5, 1, 1, 1, 6, 2, 1, 1),
    is_hotspot = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  got <- stratified_permutation_pvalues(toy, n_perm = 4000L, seed = 7L,
                                        return_null_distribution = TRUE)
  exact <- c(L1 = 2 / 3 + 1 / 4 + 2 / 4, L2 = 2 / 3 + 1 / 4 + 2 / 4,
             L3 = 2 / 3 + 1 / 4 + 2 / 4, L4 = 0 + 1 / 4 + 2 / 4)
  expect_equal(got$pvalues$x_expected, unname(exact[got$pvalues$locus_id]))
  nd <- got$null_distribution
  mc_mean <- tapply(nd$x_null * nd$probability, nd$locus_id, sum)
  expect_lt(max(abs(mc_mean[names(exact)] - exact)), 0.05)
  pv <- got$pvalues
  expect_equal(pv$p_mc_se, sqrt(pv$p_perm_raw * (1 - pv$p_perm_raw) / 4000))
})

test_that("the caller's random-number state is not changed", {
  toy <- data.frame(
    species = c(rep("S1", 3), rep("S2", 3), rep("S3", 3)),
    locus_id = rep(c("L1", "L2", "L3"), 3),
    frequency_per_kb = c(3, 2, 1, 4, 1, 1, 5, 2, 1),
    is_hotspot = c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  set.seed(123L)
  before <- .Random.seed
  stratified_permutation_pvalues(toy, n_perm = 20L, seed = 1L)
  expect_identical(.Random.seed, before)
})

test_that("hotspots outside the nonzero set and duplicated loci are rejected", {
  zero_hot <- data.frame(
    species = c("S1", "S1", "S2", "S2", "S3", "S3"),
    locus_id = rep(c("L1", "L2"), 3),
    frequency_per_kb = c(0, 1, 2, 1, 2, 1),
    is_hotspot = c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE),
    stringsAsFactors = FALSE
  )
  expect_error(stratified_permutation_pvalues(zero_hot, n_perm = 5L), "outside the eligible")
  dup <- zero_hot
  dup$frequency_per_kb[1] <- 3
  dup$locus_id[2] <- "L1"
  expect_error(stratified_permutation_pvalues(dup, n_perm = 5L), "duplicated locus_id")
})

test_that("the test table applies BH within its single family", {
  ranked <- data.frame(
    species = rep(c("S1", "S2", "S3", "S4"), each = 4),
    gene = rep(c("g1", "g2", "g3", "g4"), 4),
    region_type = "CDS",
    frequency_per_kb = rep(c(4, 3, 2, 1), 4),
    is_potential_hotspot = rep(c(TRUE, FALSE, FALSE, FALSE), 4),
    stringsAsFactors = FALSE
  )
  tmp <- tempfile()
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  cfg <- list(session_info = list(session_id = "t"), visualization_settings = list())
  res <- run_hotspot_sharing_permutation(
    ranked_df = ranked, config = cfg,
    task_params = list(n_permutations = 199L, permutation_seed = 1L,
                       frequency_percentile = 0.75, alpha_level = 0.05),
    output_dir = tmp, locus_col = "gene", region_type = "CDS",
    module = "M03_hotspot", output_prefix = "M03"
  )
  tests <- res$tests
  expect_equal(tests$p_adj, stats::p.adjust(tests$p, method = "BH"))
  expect_true(all(tests$family == "CDS|25"))
  expect_true(all(tests$family_size == 4L))
  expect_equal(tests$effect_size, tests$x_obs / tests$x_expected)
  expect_equal(tests$x_expected, rep(1, 4))
  expect_true(all(tests$status == "validated"))
})

test_that("a locus with repeated rows in one species is split by genome region", {
  ranked <- data.frame(
    species = rep(c("S1", "S2", "S3"), each = 3),
    gene = rep(c("rps12", "rps12", "psbA"), 3),
    genome_region = rep(c("IRA", "LSC", "LSC"), 3),
    region_type = "CDS",
    frequency_per_kb = c(5, 1, 2, 4, 0, 3, 6, 2, 1),
    is_potential_hotspot = c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE),
    stringsAsFactors = FALSE
  )
  ann <- hotspot_permutation_annotated_table(ranked, locus_col = "gene", region_type = "CDS")
  expect_setequal(unique(ann$locus_id), c("rps12|IRA", "rps12|LSC", "psbA"))
  expect_true("rps12 (IRA)" %in% ann$locus_display)
  pv <- stratified_permutation_pvalues(ann, n_perm = 50L, seed = 1L)
  expect_equal(pv$x_obs[pv$locus_id == "rps12|IRA"], 3L)
  no_split <- ranked[, setdiff(names(ranked), "genome_region")]
  expect_error(hotspot_permutation_annotated_table(no_split, locus_col = "gene", region_type = "CDS"),
               "Repeated species x locus")
})

test_that("each observed-vs-null panel draws only its own observed line", {
  tests_df <- data.frame(locus_id = c("A", "B"), locus_display = c("A", "B"),
                         x_obs = c(3L, 1L), p = c(0.01, 0.5), p_adj = c(0.02, 0.5),
                         stringsAsFactors = FALSE)
  null_df <- data.frame(locus_id = rep(c("A", "B"), each = 4), x_null = rep(0:3, 2),
                        probability = rep(0.25, 8), stringsAsFactors = FALSE)
  p <- plot_locus_observed_vs_null(null_df, tests_df, "grey75", "firebrick", 99L)
  vl <- ggplot2::ggplot_build(p)$data[[2]]
  expect_equal(as.integer(table(vl$PANEL)), c(1L, 1L))
  expect_equal(sort(vl$xintercept), c(1, 3))
})
