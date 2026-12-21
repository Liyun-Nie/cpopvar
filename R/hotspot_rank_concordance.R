#' Threshold-free continuous-rank hotspot concordance tests.
#'
#' Pure statistics follow
#' `project_analysis/scripts/hotspot_threshold_free_analysis/hotspot_threshold_free_helpers.R`,
#' including the random-number order of the permutation loop, so that frozen
#' results reproduce exactly when `seed` and `chunk_size` are held fixed.
#' Locus identifiers come from [hotspot_locus_key()], shared with the
#' species-stratified sharing permutation test.
#'
#' Roles: Q_high is the pre-specified primary omnibus statistic; C_global and
#' M_max are auxiliary; T_l is the per-locus score (K_l < k_min is audit-only).

#' Species x locus matrices for the continuous-rank test.
#'
#' Zeros are analyzable values; a species x locus pair absent from the table is
#' missing and does not enter the ranking. When `region_length` is absent (IGS),
#' length is recovered as `variant_count * 1000 / frequency_per_kb` on positive
#' rows only.
#'
#' @param ranked_df Ranked frequency table with `species`, the locus column,
#'   `frequency_per_kb` and `variant_count`.
#' @param locus_col Locus identifier column (`gene` or `poiGS_ID`).
#' @param region_type `CDS` or `IGS`.
#' @param display_col Optional display-name column.
#' @param split_col Column that separates repeated rows of one locus.
#' @return List with the long table and species x locus matrices.
#' @export
rank_concordance_matrices <- function(ranked_df,
                                      locus_col,
                                      region_type,
                                      display_col = NULL,
                                      split_col = "genome_region") {
  if (is.null(ranked_df) || nrow(ranked_df) == 0) {
    stop("ranked_df is empty")
  }
  required <- c("species", locus_col, "frequency_per_kb", "variant_count")
  missing <- setdiff(required, names(ranked_df))
  if (length(missing)) {
    stop("Ranked table missing columns: ", paste(missing, collapse = ", "))
  }
  region_type <- toupper(as.character(region_type)[[1]])
  freq <- as.numeric(ranked_df$frequency_per_kb)
  count <- as.numeric(ranked_df$variant_count)
  if (any(!is.finite(freq))) {
    stop(region_type, " frequency_per_kb contains non-finite values; missing must not appear as NA in the long table")
  }
  if (any(!is.finite(count))) {
    stop(region_type, " variant_count contains non-finite values")
  }
  if (any(freq < 0) || any(count < 0)) {
    stop(region_type, " has negative frequency or variant_count")
  }
  if (any((freq == 0) != (count == 0))) {
    stop(region_type, " zero frequency and zero variant_count disagree")
  }
  if ("region_length" %in% names(ranked_df)) {
    region_length <- as.numeric(ranked_df$region_length)
    length_source <- ifelse(is.finite(region_length) & region_length > 0,
                            "ranked_table", "missing")
  } else {
    region_length <- ifelse(freq > 0 & count > 0, count * 1000 / freq, NA_real_)
    length_source <- ifelse(is.finite(region_length),
                            "recovered_count_over_frequency",
                            "unknown_zero_or_missing")
  }
  key <- hotspot_locus_key(ranked_df, locus_col, display_col, split_col)
  long <- data.frame(
    species = as.character(ranked_df$species),
    locus_id = key$locus_id,
    locus_display = key$locus_display,
    region_type = region_type,
    frequency_per_kb = freq,
    variant_count = count,
    region_length = as.numeric(region_length),
    length_source = length_source,
    stringsAsFactors = FALSE
  )
  dup <- duplicated(paste(long$species, long$locus_id, sep = "\r"))
  if (any(dup)) {
    stop(region_type, " species x locus is not unique after splitting: ",
         paste(unique(long$locus_id[dup]), collapse = ", "))
  }
  if (identical(locus_col, "poiGS_ID")) {
    ids <- unique(long$locus_id)
    parts <- strsplit(sub("^poiGS_", "", ids), "-", fixed = TRUE)
    unordered <- vapply(parts, function(p) {
      if (length(p) == 2L) paste(sort(p), collapse = "-") else paste(p, collapse = "-")
    }, character(1))
    alias <- unordered[duplicated(unordered)]
    if (length(alias)) {
      stop("IGS loci differ only in flank order: ",
           paste(ids[unordered %in% alias], collapse = ", "))
    }
  }
  species <- sort(unique(long$species))
  loci <- sort(unique(long$locus_id))
  empty <- matrix(NA_real_, length(species), length(loci), dimnames = list(species, loci))
  freq_mat <- empty
  count_mat <- empty
  length_mat <- empty
  idx <- cbind(match(long$species, species), match(long$locus_id, loci))
  freq_mat[idx] <- long$frequency_per_kb
  count_mat[idx] <- long$variant_count
  length_mat[idx] <- long$region_length
  list(
    long = long,
    species = species,
    loci = loci,
    display = long$locus_display[match(loci, long$locus_id)],
    frequency = freq_mat,
    variant_count = count_mat,
    region_length = length_mat,
    analyzable = is.finite(freq_mat)
  )
}

#' Within-species midrank, percentile and normal scores.
#'
#' For each species (row), finite values are ranked with average ties;
#' u = (r - 0.5) / n and z = qnorm(u). Missing cells stay NA.
#'
#' @param value_mat Species x locus numeric matrix.
#' @return List of `rank`, `u`, `z` matrices and `n_analyzable` per species.
#' @export
rank_scores_by_species <- function(value_mat) {
  r_mat <- matrix(NA_real_, nrow(value_mat), ncol(value_mat), dimnames = dimnames(value_mat))
  u_mat <- r_mat
  z_mat <- r_mat
  n_analyzable <- setNames(integer(nrow(value_mat)), rownames(value_mat))
  for (i in seq_len(nrow(value_mat))) {
    x <- value_mat[i, ]
    ok <- is.finite(x)
    n <- as.integer(sum(ok))
    n_analyzable[i] <- n
    if (n < 1L) {
      next
    }
    r <- rank(x[ok], ties.method = "average")
    u <- (r - 0.5) / n
    z <- stats::qnorm(u)
    if (any(!is.finite(z))) {
      stop("Non-finite normal scores; midrank percentiles must stay inside (0,1)")
    }
    r_mat[i, ok] <- r
    u_mat[i, ok] <- u
    z_mat[i, ok] <- z
  }
  list(rank = r_mat, u = u_mat, z = z_mat, n_analyzable = n_analyzable)
}

rank_locus_T <- function(score_mat, k_min = 2L) {
  K <- as.integer(colSums(is.finite(score_mat)))
  names(K) <- colnames(score_mat)
  T <- colSums(score_mat, na.rm = TRUE) / sqrt(K)
  T[!is.finite(K) | K < as.integer(k_min)] <- NA_real_
  list(T = T, K = K)
}

rank_Q_high <- function(T) {
  sum(pmax(as.numeric(T), 0)^2, na.rm = TRUE)
}

rank_M_max <- function(T) {
  T <- as.numeric(T)
  if (!any(is.finite(T))) {
    return(NA_real_)
  }
  max(T[is.finite(T)])
}

#' Pairwise Pearson correlation of within-species percentiles.
#'
#' @param u_mat Species x locus percentile matrix.
#' @param min_overlap Minimum shared analyzable loci for a pair.
#' @return List with overlap-weighted mean `C` and per-pair table `pairs`.
#' @export
rank_pairwise_concordance <- function(u_mat, min_overlap = 3L) {
  species <- rownames(u_mat)
  n_s <- length(species)
  rows <- vector("list", n_s * (n_s - 1L) / 2L)
  k <- 1L
  csum <- 0
  wsum <- 0
  for (i in seq_len(n_s - 1L)) {
    for (j in (i + 1L):n_s) {
      ok <- is.finite(u_mat[i, ]) & is.finite(u_mat[j, ])
      n_ij <- as.integer(sum(ok))
      r <- NA_real_
      if (n_ij >= as.integer(min_overlap)) {
        r <- suppressWarnings(stats::cor(u_mat[i, ok], u_mat[j, ok], method = "pearson"))
      }
      rows[[k]] <- data.frame(
        species_a = species[i],
        species_b = species[j],
        n_overlap = n_ij,
        r = r,
        stringsAsFactors = FALSE
      )
      if (is.finite(r)) {
        csum <- csum + r * n_ij
        wsum <- wsum + n_ij
      }
      k <- k + 1L
    }
  }
  list(C = if (wsum > 0) csum / wsum else NA_real_, pairs = do.call(rbind, rows))
}

rank_row_pearson <- function(A, B) {
  if (ncol(A) < 3L) {
    return(rep(NA_real_, nrow(A)))
  }
  Am <- A - rowMeans(A)
  Bm <- B - rowMeans(B)
  num <- rowSums(Am * Bm)
  den <- sqrt(rowSums(Am * Am) * rowSums(Bm * Bm))
  ifelse(den > 0, num / den, NA_real_)
}

rank_species_slots <- function(score_mat) {
  lapply(seq_len(nrow(score_mat)), function(i) {
    ok <- which(is.finite(score_mat[i, ]))
    list(col_idx = ok, values = score_mat[i, ok])
  })
}

rank_overlaps <- function(u_mat, min_overlap = 3L) {
  n_s <- nrow(u_mat)
  pairs <- list()
  k <- 1L
  for (i in seq_len(n_s - 1L)) {
    for (j in (i + 1L):n_s) {
      ok <- which(is.finite(u_mat[i, ]) & is.finite(u_mat[j, ]))
      if (length(ok) >= as.integer(min_overlap)) {
        pairs[[k]] <- list(i = i, j = j, ok = ok, w = length(ok))
        k <- k + 1L
      }
    }
  }
  pairs
}

#' Within-species rank-label permutation test.
#'
#' In each permutation, every species' analyzable scores are shuffled among its
#' analyzable loci (zeros, ties, missingness and the z/u pairing preserved);
#' species do not exchange data. Draws use `set.seed(seed)` and proceed in
#' chunks of `chunk_size` permutations, species in row order, one
#' `sample.int()` per species and permutation; exact reproduction requires the
#' same `seed` and `chunk_size`. Upper-tail p = (1 + b) / (1 + B). The caller's
#' random-number state is restored on exit.
#'
#' @param z_mat Species x locus score matrix used for T_l, Q_high and M_max.
#' @param u_mat Species x locus percentile matrix used for C_global and pairs.
#' @param n_perm Number of permutations B.
#' @param seed Integer seed.
#' @param chunk_size Permutations drawn per chunk.
#' @param k_min Minimum analyzable species for a locus to be tested.
#' @param min_overlap Minimum shared loci for a species pair.
#' @param compute_C If TRUE, also test C_global and species pairs.
#' @return List of observed statistics, exceedance counts `n_ge_*`, p-values
#'   and null vectors.
#' @export
rank_concordance_permutation <- function(z_mat,
                                         u_mat,
                                         n_perm,
                                         seed,
                                         chunk_size = 250L,
                                         k_min = 2L,
                                         min_overlap = 3L,
                                         compute_C = TRUE) {
  n_perm <- suppressWarnings(as.integer(n_perm))
  seed <- suppressWarnings(as.integer(seed))
  chunk_size <- suppressWarnings(as.integer(chunk_size))
  k_min <- as.integer(k_min)
  if (length(n_perm) != 1L || is.na(n_perm) || n_perm < 1L) {
    stop("n_perm must be a positive integer")
  }
  if (length(seed) != 1L || is.na(seed)) {
    stop("seed must be an integer")
  }
  if (length(chunk_size) != 1L || is.na(chunk_size) || chunk_size < 1L) {
    stop("chunk_size must be a positive integer")
  }
  n_l <- ncol(z_mat)
  obs <- rank_locus_T(z_mat, k_min = k_min)
  T_obs <- obs$T
  K <- obs$K
  Q_obs <- rank_Q_high(T_obs)
  M_obs <- rank_M_max(T_obs)
  C_obs <- if (isTRUE(compute_C)) rank_pairwise_concordance(u_mat, min_overlap)$C else NA_real_
  sqrt_K <- sqrt(K)
  sqrt_K[K < k_min] <- NA_real_
  finite_T <- is.finite(T_obs)
  slots_z <- rank_species_slots(z_mat)
  slots_u <- rank_species_slots(u_mat)
  overlaps <- if (isTRUE(compute_C)) rank_overlaps(u_mat, min_overlap) else list()
  pair_keys <- vapply(overlaps, function(pr) {
    paste(rownames(u_mat)[pr$i], rownames(u_mat)[pr$j], sep = "\t")
  }, character(1))
  pair_obs <- vapply(overlaps, function(pr) {
    suppressWarnings(stats::cor(u_mat[pr$i, pr$ok], u_mat[pr$j, pr$ok], method = "pearson"))
  }, numeric(1))
  names(pair_obs) <- pair_keys
  n_ge_Q <- 0
  n_ge_C <- 0
  n_ge_M <- 0
  n_ge_pair <- setNames(integer(length(overlaps)), pair_keys)
  n_ge_T <- setNames(rep(0, n_l), colnames(z_mat))
  n_ge_maxT <- setNames(rep(0, n_l), colnames(z_mat))
  Q_null <- rep(NA_real_, n_perm)
  C_null <- rep(NA_real_, n_perm)
  M_null <- rep(NA_real_, n_perm)
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  set.seed(seed)
  pos <- 1L
  while (pos <= n_perm) {
    B <- min(chunk_size, n_perm - pos + 1L)
    Zsum <- matrix(0, nrow = B, ncol = n_l)
    Ulist <- vector("list", length(slots_u))
    for (s in seq_along(slots_z)) {
      col_idx <- slots_z[[s]]$col_idx
      z_vals <- slots_z[[s]]$values
      u_vals <- slots_u[[s]]$values
      if (length(col_idx) != length(u_vals)) {
        stop("z and u analyzable slots disagree for species index ", s)
      }
      Zs <- matrix(NA_real_, nrow = B, ncol = n_l)
      Us <- matrix(NA_real_, nrow = B, ncol = n_l)
      n_ok <- length(col_idx)
      if (n_ok == 1L) {
        Zs[, col_idx] <- z_vals
        if (isTRUE(compute_C)) {
          Us[, col_idx] <- u_vals
        }
      } else if (n_ok > 1L && isTRUE(compute_C)) {
        for (b in seq_len(B)) {
          ord <- sample.int(n_ok)
          Zs[b, col_idx] <- z_vals[ord]
          Us[b, col_idx] <- u_vals[ord]
        }
      } else if (n_ok > 1L) {
        for (b in seq_len(B)) {
          Zs[b, col_idx] <- z_vals[sample.int(n_ok)]
        }
      }
      if (isTRUE(compute_C)) {
        Ulist[[s]] <- Us
      }
      Zs[!is.finite(Zs)] <- 0
      Zsum <- Zsum + Zs
    }
    T_chunk <- sweep(Zsum, 2, sqrt_K, "/")
    T_chunk[, !finite_T] <- NA_real_
    Q_chunk <- rowSums(pmax(T_chunk, 0)^2, na.rm = TRUE)
    M_chunk <- apply(T_chunk, 1, function(v) {
      ok <- is.finite(v)
      if (!any(ok)) NA_real_ else max(v[ok])
    })
    if (isTRUE(compute_C)) {
      c_acc <- rep(0, B)
      w_acc <- rep(0, B)
      for (pair_idx in seq_along(overlaps)) {
        pr <- overlaps[[pair_idx]]
        r <- rank_row_pearson(Ulist[[pr$i]][, pr$ok, drop = FALSE],
                              Ulist[[pr$j]][, pr$ok, drop = FALSE])
        fin <- is.finite(r)
        c_acc[fin] <- c_acc[fin] + r[fin] * pr$w
        w_acc[fin] <- w_acc[fin] + pr$w
        if (is.finite(pair_obs[pair_idx])) {
          n_ge_pair[pair_idx] <- n_ge_pair[pair_idx] + sum(fin & r >= pair_obs[pair_idx])
        }
      }
      C_chunk <- ifelse(w_acc > 0, c_acc / w_acc, NA_real_)
    } else {
      C_chunk <- rep(NA_real_, B)
    }
    idx <- pos:(pos + B - 1L)
    Q_null[idx] <- Q_chunk
    C_null[idx] <- C_chunk
    M_null[idx] <- M_chunk
    n_ge_Q <- n_ge_Q + sum(Q_chunk >= Q_obs, na.rm = TRUE)
    if (isTRUE(compute_C)) {
      n_ge_C <- n_ge_C + sum(C_chunk >= C_obs, na.rm = TRUE)
    }
    n_ge_M <- n_ge_M + sum(M_chunk >= M_obs, na.rm = TRUE)
    ge_T <- sweep(T_chunk, 2, T_obs, ">=")
    ge_T[, !finite_T] <- FALSE
    n_ge_T <- n_ge_T + colSums(ge_T, na.rm = TRUE)
    ge_max <- matrix(M_chunk, nrow = B, ncol = n_l) >= matrix(T_obs, nrow = B, ncol = n_l, byrow = TRUE)
    ge_max[, !finite_T] <- FALSE
    n_ge_maxT <- n_ge_maxT + colSums(ge_max, na.rm = TRUE)
    pos <- pos + B
  }
  p_emp <- function(n_ge) (1 + n_ge) / (n_perm + 1)
  p_T <- p_emp(n_ge_T)
  p_maxT <- p_emp(n_ge_maxT)
  p_T[!finite_T] <- NA_real_
  p_maxT[!finite_T] <- NA_real_
  p_pair <- p_emp(n_ge_pair)
  p_pair[!is.finite(pair_obs)] <- NA_real_
  names(p_pair) <- pair_keys
  list(
    n_perm = n_perm,
    seed = seed,
    chunk_size = chunk_size,
    k_min = k_min,
    T_obs = T_obs,
    K = K,
    Q_obs = Q_obs,
    C_obs = C_obs,
    M_obs = M_obs,
    n_ge_Q = n_ge_Q,
    n_ge_C = if (isTRUE(compute_C)) n_ge_C else NA_real_,
    n_ge_M = n_ge_M,
    n_ge_T = n_ge_T,
    n_ge_maxT = n_ge_maxT,
    p_Q = p_emp(n_ge_Q),
    p_C = if (isTRUE(compute_C)) p_emp(n_ge_C) else NA_real_,
    p_M = p_emp(n_ge_M),
    p_T = p_T,
    p_maxT = p_maxT,
    pair_keys = pair_keys,
    pair_obs = pair_obs,
    n_ge_pair = n_ge_pair,
    p_pair = p_pair,
    Q_null = Q_null,
    C_null = C_null,
    M_null = M_null
  )
}

rank_mc_se <- function(p, n_perm) {
  p <- as.numeric(p)
  sqrt(p * (1 - p) / as.numeric(n_perm))
}

#' Alternative score matrices for the zero and length sensitivity analyses.
#'
#' `zero_prevalence_binary`: 1 if frequency > 0, 0 for a true zero.
#' `positive_intensity_nonzero_only`: frequency with true zeros set to missing.
#' `length_pearson_residual`: within-species Pearson residual of the variant
#' count against a constant per-base rate, (count - mu) / sqrt(mu); cells with
#' unknown length are missing.
#'
#' @param mats Output of [rank_concordance_matrices()].
#' @return Named list of species x locus matrices.
#' @export
rank_sensitivity_matrices <- function(mats) {
  freq <- mats$frequency
  ok <- is.finite(freq)
  prevalence <- matrix(NA_real_, nrow(freq), ncol(freq), dimnames = dimnames(freq))
  prevalence[ok] <- as.numeric(freq[ok] > 0)
  intensity <- freq
  intensity[ok & freq == 0] <- NA_real_
  count_mat <- mats$variant_count
  length_mat <- mats$region_length
  resid <- matrix(NA_real_, nrow(count_mat), ncol(count_mat), dimnames = dimnames(count_mat))
  for (i in seq_len(nrow(count_mat))) {
    keep <- is.finite(count_mat[i, ]) & is.finite(length_mat[i, ]) & length_mat[i, ] > 0
    if (!any(keep)) {
      next
    }
    count <- count_mat[i, keep]
    len <- length_mat[i, keep]
    mu <- sum(count) / sum(len) * len
    denom <- sqrt(pmax(mu, 0))
    resid[i, keep] <- ifelse(denom > 0, (count - mu) / denom, 0)
  }
  list(
    zero_prevalence_binary = prevalence,
    positive_intensity_nonzero_only = intensity,
    length_pearson_residual = resid
  )
}

rank_centered_midrank <- function(rank_mat, n_analyzable) {
  out <- rank_mat
  for (i in seq_len(nrow(rank_mat))) {
    n <- n_analyzable[i]
    if (n > 0L) {
      ok <- is.finite(rank_mat[i, ])
      out[i, ok] <- rank_mat[i, ok] - (n + 1) / 2
    }
  }
  out
}

#' Run the main and sensitivity rank permutations on one region.
#'
#' Sensitivity seeds are `seed + 11` ... `seed + 15` in the order
#' zero prevalence, positive intensity, length residual, centered percentile u,
#' centered raw midrank.
#'
#' @param mats Output of [rank_concordance_matrices()].
#' @param n_perm Permutations for the main analysis.
#' @param n_perm_sensitivity Permutations for each sensitivity analysis.
#' @param seed Integer seed for the main analysis.
#' @param chunk_size Permutations drawn per chunk.
#' @param k_min Minimum analyzable species for a locus.
#' @param min_overlap Minimum shared loci for a species pair.
#' @param sensitivity If TRUE, run the five sensitivity analyses.
#' @return List with `scores`, `main` and named list `sensitivity`.
#' @export
rank_concordance_analysis <- function(mats,
                                      n_perm,
                                      n_perm_sensitivity = n_perm,
                                      seed,
                                      chunk_size = 250L,
                                      k_min = 2L,
                                      min_overlap = 3L,
                                      sensitivity = TRUE) {
  scores <- rank_scores_by_species(mats$frequency)
  run <- function(z, u, s, compute_C, B) {
    rank_concordance_permutation(z, u, n_perm = B, seed = s, chunk_size = chunk_size,
                                 k_min = k_min, min_overlap = min_overlap,
                                 compute_C = compute_C)
  }
  main <- run(scores$z, scores$u, seed, TRUE, n_perm)
  sens <- list()
  if (isTRUE(sensitivity)) {
    alt <- rank_sensitivity_matrices(mats)
    offset <- c(zero_prevalence_binary = 11L, positive_intensity_nonzero_only = 12L,
                length_pearson_residual = 13L)
    for (nm in names(offset)) {
      sc <- rank_scores_by_species(alt[[nm]])
      sens[[nm]] <- run(sc$z, sc$u, seed + offset[[nm]], TRUE, n_perm_sensitivity)
    }
    sens$monotone_centered_percentile_u <- run(scores$u - 0.5, scores$u, seed + 14L,
                                               FALSE, n_perm_sensitivity)
    sens$monotone_centered_raw_midrank <- run(
      rank_centered_midrank(scores$rank, scores$n_analyzable), scores$u, seed + 15L,
      FALSE, n_perm_sensitivity
    )
  }
  list(scores = scores, main = main, sensitivity = sens)
}

rank_test_text <- function() {
  list(
    h0 = "Within each species, observed rank scores are randomly reassigned among that species' analyzable loci (zeros included, missing excluded); species do not exchange data.",
    unit = "species \u00d7 locus",
    method = "within_species_rank_label_permutation",
    question = c(
      Q_high = "Do the same loci rank high within species in more species than expected under random locus labels?",
      C_global = "Are within-species rank landscapes more concordant between species than expected under random locus labels?",
      M_max = "Is the most recurrent high-rank locus more extreme than expected under random locus labels?"
    ),
    role = c(Q_high = "primary", C_global = "auxiliary", M_max = "auxiliary"),
    analysis_note = c(
      main_frequency_midrank_normal = "Scores: within-species midrank of frequency_per_kb, u=(r-0.5)/n, z=qnorm(u).",
      zero_prevalence_binary = "Sensitivity: 1 if frequency_per_kb>0, 0 for a true zero; midrank normal scores.",
      positive_intensity_nonzero_only = "Sensitivity: true zeros set to missing; positive frequencies ranked.",
      length_pearson_residual = "Sensitivity: within-species Pearson residual (count-mu)/sqrt(mu), mu=rate*length; IGS length recovered from count/frequency on positive rows, so IGS zero cells drop out.",
      monotone_centered_percentile_u = "Sensitivity: u-0.5 replaces z; C_global not repeated.",
      monotone_centered_raw_midrank = "Sensitivity: r-(n+1)/2 replaces z; C_global not repeated."
    )
  )
}

#' Assemble the global rank-test table with unified test fields.
#'
#' One row per statistic and analysis. Q_high is the pre-specified primary
#' statistic; C_global and M_max are auxiliary; zero and length sensitivity
#' rows have `role = "robustness"`. Each row is its own family (`p_adj = p`).
#' `effect_size` is (observed - null mean) / null SD.
#'
#' @param analysis Output of [rank_concordance_analysis()], or NULL when the
#'   test is skipped.
#' @param meta Named list (analysis_id, module, figure_ref, region_type, alpha,
#'   n_species, n_loci_tested, skip_test, n_permutations, seed).
#' @return Data frame.
#' @export
build_rank_global_tests <- function(analysis, meta) {
  txt <- rank_test_text()
  one <- function(pr, analysis_name, stat, role) {
    obs <- switch(stat, Q_high = pr$Q_obs, C_global = pr$C_obs, M_max = pr$M_obs)
    n_ge <- switch(stat, Q_high = pr$n_ge_Q, C_global = pr$n_ge_C, M_max = pr$n_ge_M)
    p <- switch(stat, Q_high = pr$p_Q, C_global = pr$p_C, M_max = pr$p_M)
    null <- switch(stat, Q_high = pr$Q_null, C_global = pr$C_null, M_max = pr$M_null)
    null <- null[is.finite(null)]
    null_mean <- if (length(null)) mean(null) else NA_real_
    null_sd <- if (length(null) > 1L) stats::sd(null) else NA_real_
    data.frame(
      statistic_name = stat, analysis = analysis_name, role = role,
      statistic = obs,
      effect_size = if (is.finite(null_sd) && null_sd > 0) (obs - null_mean) / null_sd else NA_real_,
      p = p, p_mc_se = rank_mc_se(p, pr$n_perm),
      n_ge = as.numeric(n_ge), null_mean = null_mean, null_sd = null_sd,
      n_permutations = as.integer(pr$n_perm), seed = as.integer(pr$seed),
      stringsAsFactors = FALSE
    )
  }
  rows <- list()
  if (!isTRUE(meta$skip_test) && !is.null(analysis)) {
    m <- analysis$main
    for (stat in c("Q_high", "C_global", "M_max")) {
      rows[[length(rows) + 1L]] <- one(m, "main_frequency_midrank_normal", stat, txt$role[[stat]])
    }
    for (nm in names(analysis$sensitivity)) {
      pr <- analysis$sensitivity[[nm]]
      stats_here <- if (is.finite(pr$C_obs)) c("Q_high", "C_global", "M_max") else c("Q_high", "M_max")
      for (stat in stats_here) {
        rows[[length(rows) + 1L]] <- one(pr, nm, stat, "robustness")
      }
    }
  }
  core <- if (length(rows)) do.call(rbind, rows) else data.frame(
    statistic_name = character(), analysis = character(), role = character(),
    statistic = numeric(), effect_size = numeric(), p = numeric(), p_mc_se = numeric(),
    n_ge = numeric(), null_mean = numeric(), null_sd = numeric(),
    n_permutations = integer(), seed = integer(), stringsAsFactors = FALSE
  )
  n <- nrow(core)
  alpha <- as.numeric(meta$alpha)
  family <- if (n) paste(meta$region_type, "rank_global", core$analysis, core$statistic_name, sep = "|") else character()
  note <- if (n) {
    paste(
      unname(txt$analysis_note[core$analysis]),
      "Q_high is the pre-specified primary statistic; C_global and M_max are auxiliary and not independent of it. p = (1+b)/(1+B)."
    )
  } else {
    character()
  }
  data.frame(
    analysis_id = rep(meta$analysis_id, n),
    module = rep(meta$module, n),
    figure_ref = rep(meta$figure_ref, n),
    question = unname(txt$question[core$statistic_name]),
    h0 = rep(txt$h0, n),
    unit = rep(txt$unit, n),
    n_independent = rep(as.integer(meta$n_species), n),
    n_rows = rep(as.integer(meta$n_loci_tested), n),
    method = rep(txt$method, n),
    alternative = rep("greater", n),
    statistic = core$statistic,
    df = rep(NA_real_, n),
    effect_size = core$effect_size,
    effect_size_type = rep("standardized_effect_vs_permutation_null", n),
    effect_ci_low = rep(NA_real_, n),
    effect_ci_high = rep(NA_real_, n),
    p = core$p,
    p_mc_se = core$p_mc_se,
    p_adj = core$p,
    p_adjust_method = rep("none", n),
    family = family,
    family_size = rep(1L, n),
    alpha = rep(alpha, n),
    significant = core$p < alpha,
    assumptions_note = note,
    status = rep("validated", n),
    region_type = rep(meta$region_type, n),
    statistic_name = core$statistic_name,
    analysis = core$analysis,
    role = core$role,
    n_ge = core$n_ge,
    null_mean = core$null_mean,
    null_sd = core$null_sd,
    n_permutations = core$n_permutations,
    seed = core$seed,
    stringsAsFactors = FALSE
  )
}

#' Assemble the per-locus rank-test table with unified test fields.
#'
#' `statistic` is T_l = sum(z) / sqrt(K_l); `effect_size` is the mean
#' within-species percentile u over covering species (0.5 under exchangeable
#' labels). `p_adj` is BH over loci with K_l >= k_min; `p_maxT` is the
#' Westfall-Young single-step maxT adjusted p (FWER).
#'
#' @param mats Output of [rank_concordance_matrices()].
#' @param analysis Output of [rank_concordance_analysis()], or NULL when
#'   skipped.
#' @param meta Named list as in [build_rank_global_tests()], plus `k_min`.
#' @return Data frame ordered by testability, then decreasing T_l.
#' @export
build_rank_locus_tests <- function(mats, analysis, meta) {
  txt <- rank_test_text()
  k_min <- as.integer(meta$k_min)
  scores <- if (is.null(analysis)) rank_scores_by_species(mats$frequency) else analysis$scores
  obs <- rank_locus_T(scores$z, k_min = k_min)
  loci <- mats$loci
  K <- as.integer(obs$K[loci])
  T_l <- as.numeric(obs$T[loci])
  tested <- K >= k_min
  mean_u <- colMeans(scores$u, na.rm = TRUE)[loci]
  mean_u[!tested] <- NA_real_
  covered <- vapply(loci, function(l) {
    paste(rownames(scores$z)[is.finite(scores$z[, l])], collapse = ",")
  }, character(1))
  skip <- isTRUE(meta$skip_test) || is.null(analysis)
  if (skip) {
    p <- p_maxT <- n_ge <- n_ge_maxT <- rep(NA_real_, length(loci))
    n_perm <- as.integer(meta$n_permutations)
    seed <- as.integer(meta$seed)
    status <- ifelse(tested, sprintf("not tested (n_species < 3)"), sprintf("not tested (K_l < %d)", k_min))
  } else {
    m <- analysis$main
    p <- as.numeric(m$p_T[loci])
    p_maxT <- as.numeric(m$p_maxT[loci])
    n_ge <- as.numeric(m$n_ge_T[loci])
    n_ge_maxT <- as.numeric(m$n_ge_maxT[loci])
    n_perm <- m$n_perm
    seed <- m$seed
    status <- ifelse(tested, "validated", sprintf("not tested (K_l < %d)", k_min))
  }
  n_perm <- as.integer(n_perm)
  p_adj <- adjust_p_family(p, method = "BH")
  alpha <- as.numeric(meta$alpha)
  n <- length(loci)
  out <- data.frame(
    analysis_id = rep(meta$analysis_id, n),
    module = rep(meta$module, n),
    figure_ref = rep(meta$figure_ref, n),
    question = rep("Does this locus rank high within species across more species than expected under random locus labels?", n),
    h0 = rep(txt$h0, n),
    unit = rep(txt$unit, n),
    n_independent = K,
    n_rows = K,
    method = rep(txt$method, n),
    alternative = rep("greater", n),
    statistic = T_l,
    df = rep(NA_real_, n),
    effect_size = as.numeric(mean_u),
    effect_size_type = rep("mean_within_species_percentile", n),
    effect_ci_low = rep(NA_real_, n),
    effect_ci_high = rep(NA_real_, n),
    p = p,
    p_mc_se = rank_mc_se(p, n_perm),
    p_adj = p_adj,
    p_adjust_method = rep("BH", n),
    family = rep(paste(meta$region_type, "rank_locus", sep = "|"), n),
    family_size = rep(as.integer(sum(is.finite(p))), n),
    alpha = rep(alpha, n),
    significant = ifelse(is.finite(p_adj), p_adj < alpha, NA),
    assumptions_note = rep(sprintf(
      "Loci with K_l < %d analyzable species are not tested. Zeros are ranked; missing species x locus cells are excluded. p_maxT is Westfall-Young single-step maxT over the same permutations. p = (1+b)/(1+B).",
      k_min
    ), n),
    status = status,
    region_type = rep(meta$region_type, n),
    locus_id = loci,
    locus_display = mats$display,
    K_l = K,
    T_l = T_l,
    mean_percentile_u = as.numeric(mean_u),
    n_ge = n_ge,
    p_maxT = p_maxT,
    p_maxT_mc_se = rank_mc_se(p_maxT, n_perm),
    n_ge_maxT = n_ge_maxT,
    significant_maxT = ifelse(is.finite(p_maxT), p_maxT < alpha, NA),
    covered_species = unname(covered),
    n_permutations = rep(n_perm, n),
    seed = rep(as.integer(seed), n),
    stringsAsFactors = FALSE
  )
  ord <- order(!tested, -ifelse(is.finite(T_l), T_l, -Inf), loci)
  out <- out[ord, , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Decompose Q_high into per-locus shares.
#'
#' `Q_contribution_fraction = max(T_l, 0)^2 / Q_high` is a share of the
#' statistic, not a share of biological variance.
#'
#' @param locus_tests Output of [build_rank_locus_tests()].
#' @param z_mat Species x locus normal-score matrix.
#' @return Data frame ordered by decreasing contribution.
#' @export
build_rank_Q_contributions <- function(locus_tests, z_mat) {
  out <- locus_tests[is.finite(locus_tests$T_l), , drop = FALSE]
  if (!nrow(out)) {
    return(data.frame())
  }
  z_sub <- z_mat[, out$locus_id, drop = FALSE]
  above <- vapply(seq_len(ncol(z_sub)), function(j) {
    z <- z_sub[, j]
    paste(rownames(z_sub)[is.finite(z) & z > 0], collapse = ",")
  }, character(1))
  n_above <- colSums(is.finite(z_sub) & z_sub > 0)
  n_at <- colSums(is.finite(z_sub) & z_sub == 0)
  q <- pmax(out$T_l, 0)^2
  q_total <- sum(q)
  frac <- if (q_total > 0) q / q_total else rep(NA_real_, nrow(out))
  ord <- order(-q, -out$T_l, out$locus_id)
  q <- q[ord]
  frac <- frac[ord]
  out <- out[ord, , drop = FALSE]
  contribution_rank <- rep(NA_integer_, nrow(out))
  contribution_rank[q > 0] <- rank(-q[q > 0], ties.method = "min")
  max_t <- max(out$T_l)
  data.frame(
    analysis_id = out$analysis_id,
    module = out$module,
    region_type = out$region_type,
    Q_contribution_rank = contribution_rank,
    locus_id = out$locus_id,
    locus_display = out$locus_display,
    K_l = out$K_l,
    n_species_above_median = as.integer(n_above[ord]),
    n_species_at_median = as.integer(n_at[ord]),
    species_above_median = above[ord],
    T_l = out$T_l,
    mean_percentile_u = out$mean_percentile_u,
    Q_component = q,
    Q_total = rep(q_total, nrow(out)),
    Q_contribution_fraction = frac,
    Q_contribution_percent = 100 * frac,
    Q_cumulative_fraction = cumsum(frac),
    Q_cumulative_percent = 100 * cumsum(frac),
    is_M_max_locus = abs(out$T_l - max_t) < sqrt(.Machine$double.eps),
    p = out$p,
    p_adj = out$p_adj,
    p_maxT = out$p_maxT,
    significant_maxT = out$significant_maxT,
    stringsAsFactors = FALSE
  )
}

#' Assemble the pairwise species rank-concordance table.
#'
#' Exploratory post hoc: each pair's upper-tail p uses the same permutations as
#' C_global; BH within region type. C_global remains the omnibus test.
#'
#' @param analysis Output of [rank_concordance_analysis()], or NULL.
#' @param meta Named list as in [build_rank_global_tests()], plus
#'   `min_overlap`.
#' @param u_mat Percentile matrix (used when `analysis` is NULL).
#' @return Data frame, one row per species pair.
#' @export
build_rank_pairwise_tests <- function(analysis, meta, u_mat = NULL) {
  u <- if (is.null(analysis)) u_mat else analysis$scores$u
  pairs <- rank_pairwise_concordance(u, min_overlap = meta$min_overlap)$pairs
  n <- nrow(pairs)
  key <- paste(pairs$species_a, pairs$species_b, sep = "\t")
  skip <- isTRUE(meta$skip_test) || is.null(analysis)
  if (skip) {
    p <- n_ge <- rep(NA_real_, n)
    n_perm <- as.integer(meta$n_permutations)
    seed <- as.integer(meta$seed)
  } else {
    m <- analysis$main
    idx <- match(key, m$pair_keys)
    p <- as.numeric(m$p_pair[idx])
    n_ge <- as.numeric(m$n_ge_pair[idx])
    n_perm <- m$n_perm
    seed <- m$seed
  }
  p_adj <- adjust_p_family(p, method = "BH")
  alpha <- as.numeric(meta$alpha)
  status <- if (skip) {
    rep("not tested (n_species < 3)", n)
  } else {
    ifelse(is.finite(p), "validated",
           ifelse(pairs$n_overlap < as.integer(meta$min_overlap),
                  sprintf("not tested (n_overlap < %d)", as.integer(meta$min_overlap)),
                  "not tested (zero variance)"))
  }
  data.frame(
    analysis_id = rep(meta$analysis_id, n),
    module = rep(meta$module, n),
    figure_ref = rep(meta$figure_ref, n),
    question = rep("Are the within-species rank landscapes of these two species positively correlated beyond random locus labels?", n),
    h0 = rep(rank_test_text()$h0, n),
    unit = rep("shared analyzable locus", n),
    n_independent = pairs$n_overlap,
    n_rows = pairs$n_overlap,
    method = rep("within_species_rank_label_permutation", n),
    alternative = rep("greater", n),
    statistic = pairs$r,
    df = rep(NA_real_, n),
    effect_size = pairs$r,
    effect_size_type = rep("pearson_r_within_species_percentile", n),
    effect_ci_low = rep(NA_real_, n),
    effect_ci_high = rep(NA_real_, n),
    p = p,
    p_mc_se = rank_mc_se(p, n_perm),
    p_adj = p_adj,
    p_adjust_method = rep("BH", n),
    family = rep(paste(meta$region_type, "rank_pairwise", sep = "|"), n),
    family_size = rep(as.integer(sum(is.finite(p))), n),
    alpha = rep(alpha, n),
    significant = ifelse(is.finite(p_adj), p_adj < alpha, NA),
    assumptions_note = rep("Exploratory post hoc localisation of C_global; pairs sharing a species are not independent. p = (1+b)/(1+B).", n),
    status = status,
    region_type = rep(meta$region_type, n),
    species_a = pairs$species_a,
    species_b = pairs$species_b,
    n_overlap = pairs$n_overlap,
    r = pairs$r,
    n_ge = n_ge,
    role = rep("exploratory_post_hoc", n),
    n_permutations = rep(as.integer(n_perm), n),
    seed = rep(as.integer(seed), n),
    stringsAsFactors = FALSE
  )
}

#' Long species x locus table of frequencies and rank scores.
#'
#' @param mats Output of [rank_concordance_matrices()].
#' @param scores Output of [rank_scores_by_species()].
#' @return Data frame, one row per species x locus cell.
#' @export
build_rank_matrix_long <- function(mats, scores) {
  grid <- expand.grid(species = mats$species, locus_id = mats$loci, stringsAsFactors = FALSE)
  idx <- cbind(as.character(grid$species), as.character(grid$locus_id))
  j <- match(paste(grid$species, grid$locus_id, sep = "\r"),
             paste(mats$long$species, mats$long$locus_id, sep = "\r"))
  analyzable <- as.logical(mats$analyzable[idx])
  freq <- as.numeric(mats$frequency[idx])
  is_zero <- freq == 0
  is_zero[!analyzable] <- NA
  data.frame(
    region_type = mats$long$region_type[[1]],
    species = as.character(grid$species),
    locus_id = as.character(grid$locus_id),
    locus_display = mats$display[match(grid$locus_id, mats$loci)],
    analyzable = analyzable,
    frequency_per_kb = freq,
    variant_count = as.numeric(mats$variant_count[idx]),
    region_length = as.numeric(mats$region_length[idx]),
    is_zero = is_zero,
    is_missing = !analyzable,
    midrank = scores$rank[idx],
    u_percentile = scores$u[idx],
    z_normal = scores$z[idx],
    length_source = mats$long$length_source[j],
    stringsAsFactors = FALSE
  )
}

#' Global observed-versus-permutation-null histograms.
#'
#' @param null_df Data frame with columns `Q_high`, `C_global`, `M_max`.
#' @param global_tests Rows of [build_rank_global_tests()] for the main analysis.
#' @param fill_color Histogram fill.
#' @param line_color Observed-value line colour.
#' @return A ggplot object, or NULL if there is nothing to plot.
#' @export
plot_rank_global_observed_vs_null <- function(null_df, global_tests, fill_color, line_color) {
  main <- global_tests[global_tests$analysis == "main_frequency_midrank_normal", , drop = FALSE]
  if (is.null(null_df) || !nrow(null_df) || !nrow(main)) {
    return(NULL)
  }
  stats <- intersect(c("Q_high", "C_global", "M_max"), main$statistic_name)
  long <- do.call(rbind, lapply(stats, function(s) {
    v <- null_df[[s]]
    data.frame(statistic_name = s, value = v[is.finite(v)], stringsAsFactors = FALSE)
  }))
  lab <- main[match(stats, main$statistic_name), c("statistic_name", "statistic", "p"), drop = FALSE]
  panel <- sprintf("%s (%s)\nobserved=%s; p=%s", lab$statistic_name,
                   ifelse(lab$statistic_name == "Q_high", "primary", "auxiliary"),
                   cpop_format_sig3(lab$statistic),
                   cpop_format_sig3(lab$p))
  levels_panel <- setNames(panel, lab$statistic_name)
  long$panel <- factor(levels_panel[long$statistic_name], levels = panel)
  lab$panel <- factor(levels_panel[lab$statistic_name], levels = panel)
  B <- main$n_permutations[[1]]
  ggplot2::ggplot(long, ggplot2::aes(x = value)) +
    ggplot2::geom_histogram(bins = 40, fill = fill_color, colour = NA) +
    ggplot2::geom_vline(data = lab, ggplot2::aes(xintercept = statistic),
                        colour = line_color, linewidth = 0.9) +
    ggplot2::facet_wrap(~panel, scales = "free") +
    ggplot2::labs(
      x = "Statistic",
      y = "Permutations",
      title = sprintf("Observed vs within-species rank-label permutation null (B=%s)",
                      format(as.integer(B), big.mark = ",", scientific = FALSE))
    ) +
    cpop_plot_theme(NULL) +
    ggplot2::theme(strip.text = ggplot2::element_text(size = 9))
}

#' Per-locus continuous recurrence scores T_l against K_l.
#'
#' @param locus_tests Output of [build_rank_locus_tests()].
#' @param colors Named colours for `maxT`, `BH`, `neither`.
#' @param n_label Number of highest-T_l loci to label.
#' @return A ggplot object, or NULL if no locus was tested.
#' @export
plot_rank_locus_scores <- function(locus_tests, colors, n_label = 8L) {
  loc <- locus_tests[locus_tests$status == "validated" & is.finite(locus_tests$T_l), , drop = FALSE]
  if (!nrow(loc)) {
    return(NULL)
  }
  loc$class <- ifelse(!is.na(loc$significant_maxT) & loc$significant_maxT, "maxT",
                      ifelse(!is.na(loc$significant) & loc$significant, "BH", "neither"))
  alpha <- loc$alpha[[1]]
  class_labels <- c(
    maxT = sprintf("maxT p < %s", alpha),
    BH = sprintf("BH p < %s only", alpha),
    neither = "neither"
  )
  loc$class <- factor(class_labels[loc$class], levels = unname(class_labels))
  top <- loc[order(-loc$T_l), , drop = FALSE]
  top <- top[seq_len(min(as.integer(n_label), nrow(top))), , drop = FALSE]
  col_values <- setNames(unname(colors[c("maxT", "BH", "neither")]), unname(class_labels))
  ggplot2::ggplot(loc, ggplot2::aes(x = K_l, y = T_l, colour = class, shape = class)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.4) +
    ggplot2::geom_point(size = 2) +
    ggrepel::geom_text_repel(data = top, ggplot2::aes(label = locus_display),
                             size = 3, show.legend = FALSE, max.overlaps = Inf) +
    ggplot2::scale_colour_manual(values = col_values, drop = FALSE, name = NULL) +
    ggplot2::scale_shape_manual(
      values = setNames(c(16, 17, 1), unname(class_labels)),
      drop = FALSE, name = NULL
    ) +
    ggplot2::labs(
      x = "K_l (analyzable species)",
      y = "T_l = sum(z) / sqrt(K_l)",
      title = sprintf("%s continuous recurrence scores", loc$region_type[[1]])
    ) +
    cpop_plot_theme(NULL) +
    ggplot2::theme(legend.position = "top")
}

rank_plot_colors <- function(config) {
  st <- cpop_style(config)
  list(
    fill = st$neutral$missing,
    line = st$observe,
    locus = c(
      maxT = st$signif$strong,
      BH = st$signif$weak,
      neither = st$neutral$line
    )
  )
}

rank_concordance_report_lines <- function(global_tests, locus_tests, pair_tests, meta) {
  main <- global_tests[global_tests$analysis == "main_frequency_midrank_normal", , drop = FALSE]
  tested <- locus_tests$status == "validated"
  c(
    "=== Threshold-free continuous-rank concordance test ===",
    sprintf("Module: %s", meta$module),
    sprintf("Analysis id: %s", meta$analysis_id),
    sprintf("Region type: %s", meta$region_type),
    sprintf("Permutations B=%s (main and each sensitivity analysis); seed=%s; chunk_size=%s",
            meta$n_permutations, meta$seed, meta$chunk_size),
    sprintf("Independent units: %s species (unit = species \u00d7 locus)", meta$n_species),
    sprintf("Loci tested (K_l >= %s): %s of %s", meta$k_min, sum(tested), nrow(locus_tests)),
    sprintf("Global statistics reported: %s", paste(main$statistic_name, collapse = ", ")),
    sprintf("Locus correction: BH within %s|rank_locus; Westfall-Young single-step maxT reported as p_maxT (alpha=%s)",
            meta$region_type, meta$alpha),
    sprintf("Species pairs: %s (exploratory; BH within %s|rank_pairwise)",
            nrow(pair_tests), meta$region_type),
    "",
    "Method",
    "Within each species, every analyzable locus (zeros included, missing",
    "excluded) is ranked by frequency_per_kb with average ties; u=(r-0.5)/n and",
    "z=qnorm(u). T_l = sum(z)/sqrt(K_l) over the K_l species that cover locus l.",
    "Q_high = sum(max(T_l,0)^2) is the pre-specified primary statistic; C_global",
    "(overlap-weighted mean Pearson correlation of u between species) and",
    "M_max = max T_l are auxiliary. The null shuffles each species' scores among",
    "its own analyzable loci; species do not exchange data. Upper-tail",
    "p = (1+b)/(1+B); p_mc_se = sqrt(p(1-p)/B). effect_size of global rows is",
    "(observed - null mean)/null SD.",
    "",
    "Zero and length sensitivity analyses (role = robustness)",
    "zero prevalence (binary), positive intensity (zeros as missing), length",
    "Pearson residual, centered percentile u, centered raw midrank. Seeds are",
    "seed+11 ... seed+15. They check the same hypothesis under other scores and",
    "are not independent tests.",
    "",
    "Scope",
    "- No hotspot threshold is used.",
    "- The permutation rejects random assignment of rank scores to locus labels",
    "  within species; it does not identify length, functional constraint,",
    "  region class or phylogenetic causes.",
    "- Species are related; recurrence across species is not equivalent to",
    "  independent evolutionary replicates.",
    "- Q contribution fractions are shares of the statistic, not of biological",
    "  variance.",
    "- This test does not assess physical clustering."
  )
}

#' Run the threshold-free rank concordance test and write module outputs.
#'
#' Task-controller: reads `n_permutations`, `rank_permutation_seed`,
#' `rank_chunk_size`, `rank_k_min`, `rank_min_overlap`, `rank_sensitivity`,
#' `rank_n_label_loci` and `alpha_level` from `task_params` / `config`.
#'
#' @param ranked_df Complete ranked table from M03 or M04 (zeros included).
#' @param config Configuration object.
#' @param task_params Task parameters.
#' @param output_dir Directory for CSV/PDF/report.
#' @param locus_col Locus column name.
#' @param region_type `CDS` or `IGS`.
#' @param module Module id.
#' @param output_prefix File prefix (`M03` or `M04`).
#' @param display_col Optional display column.
#' @return List with tables, plots, file paths and metadata.
#' @export
run_hotspot_rank_concordance <- function(ranked_df,
                                         config,
                                         task_params,
                                         output_dir,
                                         locus_col,
                                         region_type,
                                         module,
                                         output_prefix,
                                         display_col = NULL) {
  n_perm <- as.integer(get_task_parameter(task_params, config, "n_permutations", 9999L, log_default = TRUE))
  seed <- as.integer(get_task_parameter(task_params, config, "rank_permutation_seed", 20260915L, log_default = TRUE))
  chunk_size <- as.integer(get_task_parameter(task_params, config, "rank_chunk_size", 250L, log_default = FALSE))
  k_min <- as.integer(get_task_parameter(task_params, config, "rank_k_min", 2L, log_default = FALSE))
  min_overlap <- as.integer(get_task_parameter(task_params, config, "rank_min_overlap", 3L, log_default = FALSE))
  sensitivity <- isTRUE(as.logical(get_task_parameter(task_params, config, "rank_sensitivity", TRUE, log_default = FALSE)))
  n_label <- as.integer(get_task_parameter(task_params, config, "rank_n_label_loci", 8L, log_default = FALSE))
  alpha <- as.numeric(get_task_parameter(task_params, config, "alpha_level", 0.05, log_default = TRUE))
  region_type <- toupper(region_type)
  mats <- rank_concordance_matrices(ranked_df, locus_col = locus_col,
                                    region_type = region_type, display_col = display_col)
  n_species <- length(mats$species)
  skip <- n_species < 3L
  meta <- list(
    analysis_id = as.character(config$session_info$session_id %||% "unknown"),
    module = module,
    region_type = region_type,
    n_species = n_species,
    n_permutations = n_perm,
    seed = seed,
    chunk_size = chunk_size,
    k_min = k_min,
    min_overlap = min_overlap,
    alpha = alpha,
    skip_test = skip
  )
  analysis <- NULL
  if (!skip) {
    log_message(sprintf(
      "%s: rank concordance permutation B=%s seed=%s n_species=%s n_loci=%s sensitivity=%s",
      output_prefix, n_perm, seed, n_species, length(mats$loci), sensitivity
    ))
    analysis <- rank_concordance_analysis(
      mats, n_perm = n_perm, n_perm_sensitivity = n_perm, seed = seed,
      chunk_size = chunk_size, k_min = k_min, min_overlap = min_overlap,
      sensitivity = sensitivity
    )
  } else {
    log_message(sprintf("%s: skipping rank concordance test (n_species=%s < 3)",
                        output_prefix, n_species), level = "warning")
  }
  scores <- if (is.null(analysis)) rank_scores_by_species(mats$frequency) else analysis$scores
  meta$n_loci_tested <- sum(rank_locus_T(scores$z, k_min)$K >= k_min)
  meta$figure_ref <- paste0(output_prefix, "_rank_locus_scores")
  locus_tests <- build_rank_locus_tests(mats, analysis, meta)
  meta$figure_ref <- paste0(output_prefix, "_rank_global_observed_vs_null")
  global_tests <- build_rank_global_tests(analysis, meta)
  meta$figure_ref <- NA_character_
  pair_tests <- build_rank_pairwise_tests(analysis, meta, u_mat = scores$u)
  q_tab <- build_rank_Q_contributions(locus_tests, scores$z)
  null_df <- if (is.null(analysis)) {
    data.frame(permutation = integer(), Q_high = numeric(), C_global = numeric(), M_max = numeric())
  } else {
    data.frame(
      permutation = seq_len(analysis$main$n_perm),
      Q_high = analysis$main$Q_null,
      C_global = analysis$main$C_null,
      M_max = analysis$main$M_null
    )
  }
  path <- function(stem, ext = "csv") file.path(output_dir, sprintf("%s_%s.%s", output_prefix, stem, ext))
  files <- list(
    global_tests = path("rank_global_tests"),
    global_null = path("rank_global_null_distribution"),
    locus_tests = path("rank_locus_tests"),
    q_contributions = path("rank_Q_contributions"),
    pairwise = path("rank_pairwise_concordance"),
    rank_matrix = path("rank_matrix"),
    report = path("rank_concordance_report", "txt")
  )
  utils::write.csv(global_tests, files$global_tests, row.names = FALSE)
  utils::write.csv(null_df, files$global_null, row.names = FALSE)
  utils::write.csv(locus_tests, files$locus_tests, row.names = FALSE)
  utils::write.csv(q_tab, files$q_contributions, row.names = FALSE)
  utils::write.csv(pair_tests, files$pairwise, row.names = FALSE)
  utils::write.csv(build_rank_matrix_long(mats, scores), files$rank_matrix, row.names = FALSE)
  writeLines(rank_concordance_report_lines(global_tests, locus_tests, pair_tests, meta), files$report)
  plots <- list()
  if (!skip) {
    cols <- rank_plot_colors(config)
    plots$global <- plot_rank_global_observed_vs_null(null_df, global_tests, cols$fill, cols$line)
    plots$locus <- plot_rank_locus_scores(locus_tests, cols$locus, n_label = n_label)
    if (!is.null(plots$global)) {
      files$global_plot <- save_plot(plots$global, file.path(output_dir, sprintf("%s_rank_global_observed_vs_null", output_prefix)),
                                     config, width = 11, height = 5)
    }
    if (!is.null(plots$locus)) {
      files$locus_plot <- save_plot(plots$locus, file.path(output_dir, sprintf("%s_rank_locus_scores", output_prefix)),
                                    config, width = 9, height = 7)
    }
  }
  list(
    global_tests = global_tests,
    locus_tests = locus_tests,
    pairwise = pair_tests,
    q_contributions = q_tab,
    null_distribution = null_df,
    plots = plots,
    files = files,
    meta = meta
  )
}
