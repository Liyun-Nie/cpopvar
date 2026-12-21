############################################################
#### m02_simple_effects.R - dual-factor simple effects (P within S) ####
############################################################

#' M02 x-axis text: horizontal unless any level name exceeds 12 characters
#'
#' @keywords internal
m02_axis_text_x <- function(levels) {
  if (any(nchar(as.character(levels)) > 12L, na.rm = TRUE)) {
    return(ggplot2::element_text(angle = 45, hjust = 1))
  }
  ggplot2::element_text(angle = 0, hjust = 0.5)
}

#' One-way diagnostic + overall test + unadjusted pairwise (P levels)
#'
#' Same assumption checks as the single-factor engine: Levene + Shapiro-Wilk
#' per P level; ANOVA + unadjusted pairwise t, or Kruskal-Wallis + Dunn
#' unadjusted p. Pairwise BH is applied later across the whole figure.
#'
#' @keywords internal
m02_one_way_simple <- function(df, factor_col, freq_col, alpha = 0.05) {
  empty_pairs <- data.frame(
    level1 = character(),
    level2 = character(),
    statistic = numeric(),
    p_unadj = numeric(),
    method = character(),
    stringsAsFactors = FALSE
  )
  out <- list(
    n_obs = nrow(df),
    n_groups = length(unique(df[[factor_col]])),
    diagnostic = list(),
    pathway = "non-parametric",
    overall_method = "Kruskal-Wallis",
    overall_statistic = NA_real_,
    overall_df = NA_real_,
    overall_p = NA_real_,
    pairs = empty_pairs
  )
  if (nrow(df) < 2L || out$n_groups < 2L) {
    return(out)
  }
  levs <- levels(df[[factor_col]])
  if (is.null(levs)) {
    levs <- sort(unique(as.character(df[[factor_col]])))
  }
  levs <- as.character(levs)
  levs <- levs[levs %in% as.character(df[[factor_col]])]
  homogeneity_ok <- FALSE
  normality_ok <- TRUE
  diagnostic <- list()
  if (requireNamespace("car", quietly = TRUE)) {
    lev_res <- tryCatch(
      car::leveneTest(as.formula(paste(freq_col, "~", factor_col)), data = df),
      error = function(e) NULL
    )
    if (!is.null(lev_res) && is.data.frame(lev_res) && "Pr(>F)" %in% names(lev_res)) {
      diagnostic$levene_test <- lev_res
      diagnostic$homogeneity_ok <- isTRUE(as.numeric(lev_res$`Pr(>F)`[1]) >= alpha)
      homogeneity_ok <- diagnostic$homogeneity_ok
    }
  } else {
    diagnostic$homogeneity_ok <- FALSE
  }
  shapiro <- list()
  for (lv in levs) {
    sub <- df[as.character(df[[factor_col]]) == lv, , drop = FALSE]
    if (nrow(sub) >= 3L) {
      sh <- tryCatch(stats::shapiro.test(sub[[freq_col]]), error = function(e) NULL)
      if (!is.null(sh)) {
        shapiro[[lv]] <- sh
        if (isTRUE(sh$p.value < alpha)) {
          normality_ok <- FALSE
        }
      } else {
        normality_ok <- FALSE
      }
    } else {
      normality_ok <- FALSE
    }
  }
  diagnostic$normality_tests <- shapiro
  diagnostic$normality_ok <- normality_ok
  use_param <- isTRUE(homogeneity_ok) && isTRUE(normality_ok)
  diagnostic$statistical_pathway <- if (use_param) "parametric" else "non-parametric"
  out$diagnostic <- diagnostic
  if (use_param) {
    aov_fit <- tryCatch(
      stats::aov(as.formula(paste(freq_col, "~", factor_col)), data = df),
      error = function(e) NULL
    )
    if (!is.null(aov_fit)) {
      sm <- summary(aov_fit)[[1]]
      out$pathway <- "parametric"
      out$overall_method <- "ANOVA"
      if (is.data.frame(sm) && nrow(sm) > 0L) {
        out$overall_statistic <- as.numeric(sm[1, "F value"])
        out$overall_df <- as.numeric(sm[1, "Df"])
        out$overall_p <- as.numeric(sm[1, "Pr(>F)"])
      }
      out$anova_test <- list(sm)
    }
    pw <- tryCatch(
      stats::pairwise.t.test(df[[freq_col]], df[[factor_col]], p.adjust.method = "none"),
      error = function(e) NULL
    )
    if (!is.null(pw) && !is.null(pw$p.value)) {
      mat <- pw$p.value
      rn <- rownames(mat)
      cn <- colnames(mat)
      rows <- list()
      for (i in seq_len(nrow(mat))) {
        for (j in seq_len(ncol(mat))) {
          p <- as.numeric(mat[i, j])
          if (!is.finite(p)) next
          rows[[length(rows) + 1L]] <- data.frame(
            level1 = rn[[i]],
            level2 = cn[[j]],
            statistic = NA_real_,
            p_unadj = p,
            method = "t-test",
            stringsAsFactors = FALSE
          )
        }
      }
      if (length(rows)) {
        out$pairs <- do.call(rbind, rows)
      }
    }
  } else {
    kt <- tryCatch(
      stats::kruskal.test(df[[freq_col]], df[[factor_col]]),
      error = function(e) NULL
    )
    out$pathway <- "non-parametric"
    out$overall_method <- "Kruskal-Wallis"
    if (!is.null(kt)) {
      out$overall_test <- kt
      out$overall_statistic <- as.numeric(kt$statistic)[1]
      out$overall_df <- as.numeric(kt$parameter)[1]
      out$overall_p <- as.numeric(kt$p.value)[1]
    }
    if (requireNamespace("FSA", quietly = TRUE) && length(levs) >= 2L) {
      dn <- tryCatch(
        FSA::dunnTest(df[[freq_col]], df[[factor_col]], method = "none"),
        error = function(e) NULL
      )
      if (!is.null(dn) && is.data.frame(dn$res) && nrow(dn$res) > 0L) {
        ab <- lapply(dn$res$Comparison, m02_split_comparison)
        out$pairs <- data.frame(
          level1 = vapply(ab, `[[`, character(1), 1L),
          level2 = vapply(ab, `[[`, character(1), 2L),
          statistic = if ("Z" %in% names(dn$res)) as.numeric(dn$res$Z) else NA_real_,
          p_unadj = if ("P.unadj" %in% names(dn$res)) as.numeric(dn$res$P.unadj) else as.numeric(dn$res$P.adj),
          method = "Dunn",
          stringsAsFactors = FALSE
        )
      }
    }
  }
  out
}

#' Simple effects: P compared inside each level of S
#'
#' BH family for pairwise p = all pairs on this figure. BH family for overall
#' tests = one p per S level on this figure.
#'
#' @keywords internal
m02_dual_simple_effects <- function(df, primary, secondary, freq_col, alpha = 0.05) {
  s_levels <- levels(df[[secondary]])
  if (is.null(s_levels)) {
    s_levels <- sort(unique(as.character(df[[secondary]])))
  }
  s_levels <- as.character(s_levels)
  overall <- list()
  pairs <- list()
  engines <- list()
  for (s in s_levels) {
    sub <- df[as.character(df[[secondary]]) == s, , drop = FALSE]
    n_p <- length(unique(as.character(sub[[primary]])))
    if (n_p < 2L) {
      next
    }
    eng <- m02_one_way_simple(sub, primary, freq_col, alpha)
    engines[[s]] <- eng
    overall[[length(overall) + 1L]] <- data.frame(
      fixed_level = s,
      n_obs = eng$n_obs,
      n_groups = eng$n_groups,
      pathway = eng$pathway,
      test_method = eng$overall_method,
      statistic = eng$overall_statistic,
      df = eng$overall_df,
      p_value = eng$overall_p,
      stringsAsFactors = FALSE
    )
    if (nrow(eng$pairs) > 0L) {
      pr <- eng$pairs
      pr$fixed_level <- s
      pairs[[length(pairs) + 1L]] <- pr
    }
  }
  overall_df <- if (length(overall)) {
    do.call(rbind, overall)
  } else {
    data.frame(
      fixed_level = character(), n_obs = numeric(), n_groups = numeric(),
      pathway = character(), test_method = character(), statistic = numeric(),
      df = numeric(), p_value = numeric(), stringsAsFactors = FALSE
    )
  }
  pairs_df <- if (length(pairs)) {
    do.call(rbind, pairs)
  } else {
    data.frame(
      level1 = character(), level2 = character(), statistic = numeric(),
      p_unadj = numeric(), method = character(), fixed_level = character(),
      stringsAsFactors = FALSE
    )
  }
  if (nrow(overall_df) > 0L) {
    overall_df$p_adj <- adjust_p_family(overall_df$p_value, "BH")
    overall_df$significant <- is.finite(overall_df$p_adj) & overall_df$p_adj < alpha
  } else {
    overall_df$p_adj <- numeric()
    overall_df$significant <- logical()
  }
  if (nrow(pairs_df) > 0L) {
    pairs_df$p_adj <- adjust_p_family(pairs_df$p_unadj, "BH")
    pairs_df$significant <- is.finite(pairs_df$p_adj) & pairs_df$p_adj < alpha
    pairs_df$compared_factor <- primary
    pairs_df$fixed_factor <- secondary
  } else {
    pairs_df$p_adj <- numeric()
    pairs_df$significant <- logical()
    pairs_df$compared_factor <- character()
    pairs_df$fixed_factor <- character()
  }
  list(
    engines = engines,
    overall = overall_df,
    pairs = pairs_df,
    s_levels = s_levels,
    diagnostic = if (length(engines)) engines[[1]]$diagnostic else list()
  )
}

#' Significance brackets built from ggplot2 primitives only
#'
#' Shared by the M02 single-factor plot, the M02 dual-factor plot and the
#' summary figures. Each bracket is a horizontal bar with two downward tips
#' and a label centred above the bar. Positions are in data units; on a
#' discrete axis level i sits at x = i (dodged groups at fractional x).
#'
#' @param xmin,xmax Numeric left and right ends of each bracket.
#' @param y Numeric bracket heights.
#' @param label Text drawn above each bracket (stars from [p_to_stars()]).
#' @param colour Optional colour(s), recycled to the number of brackets.
#' @param tip_length Tip length in data units; default 2% of the highest bracket.
#' @param text_size Label size in ggplot2 size units (mm).
#' @param linewidth Bracket line width.
#' @param family Optional font family of the labels (`NULL`: device default).
#' @return A list of ggplot2 layers that can be added with `+`; an empty list
#'   when there is nothing to draw.
#' @keywords internal
m02_bracket_layers <- function(xmin, xmax, y, label, colour = NULL, tip_length = NULL,
                               text_size = 3.2, linewidth = 0.5, family = NULL) {
  y <- as.numeric(y)
  n <- length(y)
  if (n == 0L) {
    return(list())
  }
  xmin <- rep_len(as.numeric(xmin), n)
  xmax <- rep_len(as.numeric(xmax), n)
  label <- rep_len(as.character(label), n)
  label[is.na(label)] <- ""
  if (is.null(colour) || length(colour) == 0L) {
    colour <- "black"
  }
  colour <- rep_len(as.character(colour), n)
  if (is.null(tip_length)) {
    tip_length <- 0.02 * max(abs(y), na.rm = TRUE)
  }
  tip <- rep_len(as.numeric(tip_length), n)
  tip[!is.finite(tip) | tip == 0] <- 0.02
  seg <- data.frame(
    x = c(xmin, xmin, xmax),
    xend = c(xmax, xmin, xmax),
    y = c(y, y, y),
    yend = c(y, y - tip, y - tip),
    stringsAsFactors = FALSE
  )
  seg_col <- c(colour, colour, colour)
  txt <- data.frame(x = (xmin + xmax) / 2, y = y, label = label, stringsAsFactors = FALSE)
  list(
    ggplot2::geom_segment(
      data = seg,
      mapping = ggplot2::aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$yend),
      colour = seg_col,
      linewidth = linewidth,
      inherit.aes = FALSE
    ),
    ggplot2::geom_text(
      data = txt,
      mapping = ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
      colour = colour,
      size = text_size,
      vjust = 0,
      family = family %||% "",
      fontface = "plain",
      inherit.aes = FALSE
    )
  )
}

#' Bracket positions for the dual-factor plot (P within each S level)
#'
#' Only pairs significant inside one S level are kept. Each bracket sits over
#' the dodged boxes of its S level, takes that level's colour, and gets its
#' own height tier so brackets never overlap. Positions and labels only; draw
#' them with [m02_bracket_layers()].
#'
#' @return List with `data` (xmin, xmax, y.position, p.signif, colour,
#'   fixed_level; NULL when nothing is significant), `overflow_note`, `n_sig`,
#'   `n_pairs`.
#' @keywords internal
m02_simple_effect_brackets <- function(pairs_df, s_levels, p_levels, s_colors, y_max,
                                       alpha = 0.05, dodge_width = 0.8) {
  empty <- list(data = NULL, overflow_note = NULL, n_sig = 0L, n_pairs = 0L)
  if (is.null(pairs_df) || !is.data.frame(pairs_df) || nrow(pairs_df) == 0L) {
    return(empty)
  }
  p_adj <- suppressWarnings(as.numeric(pairs_df$p_adj))
  sig <- pairs_df[is.finite(p_adj) & p_adj < alpha, , drop = FALSE]
  n_sig <- nrow(sig)
  n_pairs <- nrow(pairs_df)
  if (n_sig == 0L) {
    empty$n_pairs <- n_pairs
    return(empty)
  }
  s_levels <- as.character(s_levels)
  n_s <- max(1L, length(s_levels))
  step <- abs(y_max) * 0.10
  if (!is.finite(step) || step == 0) {
    step <- 0.1
  }
  p_levels <- as.character(p_levels)
  si <- match(as.character(sig$fixed_level), s_levels)
  si[is.na(si)] <- 1L
  x1 <- match(as.character(sig$level1), p_levels)
  x2 <- match(as.character(sig$level2), p_levels)
  x1[is.na(x1)] <- 1
  x2[is.na(x2)] <- 2
  lo <- pmin(x1, x2)
  hi <- pmax(x1, x2)
  ord <- order(si, hi - lo, lo)
  sig <- sig[ord, , drop = FALSE]
  si <- si[ord]
  lo <- lo[ord]
  hi <- hi[ord]
  x_off <- (si - (n_s + 1) / 2) * (dodge_width / n_s)
  cols <- vapply(as.character(sig$fixed_level), function(s) {
    if (!is.null(s_colors) && s %in% names(s_colors)) as.character(s_colors[[s]])[1] else "grey40"
  }, character(1), USE.NAMES = FALSE)
  df <- data.frame(
    xmin = lo + x_off,
    xmax = hi + x_off,
    y.position = y_max * 1.04 + (seq_len(n_sig) - 1L) * step,
    p.signif = p_to_stars(as.numeric(sig$p_adj), alpha = alpha, nonsignificant = ""),
    colour = cols,
    fixed_level = as.character(sig$fixed_level),
    stringsAsFactors = FALSE
  )
  list(data = df, overflow_note = NULL, n_sig = n_sig, n_pairs = n_pairs)
}
