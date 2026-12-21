# Unified plot style: palette, class colours, theme, base_size.
# Defaults live here; UI settings and run_analysis() share the same keys.

cpop_style_default_palette <- function() "npg"
cpop_style_default_theme <- function() "professional_light"
cpop_style_default_base_size <- function() 11

cpop_style_allowed_palettes <- function() {
  c("npg", "aaas", "lancet", "jco", "d3")
}

cpop_style_allowed_themes <- function() {
  c("professional_light", "classic", "minimal")
}

# Semantic colours are fixed (scheme D). Journal palettes colour user groups only.
cpop_style_semantic_map <- function() {
  list(
    CDS = "#D55E00", IGS = "#0072B2", intron = "#009E73", RNA = "#CC79A7",
    SNP = "#E69F00", INDEL = "#56B4E9", MNP = "#882255", complex = "#999933",
    LSC = "#332288", IR = "#DDCC77", IRa = "#DDCC77", IRb = "#DDCC77", SSC = "#44AA99"
  )
}

cpop_style_default_seq <- function() {
  c(low = "white", mid = "#7FB8D8", high = "#0072B2")
}

cpop_style_default_div <- function() {
  c(low = "#0072B2", mid = "white", high = "#D55E00")
}

cpop_style_missing_color <- function() "grey75"

cpop_rgb_euclid <- function(col_a, col_b) {
  a <- as.numeric(grDevices::col2rgb(col_a)[, 1])
  b <- as.numeric(grDevices::col2rgb(col_b)[, 1])
  sqrt(sum((a - b)^2))
}

cpop_colors_too_close_to_missing <- function(cols, threshold = 40) {
  miss <- cpop_style_missing_color()
  cols <- as.character(cols)
  cols <- cols[!is.na(cols) & nzchar(cols)]
  if (!length(cols)) {
    return(FALSE)
  }
  any(vapply(cols, function(col) {
    ok <- TRUE
    dist <- tryCatch(cpop_rgb_euclid(col, miss), error = function(e) {
      ok <<- FALSE
      Inf
    })
    isTRUE(ok) && is.finite(dist) && dist < threshold
  }, logical(1)))
}

cpop_mix_color <- function(col, with, weight) {
  a <- grDevices::col2rgb(col) / 255
  b <- grDevices::col2rgb(with) / 255
  m <- (1 - weight) * a + weight * b
  grDevices::rgb(m[1], m[2], m[3])
}

cpop_style_alias_key <- function(x) {
  x <- trimws(as.character(x)[1])
  if (!nzchar(x) || is.na(x)) {
    return(NA_character_)
  }
  key <- tolower(gsub("[^A-Za-z0-9]+", "", x))
  table <- c(
    cds = "CDS",
    igs = "IGS", intergenic = "IGS", poigs = "IGS", poigsid = "IGS",
    intron = "intron",
    rna = "RNA", trna = "RNA", rrna = "RNA",
    snp = "SNP",
    indel = "INDEL", indels = "INDEL",
    mnp = "MNP",
    complex = "complex",
    lsc = "LSC",
    ir = "IR", ira = "IRa", irb = "IRb",
    ssc = "SSC",
    synonymous = "synonymous", syn = "synonymous",
    nonsynonymous = "nonsynonymous", nonsyn = "nonsynonymous",
    mixed = "mixed",
    insertion = "insertion", ins = "insertion",
    deletion = "deletion", del = "deletion",
    geneonly = "gene_only", poigsonly = "poigs_only", igsonly = "poigs_only",
    bothnonzero = "both_nonzero", neitherzero = "both_nonzero", bothzero = "both_zero"
  )
  unname(table[key])
}

cpop_pick_rank <- function(qual, rank) {
  n <- length(qual)
  if (n < 1L) {
    return("grey60")
  }
  r <- as.integer(rank)[1]
  if (is.na(r) || r < 1L) {
    r <- 1L
  }
  if (r > n) {
    extra <- grDevices::colorRampPalette(qual)(r)
    return(extra[[r]])
  }
  qual[[r]]
}

cpop_style_read_palette <- function(config) {
  vs <- if (is.list(config)) config$visualization_settings else NULL
  pal <- vs$palette %||% vs$color_system$default_palette$selected %||%
    cpop_style_default_palette()
  pal <- as.character(pal)[1]
  if (!pal %in% cpop_style_allowed_palettes()) {
    pal <- cpop_style_default_palette()
  }
  pal
}

cpop_style_read_theme <- function(config) {
  cpop_style_default_theme()
}

cpop_style_read_base_size <- function(config) {
  vs <- if (is.list(config)) config$visualization_settings else NULL
  bs <- vs$base_size %||% vs$theme_and_sizing$base_size %||%
    cpop_style_default_base_size()
  bs <- suppressWarnings(as.numeric(bs)[1])
  if (!is.finite(bs) || bs <= 0) {
    bs <- cpop_style_default_base_size()
  }
  bs
}

cpop_style_normalize_color <- function(x, fallback) {
  x <- as.character(x)[1]
  if (is.na(x) || !nzchar(x)) {
    return(fallback)
  }
  ok <- TRUE
  tryCatch(grDevices::col2rgb(x), error = function(e) {
    ok <<- FALSE
    NULL
  })
  if (!ok) fallback else x
}

cpop_style_read_gradients <- function(config) {
  vs <- if (is.list(config)) config$visualization_settings else NULL
  dseq <- cpop_style_default_seq()
  ddiv <- cpop_style_default_div()
  seq_cols <- c(
    low = cpop_style_normalize_color(vs$gradient_low, dseq[["low"]]),
    mid = cpop_style_normalize_color(vs$gradient_mid, dseq[["mid"]]),
    high = cpop_style_normalize_color(vs$gradient_high, dseq[["high"]])
  )
  div_cols <- c(
    low = cpop_style_normalize_color(vs$diverging_low, ddiv[["low"]]),
    mid = cpop_style_normalize_color(vs$diverging_mid, ddiv[["mid"]]),
    high = cpop_style_normalize_color(vs$diverging_high, ddiv[["high"]])
  )
  cols_equal <- function(a, b) {
    identical(
      as.numeric(grDevices::col2rgb(a)[, 1]),
      as.numeric(grDevices::col2rgb(b)[, 1])
    )
  }
  seq_custom <- !all(mapply(cols_equal, unname(seq_cols), unname(dseq)))
  all_user <- c(unname(seq_cols), unname(div_cols))
  if (cpop_colors_too_close_to_missing(all_user)) {
    log_message(
      "Gradient colours too close to missing-value colour (grey75); reverted to defaults.",
      level = "note"
    )
    seq_cols <- dseq
    div_cols <- ddiv
    seq_custom <- FALSE
  }
  list(seq = unname(seq_cols), div = unname(div_cols), seq_custom = seq_custom)
}

cpop_style_strip_alpha <- function(cols) {
  cols <- as.character(cols)
  ifelse(nchar(cols) == 9L & startsWith(cols, "#"), substr(cols, 1L, 7L), cols)
}

#' Resolve the run-wide plot style from visualization_settings.
#'
#' @param config Run config, a visualization_settings list, or NULL.
#' @return A list with palette name, theme, base_size, qual, class, accent,
#'   seq(), div, neutral, observe, and groups().
#' @keywords internal
cpop_style <- function(config = NULL) {
  if (is.list(config) && is.null(config$visualization_settings) &&
      (!is.null(config$palette) || !is.null(config$color_system) ||
       !is.null(config$theme))) {
    config <- list(visualization_settings = config)
  }
  palette <- cpop_style_read_palette(config)
  theme <- cpop_style_read_theme(config)
  base_size <- cpop_style_read_base_size(config)
  grads <- cpop_style_read_gradients(config)
  qual <- cpop_style_strip_alpha(get_ggsci_colors(palette))
  if (is.null(qual) || length(qual) < 1L) {
    qual <- c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F",
              "#8491B4", "#91D1C2", "#DC0000", "#7E6148", "#B09C85")
  }
  class_cols <- unlist(cpop_style_semantic_map())
  cds <- class_cols[["CDS"]]
  indel <- class_cols[["INDEL"]]
  class_cols <- c(
    class_cols,
    mixed = "grey60",
    both_nonzero = "grey30",
    both_zero = "grey85",
    nonsynonymous = cds,
    synonymous = cpop_mix_color(cds, "white", 0.5),
    deletion = cpop_mix_color(indel, "black", 0.35),
    insertion = cpop_mix_color(indel, "white", 0.4),
    gene_only = cds,
    poigs_only = class_cols[["IGS"]]
  )
  accent <- "grey35"
  observe <- "grey15"
  seq_cols <- grads$seq
  seq_fun <- function(target = NULL, point = FALSE) {
    cols <- seq_cols
    if (!is.null(target) && nzchar(as.character(target)[1]) &&
        !is.na(as.character(target)[1])) {
      cols[[length(cols)]] <- as.character(target)[1]
    }
    if (isTRUE(point)) cols[c(2L, 3L)] else cols
  }
  groups_fun <- function(levels) {
    lv <- unique(as.character(levels))
    lv <- lv[!is.na(lv) & nzchar(lv)]
    n <- length(lv)
    if (n == 0L) {
      return(stats::setNames(character(), character()))
    }
    cols <- if (n <= length(qual)) {
      qual[seq_len(n)]
    } else {
      grDevices::colorRampPalette(qual)(n)
    }
    stats::setNames(as.character(cols), lv)
  }
  list(
    palette = palette,
    theme = theme,
    base_size = base_size,
    qual = unname(as.character(qual)),
    class = class_cols,
    accent = accent,
    observe = observe,
    seq = seq_fun,
    seq_custom = grads$seq_custom,
    div = grads$div,
    neutral = list(
      line = "grey60",
      missing = cpop_style_missing_color(),
      grid = "grey90",
      empty = "grey92"
    ),
    signif = list(strong = "grey15", weak = "grey55",
                  strong_lty = "solid", weak_lty = "dashed"),
    groups = groups_fun
  )
}

cpop_class_color <- function(style, key) {
  if (is.null(style)) {
    style <- cpop_style(NULL)
  }
  canon <- cpop_style_alias_key(key)
  if (is.na(canon) || !canon %in% names(style$class)) {
    return(NA_character_)
  }
  unname(style$class[[canon]])
}

cpop_colors_for_levels <- function(style, levels) {
  lv <- as.character(unique(levels))
  out <- character(length(lv))
  names(out) <- lv
  unknown <- character()
  for (nm in lv) {
    col <- cpop_class_color(style, nm)
    if (is.na(col)) {
      unknown <- c(unknown, nm)
    } else {
      out[[nm]] <- col
    }
  }
  if (length(unknown)) {
    free <- setdiff(style$qual, out[nzchar(out)])
    if (length(free) < length(unknown)) {
      free <- c(free, grDevices::colorRampPalette(style$qual)(length(style$qual) + length(unknown)))
      free <- setdiff(unique(free), out[nzchar(out)])
    }
    out[unknown] <- free[seq_along(unknown)]
    log_message(
      sprintf(
        "Unmapped grouping levels used leftover palette colours: %s",
        paste(unknown, collapse = ", ")
      ),
      level = "note"
    )
  }
  out
}

cpop_concept_palette <- function(style, concept) {
  concept <- as.character(concept)[1]
  class_vec <- function(keys) {
    v <- vapply(keys, function(k) unname(style$class[[k]]), character(1))
    stats::setNames(v, keys)
  }
  var_type <- c(
    class_vec(c("SNP", "INDEL", "MNP", "complex")),
    snp = unname(style$class[["SNP"]]),
    SNP = unname(style$class[["SNP"]]),
    INDEL = unname(style$class[["INDEL"]])
  )
  structure_vec <- c(
    class_vec(c("LSC", "IRa", "SSC", "IRb")),
    IRA = unname(style$class[["IRa"]]),
    IRB = unname(style$class[["IRb"]]),
    IR = unname(style$class[["IR"]])
  )
  switch(
    concept,
    region_type = class_vec(c("CDS", "IGS", "intron", "RNA")),
    var_type = var_type,
    genome_region =,
    genome_structure = structure_vec,
    primary = c(fill = style$accent),
    distribution_histogram = style$accent,
    global_heatmap = list(gradient = style$seq()),
    hotspot_correlation = list(gradient = style$div),
    dual_enrichment = list(
      gradient = style$seq(),
      ref_line_color = style$neutral$line
    ),
    statistical_test = stats::setNames(
      c(style$neutral$missing, style$observe, style$signif$strong,
        style$signif$weak, style$neutral$line),
      c("permutation_null", "observed", "maxT_significant",
        "BH_significant", "not_significant")
    ),
    upset = list(
      sets_bar_color = style$accent,
      main_bar_color = style$accent,
      matrix_dot_color = style$observe
    ),
    global_pca = list(
      scree_bar = style$accent,
      scree_line = style$observe,
      loadings_points = style$accent
    ),
    M03_hotspot = list(primary = style$accent),
    cpop_colors_for_levels(style, concept)
  )
}

#' Remove in-figure title, subtitle and caption.
#'
#' Explanatory text belongs in the figure legend (UI and figure_legends.csv);
#' facet strips, axis titles and legends stay.
#'
#' @keywords internal
cpop_strip_plot_text <- function(plot) {
  blank <- ggplot2::theme(
    plot.title = ggplot2::element_blank(),
    plot.subtitle = ggplot2::element_blank(),
    plot.caption = ggplot2::element_blank()
  )
  if (inherits(plot, "patchwork")) {
    plot$patches$annotation$title <- NULL
    plot$patches$annotation$subtitle <- NULL
    plot$patches$annotation$caption <- NULL
    return(plot & blank)
  }
  # Layer-less placeholders ("No Data Available") keep their message.
  if (inherits(plot, "ggplot") && length(plot$layers) > 0L) {
    return(plot + ggplot2::labs(title = NULL, subtitle = NULL, caption = NULL) + blank)
  }
  plot
}

#' Colour as 6-digit hex without "#" (RIdeogram marker format).
#'
#' @keywords internal
cpop_hex6 <- function(col) {
  col <- as.character(col)
  bare <- grepl("^[0-9A-Fa-f]{6}$", col)
  col[bare] <- paste0("#", col[bare])
  m <- grDevices::col2rgb(col)
  sprintf("%02X%02X%02X", m[1, ], m[2, ], m[3, ])
}

cpop_format_sig3 <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  out <- formatC(signif(x, 3), format = "fg", digits = 3)
  small <- is.finite(x) & x != 0 & abs(x) < 1e-3
  out[small] <- formatC(x[small], format = "e", digits = 2)
  out[!is.finite(x)] <- "NA"
  trimws(out)
}

#' `ggplot2::ggsave()` after [cpop_strip_plot_text()].
#'
#' For a PDF target, a PNG of the same size (and, inside a session, its
#' thumbnail) is written as well when `png` is not `NULL`. The default is the
#' run's export setting, see [cpop_png_settings()].
#'
#' @keywords internal
cpop_ggsave <- function(filename, plot = ggplot2::last_plot(), ..., png = cpop_png_settings()) {
  plot <- cpop_strip_plot_text(plot)
  out <- ggplot2::ggsave(filename = filename, plot = plot, ...)
  cpop_ggsave_png(filename, plot, png, ...)
  invisible(out)
}

#' ggplot2 theme from the run style (theme name + base_size).
#'
#' @keywords internal
cpop_plot_theme <- function(config = NULL) {
  st <- cpop_style(config)
  get_application_theme(st$theme, NULL, st$base_size)
}

cpop_style_html_hex <- function(col) {
  m <- grDevices::col2rgb(col)
  sprintf("#%02X%02X%02X", m[1], m[2], m[3])
}

cpop_gradient_preview_html <- function(low, mid, high) {
  low <- cpop_style_html_hex(low)
  mid <- cpop_style_html_hex(mid)
  high <- cpop_style_html_hex(high)
  sprintf(
    paste0(
      "<div style=\"height:14px;width:160px;border:1px solid silver;",
      "background:linear-gradient(to right,%s,%s,%s)\"></div>"
    ),
    low, mid, high
  )
}

cpop_palette_swatch_html <- function(palette = "npg", n = 8L) {
  st <- cpop_style(list(visualization_settings = list(palette = palette)))
  cols <- st$qual[seq_len(min(as.integer(n), length(st$qual)))]
  cells <- paste(
    sprintf(
      paste0(
        "<span style=\"display:inline-block;width:22px;height:22px;",
        "margin-right:4px;border:1px solid silver;background:%s\" title=\"%s\"></span>"
      ),
      cols, cols
    ),
    collapse = ""
  )
  sprintf("<div class=\"cpop-swatch\">%s</div>", cells)
}
