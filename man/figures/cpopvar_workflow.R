# Regenerates man/figures/cpopvar_workflow.svg, .pdf, and preview PNG.
# Print panel: 176 mm x 106 mm (landscape correspondence schematic).
# Sequential two-row journal figure. Real SVG <text> (not outlined paths).
# Run from the package root:
#   "D:\\R\\R-4.5.3\\bin\\Rscript.exe" man/figures/cpopvar_workflow.R
#
# Prefer rsvg, then magick/pdftools; cairo devices are the fallback.
# This script does not touch statistical analysis code.

W <- 176
H <- 106
FONT <- "Arial, Helvetica, Liberation Sans, sans-serif"
FONT_GRID <- "sans"

INK <- "#1F2421"
ACCENT <- "#3E5A4C"
BG <- "#FFFFFF"
# 10% accent on white: journal wash, not a filled card.
FILL <- "#ECEFED"

layout <- list(
  title = list(x = W / 2, y = 6.6, size = 3.55),
  subtitle = list(
    x = W / 2, y = 11.15, size = 2.12,
    text = "Plastome population-variation analysis in four questions"
  ),
  rule = list(x1 = 63, x2 = 113, y = 13.55),
  row1_label = list(x = 8.0, y = 18.15, text = "DATA FOUNDATION"),
  row2_label = list(x = 8.0, y = 38.20, text = "SCIENTIFIC QUESTIONS"),
  elbow_y = 43.90,
  cap_y1 = 74.55,
  cap_y2 = 76.95,
  iterate_y = 87.4,
  iterate_x = 4.8,
  iterate_label = list(x = W / 2, y = 90.15, text = "optional iterate"),
  footer = list(
    x = W / 2, y = 101.6,
    text = paste(
      "Solid arrows: primary session order.",
      "Dashed: optional rerun after inspecting outputs."
    )
  )
)

rx <- 2.3
sw_box <- 0.18
sw_arrow <- 0.20
sw_dash <- 0.16

# Row 1: four equal boxes, left to right.
r1_y <- 20.05
r1_h <- 16.4
r1_w <- 34.0
r1_gap <- 8.0
r1_x <- 8.0 + c(0, 1, 2, 3) * (r1_w + r1_gap)

# Row 2: Q1, Q2, stacked Q3, Q4, session outputs.
r2_y <- 47.55
r2_h <- 23.6
q_w <- 27.4
out_w <- 23.0
r2_gap <- 6.6
q_x <- c(
  8.0,
  8.0 + q_w + r2_gap,
  8.0 + 2 * (q_w + r2_gap),
  8.0 + 3 * (q_w + r2_gap)
)
out_x <- 8.0 + 4 * (q_w + r2_gap)

q3_gap <- 1.6
q3_h <- (r2_h - q3_gap) / 2

boxes <- list(
  inp = list(
    x = r1_x[[1]], y = r1_y, w = r1_w, h = r1_h,
    fill = BG, stroke = INK,
    title = "Inputs",
    body = "Variants and annotations"
  ),
  p01 = list(
    x = r1_x[[2]], y = r1_y, w = r1_w, h = r1_h,
    fill = FILL, stroke = ACCENT,
    title = "P01",
    body = "Annotation, IR, dedup"
  ),
  p02 = list(
    x = r1_x[[3]], y = r1_y, w = r1_w, h = r1_h,
    fill = FILL, stroke = ACCENT,
    title = "P02",
    body = "Sample-frequency filter"
  ),
  p03 = list(
    x = r1_x[[4]], y = r1_y, w = r1_w, h = r1_h,
    fill = FILL, stroke = ACCENT,
    title = "P03",
    body = "Per-kb + region unify"
  ),
  q1 = list(
    x = q_x[[1]], y = r2_y, w = q_w, h = r2_h,
    fill = FILL, stroke = ACCENT,
    title = "Q1 / M01",
    body = c("Exploratory", "variation hubs")
  ),
  q2 = list(
    x = q_x[[2]], y = r2_y, w = q_w, h = r2_h,
    fill = FILL, stroke = ACCENT,
    title = "Q2 / M02",
    body = c("Single- and dual-factor", "comparative engines")
  ),
  m03 = list(
    x = q_x[[3]], y = r2_y, w = q_w, h = q3_h,
    fill = FILL, stroke = ACCENT,
    title = "M03 / Q3",
    body = "CDS hotspot analyses"
  ),
  m04 = list(
    x = q_x[[3]], y = r2_y + q3_h + q3_gap, w = q_w, h = q3_h,
    fill = FILL, stroke = ACCENT,
    title = "M04 / Q3",
    body = "IGS hotspot analyses"
  ),
  q4 = list(
    x = q_x[[4]], y = r2_y, w = q_w, h = r2_h,
    fill = FILL, stroke = ACCENT,
    title = "Q4 / M05",
    body = "Ideogram with tracks"
  ),
  out = list(
    x = out_x, y = r2_y, w = out_w, h = r2_h,
    fill = BG, stroke = INK,
    title = "Session outputs",
    body = c("Tables", "Figures", "Config", "Logs")
  )
)

captions <- list(
  q1 = list(x = q_x[[1]] + q_w / 2, lines = c(
    "Where is variation, and",
    "is it heterogeneous?"
  )),
  q2 = list(x = q_x[[2]] + q_w / 2, lines = c(
    "Which biological",
    "groups differ?"
  )),
  q3 = list(x = q_x[[3]] + q_w / 2, lines = c(
    "Which CDS/IGS are",
    "high-variation candidates?"
  )),
  q4 = list(x = q_x[[4]] + q_w / 2, lines = c(
    "Where do candidates sit",
    "on the plastome map?"
  ))
)

xml_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x
}

cx <- function(b) b$x + b$w / 2
cy <- function(b) b$y + b$h / 2
right <- function(b) b$x + b$w
bottom <- function(b) b$y + b$h

svg_text <- function(x, y, label, size, weight = "400", fill = INK,
                     anchor = "middle", opacity = 1, italic = FALSE,
                     tracking = NULL) {
  style <- if (italic) ' font-style="italic"' else ""
  op <- if (abs(opacity - 1) < 1e-6) "" else sprintf(' fill-opacity="%.2f"', opacity)
  sp <- if (is.null(tracking)) "" else sprintf(' letter-spacing="%.2f"', tracking)
  sprintf(
    paste0(
      '    <text x="%.2f" y="%.2f" text-anchor="%s" ',
      'font-family="%s" font-size="%.2f" font-weight="%s" fill="%s"%s%s%s>%s</text>'
    ),
    x, y, anchor, FONT, size, weight, fill, op, style, sp, xml_escape(label)
  )
}

svg_tspan_block <- function(x, y0, lines, size, weight = "400", fill = INK,
                            anchor = "middle", opacity = 1, leading = NULL,
                            italic = FALSE) {
  if (is.null(leading)) leading <- size * 1.32
  op <- if (abs(opacity - 1) < 1e-6) "" else sprintf(' fill-opacity="%.2f"', opacity)
  style <- if (italic) ' font-style="italic"' else ""
  tspans <- vapply(seq_along(lines), function(i) {
    dy <- if (i == 1L) 0 else leading
    sprintf('<tspan x="%.2f" dy="%.2f">%s</tspan>', x, dy, xml_escape(lines[[i]]))
  }, character(1))
  sprintf(
    paste0(
      '    <text x="%.2f" y="%.2f" text-anchor="%s" ',
      'font-family="%s" font-size="%.2f" font-weight="%s" fill="%s"%s%s>%s</text>'
    ),
    x, y0, anchor, FONT, size, weight, fill, op, style, paste(tspans, collapse = "")
  )
}

svg_rect <- function(x, y, w, h, fill, stroke, sw, rx = 2.3) {
  sprintf(
    paste0(
      '    <rect x="%.2f" y="%.2f" width="%.2f" height="%.2f" rx="%.2f" ',
      'fill="%s" stroke="%s" stroke-width="%.2f"/>'
    ),
    x, y, w, h, rx, fill, stroke, sw
  )
}

svg_line <- function(x1, y1, x2, y2, stroke, sw, dash = NULL, cap = "round",
                     marker = NULL, opacity = 1) {
  dash_attr <- if (is.null(dash)) "" else sprintf(' stroke-dasharray="%s"', dash)
  mark <- if (is.null(marker)) "" else sprintf(' marker-end="url(#%s)"', marker)
  op <- if (abs(opacity - 1) < 1e-6) "" else sprintf(' stroke-opacity="%.2f"', opacity)
  sprintf(
    paste0(
      '    <line x1="%.2f" y1="%.2f" x2="%.2f" y2="%.2f" fill="none" ',
      'stroke="%s" stroke-width="%.2f" stroke-linecap="%s"%s%s%s/>'
    ),
    x1, y1, x2, y2, stroke, sw, cap, dash_attr, mark, op
  )
}

svg_path <- function(d, stroke, sw, dash = NULL, marker = NULL, opacity = 1,
                     join = "round", cap = "round") {
  dash_attr <- if (is.null(dash)) "" else sprintf(' stroke-dasharray="%s"', dash)
  mark <- if (is.null(marker)) "" else sprintf(' marker-end="url(#%s)"', marker)
  op <- if (abs(opacity - 1) < 1e-6) "" else sprintf(' stroke-opacity="%.2f"', opacity)
  sprintf(
    paste0(
      '    <path d="%s" fill="none" stroke="%s" stroke-width="%.2f" ',
      'stroke-linecap="%s" stroke-linejoin="%s"%s%s%s/>'
    ),
    d, stroke, sw, cap, join, dash_attr, mark, op
  )
}

h_arrow <- function(b1, b2, y = NULL, marker = "arrow") {
  if (is.null(y)) y <- cy(b1)
  svg_line(right(b1) + 0.45, y, b2$x - 1.35, y, INK, sw_arrow, marker = marker)
}

box_copy <- function(b, title_size = 2.12, body_size = 1.55) {
  n_body <- length(b$body)
  if (identical(b$title, "Session outputs")) {
    title_size <- 1.58
    body_size <- 1.52
    block <- 2.2 + n_body * 3.05
    y0 <- cy(b) - block / 2 + 1.45
    return(c(
      svg_rect(b$x, b$y, b$w, b$h, b$fill, b$stroke, sw_box, rx),
      svg_text(cx(b), y0, b$title, title_size, "600", INK),
      unlist(lapply(seq_len(n_body), function(i) {
        svg_text(cx(b), y0 + 2.45 + i * 3.05, b$body[[i]], body_size, "400", INK, opacity = 0.88)
      }))
    ))
  }
  if (b$h < 14) {
    title_size <- 1.78
    body_size <- 1.48
    title_y <- cy(b) - 1.55
    body_y <- cy(b) + 2.25
    return(c(
      svg_rect(b$x, b$y, b$w, b$h, b$fill, b$stroke, sw_box, rx),
      svg_text(cx(b), title_y, b$title, title_size, "600", ACCENT),
      svg_text(cx(b), body_y, b$body[[1]], body_size, "400", INK, opacity = 0.92)
    ))
  }
  body_leading <- 2.28
  gap_tb <- 3.85
  block <- 1.55 + gap_tb + (n_body - 1) * body_leading + 1.15
  title_y <- cy(b) - block / 2 + 1.55
  body_y0 <- title_y + gap_tb
  c(
    svg_rect(b$x, b$y, b$w, b$h, b$fill, b$stroke, sw_box, rx),
    svg_text(cx(b), title_y, b$title, title_size, "600", ACCENT),
    if (n_body == 1L) {
      svg_text(cx(b), body_y0, b$body[[1]], body_size, "400", INK, opacity = 0.92)
    } else {
      svg_tspan_block(
        cx(b), body_y0, b$body, body_size, "400", INK,
        leading = body_leading, opacity = 0.92
      )
    }
  )
}

build_svg <- function() {
  b <- boxes
  q1c <- cx(b$q1)
  p03c <- cx(b$p03)
  outc <- cx(b$out)
  in_mid <- cy(b$inp)
  elbow <- layout$elbow_y

  d_feed <- sprintf(
    "M%.2f %.2f L%.2f %.2f L%.2f %.2f L%.2f %.2f",
    p03c, bottom(b$p03) + 0.35,
    p03c, elbow,
    q1c, elbow,
    q1c, b$q1$y - 1.25
  )
  d_iterate <- sprintf(
    "M%.2f %.2f L%.2f %.2f L%.2f %.2f L%.2f %.2f L%.2f %.2f",
    outc, bottom(b$out) + 0.40,
    outc, layout$iterate_y,
    layout$iterate_x, layout$iterate_y,
    layout$iterate_x, in_mid,
    b$inp$x - 1.20, in_mid
  )

  q3_mid <- cy(b$m03) + (cy(b$m04) - cy(b$m03)) / 2

  c(
    '<?xml version="1.0" encoding="UTF-8"?>',
    sprintf(
      paste0(
        '<svg xmlns="http://www.w3.org/2000/svg" ',
        'width="%gmm" height="%gmm" viewBox="0 0 %g %g" role="img">'
      ),
      W, H, W, H
    ),
    '  <title>cpopvar analysis workflow</title>',
    paste0(
      '  <desc>Sequential two-row schematic. Data foundation: Inputs, ',
      'P01 annotation/IR/dedup, P02 sample-frequency filter, P03 per-kb ',
      'and region unify. Scientific questions: Q1/M01, Q2/M02, Q3 as ',
      'M03 CDS and M04 IGS hotspot analyses, Q4/M05 ideogram. ',
      'Session outputs (tables, figures, config, logs) can restart the loop.</desc>'
    ),
    '  <defs>',
    '    <marker id="arrow" markerWidth="1.70" markerHeight="1.70" refX="1.58" refY="0.85" orient="auto" markerUnits="userSpaceOnUse">',
    sprintf('      <path d="M0 0 L1.70 0.85 L0 1.70 Z" fill="%s"/>', INK),
    '    </marker>',
    '    <marker id="arrowSoft" markerWidth="1.60" markerHeight="1.60" refX="1.48" refY="0.80" orient="auto" markerUnits="userSpaceOnUse">',
    sprintf('      <path d="M0 0 L1.60 0.80 L0 1.60 Z" fill="%s" fill-opacity="0.42"/>', INK),
    '    </marker>',
    '  </defs>',
    sprintf('  <rect x="0" y="0" width="%g" height="%g" fill="%s" stroke="none"/>', W, H, BG),

    '  <g id="title">',
    svg_text(layout$title$x, layout$title$y, "cpopvar", layout$title$size, "600", INK),
    svg_text(
      layout$subtitle$x, layout$subtitle$y, layout$subtitle$text,
      layout$subtitle$size, "400", INK, opacity = 0.70
    ),
    svg_line(
      layout$rule$x1, layout$rule$y, layout$rule$x2, layout$rule$y,
      INK, 0.14, opacity = 0.28
    ),
    "  </g>",

    '  <g id="row-labels">',
    svg_text(
      layout$row1_label$x, layout$row1_label$y, layout$row1_label$text,
      1.52, "600", ACCENT, "start", tracking = 0.28
    ),
    svg_text(
      layout$row2_label$x, layout$row2_label$y, layout$row2_label$text,
      1.52, "600", ACCENT, "start", tracking = 0.28
    ),
    "  </g>",

    '  <g id="connectors">',
    h_arrow(b$inp, b$p01),
    h_arrow(b$p01, b$p02),
    h_arrow(b$p02, b$p03),
    svg_path(d_feed, INK, sw_arrow, marker = "arrow"),
    h_arrow(b$q1, b$q2),
    svg_line(right(b$q2) + 0.45, cy(b$q2), b$m03$x - 1.35, q3_mid, INK, sw_arrow, marker = "arrow"),
    svg_line(right(b$m03) + 0.45, q3_mid, b$q4$x - 1.35, cy(b$q4), INK, sw_arrow, marker = "arrow"),
    h_arrow(b$q4, b$out),
    svg_path(d_iterate, INK, sw_dash, dash = "1.5 1.05", marker = "arrowSoft", opacity = 0.42),
    svg_text(
      layout$iterate_label$x, layout$iterate_label$y, layout$iterate_label$text,
      1.42, "400", INK, opacity = 0.45, italic = TRUE
    ),
    "  </g>",

    '  <g id="data-foundation">',
    unlist(lapply(b[c("inp", "p01", "p02", "p03")], function(bx) {
      title_size <- if (identical(bx$title, "Inputs")) 2.20 else 2.25
      title_y <- bx$y + 6.85
      body_y <- bx$y + 11.55
      c(
        svg_rect(bx$x, bx$y, bx$w, bx$h, bx$fill, bx$stroke, sw_box, rx),
        svg_text(cx(bx), title_y, bx$title, title_size, "600",
                 if (identical(bx$title, "Inputs")) INK else ACCENT),
        svg_text(cx(bx), body_y, bx$body, 1.62, "400", INK, opacity = 0.90)
      )
    })),
    "  </g>",

    '  <g id="scientific-questions">',
    box_copy(b$q1),
    box_copy(b$q2),
    box_copy(b$m03),
    box_copy(b$m04),
    box_copy(b$q4),
    box_copy(b$out),
    unlist(lapply(captions, function(cap) {
      svg_tspan_block(
        cap$x, layout$cap_y1, cap$lines, 1.42, "400", INK,
        leading = 2.40, opacity = 0.72
      )
    })),
    "  </g>",

    '  <g id="footer">',
    svg_text(
      layout$footer$x, layout$footer$y, layout$footer$text,
      1.38, "400", INK, opacity = 0.55
    ),
    "  </g>",
    "</svg>"
  )
}

mm_lwd <- function(sw) sw / 0.3527778

gpar_text <- function(size_mm, weight = "plain", col = INK, opacity = 1,
                      italic = FALSE) {
  face <- if (identical(weight, "600") || identical(weight, "700")) "bold" else "plain"
  if (italic && identical(face, "plain")) face <- "italic"
  if (italic && identical(face, "bold")) face <- "bold.italic"
  grid::gpar(
    fontsize = size_mm / 0.3527778,
    fontface = face,
    fontfamily = FONT_GRID,
    col = col,
    alpha = opacity,
    lineheight = 1.05
  )
}

grid_text <- function(x, y, label, size, weight = "400", fill = INK,
                      anchor = "middle", opacity = 1, italic = FALSE) {
  just <- switch(
    anchor,
    middle = c("center", "center"),
    start = c("left", "center"),
    end = c("right", "center"),
    c("center", "center")
  )
  grid::grid.text(
    label,
    x = grid::unit(x, "native"),
    y = grid::unit(y, "native"),
    just = just,
    gp = gpar_text(size, weight, fill, opacity, italic)
  )
}

grid_lines_block <- function(x, y0, lines, size, weight = "400", fill = INK,
                             anchor = "middle", opacity = 1, leading = NULL,
                             italic = FALSE) {
  if (is.null(leading)) leading <- size * 1.32
  for (i in seq_along(lines)) {
    grid_text(
      x, y0 + (i - 1) * leading, lines[[i]], size, weight, fill,
      anchor, opacity, italic
    )
  }
}

grid_round_box <- function(b) {
  grid::grid.roundrect(
    x = grid::unit(cx(b), "native"),
    y = grid::unit(cy(b), "native"),
    width = grid::unit(b$w, "native"),
    height = grid::unit(b$h, "native"),
    r = grid::unit(rx, "native"),
    gp = grid::gpar(fill = b$fill, col = b$stroke, lwd = mm_lwd(sw_box))
  )
}

arrow_head <- function(x, y, dx, dy, col = INK, len = 1.20, opacity = 1) {
  d <- sqrt(dx * dx + dy * dy)
  if (!is.finite(d) || d < 1e-6) return(invisible(NULL))
  ux <- dx / d
  uy <- dy / d
  px <- -uy
  py <- ux
  xs <- c(x - ux * len + px * 0.58, x, x - ux * len - px * 0.58)
  ys <- c(y - uy * len + py * 0.58, y, y - uy * len - py * 0.58)
  grid::grid.polygon(
    x = grid::unit(xs, "native"),
    y = grid::unit(ys, "native"),
    gp = grid::gpar(fill = col, col = col, lwd = 0.1, alpha = opacity)
  )
}

grid_segment <- function(x1, y1, x2, y2, col, sw, dash = NULL, opacity = 1,
                         head = FALSE) {
  grid::grid.lines(
    x = grid::unit(c(x1, x2), "native"),
    y = grid::unit(c(y1, y2), "native"),
    gp = grid::gpar(
      col = col, lwd = mm_lwd(sw), lineend = "round",
      lty = if (is.null(dash)) "solid" else "dashed",
      alpha = opacity
    )
  )
  if (head) arrow_head(x2, y2, x2 - x1, y2 - y1, col, opacity = opacity)
}

grid_poly <- function(xs, ys, col, sw, dash = NULL, opacity = 1, head = FALSE) {
  grid::grid.lines(
    x = grid::unit(xs, "native"),
    y = grid::unit(ys, "native"),
    gp = grid::gpar(
      col = col, lwd = mm_lwd(sw), lineend = "round", linejoin = "round",
      lty = if (is.null(dash)) "solid" else "dashed",
      alpha = opacity
    )
  )
  if (head) {
    n <- length(xs)
    arrow_head(xs[n], ys[n], xs[n] - xs[n - 1], ys[n] - ys[n - 1], col, opacity = opacity)
  }
}

push_native_vp <- function() {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(
    x = 0.5, y = 0.5,
    width = grid::unit(W, "mm"),
    height = grid::unit(H, "mm"),
    xscale = c(0, W),
    yscale = c(H, 0)
  ))
}

draw_row1_box <- function(bx) {
  grid_round_box(bx)
  grid_text(
    cx(bx), bx$y + 6.85, bx$title, 2.22, "600",
    if (identical(bx$title, "Inputs")) INK else ACCENT
  )
  grid_text(cx(bx), bx$y + 11.55, bx$body, 1.62, "400", INK, opacity = 0.90)
}

draw_module_box <- function(b) {
  grid_round_box(b)
  n_body <- length(b$body)
  if (identical(b$title, "Session outputs")) {
    block <- 2.2 + n_body * 3.05
    y0 <- cy(b) - block / 2 + 1.45
    grid_text(cx(b), y0, b$title, 1.58, "600")
    for (i in seq_len(n_body)) {
      grid_text(cx(b), y0 + 2.45 + i * 3.05, b$body[[i]], 1.52, "400", INK, opacity = 0.88)
    }
    return(invisible(NULL))
  }
  if (b$h < 14) {
    grid_text(cx(b), cy(b) - 1.55, b$title, 1.78, "600", ACCENT)
    grid_text(cx(b), cy(b) + 2.25, b$body[[1]], 1.48, "400", INK, opacity = 0.92)
    return(invisible(NULL))
  }
  body_leading <- 2.28
  gap_tb <- 3.85
  n_body <- length(b$body)
  block <- 1.55 + gap_tb + (n_body - 1) * body_leading + 1.15
  title_y <- cy(b) - block / 2 + 1.55
  body_y0 <- title_y + gap_tb
  grid_text(cx(b), title_y, b$title, 2.12, "600", ACCENT)
  grid_lines_block(cx(b), body_y0, b$body, 1.55, "400", INK, opacity = 0.92, leading = body_leading)
}

draw_grid_workflow <- function() {
  b <- boxes
  grid::grid.rect(gp = grid::gpar(fill = BG, col = NA))

  grid_text(layout$title$x, layout$title$y, "cpopvar", layout$title$size, "600")
  grid_text(
    layout$subtitle$x, layout$subtitle$y, layout$subtitle$text,
    layout$subtitle$size, "400", INK, opacity = 0.70
  )
  grid_segment(layout$rule$x1, layout$rule$y, layout$rule$x2, layout$rule$y, INK, 0.14, opacity = 0.28)
  grid_text(
    layout$row1_label$x, layout$row1_label$y, layout$row1_label$text,
    1.52, "600", ACCENT, "start"
  )
  grid_text(
    layout$row2_label$x, layout$row2_label$y, layout$row2_label$text,
    1.52, "600", ACCENT, "start"
  )

  q1c <- cx(b$q1)
  p03c <- cx(b$p03)
  outc <- cx(b$out)
  in_mid <- cy(b$inp)
  elbow <- layout$elbow_y
  q3_mid <- cy(b$m03) + (cy(b$m04) - cy(b$m03)) / 2

  grid_segment(right(b$inp) + 0.45, cy(b$inp), b$p01$x - 1.35, cy(b$p01), INK, sw_arrow, head = TRUE)
  grid_segment(right(b$p01) + 0.45, cy(b$p01), b$p02$x - 1.35, cy(b$p02), INK, sw_arrow, head = TRUE)
  grid_segment(right(b$p02) + 0.45, cy(b$p02), b$p03$x - 1.35, cy(b$p03), INK, sw_arrow, head = TRUE)
  grid_poly(
    c(p03c, p03c, q1c, q1c),
    c(bottom(b$p03) + 0.35, elbow, elbow, b$q1$y - 1.25),
    INK, sw_arrow, head = TRUE
  )
  grid_segment(right(b$q1) + 0.45, cy(b$q1), b$q2$x - 1.35, cy(b$q2), INK, sw_arrow, head = TRUE)
  grid_segment(right(b$q2) + 0.45, cy(b$q2), b$m03$x - 1.35, q3_mid, INK, sw_arrow, head = TRUE)
  grid_segment(right(b$m03) + 0.45, q3_mid, b$q4$x - 1.35, cy(b$q4), INK, sw_arrow, head = TRUE)
  grid_segment(right(b$q4) + 0.45, cy(b$q4), b$out$x - 1.35, cy(b$out), INK, sw_arrow, head = TRUE)
  grid_poly(
    c(outc, outc, layout$iterate_x, layout$iterate_x, b$inp$x - 1.20),
    c(bottom(b$out) + 0.40, layout$iterate_y, layout$iterate_y, in_mid, in_mid),
    INK, sw_dash, dash = "1.5 1.05", opacity = 0.42, head = TRUE
  )
  grid_text(
    layout$iterate_label$x, layout$iterate_label$y, layout$iterate_label$text,
    1.42, "400", INK, opacity = 0.45, italic = TRUE
  )

  lapply(b[c("inp", "p01", "p02", "p03")], draw_row1_box)
  lapply(b[c("q1", "q2", "m03", "m04", "q4", "out")], draw_module_box)
  lapply(captions, function(cap) {
    grid_lines_block(cap$x, layout$cap_y1, cap$lines, 1.42, "400", INK, opacity = 0.72, leading = 2.40)
  })
  grid_text(
    layout$footer$x, layout$footer$y, layout$footer$text,
    1.38, "400", INK, opacity = 0.55
  )
}

write_svg_file <- function(path) {
  lines <- build_svg()
  con <- file(path, open = "wb")
  on.exit(close(con), add = TRUE)
  writeBin(charToRaw(paste(c(lines, ""), collapse = "\n")), con)
  invisible(path)
}

write_pdf_cairo <- function(path) {
  grDevices::cairo_pdf(
    filename = path,
    width = W / 25.4,
    height = H / 25.4,
    bg = "white",
    family = "sans"
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  push_native_vp()
  draw_grid_workflow()
  invisible(path)
}

write_png_cairo <- function(path, dpi = 180) {
  grDevices::png(
    filename = path,
    width = W / 25.4,
    height = H / 25.4,
    units = "in",
    res = dpi,
    bg = "white",
    type = "cairo"
  )
  on.exit(grDevices::dev.off(), add = TRUE)
  push_native_vp()
  draw_grid_workflow()
  invisible(path)
}

export_pdf <- function(svg_path, dest) {
  if (requireNamespace("rsvg", quietly = TRUE)) {
    rsvg::rsvg_pdf(svg_path, dest)
    return("rsvg")
  }
  if (requireNamespace("magick", quietly = TRUE)) {
    img <- magick::image_read_svg(svg_path)
    magick::image_write(img, path = dest, format = "pdf")
    return("magick")
  }
  NULL
}

export_png <- function(svg_path, pdf_path, dest, dpi = 180) {
  px <- round(W / 25.4 * dpi)
  if (requireNamespace("rsvg", quietly = TRUE)) {
    rsvg::rsvg_png(svg_path, dest, width = px)
    return("rsvg")
  }
  if (requireNamespace("magick", quietly = TRUE)) {
    img <- magick::image_read_svg(svg_path, width = px)
    magick::image_write(img, path = dest, format = "png")
    return("magick")
  }
  if (requireNamespace("pdftools", quietly = TRUE) && file.exists(pdf_path)) {
    pdftools::pdf_convert(pdf_path, format = "png", dpi = dpi, filenames = dest, verbose = FALSE)
    return("pdftools")
  }
  NULL
}

main <- function(out_dir = NULL) {
  if (is.null(out_dir)) {
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)
    if (length(file_arg)) {
      out_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[[1]])))
    } else {
      out_dir <- getwd()
    }
  }
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  svg_path <- file.path(out_dir, "cpopvar_workflow.svg")
  pdf_path <- file.path(out_dir, "cpopvar_workflow.pdf")
  png_path <- file.path(out_dir, "cpopvar_workflow_preview.png")
  write_svg_file(svg_path)
  pdf_method <- export_pdf(svg_path, pdf_path)
  if (is.null(pdf_method)) {
    write_pdf_cairo(pdf_path)
    pdf_method <- "cairo_pdf"
  }
  png_method <- export_png(svg_path, pdf_path, png_path)
  if (is.null(png_method)) {
    write_png_cairo(png_path)
    png_method <- "cairo_png"
  }
  message("Wrote ", svg_path)
  message("Wrote ", pdf_path, " via ", pdf_method)
  message("Wrote ", png_path, " via ", png_method)
  invisible(list(
    svg = svg_path, pdf = pdf_path, png = png_path,
    pdf_method = pdf_method, png_method = png_method
  ))
}

if (sys.nframe() == 0L) {
  main()
}
