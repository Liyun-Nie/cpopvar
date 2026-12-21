cpop_help <- function(text) {
  shiny::tags$span(
    class = "cpop-q",
    title = as.character(text)[1],
    "?"
  )
}

cpop_panel <- function(..., title, key = FALSE, aux = FALSE, right = NULL, number = NULL) {
  cls <- "cpop-panel"
  if (isTRUE(key)) cls <- paste(cls, "key")
  if (isTRUE(aux)) cls <- paste(cls, "aux")
  shiny::div(
    class = cls,
    shiny::div(
      class = "ph",
      if (!is.null(number)) shiny::span(class = "no", number),
      title,
      if (!is.null(right)) shiny::span(class = "r", right)
    ),
    shiny::div(class = "pb", ...)
  )
}

cpop_page_header <- function(code, title, subtitle = NULL, tools = NULL) {
  badge <- if (inherits(code, "shiny.tag") || inherits(code, "shiny.tag.list")) {
    shiny::span(class = "cpop-mod-mark", code)
  } else {
    shiny::span(class = "cpop-badge", code)
  }
  shiny::div(
    class = "cpop-mhead",
    badge,
    shiny::div(
      class = "cpop-mhead-copy",
      shiny::h2(title),
      if (!is.null(subtitle)) shiny::div(class = "cpop-msub", subtitle)
    ),
    if (!is.null(tools)) shiny::div(class = "tools", tools)
  )
}

cpop_status_label <- function(kind, text) {
  cls <- switch(
    kind,
    ok = "cpop-status-ok",
    warn = "cpop-status-warn",
    review = "cpop-status-review",
    bad = "cpop-status-bad",
    "cpop-status-idle"
  )
  shiny::span(
    class = cls,
    shiny::span(class = paste("cpop-dot", kind)),
    text
  )
}

cpop_fig_thumb <- function(kind = "bars") {
  pal <- list(
    cds = "#1F7A7A", igs = "#E07B39", intron = "#8CC7C0", rna = "#7B4FA0",
    hot = "#D98C8C", hot2 = "#3E9FAF", ink = "#155E5E"
  )
  svg <- switch(
    kind,
    bars = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><rect x="8" y="18" width="10" height="22" fill="%s"/><rect x="22" y="10" width="10" height="30" fill="%s"/><rect x="36" y="22" width="10" height="18" fill="%s"/><rect x="50" y="14" width="10" height="26" fill="%s"/></svg>',
      pal$cds, pal$igs, pal$intron, pal$rna
    ),
    box = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><rect x="12" y="14" width="14" height="22" fill="none" stroke="%s" stroke-width="2"/><rect x="42" y="10" width="14" height="26" fill="none" stroke="%s" stroke-width="2"/><line x1="19" y1="8" x2="19" y2="40" stroke="%s"/><line x1="49" y1="6" x2="49" y2="42" stroke="%s"/></svg>',
      pal$cds, pal$igs, pal$cds, pal$igs
    ),
    hist = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><rect x="8" y="28" width="8" height="12" fill="%s"/><rect x="18" y="18" width="8" height="22" fill="%s"/><rect x="28" y="10" width="8" height="30" fill="%s"/><rect x="38" y="16" width="8" height="24" fill="%s"/><rect x="48" y="24" width="8" height="16" fill="%s"/></svg>',
      pal$cds, pal$cds, pal$cds, pal$intron, pal$intron
    ),
    pie = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><circle cx="24" cy="24" r="14" fill="%s"/><path d="M24 24 L24 10 A14 14 0 0 1 36 30 Z" fill="%s"/><circle cx="54" cy="24" r="10" fill="%s"/><path d="M54 24 L54 14 A10 10 0 0 1 62 28 Z" fill="%s"/></svg>',
      pal$cds, pal$igs, pal$intron, pal$rna
    ),
    map = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><rect x="6" y="18" width="60" height="12" fill="%s"/><rect x="28" y="18" width="16" height="12" fill="%s"/><circle cx="18" cy="24" r="2.5" fill="%s"/><circle cx="50" cy="24" r="2.5" fill="%s"/></svg>',
      pal$intron, pal$rna, pal$igs, pal$hot
    ),
    corr = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><line x1="10" y1="38" x2="62" y2="10" stroke="%s" stroke-width="2"/><circle cx="20" cy="32" r="3" fill="%s"/><circle cx="34" cy="24" r="3" fill="%s"/><circle cx="50" cy="16" r="3" fill="%s"/></svg>',
      pal$ink, pal$cds, pal$igs, pal$hot2
    ),
    snp = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><rect x="8" y="28" width="12" height="12" fill="%s"/><rect x="24" y="16" width="12" height="24" fill="%s"/><rect x="40" y="10" width="12" height="30" fill="%s"/><rect x="56" y="20" width="8" height="20" fill="%s"/></svg>',
      pal$cds, pal$igs, pal$hot, pal$intron
    ),
    heatmap = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><rect x="8" y="8" width="12" height="12" fill="%s"/><rect x="22" y="8" width="12" height="12" fill="%s"/><rect x="36" y="8" width="12" height="12" fill="%s"/><rect x="8" y="22" width="12" height="12" fill="%s"/><rect x="22" y="22" width="12" height="12" fill="%s"/><rect x="36" y="22" width="12" height="12" fill="%s"/><rect x="50" y="8" width="12" height="26" fill="%s"/></svg>',
      pal$hot, pal$cds, pal$hot2, pal$intron, pal$hot, pal$igs, pal$rna
    ),
    pca = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><circle cx="22" cy="18" r="4" fill="%s"/><circle cx="28" cy="24" r="4" fill="%s"/><circle cx="48" cy="30" r="4" fill="%s"/><circle cx="54" cy="16" r="4" fill="%s"/></svg>',
      pal$cds, pal$cds, pal$igs, pal$hot2
    ),
    upset = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><rect x="10" y="8" width="8" height="16" fill="%s"/><rect x="24" y="14" width="8" height="10" fill="%s"/><rect x="38" y="4" width="8" height="20" fill="%s"/><circle cx="14" cy="34" r="3" fill="%s"/><circle cx="28" cy="34" r="3" fill="%s"/><circle cx="42" cy="34" r="3" fill="%s"/><line x1="14" y1="34" x2="42" y2="34" stroke="%s"/></svg>',
      pal$cds, pal$igs, pal$hot2, pal$cds, pal$igs, pal$hot2, pal$ink
    ),
    enrich = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><circle cx="18" cy="24" r="6" fill="%s"/><circle cx="36" cy="18" r="10" fill="%s"/><circle cx="56" cy="28" r="7" fill="%s"/></svg>',
      pal$igs, pal$cds, pal$rna
    ),
    test = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><rect x="10" y="24" width="10" height="16" fill="%s"/><rect x="26" y="14" width="10" height="26" fill="%s"/><rect x="42" y="18" width="10" height="22" fill="%s"/><text x="58" y="20" font-size="10" fill="%s">*</text></svg>',
      pal$cds, pal$igs, pal$intron, pal$ink
    ),
    table = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><rect x="8" y="8" width="56" height="32" fill="none" stroke="%s"/><line x1="8" y1="18" x2="64" y2="18" stroke="%s"/><line x1="28" y1="8" x2="28" y2="40" stroke="%s"/></svg>',
      pal$ink, pal$ink, pal$ink
    ),
    atlas = sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><line x1="12" y1="12" x2="12" y2="40" stroke="%s" stroke-width="3"/><line x1="28" y1="12" x2="28" y2="40" stroke="%s" stroke-width="3"/><line x1="44" y1="12" x2="44" y2="40" stroke="%s" stroke-width="3"/><line x1="60" y1="12" x2="60" y2="40" stroke="%s" stroke-width="3"/><circle cx="12" cy="20" r="3" fill="%s"/><circle cx="44" cy="30" r="3" fill="%s"/></svg>',
      pal$cds, pal$cds, pal$cds, pal$cds, pal$hot, pal$hot2
    ),
    sprintf(
      '<svg viewBox="0 0 72 48" aria-hidden="true"><rect x="8" y="16" width="56" height="16" fill="%s"/></svg>',
      pal$cds
    )
  )
  shiny::HTML(svg)
}

cpop_html_table <- function(df, n_cols = NULL) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return(shiny::p("This file has no rows."))
  }
  cols <- names(df)
  if (!is.null(n_cols)) {
    cols <- utils::head(cols, as.integer(n_cols))
  }
  shiny::tags$table(
    class = "table",
    shiny::tags$thead(shiny::tags$tr(lapply(cols, shiny::tags$th))),
    shiny::tags$tbody(lapply(seq_len(nrow(df)), function(i) {
      shiny::tags$tr(lapply(cols, function(cn) {
        shiny::tags$td(as.character(df[[cn]][[i]]))
      }))
    }))
  )
}

cpop_prep_result_tables_ui <- function(ns, tables, others = list()) {
  if (is.null(tables) || length(tables) == 0L) {
    return(shiny::p("Waiting for this run’s output files…"))
  }
  blocks <- lapply(tables, function(tbl) {
    dl <- shiny::downloadButton(
      ns(paste0("dl_prep_", tbl$id)),
      "Download CSV",
      class = "btn btn-sm btn-outline-secondary"
    )
    shiny::div(
      class = "cpop-table-block",
      shiny::div(
        class = "cpop-table-head",
        shiny::tags$b(tbl$title),
        shiny::span(class = "fn", tbl$filename),
        if (isTRUE(tbl$exists)) dl
      ),
      if (!isTRUE(tbl$exists)) {
        shiny::p(class = "cpop-missing", tbl$missing_message)
      } else {
        shiny::tagList(
          if (nzchar(tbl$caption %||% "")) shiny::p(class = "cpop-help", tbl$caption),
          shiny::div(class = "cpop-table-scroll", cpop_html_table(tbl$data))
        )
      }
    )
  })
  extra <- NULL
  if (length(others) > 0L) {
    links <- lapply(seq_along(others), function(i) {
      o <- others[[i]]
      shiny::tagList(
        if (i > 1L) shiny::span(" · "),
        shiny::downloadLink(ns(paste0("dl_other_", o$id)), o$filename)
      )
    })
    extra <- shiny::div(
      class = "cpop-other-outputs",
      shiny::span(class = "lab", "Other outputs: "),
      links
    )
  }
  shiny::tagList(blocks, extra)
}

cpop_path_display <- function(path) {
  if (is.null(path) || !nzchar(as.character(path)[1])) {
    return("—")
  }
  p <- as.character(path)[1]
  nm <- basename(p)
  extra <- ""
  if (file.exists(p)) {
    info <- file.info(p)
    kb <- round(info$size / 1024, 1)
    extra <- sprintf(" · %s KB", kb)
  }
  paste0(nm, extra)
}
