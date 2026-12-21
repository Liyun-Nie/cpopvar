# Report page: choose the finished run behind each question and build the
# summary figure as a job (`ui_reporting_<time>`). Choosing and checking is done
# by the helpers in R/ui_report.R; the figure itself is drawn in the job process.

mod_report_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    cpop_page_header(
      "REP", "Report",
      "One summary figure from your finished runs, following the four questions from variation to hotspot positions.",
      tools = shiny::actionButton(ns("refresh"), "Refresh", class = "btn btn-outline-secondary btn-sm")
    ),
    shiny::p(
      class = "cpop-help",
      "For each question the newest finished run built on the same preprocessing is chosen. ",
      "Change a choice if you want another run. The figure only plots tables the runs already wrote."
    ),
    shiny::uiOutput(ns("sources")),
    shiny::uiOutput(ns("options")),
    shiny::uiOutput(ns("check")),
    shiny::div(class = "cpop-rep-go", shiny::uiOutput(ns("go_button")))
  )
}

mod_report_server <- function(id, start_summary, output_dir = NULL, current_page = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    out_dir <- function() output_dir %||% getOption("cpopvar.output_dir", tempdir())
    src <- cpopvar:::ui_report_sources()
    tick <- shiny::reactiveVal(0L)
    shiny::observeEvent(input$refresh, tick(tick() + 1L), ignoreInit = TRUE)
    if (!is.null(current_page)) {
      shiny::observeEvent(current_page(), {
        if (identical(current_page(), "report")) tick(tick() + 1L)
      }, ignoreInit = TRUE)
    }

    cands <- shiny::reactive({
      tick()
      cpopvar:::ui_safely(
        cpopvar:::ui_report_candidates(out_dir()),
        session, "report_candidates", out_dir()
      ) %||% cpopvar:::ui_report_empty_candidates()
    })
    plan <- shiny::reactive(cpopvar:::ui_report_plan(cands()))
    reference <- shiny::reactive(attr(plan(), "reference_fingerprint"))

    input_id <- function(key) paste0("src_", key)
    selection <- shiny::reactive({
      vals <- vapply(src$key, function(k) as.character(input[[input_id(k)]] %||% "")[1], character(1))
      vals[nzchar(vals)]
    })
    path_of <- function(key) {
      id <- selection()[key]
      if (is.na(id)) {
        return(NA_character_)
      }
      cands()$path[match(id, cands()$id)]
    }
    state_of <- function(key) {
      id <- selection()[key]
      if (is.na(id)) {
        return("missing")
      }
      fp <- cands()$fp[match(id, cands()$id)]
      if (identical(fp, reference())) "ready" else "changed"
    }

    output$sources <- shiny::renderUI({
      cd <- cands()
      pl <- plan()
      if (nrow(cd) == 0L) {
        return(shiny::div(
          class = "cpop-stale",
          cpop_status_label("warn", "No finished runs"),
          " Run preprocessing and all of M01-M05 first; they appear here when they are done. The summary figure needs all five modules."
        ))
      }
      rows <- lapply(seq_len(nrow(src)), function(i) {
        k <- src$key[[i]]
        sub <- cd[cd$key == k, , drop = FALSE]
        ref <- attr(pl, "reference_fingerprint")
        labs <- sprintf(
          "%s  (%s%s)", sub$id, format(sub$started, "%m-%d %H:%M"),
          ifelse(sub$fp == ref, "", ", other preprocessing")
        )
        choices <- c(stats::setNames("", "(none)"), stats::setNames(sub$id, labs))
        shiny::div(
          class = "cpop-rep-row",
          shiny::div(
            class = "cpop-rep-q",
            if (nzchar(src$question[[i]])) shiny::span(class = "cpop-badge", src$question[[i]]),
            shiny::span(class = "cpop-rep-name", paste(k, src$label[[i]]))
          ),
          shiny::selectInput(session$ns(input_id(k)), NULL, choices = choices,
                             selected = if (is.na(pl$selected[[i]])) "" else pl$selected[[i]], width = "100%"),
          shiny::uiOutput(session$ns(paste0("state_", k)), inline = TRUE)
        )
      })
      shiny::div(class = "cpop-rep-table", rows)
    })
    for (k in src$key) {
      local({
        key <- k
        output[[paste0("state_", key)]] <- shiny::renderUI({
          st <- state_of(key)
          switch(
            st,
            ready = cpop_status_label("ok", "Done"),
            changed = cpop_status_label("warn", "Settings changed"),
            cpop_status_label("idle", "Missing")
          )
        })
      })
    }

    m02_opts <- shiny::reactive({
      p <- path_of("M02")
      if (is.na(p)) NULL else cpopvar:::ui_report_m02_options(p)
    })
    highlight_choices <- shiny::reactive({
      cpopvar:::ui_report_highlight_choices(path_of("M03"), path_of("M04"))
    })

    output$options <- shiny::renderUI({
      shiny::req(nrow(cands()) > 0L)
      opts <- m02_opts()
      m02_ui <- if (is.null(opts)) {
        shiny::p(class = "cpop-help", "No M02 run chosen: choose one to set the group-comparison panels.")
      } else if (length(opts$single) == 0L && length(opts$dual) == 0L) {
        shiny::p(class = "cpop-help", "This M02 run has no factor that varies within species, so it adds no panel.")
      } else {
        def <- cpopvar:::ui_report_m02_defaults(opts)
        dual_vals <- vapply(opts$dual, function(p) paste(p, collapse = "|"), character(1))
        dual_labs <- vapply(opts$dual, function(p) paste(p, collapse = " × "), character(1))
        shiny::div(
          class = "cpop-rep-opts",
          if (length(opts$single)) {
            shiny::checkboxGroupInput(
              session$ns("m02_single"), "M02 single-factor panels",
              choices = opts$single, selected = def$single, inline = TRUE
            )
          },
          shiny::radioButtons(
            session$ns("m02_dual"), "M02 dual-factor panel",
            choices = c(stats::setNames(dual_vals, dual_labs), "No dual-factor panel" = "none"),
            selected = if (is.null(def$dual)) "none" else paste(def$dual, collapse = "|"),
            inline = TRUE
          )
        )
      }
      hl <- highlight_choices()
      shiny::tagList(
        m02_ui,
        shiny::div(
          class = "cpop-rep-opts",
          shiny::selectizeInput(
            session$ns("highlight"), "Highlight loci (core-shared in the chosen M03 / M04 runs)",
            choices = hl, selected = NULL, multiple = TRUE, width = "100%",
            options = list(placeholder = if (length(hl)) "none" else "choose an M03 or M04 run first")
          )
        )
      )
    })

    check <- shiny::reactive({
      cpopvar:::ui_report_check(selection(), cands())
    })
    output$check <- shiny::renderUI({
      shiny::req(nrow(cands()) > 0L)
      chk <- check()
      sel <- selection()
      if (!isTRUE(chk$ok)) {
        return(shiny::div(
          class = "cpop-stale",
          cpop_status_label("warn", "Cannot build yet"),
          lapply(chk$problems, function(p) shiny::p(p))
        ))
      }
      shiny::div(
        class = "cpop-rep-check",
        cpop_status_label("ok", sprintf("Ready · %d source run%s", length(sel), if (length(sel) == 1L) "" else "s"))
      )
    })
    output$go_button <- shiny::renderUI({
      ok <- nrow(cands()) > 0L && isTRUE(check()$ok)
      shiny::actionButton(
        session$ns("go"), "Build summary figure", class = "btn btn-primary",
        disabled = !ok
      )
    })

    shiny::observeEvent(input$go, {
      chk <- shiny::isolate(check())
      shiny::req(isTRUE(chk$ok))
      sel <- shiny::isolate(selection())
      opts <- shiny::isolate(m02_opts())
      single <- NULL
      dual <- NULL
      if (!is.null(opts)) {
        if (length(opts$single)) single <- as.character(input$m02_single %||% character())
        d <- as.character(input$m02_dual %||% "")[1]
        if (identical(d, "none")) {
          dual <- FALSE
        } else if (nzchar(d)) {
          dual <- strsplit(d, "|", fixed = TRUE)[[1]]
        }
      }
      options <- list(
        m02_single = single, m02_dual = dual,
        highlight_loci = as.character(input$highlight %||% character()), max_loci = 40L
      )
      cpopvar:::ui_safely(start_summary(sel, options), session, "report_start", out_dir())
    })
  })
}
