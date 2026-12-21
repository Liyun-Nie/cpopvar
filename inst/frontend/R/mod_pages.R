mod_placeholder_ui <- function(id, code, title, note) {
  ns <- shiny::NS(id)
  shiny::tagList(
    cpop_page_header(code, title, note),
    shiny::p("This page is filled in a later U8a commit."),
    shiny::actionButton(ns("back"), "Back to Home", class = "btn btn-outline-secondary")
  )
}

mod_placeholder_server <- function(id, navigate) {
  shiny::moduleServer(id, function(input, output, session) {
    shiny::observeEvent(input$back, navigate("home"))
  })
}

mod_recent_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    cpop_page_header(
      "RUNS", "Recent results",
      "Every run in this project folder. Tick runs to download them together.",
      tools = shiny::actionButton(ns("refresh"), "Refresh", class = "btn btn-outline-secondary btn-sm")
    ),
    shiny::div(
      class = "cpop-filter-row",
      shiny::radioButtons(
        ns("tool_filter"), NULL, inline = TRUE,
        choices = c("All" = "all", "Preprocessing" = "preprocessing", "M01" = "M01", "M02" = "M02", "M03" = "M03", "M04" = "M04", "M05" = "M05", "Report" = "reporting")
      ),
      shiny::selectInput(ns("status_filter"), "Status", choices = c("Any", "Done", "Completed with warnings", "Failed", "Modified"), selected = "Any", width = "180px")
    ),
    shiny::uiOutput(ns("counts")),
    shiny::div(
      class = "cpop-filter-row",
      shiny::downloadButton(ns("dl_selected"), "Download selected (.zip)", class = "btn btn-primary btn-sm")
    ),
    shiny::uiOutput(ns("table"))
  )
}

mod_recent_server <- function(id, navigate, output_dir = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    out_dir <- function() output_dir %||% getOption("cpopvar.output_dir", tempdir())
    empty_rows <- data.frame(
      session_id = character(), module = character(), tool = character(),
      started = character(), elapsed = character(), status = character(),
      status_kind = character(), settings = character(), key_result = character(),
      fail_reason = character(), stale = logical(),
      path = character(), stringsAsFactors = FALSE
    )
    row_sig <- function(df) {
      if (is.null(df) || nrow(df) == 0L) {
        return("")
      }
      paste(df$session_id, df$status, df$stale, df$key_result, df$settings, sep = "\t", collapse = "\n")
    }
    shown_stable <- shiny::reactiveVal(empty_rows)
    bound_actions <- new.env(parent = emptyenv())

    picked <- shiny::reactive({
      unique(as.character(unlist(input$picked %||% character())))
    })

    refresh_tick <- shiny::reactiveVal(0L)
    shiny::observeEvent(input$refresh, refresh_tick(refresh_tick() + 1L), ignoreInit = TRUE)
    rows <- shiny::reactive({
      refresh_tick()
      cpopvar:::ui_safely({
        cpopvar::ui_recent_run_rows(out_dir())
      }, session, "recent_rows", out_dir()) %||% empty_rows
    })

    shown <- shiny::reactive({
      df <- rows()
      tf <- input$tool_filter %||% "all"
      if (!identical(tf, "all")) {
        want <- cpopvar:::ui_canonical_module(tf)
        df <- df[df$module == want | (identical(tf, "preprocessing") & df$module == "preprocessing"), , drop = FALSE]
      }
      sf <- input$status_filter %||% "Any"
      if (!identical(sf, "Any") && nrow(df) > 0L) {
        df <- df[df$status == sf, , drop = FALSE]
      }
      df
    })
    shiny::observe({
      df <- shown()
      prev <- shown_stable()
      if (identical(row_sig(df), row_sig(prev))) {
        return()
      }
      shown_stable(df)
    })

    output$counts <- shiny::renderUI({
      df <- rows()
      shiny::span(
        class = "cpop-run-counts",
        sprintf("%s runs · %s modified · %s failed", nrow(df), sum(df$status == "Modified"), sum(df$status == "Failed"))
      )
    })
    selected_rows <- shiny::reactive({
      df <- rows()
      ids <- picked()
      df[df$session_id %in% ids, , drop = FALSE]
    })
    output$dl_selected <- shiny::downloadHandler(
      filename = function() {
        sprintf("cpopvar_runs_%s.zip", format(Sys.time(), "%Y%m%d_%H%M%S"))
      },
      content = function(file) {
        hits <- selected_rows()
        if (nrow(hits) == 0L) {
          stop("No runs selected")
        }
        dest <- tempfile("cpopvar_export_")
        res <- cpopvar::ui_build_export_package(out_dir(), hits, dest = dest, zip = TRUE)
        src <- res$zip_path
        if (is.na(src) || !file.exists(src)) {
          stop("Could not build zip")
        }
        file.copy(src, file, overwrite = TRUE)
      }
    )
    output$table <- shiny::renderUI({
      df <- shown_stable()
      sel <- shiny::isolate(picked())
      if (nrow(df) == 0L) {
        return(shiny::p("No runs in this project yet."))
      }
      header <- shiny::tags$tr(
        shiny::tags$th(""),
        shiny::tags$th("Tool"), shiny::tags$th("Job"),
        shiny::tags$th("Started · took"), shiny::tags$th("Status"),
        shiny::tags$th("Settings"), shiny::tags$th("Key result"),
        shiny::tags$th("")
      )
      sid_key <- function(sid) gsub("[^A-Za-z0-9]", "_", sid)
      body <- lapply(seq_len(nrow(df)), function(i) {
        r <- df[i, ]
        sid <- r$session_id
        key <- sid_key(sid)
        st_lab <- cpop_status_label(r$status_kind, r$status)
        extra <- NULL
        if (identical(r$status, "Failed") && nzchar(r$fail_reason)) {
          extra <- shiny::div(class = "cpop-fail-why", r$fail_reason)
        }
        running <- identical(r$status, "Running") || identical(r$status_kind, "running")
        actions <- shiny::div(
          class = "cpop-row-actions",
          if (running) {
            shiny::span("Running")
          } else {
            shiny::actionButton(session$ns(paste0("open_", key)), "Open", class = "btn btn-sm btn-outline-secondary")
          },
          if (identical(r$status, "Failed")) shiny::tagList(
            shiny::actionButton(session$ns(paste0("log_", key)), "Log", class = "btn btn-sm btn-outline-secondary"),
            shiny::actionButton(session$ns(paste0("edit_", key)), "Edit", class = "btn btn-sm btn-outline-secondary")
          ) else if (isTRUE(r$stale)) {
            shiny::actionButton(session$ns(paste0("rerun_", key)), "Re-run", class = "btn btn-sm btn-outline-secondary")
          } else {
            NULL
          }
        )
        ck <- shiny::tags$input(
          type = "checkbox",
          class = "cpop-run-ck",
          `data-session` = sid
        )
        if (sid %in% sel) {
          ck$attribs$checked <- "checked"
        }
        shiny::tags$tr(
          shiny::tags$td(ck),
          shiny::tags$td(r$tool),
          shiny::tags$td(r$session_id),
          shiny::tags$td(paste(r$started, r$elapsed, sep = " · ")),
          shiny::tags$td(st_lab, extra),
          shiny::tags$td(r$settings),
          shiny::tags$td(r$key_result),
          shiny::tags$td(actions)
        )
      })
      shiny::tags$table(
        class = "table cpop-recent",
        `data-picked-input` = session$ns("picked"),
        shiny::tags$thead(header),
        shiny::tags$tbody(body)
      )
    })

    shiny::observe({
      df <- shown_stable()
      sid_key <- function(sid) gsub("[^A-Za-z0-9]", "_", sid)
      lapply(seq_len(nrow(df)), function(i) {
        sid <- df$session_id[[i]]
        key <- sid_key(sid)
        if (isTRUE(bound_actions[[key]])) {
          return()
        }
        bound_actions[[key]] <- TRUE
        local({
          this_sid <- sid
          this_mod <- df$module[[i]]
          this_path <- df$path[[i]]
          shiny::observeEvent(input[[paste0("open_", key)]], {
            navigate("result", job = this_sid)
          }, ignoreInit = TRUE)
          shiny::observeEvent(input[[paste0("log_", key)]], {
            navigate("result", job = this_sid)
          }, ignoreInit = TRUE)
          shiny::observeEvent(input[[paste0("edit_", key)]], {
            cpopvar:::ui_state_patch(out_dir(), list(restore_job = this_sid, restore_module = this_mod))
            navigate(cpopvar:::ui_page_for_module(this_mod), job = this_sid)
          }, ignoreInit = TRUE)
          shiny::observeEvent(input[[paste0("rerun_", key)]], {
            cpopvar:::ui_state_patch(out_dir(), list(restore_job = this_sid, restore_module = this_mod))
            navigate(cpopvar:::ui_page_for_module(this_mod), job = this_sid)
          }, ignoreInit = TRUE)
          invisible(NULL)
        })
      })
    })

  })
}
