mod_run_card_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::uiOutput(ns("card"))
}

mod_run_card_server <- function(id, current_job, navigate, output_dir, current_page, job_state = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    out_dir <- function() output_dir %||% getOption("cpopvar.output_dir", tempdir())
    jumped_sid <- shiny::reactiveVal(NULL)
    form_page <- shiny::reactiveVal(NULL)
    show_log <- shiny::reactiveVal(FALSE)

    job <- shiny::reactive(current_job())
    # Shared with the result page: one status source per job.
    if (is.null(job_state)) {
      job_state <- cpop_job_status_source(job, out_dir)
    }
    session_info <- job_state$status

    shiny::observeEvent(job(), {
      j <- job()
      if (!is.null(j$session_id) && nzchar(j$session_id)) {
        form_page(current_page() %||% cpopvar:::ui_page_for_module(j$module))
        jumped_sid(NULL)
        show_log(FALSE)
      }
    }, ignoreNULL = TRUE)

    shiny::observe({
      j <- job()
      shiny::req(!is.null(j$session_id))
      st <- session_info()
      if (is.null(st)) return()
      prog <- cpopvar::ui_parse_task_progress_from_log(st$log_path)
      mode <- cpopvar::ui_module_card_status(st, prog, j$module)
      # Only a job started in this session jumps to its result page when it
      # finishes. A finished job that was merely opened (Recent, a link) is not
      # "fresh"; jumping for it bounced the user back from the page they had
      # just navigated to.
      if (isTRUE(j$fresh) && isTRUE(cpopvar:::ui_should_jump_to_result("card", current_page(), mode, jumped_sid(), j$session_id))) {
        jumped_sid(j$session_id)
        navigate("result", job = j$session_id)
      }
    })

    # "none" | "running" | "failed": the structure of the card. The card is
    # rebuilt only when this changes; progress is pushed into it separately, so
    # the Cancel button is not recreated every second.
    # A reactive() re-notifies its dependents on every upstream change even when
    # its value is the same, so the mode is kept in a reactiveVal, which only
    # invalidates when the value really changes (otherwise the card, and its
    # elapsed-time text, would be rebuilt on every log write).
    mode_now <- shiny::reactiveVal("none")
    shiny::observe({
      j <- job()
      m <- if (is.null(j$session_id) || !nzchar(as.character(j$session_id)[1])) {
        "none"
      } else {
        st <- session_info()
        prog <- if (!is.null(st)) cpopvar::ui_parse_task_progress_from_log(st$log_path) else NULL
        mode <- if (!is.null(st)) cpopvar::ui_module_card_status(st, prog, j$module) else "running"
        if (identical(mode, "done") || identical(mode, "warn")) {
          "none"
        } else if (identical(mode, "failed") || identical(mode, "interrupted")) {
          "failed"
        } else {
          "running"
        }
      }
      if (!identical(m, shiny::isolate(mode_now()))) mode_now(m)
    })
    card_mode <- mode_now

    shiny::observe({
      if (!identical(card_mode(), "running")) {
        return()
      }
      j <- job()
      st <- session_info()
      prog <- if (!is.null(st)) cpopvar::ui_parse_task_progress_from_log(st$log_path) else NULL
      rec <- if (!is.null(st)) cpopvar:::ui_read_run_record(st$path) else list()
      t0 <- suppressWarnings(as.POSIXct(j$started %||% rec$started %||% NA, tz = ""))
      steps <- list(
        list(id = "preprocessing"),
        list(id = "filtering"),
        list(id = "normalization"),
        list(id = j$module)
      )
      single_step <- isTRUE(j$form$skip_preprocess %||% FALSE)
      if (single_step) steps <- list(list(id = j$module))
      n_done <- sum(vapply(steps, function(s) {
        !is.null(prog) && any(prog$task == s$id & prog$event %in% c("complete", "completed", "end", "success"))
      }, logical(1)))
      pct <- max(5L, as.integer(round(100 * n_done / max(1L, length(steps)))))
      session$sendCustomMessage("cpop-progress", list(
        fill = session$ns("pfill"),
        line = session$ns("pline"),
        pct = pct,
        indeterminate = single_step,
        label = sprintf("Running %s", cpopvar:::ui_pretty_tool_name(j$module)),
        started = if (!is.na(t0)) as.numeric(t0) else NULL
      ))
    })

    output$card <- shiny::renderUI({
      j <- shiny::isolate(job())
      mode <- card_mode()
      if (identical(mode, "none")) {
        return(NULL)
      }
      st <- shiny::isolate(session_info())
      rec <- if (!is.null(st)) cpopvar:::ui_read_run_record(st$path) else list()
      if (identical(mode, "failed")) {
        why <- rec$interrupt_reason %||% cpopvar:::ui_fail_reason_from_log(st$log_path)
        why <- cpopvar:::ui_hide_abs_paths(why %||% "Job failed.")
        log_tail <- ""
        if (isTRUE(show_log()) && !is.null(st$log_path) && file.exists(st$log_path)) {
          log_tail <- paste(utils::tail(readLines(st$log_path, warn = FALSE), 40), collapse = "\n")
        }
        return(shiny::div(
          class = "cpop-run-card err",
          shiny::p(class = "cpop-status-bad", "Failed"),
          shiny::p(why),
          if (nzchar(log_tail)) shiny::tags$pre(class = "cpop-log", log_tail),
          shiny::div(
            shiny::actionButton(session$ns("show_log"), "Show log", class = "btn btn-sm btn-outline-secondary"),
            shiny::actionButton(session$ns("back_form"), "Back to form", class = "btn btn-sm btn-primary")
          )
        ))
      }
      shiny::div(
        class = "cpop-run-card",
        shiny::div(class = "cpop-progress", shiny::tags$i(id = session$ns("pfill"), style = "width:5%")),
        shiny::p(
          class = "cpop-run-line",
          shiny::span(id = session$ns("pline"), sprintf("Running %s · elapsed --:--", cpopvar:::ui_pretty_tool_name(j$module)))
        ),
        shiny::actionButton(session$ns("cancel"), "Cancel", class = "btn btn-sm btn-outline-secondary")
      )
    })

    shiny::observeEvent(input$cancel, {
      j <- job()
      st <- tryCatch(session_info(), error = function(e) NULL)
      rec <- if (!is.null(st$path)) cpopvar:::ui_read_run_record(st$path) else list()
      finished <- isTRUE(cpopvar:::ui_session_is_finished(st)) || identical(rec$status, "complete")
      if (isTRUE(finished) && !is.null(st$path)) {
        cpopvar:::ui_clear_interrupt_if_complete(st$path)
        return()
      }
      cpopvar:::ui_kill_running_jobs(out_dir(), "cancel", session_id = j$session_id)
      if (!is.null(st$path)) {
        rec2 <- cpopvar:::ui_read_run_record(st$path)
        if (identical(rec2$status, "complete")) {
          cpopvar:::ui_clear_interrupt_if_complete(st$path)
        } else {
          cpopvar:::ui_write_interrupt_mark(st$path, "Cancelled from the progress card.")
        }
      }
    })
    shiny::observeEvent(input$show_log, show_log(TRUE))
    shiny::observeEvent(input$back_form, {
      j <- job()
      pg <- form_page() %||% cpopvar:::ui_page_for_module(j$module)
      current_job(list())
      navigate(pg, job = j$session_id)
    })
  })
}
