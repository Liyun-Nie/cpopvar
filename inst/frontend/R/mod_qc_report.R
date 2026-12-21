mod_qc_report_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    cpop_page_header(
      "QC",
      "Quality check — report",
      shiny::uiOutput(ns("subtitle")),
      tools = shiny::tagList(
        shiny::actionButton(ns("back_inputs"), "← Back to inputs", class = "btn btn-outline-secondary btn-sm"),
        shiny::downloadButton(ns("export_full"), "Export full report (HTML + CSV)", class = "btn btn-primary btn-sm")
      )
    ),
    shiny::uiOutput(ns("headline")),
    cpop_panel(
      title = "2. Summary by check",
      key = TRUE,
      right = "E / W / F / N · F1–F3 ticked by default · F4 / F5 / W2 apply separately",
      shiny::uiOutput(ns("table"))
    ),
    shiny::div(
      class = "cpop-runbar",
      shiny::actionButton(ns("apply_fixes"), "Apply ticked fixes", class = "btn btn-primary"),
      shiny::downloadButton(ns("export_draft"), "Export draft table to edit myself", class = "btn btn-outline-secondary"),
      shiny::actionButton(ns("rerun"), "Re-run check", class = "btn btn-outline-secondary"),
      shiny::actionButton(ns("next_prep"), "Next: Preprocessing →", class = "btn btn-primary", disabled = TRUE)
    )
  )
}

mod_qc_report_server <- function(id, data_mod, navigate, output_dir) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    out_dir <- function() output_dir %||% getOption("cpopvar.output_dir", tempdir())
    report <- shiny::reactiveVal(NULL)
    checking <- shiny::reactiveVal(FALSE)
    apply_flags <- shiny::reactiveVal(list())

    run_check <- function(apply_suggestions = FALSE, confirm_ids = character()) {
      checking(TRUE)
      on.exit(checking(FALSE), add = TRUE)
      st <- data_mod$state()
      files <- st$input_files %||% list()
      user_md <- tryCatch(data_mod$user_main_data(), error = function(e) NULL)
      if (!is.null(user_md) && nzchar(as.character(user_md)[1])) {
        files$main_data <- user_md
      }
      src <- tryCatch(data_mod$input_source(), error = function(e) "merged")
      root <- tryCatch(data_mod$snippy_root(), error = function(e) NULL)
      if (!identical(src, "snippy")) root <- NULL
      res <- shiny::withProgress(message = "Running quality check", value = 0, {
        cpopvar:::ui_run_quality_check(
          files,
          mappings = st$column_mappings %||% list(),
          snippy_root = root,
          apply_suggestions = apply_suggestions,
          confirm_edit_distance = confirm_ids,
          progress = function(value, detail = NULL) {
            shiny::setProgress(value = value, detail = detail %||% "")
          }
        )
      })
      report(res)
      cpopvar:::ui_state_patch(out_dir(), list(qc_ready = isTRUE(res$ready)))
      res
    }

    collect_ticked <- function() {
      r <- report()
      if (is.null(r) || is.null(r$checks) || nrow(r$checks) == 0L) {
        return(list(ids = character(), w2_pair_ids = character()))
      }
      ticked <- which(vapply(seq_len(nrow(r$checks)), function(i) {
        isTRUE(input[[paste0("apply_", i)]])
      }, logical(1)))
      ids <- unique(as.character(r$checks$id[ticked]))
      w2_ids <- character()
      if ("W2" %in% ids && !is.null(r$q7_pairs) && nrow(r$q7_pairs) > 0L) {
        w2_idx <- which(r$checks$id == "W2")
        for (j in seq_along(w2_idx)) {
          row_i <- w2_idx[[j]]
          if (!row_i %in% ticked) next
          if (j > nrow(r$q7_pairs)) next
          p <- r$q7_pairs[j, ]
          w2_ids <- c(w2_ids, paste(p$gene_a, p$gene_b, sep = "|"))
        }
      }
      list(ids = ids, w2_pair_ids = unique(w2_ids))
    }

    materialize_ticked <- function() {
      r <- report()
      shiny::req(!is.null(r))
      ticks <- collect_ticked()
      st <- data_mod$state()
      orig <- tryCatch(data_mod$user_main_data(), error = function(e) NULL)
      orig <- orig %||% r$source_path %||% st$input_files$main_data
      src_raw <- r$source_raw
      if (is.null(src_raw) && !is.null(orig) && nzchar(orig) && file.exists(orig)) {
        src_raw <- cpopvar:::ui_read_csv_character(orig)
      }
      info <- cpopvar:::ui_materialize_qc_corrected_copy(
        src_raw,
        orig,
        out_dir(),
        apply_ids = ticks$ids,
        w2_pair_ids = ticks$w2_pair_ids,
        mappings = st$column_mappings %||% list()
      )
      info$original_main_data <- info$original_path
      if (!is.null(info$copy_path) && nzchar(info$copy_path)) {
        data_mod$set_qc_copy(info)
        cpopvar:::ui_write_qc_log(out_dir(), info$log)
      } else {
        data_mod$clear_qc_copy()
        cpopvar:::ui_write_qc_log(out_dir(), info$log)
      }
      info
    }

    shiny::observeEvent(data_mod$qc_request(), {
      cpopvar:::ui_safely({
        if (isTRUE(data_mod$qc_request() > 0)) {
          navigate("qc")
          run_check()
        }
      }, session, "qc_run", out_dir())
    }, ignoreInit = TRUE)

    shiny::observeEvent(input$rerun, {
      cpopvar:::ui_safely(run_check(), session, "qc_rerun", out_dir())
    })
    shiny::observeEvent(input$back_inputs, navigate("input"))
    shiny::observeEvent(input$next_prep, {
      cpopvar:::ui_safely({
        if (!isTRUE(report()$ready)) {
          return()
        }
        materialize_ticked()
        navigate("prep")
      }, session, "qc_next", out_dir())
    })

    output$subtitle <- shiny::renderUI({
      if (isTRUE(checking())) return("Checking files — this can take a short while on large tables.")
      r <- report()
      if (is.null(r)) return("No check has been run yet.")
      sprintf(
        "Checked · %s species · %s samples · %s variant records",
        r$n_species, r$n_samples, r$n_records
      )
    })

    output$headline <- shiny::renderUI({
      if (isTRUE(checking())) {
        return(shiny::div(
          class = "cpop-panel key",
          shiny::div(class = "ph", "1. Quality check"),
          shiny::div(class = "pb", shiny::p("Running E / W / F / N quality checks. A progress bar is at the top of the window."))
        ))
      }
      r <- report()
      shiny::req(!is.null(r))
      kind <- if (isTRUE(r$ready)) "ok" else "bad"
      n_warn <- as.integer(r$n_warning %||% r$n_review %||% 0L)
      msg <- if (!isTRUE(r$ready)) {
        sprintf("Not ready — %s errors must be fixed in your files before preprocessing.", r$n_error)
      } else if (n_warn > 0L) {
        sprintf("Ready — %s warnings to check (they do not block Next)", n_warn)
      } else {
        "Ready — no errors. You can continue to preprocessing."
      }
      shiny::div(
        class = "cpop-panel key",
        shiny::div(class = "ph", shiny::span(class = paste("cpop-dot", kind)), "1. Quality check"),
        shiny::div(
          class = "pb",
          shiny::p(class = paste("cpop-qc-verdict", kind), cpop_status_label(kind, msg)),
          {
            info <- tryCatch(data_mod$qc_copy(), error = function(e) NULL)
            copy <- as.character(info$copy_path %||% "")[1]
            n_app <- as.integer(info$n_applied %||% 0L)
            if (nzchar(copy) && n_app > 0L) {
              shiny::p(
                class = "cpop-help",
                sprintf(
                  "This analysis uses the corrected copy (%s). The original file was not changed. %s correction(s) were written to qc_log.csv.",
                  copy,
                  n_app
                )
              )
            } else {
              NULL
            }
          },
          # The counts filter the table below in the browser (app.js sets
          # data-qcfilter on the QC page; app.css shows and hides the rows).
          {
            stat <- function(filter, value, label, style = NULL) {
              shiny::tags$button(
                type = "button", class = "cpop-qc-stat", `data-qcset` = filter,
                title = "Click to show only these checks; click again to go back",
                shiny::tags$b(value, style = style), shiny::span(label)
              )
            }
            shiny::div(
              class = "cpop-qc-stats",
              stat("error", r$n_error, "errors — block Next", "color:var(--cpop-bad)"),
              stat("warning", n_warn, "warnings — do not block", "color:#C47B16"),
              stat("fix", r$n_fix %||% r$n_suggest, "fixes — can apply", "color:var(--cpop-warn)"),
              stat("note", r$n_note, "notes"),
              stat("passed", r$n_passed, "passed", "color:var(--cpop-ok)"),
              shiny::tags$button(
                type = "button", class = "cpop-qc-stat cpop-qc-all", `data-qcset` = "all",
                shiny::tags$b(nrow(r$checks)), shiny::span("all checks")
              )
            )
          }
        )
      )
    })

    output$table <- shiny::renderUI({
      if (isTRUE(checking())) return(shiny::p("Checks will appear here when the run finishes."))
      r <- report()
      shiny::req(!is.null(r))
      rows <- lapply(seq_len(nrow(r$checks)), function(i) {
        row <- r$checks[i, ]
        kind <- switch(
          row$status,
          error = "bad", warning = "review", fix = "warn",
          review = "review", suggest = "warn", passed = "ok", "idle"
        )
        lab <- switch(
          row$status,
          error = "Error", warning = "Warning", fix = "Fix",
          review = "Warning", suggest = "Fix", passed = "Passed", note = "Note",
          row$status
        )
        unit <- row$n_unit %||% "items"
        result <- sprintf("%s %s · %s", row$n, unit, row$detail)
        action <- NULL
        can_dl <- row$status %in% c("error", "warning", "note") &&
          row$n > 0 && !identical(row$id, "N3")
        if (isTRUE(can_dl)) {
          action <- shiny::downloadButton(ns(paste0("dl_err_", row$id)), "Download list", class = "btn btn-sm btn-outline-secondary")
        }
        show_apply <- row$id %in% c("F1", "F2", "F3", "F4", "F5", "W2") &&
          (row$n > 0 || row$id %in% c("F1", "F2", "F3"))
        if (isTRUE(show_apply)) {
          def <- row$id %in% c("F1", "F2", "F3") && !isTRUE(row$edit_distance)
          note <- if (row$id %in% c("F4", "F5")) {
            shiny::tags$small("Applies this rule only (F4 and F5 are independent).")
          } else if (identical(row$id, "W2") && isTRUE(row$edit_distance)) {
            shiny::tags$small("Edit-distance pair — confirm this pair only.")
          } else {
            NULL
          }
          box <- shiny::checkboxInput(ns(paste0("apply_", i)), "apply", value = def)
          action <- if (is.null(action)) {
            shiny::tagList(box, note)
          } else {
            shiny::tagList(action, box, note)
          }
        }
        if (is.null(action)) action <- "—"
        status_key <- switch(
          row$status,
          review = "warning", suggest = "fix",
          row$status
        )
        todo <- cpopvar:::ui_qc_advice_for(row$id, row$status)
        shiny::tags$tr(
          `data-status` = status_key,
          shiny::tags$td(cpop_status_label(kind, lab)),
          shiny::tags$td(row$label),
          shiny::tags$td(
            result,
            if (!identical(status_key, "passed") && nzchar(todo)) {
              shiny::div(class = "cpop-qc-todo", shiny::tags$b("What to do: "), todo)
            }
          ),
          shiny::tags$td(action)
        )
      })
      statuses <- vapply(seq_len(nrow(r$checks)), function(i) {
        s <- r$checks$status[[i]]
        switch(s, review = "warning", suggest = "fix", s)
      }, character(1))
      n_passed_rows <- sum(statuses == "passed")
      toggle_rows <- list(
        shiny::tags$tr(
          class = "cpop-qc-toggle cpop-qc-toggle-open",
          shiny::tags$td(
            colspan = 4L,
            shiny::tags$button(
              type = "button", class = "btn btn-sm btn-link", `data-qcset` = "all",
              sprintf("%s passed check%s hidden — show", n_passed_rows, if (n_passed_rows == 1L) "" else "s")
            )
          )
        ),
        shiny::tags$tr(
          class = "cpop-qc-toggle cpop-qc-toggle-close",
          shiny::tags$td(
            colspan = 4L,
            shiny::tags$button(type = "button", class = "btn btn-sm btn-link", `data-qcset` = "issues", "Hide the passed checks")
          )
        )
      )
      # a category with no rows would leave an empty table: say so
      none_rows <- lapply(c("error", "warning", "fix", "note", "passed"), function(k) {
        if (any(statuses == k)) return(NULL)
        shiny::tags$tr(
          class = "cpop-qc-none", `data-none` = k,
          shiny::tags$td(colspan = 4L, sprintf("No %s in this check.", switch(k, error = "errors", warning = "warnings", fix = "fixes", note = "notes", passed = "passed checks")))
        )
      })
      shiny::tags$table(
        class = "table",
        shiny::tags$thead(shiny::tags$tr(
          shiny::tags$th("Status"), shiny::tags$th("Check"), shiny::tags$th("Result"), shiny::tags$th("Action")
        )),
        shiny::tags$tbody(rows, toggle_rows, none_rows)
      )
    })

    shiny::observeEvent(input$apply_fixes, {
      cpopvar:::ui_safely({
        r <- report()
        shiny::req(!is.null(r))
        ticks <- collect_ticked()
        if (length(ticks$ids) == 0L) {
          data_mod$clear_qc_copy()
          cpopvar:::ui_write_qc_log(out_dir(), NULL)
          shiny::showNotification("No fixes ticked — analysis will use the original file.", type = "message")
          return()
        }
        info <- materialize_ticked()
        if (isTRUE((info$n_applied %||% 0L) > 0L)) {
          shiny::showNotification(
            sprintf("Wrote %s correction(s) to a session copy. Original file unchanged.", info$n_applied),
            type = "message"
          )
        } else {
          shiny::showNotification("No ticked fix had a hit — analysis will use the original file.", type = "message")
        }
      }, session, "qc_apply", out_dir())
    })

    output$export_full <- shiny::downloadHandler(
      filename = function() paste0("qc_report_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".zip"),
      contentType = "application/zip",
      content = function(file) {
        r <- report()
        if (is.null(r)) {
          writeLines("Run the quality check first.", file)
          return()
        }
        cpopvar:::ui_qc_write_full_export(r, file)
      }
    )

    output$export_draft <- shiny::downloadHandler(
      filename = function() "qc_draft_variants.csv",
      content = function(file) {
        r <- report()
        utils::write.csv(r$qc$data, file, row.names = FALSE)
      }
    )

    shiny::observe({
      r <- report()
      shiny::updateActionButton(session, "next_prep", disabled = is.null(r) || !isTRUE(r$ready))
    })

    lapply(c("E1", "E2", "W1", "W2", "W3", "W4", "W5", "W6", "W7", "W8", "W9", "W10", "W11", "N1", "N2"), function(eid) {
      local({
        this <- eid
        output[[paste0("dl_err_", this)]] <- shiny::downloadHandler(
          filename = function() paste0("qc_", this, "_rows.csv"),
          content = function(file) {
            r <- report()
            tab <- if (is.null(r)) {
              data.frame(note = "Run the quality check first.", stringsAsFactors = FALSE)
            } else {
              cpopvar:::ui_qc_error_table(r, this)
            }
            utils::write.csv(tab, file, row.names = FALSE)
          }
        )
      })
    })
  })
}
