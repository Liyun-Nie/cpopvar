mod_snippy_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    shiny::h5("1. Select folder"),
    shiny::textInput(ns("root"), NULL, width = "100%", placeholder = "Snippy output folder", value = getOption("cpopvar.snippy_root", "")),
    shiny::actionButton(ns("browse_root"), "Browse"),
    shiny::h5("2. Check"),
    shiny::actionButton(ns("run_check"), "Check"),
    shiny::verbatimTextOutput(ns("counts"), placeholder = TRUE),
    shiny::checkboxInput(ns("accept_suggestions"), "Accept one-click suggestions", value = FALSE),
    shiny::uiOutput(ns("edit_distance_picks")),
    shiny::checkboxInput(ns("show_must_fix"), "Show must-fix rows", value = TRUE),
    shiny::conditionalPanel(
      condition = sprintf("input['%s']", ns("show_must_fix")),
      shiny::verbatimTextOutput(ns("must_fix_log"))
    ),
    shiny::checkboxInput(ns("show_log"), "Show full QC log", value = FALSE),
    shiny::conditionalPanel(
      condition = sprintf("input['%s']", ns("show_log")),
      shiny::verbatimTextOutput(ns("full_log"))
    ),
    shiny::h5("3. Use"),
    shiny::actionButton(ns("export_draft"), "Export draft"),
    shiny::actionButton(ns("import_corr"), "Import corrections"),
    shiny::actionButton(ns("use_variants"), "Use as Variants")
  )
}

mod_snippy_server <- function(id) {
  shiny::moduleServer(id, function(input, output, session) {
    use_path <- shiny::reactiveVal(NULL)
    qc_result <- shiny::reactiveVal(NULL)
    sample_table <- shiny::reactiveVal(NULL)
    open_browser <- cpop_file_browser_attach(input, output, session)

    shiny::observeEvent(input$browse_root, {
      cpopvar:::ui_safely({
        open_browser(target = "root", current_path = input$root %||% "", directory = TRUE)
      }, session, "snippy_browse", getOption("cpopvar.output_dir", tempdir()))
    })

    shiny::observe({
      cpopvar:::ui_safely({
        root0 <- getOption("cpopvar.snippy_root", "")
        if (nzchar(as.character(root0)[1])) {
          shiny::updateTextInput(session, "root", value = as.character(root0)[1])
        }
      }, session, "snippy_root_opt", getOption("cpopvar.output_dir", tempdir()))
    })

    run_check <- function() {
      root <- input$root
      if (is.null(root) || !nzchar(as.character(root)[1])) {
        return(invisible(NULL))
      }
      samples <- cpopvar::scan_snippy_samples(root)
      sample_table(samples)
      merged <- cpopvar::merge_snippy_tabs(samples)
      ed <- input$edit_distance_ids %||% character()
      qc <- cpopvar::qc_snippy_variants(
        merged$data,
        samples,
        apply_suggestions = isTRUE(input$accept_suggestions),
        confirm_edit_distance = ed
      )
      qc_result(qc)
      invisible(qc)
    }

    shiny::observeEvent(input$run_check, {
      cpopvar:::ui_safely(run_check(), session, "snippy_check", getOption("cpopvar.output_dir", tempdir()))
    })

    auto_checked <- shiny::reactiveVal(FALSE)
    shiny::observeEvent(input$root, {
      cpopvar:::ui_safely({
        if (!isTRUE(getOption("cpopvar.auto_snippy_check", FALSE))) {
          return()
        }
        if (isTRUE(auto_checked())) {
          return()
        }
        if (is.null(input$root) || !nzchar(as.character(input$root)[1])) {
          return()
        }
        auto_checked(TRUE)
        run_check()
      }, session, "snippy_auto_check", getOption("cpopvar.output_dir", tempdir()))
    }, ignoreInit = FALSE)

    shiny::observeEvent(input$accept_suggestions, {
      cpopvar:::ui_safely({
        qc <- qc_result()
        samples <- sample_table()
        if (is.null(qc) || is.null(samples)) {
          return()
        }
        qc_result(cpopvar::qc_snippy_variants(
          qc$data,
          samples,
          apply_suggestions = isTRUE(input$accept_suggestions),
          confirm_edit_distance = input$edit_distance_ids %||% character()
        ))
      }, session, "snippy_accept", getOption("cpopvar.output_dir", tempdir()))
    }, ignoreInit = TRUE)

    output$edit_distance_picks <- shiny::renderUI({
      cpopvar:::ui_safely({
        qc <- qc_result()
        if (is.null(qc) || is.null(qc$q7_pairs) || nrow(qc$q7_pairs) == 0L) {
          return(NULL)
        }
        ed <- qc$q7_pairs[qc$q7_pairs$type == "edit_distance", , drop = FALSE]
        if (nrow(ed) == 0L) {
          return(NULL)
        }
        ids <- paste(ed$gene_a, ed$gene_b, sep = "|")
        labs <- paste(ids, ed$type)
        shiny::checkboxGroupInput(session$ns("edit_distance_ids"), "Edit-distance pairs", choices = stats::setNames(ids, labs))
      }, session, "snippy_edit_distance", getOption("cpopvar.output_dir", tempdir()))
    })

    output$counts <- shiny::renderText({
      cpopvar:::ui_safely({
        qc <- qc_result()
        samples <- sample_table()
        if (is.null(qc)) {
          return("")
        }
        s <- qc$summary
        sprintf(
          "auto-fixed: %s\ngene names to confirm: %s\nmust fix: %s\nsamples: %s\nzero-variant samples: %s",
          s$auto_fixed, s$gene_names_to_confirm, s$must_fix,
          s$n_samples %||% nrow(samples),
          s$n_zero_variant %||% sum(samples$status == "empty_header_only")
        )
      }, session, "snippy_counts", getOption("cpopvar.output_dir", tempdir()))
    })

    output$must_fix_log <- shiny::renderText({
      cpopvar:::ui_safely({
        qc <- qc_result()
        if (is.null(qc) || nrow(qc$log) == 0L) {
          return("")
        }
        mf <- qc$log[qc$log$action == "must_fix", , drop = FALSE]
        if (nrow(mf) == 0L) {
          return("0")
        }
        paste(utils::capture.output(print(mf)), collapse = "\n")
      }, session, "snippy_must_fix", getOption("cpopvar.output_dir", tempdir()))
    })

    output$full_log <- shiny::renderText({
      cpopvar:::ui_safely({
        qc <- qc_result()
        if (is.null(qc)) {
          return("")
        }
        paste(utils::capture.output(print(qc$log)), collapse = "\n")
      }, session, "snippy_full_log", getOption("cpopvar.output_dir", tempdir()))
    })

    shiny::observeEvent(input$export_draft, {
      cpopvar:::ui_safely({
        qc <- qc_result()
        shiny::req(qc)
        open_browser(
          directory = TRUE,
          current_path = input$root %||% "",
          on_select = function(dest) {
            cpopvar::export_snippy_draft(
              qc,
              file.path(dest, "snippy_draft.csv"),
              file.path(dest, "snippy_qc.csv")
            )
          }
        )
        return()
      }, session, "snippy_export", getOption("cpopvar.output_dir", tempdir()))
    })

    shiny::observeEvent(input$import_corr, {
      cpopvar:::ui_safely({
        open_browser(
          directory = FALSE,
          on_select = function(path) {
            imported <- cpopvar::import_snippy_corrections(path)
            qc_result(cpopvar::qc_snippy_variants(imported, sample_table()))
          }
        )
        return()
      }, session, "snippy_import", getOption("cpopvar.output_dir", tempdir()))
    })

    shiny::observeEvent(input$use_variants, {
      cpopvar:::ui_safely({
        qc <- qc_result()
        shiny::req(qc)
        if (!isTRUE(qc$summary$can_use_as_main_data)) {
          shiny::showNotification("Must-fix errors remain.", type = "error")
          return()
        }
        dest <- tempfile(pattern = "snippy_main_", fileext = ".csv")
        cpopvar::export_snippy_draft(qc, dest, tempfile(fileext = ".csv"))
        use_path(dest)
      }, session, "snippy_use_variants", getOption("cpopvar.output_dir", tempdir()))
    })

    list(use_path = use_path, qc = qc_result)
  })
}
