mod_result_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    cpop_page_header(
      shiny::uiOutput(ns("mod_mark"), inline = TRUE),
      shiny::textOutput(ns("title"), inline = TRUE),
      shiny::uiOutput(ns("meta")),
      tools = shiny::tagList(
        shiny::actionButton(ns("edit"), "Edit settings", class = "btn btn-outline-secondary btn-sm"),
        shiny::downloadButton(ns("dl_config"), "Download config", class = "btn btn-outline-secondary btn-sm")
      )
    ),
    shiny::uiOutput(ns("stale_banner")),
    shiny::uiOutput(ns("warn_banner")),
    shiny::uiOutput(ns("fail_box")),
    shiny::uiOutput(ns("summary")),
    shiny::uiOutput(ns("result_tabs")),
    shiny::div(
      class = "cpop-next",
      shiny::uiOutput(ns("next_steps"), inline = TRUE),
      shiny::span(
        class = "cpop-next-right",
        shiny::downloadButton(ns("dl_zip"), "Download (.zip)", class = "btn btn-outline-secondary btn-sm")
      )
    )
  )
}

mod_job_server <- function(id, kind, current_job, navigate, output_dir, current_page = NULL, job_state = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    out_dir <- function() output_dir %||% getOption("cpopvar.output_dir", tempdir())
    job <- shiny::reactive(current_job())
    fig_pick <- shiny::reactiveVal(1L)
    view_pick <- shiny::reactiveVal(1L)
    tbl_pick <- shiny::reactiveVal(1L)

    # One status source per job, shared with the run card (see mod_job_status.R);
    # it stops polling once the job is finished and its files have settled.
    if (is.null(job_state)) {
      job_state <- cpop_job_status_source(job, out_dir)
    }
    session_info <- job_state$status
    plot_sig <- job_state$plot_sig
    sess_path <- shiny::reactive({
      st <- session_info()
      if (is.null(st)) NULL else st$path
    })
    is_finished <- shiny::reactive(isTRUE(cpopvar:::ui_session_is_finished(session_info())))

    pretty_mod <- function(mod) cpopvar:::ui_pretty_tool_name(mod)

    output$title <- shiny::renderText({
      j <- job()
      pretty_mod(j$module)
    })
    output$meta <- shiny::renderUI({
      j <- job()
      st <- tryCatch(session_info(), error = function(e) NULL)
      rec <- if (!is.null(st)) cpopvar:::ui_read_run_record(st$path) else list()
      t0 <- suppressWarnings(as.POSIXct(j$started %||% rec$started %||% NA, tz = ""))
      if (is.na(t0) && !is.null(j$session_id)) {
        t0 <- cpopvar:::ui_session_start_time(list(path = st$path %||% "", session_id = j$session_id))
      }
      t1 <- Sys.time()
      finished <- FALSE
      if (!is.null(st$end_time) && !is.na(st$end_time)) {
        te <- suppressWarnings(as.POSIXct(st$end_time, tz = ""))
        if (!is.na(te)) {
          t1 <- te
          finished <- TRUE
        }
      }
      sec <- if (!is.na(t0)) as.integer(difftime(t1, t0, units = "secs")) else NA_integer_
      elapsed <- cpopvar:::ui_format_elapsed(sec)
      settings_line <- if (!is.null(st$config)) cpopvar::ui_run_settings_line(st$config, j$module) else ""
      prog <- if (!is.null(st)) cpopvar::ui_parse_task_progress_from_log(st$log_path) else NULL
      mode <- if (!is.null(st)) cpopvar::ui_module_card_status(st, prog, j$module) else "running"
      pre_id <- rec$pre_session_id %||% NULL
      if (is.null(pre_id) && !is.null(st)) {
        cfg <- tryCatch(cpopvar:::ui_session_config(st$path), error = function(e) NULL)
        pre_id <- cfg$session_info$pre_session_id %||% NULL
      }
      status_txt <- switch(
        as.character(mode),
        warn = "Completed with warnings",
        failed = "Failed",
        done = "Completed",
        running = "Running",
        "Completed"
      )
      status_cls <- switch(
        as.character(mode),
        warn = "cpop-status-warn",
        failed = "cpop-status-bad",
        done = "cpop-status-ok",
        "cpop-job-meta"
      )
      time_bit <- if (finished && !is.na(t1)) {
        cpopvar:::ui_join_dot_bits(sprintf("finished %s", format(t1, "%H:%M")), elapsed)
      } else if (!is.na(t0)) {
        cpopvar:::ui_join_dot_bits(format(t0, "%Y-%m-%d %H:%M"), elapsed)
      } else {
        elapsed
      }
      bits <- c(
        status_txt,
        if (!is.null(pre_id) && nzchar(as.character(pre_id)[1])) sprintf("from preprocessing %s", pre_id),
        time_bit,
        settings_line
      )
      shiny::span(
        class = paste("cpop-job-meta", status_cls),
        cpopvar:::ui_join_dot_bits(bits)
      )
    })
    output$fail_box <- shiny::renderUI({
      j <- job()
      st <- session_info()
      if (is.null(st)) return(NULL)
      prog <- cpopvar::ui_parse_task_progress_from_log(st$log_path)
      mode <- cpopvar::ui_module_card_status(st, prog, j$module)
      rec <- cpopvar:::ui_read_run_record(st$path)
      interrupted <- identical(st$status, "interrupted") || identical(rec$status, "interrupted")
      if (identical(mode, "warn") || (!identical(mode, "failed") && !interrupted)) return(NULL)
      why <- rec$interrupt_reason %||% cpopvar:::ui_fail_reason_from_log(st$log_path)
      why <- cpopvar:::ui_hide_abs_paths(why %||% "")
      fail_task <- {
        if (!is.null(prog) && nrow(prog) > 0L && any(prog$event %in% c("failed", "error"))) {
          prog$task[prog$event %in% c("failed", "error")][[1]]
        } else {
          j$module
        }
      }
      shiny::div(
        class = "cpop-fail",
        shiny::p(cpop_status_label("bad", "If a job fails")),
        shiny::p(sprintf(
          "“%s failed at step %s: %s”",
          pretty_mod(j$module), fail_task, why
        )),
        shiny::actionButton(session$ns("back_form"), "Back to form (settings kept)", class = "btn btn-primary"),
        shiny::actionButton(session$ns("show_log"), "Show full log", class = "btn btn-outline-secondary")
      )
    })
    shiny::observeEvent(input$back_form, {
      j <- job()
      navigate(cpopvar:::ui_page_for_module(j$module), job = j$session_id)
    })
    shiny::observeEvent(input$show_log, {
      shiny::updateTabsetPanel(session, "tabs", selected = "Log")
    })

    output$code <- shiny::renderText(cpopvar:::ui_module_short_id(job()$module))
    output$mod_mark <- shiny::renderUI({
      mod <- cpopvar:::ui_canonical_module(job()$module)
      svg <- switch(
        mod,
        M01_distribution = cpop_svg_home_m01(),
        M02_comparative = cpop_svg_home_m02(),
        M03_hotspot = cpop_svg_home_hot(),
        M04_igs_hotspot = cpop_svg_home_hot(),
        M05_hotspot_ideogram = cpop_svg_home_m05(),
        NULL
      )
      if (is.null(svg)) {
        return(shiny::span(class = "cpop-badge", cpopvar:::ui_module_short_id(mod)))
      }
      shiny::HTML(svg)
    })
    output$warn_banner <- shiny::renderUI({
      st <- tryCatch(session_info(), error = function(e) NULL)
      j <- job()
      if (is.null(st)) return(NULL)
      prog <- cpopvar::ui_parse_task_progress_from_log(st$log_path)
      mode <- cpopvar::ui_module_card_status(st, prog, j$module)
      if (!identical(mode, "warn")) return(NULL)
      errs <- cpopvar:::ui_log_error_lines(st$log_path)
      gaps <- st$artifact_gaps %||% list()
      extra <- character()
      if (length(gaps$missing)) extra <- c(extra, paste("Missing figures:", paste(gaps$missing, collapse = ", ")))
      if (length(gaps$not_produced)) extra <- c(extra, paste("Not produced for this data:", paste(gaps$not_produced, collapse = ", ")))
      shiny::div(
        class = "cpop-stale",
        cpop_status_label("warn", "Completed with warnings"),
        shiny::tags$pre(paste(c(errs, extra), collapse = "\n"))
      )
    })
    output$stale_banner <- shiny::renderUI({
      st <- session_info()
      if (is.null(st)) return(NULL)
      fp <- cpopvar:::ui_current_project_fingerprint(out_dir())
      if (!isTRUE(cpopvar::ui_session_is_stale(st$path, fp))) return(NULL)
      shiny::div(
        class = "cpop-stale",
        cpop_status_label("warn", "Modified"),
        " Preprocessing settings or input files changed after this run. Numbers no longer match the current project.",
        shiny::actionButton(session$ns("rerun"), "Re-run", class = "btn btn-sm btn-primary")
      )
    })
    output$summary <- shiny::renderUI({
      j <- job()
      if (!identical(cpopvar:::ui_canonical_module(j$module), "preprocessing")) {
        return(NULL)
      }
      st <- session_info()
      shiny::req(!is.null(st))
      kn <- tryCatch(cpopvar::ui_read_key_numbers(st$path, j$module), error = function(e) NULL)
      if (is.null(kn) || nrow(kn) == 0L) return(NULL)
      keep <- is.finite(kn$value) | (!is.na(kn$display) & nzchar(kn$display) & kn$display != kn$id & kn$display != kn$label)
      kn <- kn[keep, , drop = FALSE]
      if (nrow(kn) == 0L) return(NULL)
      shiny::div(class = "cpop-sumg", lapply(seq_len(min(4, nrow(kn))), function(i) {
        shiny::div(shiny::tags$b(kn$display[[i]] %||% kn$value[[i]]), shiny::span(kn$label[[i]] %||% kn$id[[i]]))
      }))
    })
    output$result_tabs <- shiny::renderUI({
      j <- job()
      is_prep <- identical(cpopvar:::ui_canonical_module(j$module), "preprocessing")
      tabs <- list()
      if (!isTRUE(is_prep)) {
        tabs <- c(tabs, list(shiny::tabPanel("Figures", shiny::uiOutput(session$ns("figures")))))
      }
      tabs <- c(tabs, list(
        shiny::tabPanel("Tables", shiny::uiOutput(session$ns("tables"))),
        shiny::tabPanel("Settings used", shiny::verbatimTextOutput(session$ns("settings"))),
        shiny::tabPanel("Log", shiny::verbatimTextOutput(session$ns("log")))
      ))
      sel <- if (isTRUE(is_prep)) "Tables" else "Figures"
      do.call(shiny::tabsetPanel, c(list(id = session$ns("tabs"), selected = sel), tabs))
    })
    shiny::outputOptions(output, "result_tabs", suspendWhenHidden = FALSE)
    shiny::observeEvent(input$open_log_tab, {
      shiny::updateTabsetPanel(session, "tabs", selected = "Log")
    })
    result_copies <- shiny::reactive({
      sp <- sess_path()
      j <- job()
      shiny::req(!is.null(sp), !is.null(j$module))
      plot_sig()
      copies <- tryCatch(cpopvar::ui_ensure_display_copies(sp, j$module), error = function(e) list())
      if (length(copies) == 0L) {
        arts <- cpopvar::ui_list_module_artifacts(sp, j$module)
        pngs <- arts[arts$kind == "png", , drop = FALSE]
        copies <- lapply(seq_len(nrow(pngs)), function(i) {
          list(display = pngs$path[[i]], kind = "png", name = pngs$name[[i]])
        })
      }
      cpopvar:::ui_catalog_order_copies(j$module, copies)
    })
    result_groups <- shiny::reactive({
      j <- job()
      shiny::req(!is.null(j$module))
      copies <- tryCatch(result_copies(), error = function(e) list())
      cpopvar:::ui_catalog_view_groups(j$module, copies)
    })
    result_tables <- shiny::reactive({
      sp <- sess_path()
      j <- job()
      shiny::req(!is.null(sp), !is.null(j$module))
      plot_sig()
      arts <- cpopvar::ui_list_module_artifacts(sp, j$module)
      csvs <- arts[arts$kind %in% c("csv", "txt"), , drop = FALSE]
      cpopvar:::ui_catalog_order_tables(j$module, csvs)
    })
    shiny::observeEvent(job()$session_id, {
      fig_pick(1L)
      view_pick(1L)
      tbl_pick(1L)
    }, ignoreNULL = TRUE)
    shiny::observeEvent(input$fig_nav, {
      groups <- tryCatch(result_groups(), error = function(e) list())
      n <- length(groups)
      if (n < 1L) return()
      val <- input$fig_nav
      if (is.list(val) && !is.null(val$idx)) val <- val$idx
      if (identical(as.character(val)[1], "prev")) {
        i <- max(1L, as.integer(fig_pick()) - 1L)
        fig_pick(i)
        view_pick(groups[[i]]$default_idx %||% 1L)
        return()
      }
      if (identical(as.character(val)[1], "next")) {
        i <- min(n, as.integer(fig_pick()) + 1L)
        fig_pick(i)
        view_pick(groups[[i]]$default_idx %||% 1L)
        return()
      }
      idx <- suppressWarnings(as.integer(val)[1])
      if (!is.na(idx) && idx >= 1L && idx <= n) {
        fig_pick(idx)
        view_pick(groups[[idx]]$default_idx %||% 1L)
      }
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$view_nav, {
      groups <- tryCatch(result_groups(), error = function(e) list())
      g_idx <- as.integer(fig_pick())
      if (g_idx < 1L || g_idx > length(groups)) return()
      views <- groups[[g_idx]]$views %||% list()
      idx <- suppressWarnings(as.integer(input$view_nav)[1])
      if (is.na(idx) || idx < 1L || idx > length(views)) return()
      if (isTRUE(views[[idx]]$missing)) return()
      view_pick(idx)
    }, ignoreInit = TRUE)
    shiny::observeEvent(input$tbl_nav, {
      tabs <- tryCatch(result_tables(), error = function(e) list())
      n <- length(tabs)
      if (n < 1L) return()
      idx <- suppressWarnings(as.integer(input$tbl_nav)[1])
      if (!is.na(idx) && idx >= 1L && idx <= n) {
        tbl_pick(idx)
      }
    }, ignoreInit = TRUE)
    cur_view <- shiny::reactive({
      groups <- tryCatch(result_groups(), error = function(e) list())
      shiny::req(length(groups) > 0L)
      idx <- suppressWarnings(as.integer(fig_pick()))
      if (is.na(idx) || idx < 1L || idx > length(groups)) idx <- 1L
      grp <- groups[[idx]]
      n_views <- length(grp$views)
      v_idx <- suppressWarnings(as.integer(view_pick()))
      if (is.na(v_idx) || v_idx < 1L || v_idx > n_views || isTRUE(grp$views[[v_idx]]$missing)) {
        v_idx <- grp$default_idx %||% 1L
      }
      cur <- grp$views[[v_idx]]
      list(
        idx = idx, grp = grp, n_views = n_views, v_idx = v_idx, cur = cur, main = cur$copy,
        disp = grp$display_code %||% cur$display_code %||% cur$code %||% ""
      )
    })
    # Folder served to the browser for a file (PNG, PDF), registered once per folder.
    res_url <- function(path) {
      key <- paste0("cpop_res_", gsub("[^A-Za-z0-9]", "_", dirname(path)))
      shiny::addResourcePath(key, dirname(path))
      utils::URLencode(paste0(key, "/", basename(path)))
    }
    pdf_only_figures <- shiny::reactive({
      sp <- sess_path()
      plot_sig()
      shiny::req(!is.null(sp))
      cpopvar:::ui_pdf_only_figures(sp, job()$module)
    })
    pdf_links <- function(paths, max_n = 12L) {
      if (length(paths) == 0L) return(NULL)
      shown <- utils::head(paths, max_n)
      shiny::tagList(lapply(seq_along(shown), function(i) {
        shiny::tagList(
          if (i > 1L) ", ",
          shiny::tags$a(href = res_url(shown[[i]]), target = "_blank", rel = "noopener", basename(shown[[i]]))
        )
      }), if (length(paths) > max_n) sprintf(" and %d more", length(paths) - max_n))
    }
    output$figures <- shiny::renderUI({
      sp <- sess_path()
      j <- job()
      shiny::req(!is.null(sp))
      if (identical(cpopvar:::ui_canonical_module(j$module), "preprocessing")) {
        return(shiny::p("Preprocessing does not produce figures. Species counts are under Tables."))
      }
      view_groups <- tryCatch(result_groups(), error = function(e) list())
      pdf_only <- tryCatch(pdf_only_figures(), error = function(e) character())
      if (length(view_groups) == 0L) {
        if (!is_finished()) {
          return(shiny::tagList(
            shiny::p("Running — figures appear when the run finishes."),
            shiny::actionLink(session$ns("open_log_tab"), "Open the Log tab")
          ))
        }
        if (length(pdf_only) > 0L) {
          return(shiny::tagList(
            shiny::p(
              class = "cpop-help",
              "This run wrote its figures as PDF only (no PNG preview). Open them here or in the .zip download: ",
              pdf_links(pdf_only)
            )
          ))
        }
        return(shiny::p("This run has no figures. Check the Log tab for the reason."))
      }
      idx0 <- shiny::isolate(suppressWarnings(as.integer(fig_pick())))
      if (is.na(idx0) || idx0 < 1L || idx0 > length(view_groups)) idx0 <- 1L
      rail_items <- lapply(seq_along(view_groups), function(i) {
        g <- view_groups[[i]]
        present <- Filter(function(v) !isTRUE(v$missing) && !is.null(v$copy), g$views)
        thumb_copy <- if (length(present)) present[[1]]$copy else NULL
        list(
          name = g$id,
          code = g$display_code %||% g$core_code,
          title = g$title,
          section_id = g$section_id,
          section_title = g$section_title,
          display = thumb_copy$display,
          thumb = thumb_copy$thumb,
          group_idx = i
        )
      })
      groups <- cpopvar:::ui_catalog_group(rail_items)
      thumb_src <- function(item) {
        thumb <- item$thumb %||% item$display
        if (is.null(thumb) || !nzchar(as.character(thumb)[1]) || !file.exists(thumb)) {
          return("")
        }
        res_url(thumb)
      }
      shiny::tagList(
        if (length(pdf_only) > 0L) {
          shiny::p(
            class = "cpop-help",
            sprintf("%d figure(s) have no PNG preview and exist as PDF only: ", length(pdf_only)),
            pdf_links(pdf_only)
          )
        },
        shiny::div(
          class = "cpop-slide",
          `data-slide` = "figures",
          `data-fig-input` = session$ns("fig_nav"),
          `data-view-input` = session$ns("view_nav"),
          `data-tbl-input` = session$ns("tbl_nav"),
          `data-tabs-input` = session$ns("tabs"),
          shiny::div(
            class = "cpop-slide-rail",
            lapply(groups, function(g) {
              shiny::tagList(
                shiny::div(class = "cpop-slide-group", g$title),
                lapply(g$items, function(item) {
                  i <- item$group_idx
                  ts <- thumb_src(item)
                  shiny::tags$button(
                    type = "button",
                    class = paste("cpop-slide-thumb", if (identical(i, idx0)) "on" else ""),
                    `data-fig-idx` = i,
                    if (nzchar(ts)) shiny::tags$img(src = ts, alt = item$title, loading = "lazy", decoding = "async") else NULL,
                    shiny::div(class = "cpop-slide-thumb-code", item$code %||% ""),
                    shiny::div(class = "cpop-slide-thumb-title", item$title %||% item$name)
                  )
                })
              )
            })
          ),
          shiny::div(
            class = "cpop-slide-stage",
            shiny::uiOutput(session$ns("fig_head")),
            shiny::div(
              class = "cpop-canvas-tools",
              shiny::tags$button(type = "button", class = "btn btn-sm btn-outline-secondary", `data-fig-step` = "prev", "Previous"),
              shiny::tags$button(type = "button", class = "btn btn-sm btn-outline-secondary", `data-fig-step` = "next", "Next"),
              shiny::tags$button(type = "button", class = "btn btn-sm btn-outline-secondary", `data-canvas-act` = "in", "+"),
              shiny::tags$button(type = "button", class = "btn btn-sm btn-outline-secondary", `data-canvas-act` = "out", "−"),
              shiny::tags$button(type = "button", class = "btn btn-sm btn-outline-secondary", `data-canvas-act` = "reset", "Reset"),
              shiny::tags$button(type = "button", class = "btn btn-sm btn-outline-secondary", `data-canvas-act` = "full", "Full screen")
            ),
            shiny::uiOutput(session$ns("fig_tail"))
          )
        )
      )
    })
    shiny::outputOptions(output, "figures", suspendWhenHidden = FALSE)
    # Switching figure or view re-renders only the stage below; the thumbnail
    # rail and the tool buttons stay, and the rail just moves its highlight.
    shiny::observeEvent(fig_pick(), {
      session$sendCustomMessage("cpop-fig-on", list(root = session$ns("figures"), idx = as.integer(fig_pick())))
    }, ignoreInit = TRUE)
    output$fig_head <- shiny::renderUI({
      cv <- cur_view()
      sp <- sess_path()
      j <- job()
      shiny::req(!is.null(sp))
      grp <- cv$grp
      cur <- cv$cur
      main <- cv$main
      key <- paste0("cpop_disp_", gsub("[^A-Za-z0-9]", "_", paste(j$session_id %||% "job", cv$idx, cv$v_idx, sep = "_")))
      shiny::addResourcePath(key, dirname(main$display))
      src <- paste0(key, "/", basename(main$display))
      media <- if (identical(main$kind, "svg")) {
        shiny::tags$object(data = src, type = "image/svg+xml", class = "cpop-canvas-media")
      } else {
        shiny::tags$img(src = src, alt = cur$title %||% main$name, class = "cpop-canvas-media", decoding = "async")
      }
      switcher <- if (cv$n_views > 1L) {
        shiny::div(
          class = "cpop-view-switch",
          lapply(seq_along(grp$views), function(vi) {
            v <- grp$views[[vi]]
            missing <- isTRUE(v$missing)
            shiny::tags$button(
              type = "button",
              class = paste(
                "cpop-view-btn",
                if (identical(vi, cv$v_idx)) "on" else "",
                if (missing) "missing" else ""
              ),
              disabled = if (missing) NA else NULL,
              `data-view-idx` = vi,
              v$view_label %||% v$title
            )
          })
        )
      } else {
        NULL
      }
      q_slot <- grp$question %||% ""
      q_sec <- grp$section_question %||% ""
      cfg <- tryCatch(cpopvar:::ui_session_config(sp), error = function(e) list())
      note <- cpopvar:::ui_legend_note_text(j$module, sp, main$name)
      cap_txt <- cur$caption %||% ""
      rd_spec <- cur$run_details %||% grp$run_details %||% list()
      rd_lines <- cpopvar:::ui_run_details_text(rd_spec, sp, cfg)
      legend <- shiny::div(
        class = "cpop-legend-panel cpop-points-card",
        if (nzchar(note)) lapply(strsplit(note, "\n", fixed = TRUE)[[1]], function(ln) shiny::p(class = "cpop-legend-note", ln)),
        if (nzchar(cap_txt)) shiny::p(class = "cpop-legend-caption", cap_txt),
        if (length(rd_lines)) shiny::tagList(
          shiny::p(class = "cpop-run-details-h", "Run details"),
          shiny::tags$ul(class = "cpop-run-details", lapply(rd_lines, function(ln) shiny::tags$li(ln)))
        )
      )
      pdf_path <- sub("\\.png$", ".pdf", main$src %||% "", ignore.case = TRUE)
      pdf_link <- if (identical(main$kind, "png") && nzchar(pdf_path) && file.exists(pdf_path)) {
        shiny::tags$a(
          class = "btn btn-sm btn-outline-secondary cpop-open-pdf",
          href = res_url(pdf_path), target = "_blank", rel = "noopener", "Open PDF"
        )
      }
      shiny::tagList(
        if (nzchar(q_sec)) shiny::p(class = "cpop-section-q", q_sec),
        shiny::div(
          class = "cpop-slide-meta",
          shiny::tags$b(paste0(cv$disp, ". ", cur$title %||% tools::file_path_sans_ext(main$name))),
          if (nzchar(q_slot)) shiny::p(q_slot) else NULL,
          pdf_link
        ),
        switcher,
        shiny::div(
          class = "cpop-slot-grid",
          shiny::div(
            class = "cpop-canvas-wrap",
            shiny::div(class = "cpop-canvas", `data-canvas` = "1", media)
          ),
          legend
        )
      )
    })
    output$fig_tail <- shiny::renderUI({
      cv <- cur_view()
      sp <- sess_path()
      j <- job()
      shiny::req(!is.null(sp))
      grp <- cv$grp
      main <- cv$main
      disp <- cv$disp
      cfg <- tryCatch(cpopvar:::ui_session_config(sp), error = function(e) list())
      fts <- grp$result_tables %||% grp$figure_tables %||% list()
      fig_tables_ui <- NULL
      if (length(fts) > 0L) {
        fig_tables_ui <- lapply(seq_along(fts), function(ti) {
          spec <- fts[[ti]]
          stem <- cpopvar:::ui_catalog_stem(spec$file %||% "")
          path <- cpopvar:::ui_m02_find_csv(sp, stem)
          n <- cpopvar:::ui_table_number(j$module, sp, stem)
          heading <- cpopvar:::ui_figure_table_heading(disp, if (is.na(n)) ti else n, spec, j$module, sp)
          if (!nzchar(path) || !file.exists(path)) {
            return(NULL)
          }
          raw <- tryCatch(utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
          if (identical(stem, "M02_test_results") && !is.null(raw) && "analysis_id" %in% names(raw)) {
            aid <- cpopvar:::ui_m02_analysis_id_from_plot(main$name)
            png <- paste0(cpopvar:::ui_catalog_stem(main$name), ".png")
            raw <- raw[as.character(raw$analysis_id) == aid | as.character(raw$plot_file) == png, , drop = FALSE]
          }
          prep <- cpopvar:::ui_prepare_figure_table(raw, spec, config = cfg)
          df <- prep$data
          if (is.null(df) || nrow(df) == 0L) {
            return(NULL)
          }
          shiny::div(
            class = "cpop-fig-table",
            id = paste0("tbl-", gsub("[^A-Za-z0-9]", "", stem)),
            shiny::tags$b(heading),
            shiny::p(class = "cpop-tbl-file", paste0(stem, ".csv")),
            shiny::tags$table(
              class = "cpop-tbl-preview",
              shiny::tags$thead(shiny::tags$tr(lapply(names(df), function(nm) shiny::tags$th(nm)))),
              shiny::tags$tbody(lapply(seq_len(nrow(df)), function(r) {
                shiny::tags$tr(lapply(df[r, , drop = FALSE], function(cell) shiny::tags$td(as.character(cell)[1])))
              }))
            ),
            if (isTRUE(prep$truncated)) {
              shiny::p(
                class = "cpop-help",
                sprintf("showing %s of %s rows ", nrow(df), prep$n_total),
                shiny::tags$a(
                  href = "#",
                  `data-tbl-idx` = if (is.na(n)) ti else n,
                  `data-tbl-input` = session$ns("tbl_nav"),
                  `data-tabs-input` = session$ns("tabs"),
                  "full CSV"
                )
              )
            }
          )
        })
      }
      posthoc_ui <- NULL
      if (identical(cpopvar:::ui_canonical_module(j$module), "M02_comparative")) {
        info <- tryCatch(cpopvar:::ui_m02_card_for_plot(sp, main$name), error = function(e) NULL)
        if (!is.null(info) && isTRUE(info$ok)) {
          view <- cpopvar:::ui_m02_posthoc_for_card(info$posthoc)
          disp_groups <- cpopvar:::ui_m02_drop_two_level_posthoc_groups(view$groups %||% list(), info$rows)
          p_head <- if (grepl("_dual_", main$name)) "p (BH)" else "p (adj.)"
          blocks <- lapply(disp_groups, function(g) {
            ph <- g$rows
            if (is.null(ph) || nrow(ph) == 0L) return(NULL)
            cf <- as.character(g$compared_factor %||% "")[1]
            h1 <- if (nzchar(cf)) sprintf("%s: level 1", cf) else "level 1"
            shiny::tagList(
              shiny::p(class = "cpop-posthoc-group", g$title %||% ""),
              shiny::tags$table(
                class = "cpop-posthoc",
                shiny::tags$thead(shiny::tags$tr(lapply(c(h1, "level 2", p_head, "Sig."), function(nm) shiny::tags$th(nm)))),
                shiny::tags$tbody(lapply(seq_len(nrow(ph)), function(r) {
                  sig <- isTRUE(ph$significant[[r]]) || identical(as.character(ph$significant[[r]]), "TRUE")
                  l1 <- if ("level1" %in% names(ph) && !is.na(ph$level1[[r]])) ph$level1[[r]] else ph$group1[[r]]
                  l2 <- if ("level2" %in% names(ph) && !is.na(ph$level2[[r]])) ph$level2[[r]] else ph$group2[[r]]
                  shiny::tags$tr(
                    class = if (sig) "sig" else "",
                    shiny::tags$td(as.character(l1)),
                    shiny::tags$td(as.character(l2)),
                    shiny::tags$td(cpopvar:::ui_format_pvalue(ph$p_adj[[r]])),
                    shiny::tags$td(cpopvar:::p_to_stars(ph$p_adj[[r]], alpha = 0.05, nonsignificant = ""))
                  )
                }))
              )
            )
          })
          if (length(Filter(Negate(is.null), blocks))) {
            blocks <- c(blocks, list(shiny::p(
              class = "cpop-help",
              sprintf("Sig.: * %s < 0.05, ** < 0.01, *** < 0.001", p_head)
            )))
          }
          posthoc_ui <- shiny::div(class = "cpop-fig-table", blocks)
        }
      }
      data_links <- cpopvar:::ui_data_table_links(grp$data_tables %||% character(), j$module, sp)
      data_row <- if (length(data_links)) {
        shiny::p(
          class = "cpop-data-row",
          "Data: ",
          lapply(seq_along(data_links), function(i) {
            shiny::tagList(
              if (i > 1L) ", ",
              shiny::tags$a(
                href = "#",
                `data-tbl-idx` = data_links[[i]]$n,
                `data-tbl-input` = session$ns("tbl_nav"),
                `data-tabs-input` = session$ns("tabs"),
                data_links[[i]]$label
              )
            )
          })
        )
      } else {
        NULL
      }
      shiny::tagList(fig_tables_ui, posthoc_ui, data_row)
    })
    shiny::outputOptions(output, "fig_head", suspendWhenHidden = FALSE)
    shiny::outputOptions(output, "fig_tail", suspendWhenHidden = FALSE)
    output$tables <- shiny::renderUI({
      st <- tryCatch(session_info(), error = function(e) NULL)
      j <- job()
      if (is.null(st) || is.null(st$path)) {
        return(shiny::p("Waiting for this run’s output files…"))
      }
      if (identical(cpopvar:::ui_canonical_module(j$module), "preprocessing")) {
        nmax <- 200L
        tbls <- cpopvar:::ui_prep_result_tables(st$path, preview_rows = nmax)
        others <- cpopvar:::ui_prep_other_outputs(st$path)
        return(cpop_prep_result_tables_ui(session$ns, tbls, others))
      }
      tabs <- tryCatch(result_tables(), error = function(e) list())
      if (length(tabs) == 0L) return(shiny::p("No tables."))
      idx <- as.integer(tbl_pick())
      if (idx < 1L || idx > length(tabs)) idx <- 1L
      one <- tabs[[idx]]
      nmax <- 200L
      prev <- cpopvar:::ui_preview_csv_head(one$path, nmax)
      groups <- cpopvar:::ui_catalog_group(tabs)
      head_html <- if (!isTRUE(prev$ok) || is.null(prev$data)) {
        shiny::p(prev$error %||% "Could not preview this table.")
      } else {
        df <- cpopvar:::ui_format_table_display(prev$data)
        shiny::div(
          class = "cpop-tbl-preview-wrap",
          shiny::tags$table(
            class = "cpop-tbl-preview",
            shiny::tags$thead(shiny::tags$tr(lapply(names(df), function(nm) shiny::tags$th(nm)))),
            shiny::tags$tbody(lapply(seq_len(nrow(df)), function(r) {
              shiny::tags$tr(lapply(df[r, , drop = FALSE], function(cell) shiny::tags$td(as.character(cell)[1])))
            }))
          )
        )
      }
      shiny::div(
        class = "cpop-slide",
        `data-slide` = "tables",
        `data-fig-input` = session$ns("fig_nav"),
        `data-tbl-input` = session$ns("tbl_nav"),
        shiny::div(
          class = "cpop-slide-rail",
          lapply(groups, function(g) {
            shiny::tagList(
              shiny::div(class = "cpop-slide-group", g$title),
              lapply(g$items, function(item) {
                i <- match(item$name, vapply(tabs, function(x) x$name, character(1)))
                shiny::tags$button(
                  type = "button",
                  class = paste("cpop-slide-tbl", if (identical(i, idx)) "on" else ""),
                  `data-tbl-idx` = i,
                  shiny::div(class = "cpop-slide-thumb-code", paste(item$display_code %||% "", item$title %||% "")),
                  shiny::div(class = "cpop-slide-thumb-title", item$name)
                )
              })
            )
          })
        ),
        shiny::div(
          class = "cpop-slide-stage",
          shiny::div(
            class = "cpop-slide-meta",
            shiny::tags$b(paste(one$display_code %||% sprintf("Table %s", idx), one$title %||% one$name, sep = ". ")),
            shiny::p(class = "cpop-tbl-file", one$name),
            shiny::p(one$caption %||% ""),
            if (isTRUE(prev$ok) && isTRUE(prev$truncated)) {
              shiny::p(sprintf("Showing the first %s rows (Preferences → Preview table rows).", prev$n_shown))
            }
          ),
          shiny::div(
            class = "cpop-canvas-tools",
            shiny::downloadButton(session$ns("dl_table"), "Download CSV", class = "btn btn-sm btn-outline-secondary")
          ),
          head_html,
          shiny::p(
            class = "cpop-help cpop-tbl-source",
            sprintf(
              "Source tables behind each figure are in the session folder: %s",
              basename(st$path)
            )
          )
        )
      )
    })
    shiny::outputOptions(output, "tables", suspendWhenHidden = FALSE)
    output$dl_table <- shiny::downloadHandler(
      filename = function() {
        tabs <- tryCatch(result_tables(), error = function(e) list())
        idx <- as.integer(tbl_pick())
        if (idx >= 1L && idx <= length(tabs)) tabs[[idx]]$name else "table.csv"
      },
      content = function(file) {
        tabs <- tryCatch(result_tables(), error = function(e) list())
        idx <- as.integer(tbl_pick())
        src <- if (idx >= 1L && idx <= length(tabs)) tabs[[idx]]$path else NA_character_
        if (!is.na(src) && file.exists(src)) {
          file.copy(src, file, overwrite = TRUE)
        } else {
          writeLines("file not found", file)
        }
      }
    )
    for (prep_tid in c("p01", "p02", "p03")) {
      local({
        tid <- prep_tid
        output[[paste0("dl_prep_", tid)]] <- shiny::downloadHandler(
          filename = function() {
            st <- tryCatch(session_info(), error = function(e) NULL)
            if (is.null(st$path)) return(paste0(tid, ".csv"))
            tabs <- cpopvar:::ui_prep_result_tables(st$path)
            one <- Filter(function(t) identical(t$id, tid), tabs)
            if (length(one)) one[[1]]$filename else paste0(tid, ".csv")
          },
          content = function(file) {
            st <- tryCatch(session_info(), error = function(e) NULL)
            if (is.null(st$path)) {
              writeLines("file not found", file)
              return()
            }
            tabs <- cpopvar:::ui_prep_result_tables(st$path)
            one <- Filter(function(t) identical(t$id, tid), tabs)
            src <- if (length(one)) one[[1]]$path else NA_character_
            if (!is.na(src) && nzchar(src) && file.exists(src)) {
              file.copy(src, file, overwrite = TRUE)
            } else {
              writeLines("file not found", file)
            }
          }
        )
      })
    }
    for (other_spec in cpopvar:::ui_prep_other_output_specs()) {
      local({
        spec <- other_spec
        output[[paste0("dl_other_", spec$id)]] <- shiny::downloadHandler(
          filename = function() spec$filename,
          content = function(file) {
            st <- tryCatch(session_info(), error = function(e) NULL)
            src <- if (!is.null(st$path)) file.path(st$path, spec$expected) else NA_character_
            if (!is.na(src) && file.exists(src)) {
              file.copy(src, file, overwrite = TRUE)
            } else {
              writeLines("file not found", file)
            }
          }
        )
      })
    }
    output$settings <- shiny::renderText({
      st <- session_info()
      shiny::req(!is.null(st))
      cfg <- file.path(st$path, "results", "config_used.yml")
      if (!file.exists(cfg)) return("No config_used.yml")
      paste(readLines(cfg, warn = FALSE), collapse = "\n")
    })
    output$log <- shiny::renderText({
      st <- session_info()
      if (is.null(st) || is.na(st$log_path) || !file.exists(st$log_path)) return("")
      paste(readLines(st$log_path, warn = FALSE), collapse = "\n")
    })
    output$next_steps <- shiny::renderUI({
      j <- job()
      steps <- cpopvar::ui_next_steps(j$module)
      if (!length(steps)) return(NULL)
      shiny::tagList(
        shiny::span("Next:"),
        lapply(seq_along(steps), function(i) {
          shiny::actionButton(session$ns(paste0("next_", i)), steps[[i]]$label, class = "btn btn-outline-secondary btn-sm")
        })
      )
    })
    shiny::observe({
      j <- job()
      steps <- cpopvar::ui_next_steps(j$module)
      lapply(seq_along(steps), function(i) {
        shiny::observeEvent(input[[paste0("next_", i)]], {
          navigate(steps[[i]]$page, htab = steps[[i]]$htab)
        }, ignoreInit = TRUE)
      })
    })
    go_form <- function() {
      j <- job()
      cpopvar:::ui_state_patch(out_dir(), list(restore_job = j$session_id, restore_module = j$module, page = cpopvar:::ui_page_for_module(j$module)))
      navigate(cpopvar:::ui_page_for_module(j$module))
    }
    shiny::observeEvent(input$edit, go_form())
    shiny::observeEvent(input$rerun, go_form())
    output$dl_config <- shiny::downloadHandler(
      filename = function() paste0(job()$session_id %||% "config", "_config_used.yml"),
      content = function(file) {
        st <- session_info()
        src <- file.path(st$path, "results", "config_used.yml")
        if (file.exists(src)) file.copy(src, file, overwrite = TRUE) else writeLines("", file)
      }
    )
    output$dl_zip <- shiny::downloadHandler(
      filename = function() paste0(job()$session_id %||% "run", ".zip"),
      content = function(file) {
        st <- session_info()
        j <- job()
        res <- cpopvar::ui_zip_session_result(out_dir(), st$path, j$module)
        if (isTRUE(file.exists(res$zip_path))) {
          file.copy(res$zip_path, file, overwrite = TRUE)
        } else {
          writeBin(raw(0), file)
        }
      }
    )
  })
}
