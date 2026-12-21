out_dir <- getOption("cpopvar.output_dir", tempdir())

frontend_r <- file.path("R")
if (dir.exists(frontend_r)) {
  for (f in list.files(frontend_r, pattern = "[.]R$", full.names = TRUE)) {
    source(f, local = TRUE)
  }
}

asset_ver <- cpopvar:::ui_asset_version()
open_page0 <- cpopvar:::ui_normalize_page(getOption("cpopvar.open_tab", "home"))

ui <- bslib::page_fluid(
  shiny::useBusyIndicators(spinners = FALSE, pulse = TRUE),
  theme = bslib::bs_theme(
    version = 5,
    primary = "#1F7A7A",
    bg = "#F7FAF9",
    fg = "#1E2A2A",
    "border-radius" = "0.2rem"
  ),
  title = "cpopvar",
  shiny::tags$head(
    shiny::tags$link(
      rel = "stylesheet",
      type = "text/css",
      href = sprintf("app.css?v=%s", asset_ver)
    ),
    shiny::tags$script(src = sprintf("app.js?v=%s", asset_ver))
  ),
  shiny::div(
    class = "cpop-shell",
    shiny::div(
      class = "cpop-topbar",
      shiny::span(class = "cpop-brand", "cpopvar"),
      shiny::span(class = "cpop-ver", cpopvar:::ui_app_version_label()),
      shiny::actionLink("nav_home", "Home", class = "cpop-navlink on", `data-page` = "home"),
      shiny::actionLink("nav_report", "Report", class = "cpop-navlink", `data-page` = "report"),
      shiny::actionLink("nav_recent", "Recent results", class = "cpop-navlink", `data-page` = "recent"),
      shiny::actionLink("nav_help", "Help", class = "cpop-navlink", `data-page` = "help"),
      shiny::actionLink("nav_prefs", "Preferences", class = "cpop-navlink", `data-page` = "prefs"),
      shiny::span(class = "cpop-spacer"),
      shiny::span(class = "cpop-busy", role = "status", "Working…"),
      shiny::span(class = "cpop-data-pill", shiny::textOutput("dataset_pill", inline = TRUE))
    ),
    shiny::div(class = "cpop-crumb", shiny::uiOutput("crumb", inline = TRUE)),
    shiny::div(
      class = "cpop-page-wrap",
      shiny::div(class = "cpop-page show", `data-page` = "home", mod_home_ui("home")),
      shiny::div(class = "cpop-page", `data-page` = "input", shiny::tagList(
        cpop_page_header("QC", "Input & QC", "Point to your files, then let cpopvar check them."),
        mod_data_ui("data")
      )),
      shiny::div(class = "cpop-page", `data-page` = "qc", `data-qcfilter` = "issues", mod_qc_report_ui("qc")),
      shiny::div(class = "cpop-page", `data-page` = "prep", mod_prep_ui("prep")),
      shiny::div(class = "cpop-page", `data-page` = "m01", mod_tool_form_ui("m01", "m01")),
      shiny::div(class = "cpop-page", `data-page` = "m02", mod_tool_form_ui("m02", "m02")),
      shiny::div(class = "cpop-page", `data-page` = "hotspots", mod_tool_form_ui("hotspots", "hotspots")),
      shiny::div(class = "cpop-page", `data-page` = "m05", mod_tool_form_ui("m05", "m05")),
      shiny::div(class = "cpop-page", `data-page` = "report", mod_report_ui("report")),
      shiny::div(class = "cpop-page", `data-page` = "result", mod_result_ui("resjob")),
      shiny::div(class = "cpop-page", `data-page` = "recent", mod_recent_ui("recent")),
      shiny::div(class = "cpop-page", `data-page` = "help", mod_help_ui("help")),
      shiny::div(class = "cpop-page", `data-page` = "prefs", mod_settings_ui("settings"))
    ),
    shiny::div(
      class = "cpop-footer",
      "Runs locally. Your data never leave this computer."
    ),
    mod_run_card_ui("runcard")
  )
)

server <- function(input, output, session) {
  session$allowReconnect(TRUE)
  out <- getOption("cpopvar.output_dir", tempdir())
  if (is.function(shiny::onUnhandledError)) {
    shiny::onUnhandledError(function(err) {
      cpopvar:::ui_app_log_append(
        out,
        "unhandled",
        sprintf("session=%s %s", session$token %||% "", conditionMessage(err))
      )
    })
  }
  session$onSessionEnded(function() {
    NULL
  })
  shiny::onStop(function() {
    cpopvar:::ui_kill_running_jobs(out, "app-stop")
  })

  current_page <- shiny::reactiveVal(open_page0)

  navigate <- function(page, job = NULL, htab = NULL) {
    page <- cpopvar:::ui_normalize_page(page)
    current_page(page)
    cpopvar:::ui_navigate_page(session, page, out, job = job, htab = htab)
    session$sendCustomMessage("cpop-page", page)
    # "Run IGS hotspots (M04)" must land on the M04 tab of the Hotspots page.
    if (identical(page, "hotspots") && !is.null(htab) && htab %in% c("m03", "m04")) {
      shiny::updateRadioButtons(session, "hotspots-hot_tab", selected = htab)
    }
  }

  data_mod <- mod_data_server("data", navigate = navigate)
  current_job <- shiny::reactiveVal(list())
  # One status poll per job for the run card and the result page.
  job_state <- cpop_job_status_source(shiny::reactive(current_job()), function() out)
  start_job <- function(module, form, prep) {
    st <- data_mod$state()
    sid <- paste0("ui_", cpopvar:::ui_module_short_id(module), "_", format(Sys.time(), "%Y%m%d_%H%M%S"))
    files <- st$input_files %||% list()
    if (isTRUE(form$skip_preprocess) && nzchar(form$pre_session_path %||% "")) {
      pre_cfg <- cpopvar:::ui_session_config(form$pre_session_path)
      pre_files <- pre_cfg$input_files %||% list()
      for (nm in names(pre_files)) {
        if (is.null(files[[nm]]) || !nzchar(as.character(files[[nm]])[1])) {
          files[[nm]] <- pre_files[[nm]]
        }
      }
    }
    built <- cpopvar:::ui_form_to_config(
      module, files, form,
      prep = prep, settings = cpopvar::ui_settings_read(out),
      column_mappings = st$column_mappings, session_id = sid,
      qc_copy = st$qc_copy
    )
    user_files <- st$input_files %||% list()
    user_md <- tryCatch(data_mod$user_main_data(), error = function(e) NULL)
    if (!is.null(user_md) && nzchar(as.character(user_md)[1])) {
      user_files$main_data <- user_md
    }
    cpopvar:::ui_state_patch(out, list(data = user_files, prep = prep, last_job = sid))
    cpopvar::ui_start_run(built$config, output_dir = out, session_id = sid, background = TRUE)
    current_job(list(
      session_id = sid,
      module = cpopvar:::ui_canonical_module(module),
      started = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      form = form,
      fresh = TRUE
    ))
  }
  # Report page: the summary figure is built by its own job (ui_reporting_<time>)
  # in a background R process; the source jobs are only read.
  start_summary <- function(sources, options) {
    res <- cpopvar::ui_start_summary_job(out, sources, options)
    current_job(list(
      session_id = res$session_id,
      module = "reporting",
      started = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      form = list(skip_preprocess = TRUE),
      fresh = TRUE
    ))
  }
  mod_help_server("help")
  mod_settings_server("settings", output_dir = out)
  mod_home_server("home", navigate = navigate)
  mod_recent_server("recent", navigate, output_dir = out)
  mod_qc_report_server("qc", data_mod = data_mod, navigate = navigate, output_dir = out)
  prep_mod <- mod_prep_server("prep", data_mod = data_mod, navigate = navigate, start_job = start_job, output_dir = out)
  mod_tool_form_server("m01", "m01", data_mod, prep_mod, navigate, start_job, out, current_page)
  mod_tool_form_server("m02", "m02", data_mod, prep_mod, navigate, start_job, out, current_page)
  mod_tool_form_server("hotspots", "hotspots", data_mod, prep_mod, navigate, start_job, out, current_page)
  mod_tool_form_server("m05", "m05", data_mod, prep_mod, navigate, start_job, out, current_page)
  mod_report_server("report", start_summary = start_summary, output_dir = out, current_page = current_page)
  mod_job_server("resjob", "result", current_job, navigate, out, current_page, job_state = job_state)
  mod_run_card_server("runcard", current_job, navigate, out, current_page, job_state = job_state)

  output$dataset_pill <- shiny::renderText({
    cpopvar:::ui_safely({
      paste("Project:", cpopvar:::ui_dataset_display_name(out, data_mod$state()$input_files))
    }, session, "dataset_pill", out)
  })

  output$crumb <- shiny::renderUI({
    p <- current_page()
    lab <- switch(
      p,
      home = shiny::tags$b("Home"),
      input = shiny::tagList("Home › ", shiny::tags$b("Input & QC")),
      qc = shiny::tagList("Home › Input & QC › ", shiny::tags$b("Quality check report")),
      prep = shiny::tagList("Home › ", shiny::tags$b("Preprocessing")),
      m01 = shiny::tagList("Home › Analysis tools › ", shiny::tags$b("M01 · Variant distribution")),
      m02 = shiny::tagList("Home › Analysis tools › ", shiny::tags$b("M02 · Group comparison")),
      hotspots = shiny::tagList("Home › Analysis tools › ", shiny::tags$b("Hotspots")),
      m05 = shiny::tagList("Home › Analysis tools › ", shiny::tags$b("M05 · Hotspot atlas")),
      report = shiny::tags$b("Report"),
      result = shiny::tagList("Home › ", shiny::tags$b("Result")),
      recent = shiny::tags$b("Recent results"),
      help = shiny::tags$b("Help"),
      prefs = shiny::tags$b("Preferences"),
      shiny::tags$b("Home")
    )
    lab
  })

  shiny::observeEvent(input$nav_home, navigate("home"))
  shiny::observeEvent(input$nav_report, navigate("report"))
  shiny::observeEvent(input$nav_recent, navigate("recent"))
  shiny::observeEvent(input$nav_help, navigate("help"))
  shiny::observeEvent(input$nav_prefs, navigate("prefs"))

  shiny::observeEvent(session$clientData$url_search, {
    cpopvar:::ui_safely({
      query <- shiny::parseQueryString(session$clientData$url_search)
      parsed <- cpopvar:::ui_page_from_query(query)
      if (!is.null(parsed$page) && nzchar(parsed$page)) {
        dest <- parsed$page
        if (dest %in% c("analysis", "tune", "workbench")) {
          dest <- "home"
        }
        current_page(dest)
        session$sendCustomMessage("cpop-page", dest)
        if (identical(dest, "hotspots") && !is.null(parsed$tab) && parsed$tab %in% c("m03", "m04")) {
          shiny::updateRadioButtons(session, "hotspots-hot_tab", selected = parsed$tab)
        }
        cpopvar:::ui_state_patch(out, list(page = dest, main_tab = cpopvar:::ui_option_to_tab(dest)))
      }
      if (!is.null(parsed$job) && nzchar(as.character(parsed$job)[1])) {
        sid <- as.character(parsed$job)[1]
        sdir <- file.path(cpopvar:::ui_session_root(out), sid)
        hit <- if (dir.exists(sdir)) list(cpopvar::ui_read_session_status(sdir)) else list()
        if (length(hit) == 0L) {
          current_job(list(session_id = sid, module = "preprocessing", started = NA, form = list()))
        } else {
          rec <- cpopvar:::ui_read_run_record(hit[[1]]$path)
          tasks <- setdiff(
            as.character(hit[[1]]$enabled_tasks %||% character()),
            c("preprocessing", "filtering", "normalization")
          )
          mod <- rec$module %||% (if (length(tasks)) tasks[[1]] else "preprocessing")
          current_job(list(session_id = sid, module = mod, started = rec$started %||% NA, form = list()))
          prog <- cpopvar::ui_parse_task_progress_from_log(hit[[1]]$log_path)
          mode <- cpopvar::ui_module_card_status(hit[[1]], prog, mod)
          dest <- if (mode %in% c("done", "warn")) {
            "result"
          } else {
            cpopvar:::ui_page_for_module(mod)
          }
          asked <- as.character(query$page %||% "")[1]
          stay <- nzchar(asked) && !asked %in% c("run", "result", "job")
          if (isTRUE(stay)) {
            current_page(parsed$page)
            session$sendCustomMessage("cpop-page", parsed$page)
          } else {
            current_page(dest)
            session$sendCustomMessage("cpop-page", dest)
          }
        }
      }
      if (identical(query$snippy, "1") || isTRUE(getOption("cpopvar.start_snippy", FALSE))) {
        navigate("input")
        data_mod$open_snippy(TRUE)
      }
    }, session, "query_restore", out)
  }, ignoreNULL = FALSE)

  shiny::observeEvent(current_page(), {
    cpopvar:::ui_safely(
      cpopvar:::ui_state_patch(out, list(main_tab = cpopvar:::ui_option_to_tab(current_page()), page = current_page())),
      session, "persist_main_tab", out
    )
  }, ignoreInit = TRUE)

  shiny::observe({
    cpopvar:::ui_safely({
      st <- data_mod$state()
      # selected_module / enabled_modules / analysis in ui_state.yml: the former
      # Analysis page is gone, so they keep their stored values (defaults: M03).
      overlay <- list(
        selected_module = cpopvar:::ui_canonical_module(getOption("cpopvar.selected_module", "M03_hotspot")),
        settings = cpopvar::ui_settings_read(out),
        page = current_page()
      )
      if (isTRUE(data_mod$hydrated())) {
        overlay$data <- st$input_files %||% list()
        user_md <- tryCatch(data_mod$user_main_data(), error = function(e) NULL)
        if (!is.null(user_md) && nzchar(as.character(user_md)[1])) {
          overlay$data$main_data <- user_md
        }
        overlay$column_mappings <- st$column_mappings %||% list()
        overlay$input_source <- tryCatch(data_mod$input_source(), error = function(e) NULL)
      }
      if (isTRUE(data_mod$hydrated()) && !cpopvar:::ui_is_true(cpopvar:::ui_state_read(out)$analysis$edited)) {
        overlay$analysis <- list(initialized = TRUE, edited = FALSE)
      }
      cpopvar:::ui_state_patch(out, overlay, empty_ok = data_mod$explicit_clears())
    }, session, "persist_ui_state", out)
  })
}

shiny::shinyApp(ui, server)
