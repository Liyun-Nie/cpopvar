mod_prep_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    cpop_page_header(
      "PRE", "Preprocessing",
      "One set of settings for the whole project; every analysis tool uses the result.",
      tools = shiny::tagList(
        shiny::actionButton(ns("apply"), "Apply settings", class = "btn btn-outline-secondary btn-sm"),
        shiny::actionButton(ns("reset"), "Reset to defaults", class = "btn btn-outline-secondary btn-sm"),
        shiny::downloadButton(ns("dl_config"), "Download config", class = "btn btn-outline-secondary btn-sm")
      )
    ),
    cpop_panel(
      title = "P01. Regions and IR",
      right = "no settings · checks only",
      shiny::uiOutput(ns("p01_table"))
    ),
    cpop_panel(
      title = "P02. Population-support filter",
      key = TRUE,
      right = "removes sites seen in very few individuals (likely sequencing or mapping errors)",
      shiny::p("Keep a variant site in a species only if at least N individuals of that species carry it."),
      shiny::div(
        class = "cpop-same-n",
        shiny::checkboxInput(ns("same_n"), "Same N for all types", value = FALSE),
        cpop_help("A proportion mode (“at least X % of the species’ individuals”) is planned after v1.0.0. Apply settings or run preprocessing to save; later analysis results then show as Modified if these values change.")
      ),
      shiny::sliderInput(ns("thr_snp"), "snp", min = 1, max = 20, value = 3),
      shiny::sliderInput(ns("thr_indel"), "INDEL", min = 1, max = 20, value = 3),
      shiny::sliderInput(ns("thr_complex"), "complex", min = 1, max = 20, value = 3),
      shiny::sliderInput(ns("thr_mnp"), "mnp", min = 1, max = 20, value = 3)
    ),
    cpop_panel(
      title = "P03. Length normalisation",
      shiny::radioButtons(ns("freq_unit"), "Report variant density as", inline = TRUE,
        choiceNames = c("per 100 bp", "per kb", "per 10 kb"),
        choiceValues = c("100", "1000", "10000"),
        selected = "1000"
      ),
      shiny::checkboxInput(ns("rna_agg"), "Aggregate RNA genes (tRNA and rRNA counted as one region type RNA)", value = TRUE)
    ),
    shiny::div(
      class = "cpop-runbar",
      shiny::actionButton(ns("run"), "Run preprocessing", class = "btn cpop-btn-go"),
      shiny::span(class = "say", shiny::textOutput(ns("say"), inline = TRUE))
    )
  )
}

mod_prep_server <- function(id, data_mod, navigate, start_job, output_dir) {
  shiny::moduleServer(id, function(input, output, session) {
    out_dir <- function() output_dir %||% getOption("cpopvar.output_dir", tempdir())
    shiny::observeEvent(input$same_n, {
      if (isTRUE(input$same_n)) {
        n <- input$thr_snp %||% 3
        shiny::updateSliderInput(session, "thr_indel", value = n)
        shiny::updateSliderInput(session, "thr_complex", value = n)
        shiny::updateSliderInput(session, "thr_mnp", value = n)
      }
    })
    shiny::observeEvent(input$thr_snp, {
      if (isTRUE(input$same_n)) {
        shiny::updateSliderInput(session, "thr_indel", value = input$thr_snp)
        shiny::updateSliderInput(session, "thr_complex", value = input$thr_snp)
        shiny::updateSliderInput(session, "thr_mnp", value = input$thr_snp)
      }
    })
    live_values <- shiny::reactive({
      list(
        thr_snp = as.integer(input$thr_snp %||% 3),
        thr_indel = as.integer(input$thr_indel %||% 3),
        thr_complex = as.integer(input$thr_complex %||% 3),
        thr_mnp = as.integer(input$thr_mnp %||% 3),
        frequency_unit = as.numeric(input$freq_unit %||% 1000),
        rna_aggregation = isTRUE(input$rna_agg)
      )
    })
    read_saved_prep <- function() {
      st <- cpopvar::ui_state_read(out_dir())
      pr <- st$prep %||% list()
      if (!length(pr)) {
        return(list(
          thr_snp = 3L, thr_indel = 3L, thr_complex = 3L, thr_mnp = 3L,
          frequency_unit = 1000, rna_aggregation = TRUE
        ))
      }
      list(
        thr_snp = as.integer(pr$thr_snp %||% pr$snp %||% 3),
        thr_indel = as.integer(pr$thr_indel %||% pr$INDEL %||% 3),
        thr_complex = as.integer(pr$thr_complex %||% pr$complex %||% 3),
        thr_mnp = as.integer(pr$thr_mnp %||% pr$mnp %||% 3),
        frequency_unit = as.numeric(pr$frequency_unit %||% 1000),
        rna_aggregation = isTRUE(pr$rna_aggregation %||% TRUE)
      )
    }
    saved_prep <- shiny::reactiveVal(read_saved_prep())
    apply_prep <- function(v) {
      cpopvar:::ui_state_patch(out_dir(), list(prep = v))
      saved_prep(v)
    }
    values <- shiny::reactive(saved_prep())
    shiny::observeEvent(TRUE, {
      pr <- read_saved_prep()
      saved_prep(pr)
      shiny::updateSliderInput(session, "thr_snp", value = pr$thr_snp)
      shiny::updateSliderInput(session, "thr_indel", value = pr$thr_indel)
      shiny::updateSliderInput(session, "thr_complex", value = pr$thr_complex)
      shiny::updateSliderInput(session, "thr_mnp", value = pr$thr_mnp)
      shiny::updateRadioButtons(session, "freq_unit", selected = as.character(pr$frequency_unit))
      shiny::updateCheckboxInput(session, "rna_agg", value = isTRUE(pr$rna_aggregation))
    }, once = TRUE, ignoreInit = FALSE)
    shiny::observeEvent(input$apply, {
      apply_prep(live_values())
      shiny::showNotification("Preprocessing settings saved for this project.", duration = 3)
    })
    shiny::observeEvent(input$reset, {
      shiny::updateSliderInput(session, "thr_snp", value = 3)
      shiny::updateSliderInput(session, "thr_indel", value = 3)
      shiny::updateSliderInput(session, "thr_complex", value = 3)
      shiny::updateSliderInput(session, "thr_mnp", value = 3)
      shiny::updateRadioButtons(session, "freq_unit", selected = "1000")
      shiny::updateCheckboxInput(session, "rna_agg", value = TRUE)
      shiny::updateCheckboxInput(session, "same_n", value = FALSE)
    })
    output$say <- shiny::renderText({
      v <- live_values()
      nsp <- tryCatch({
        st <- data_mod$state()
        df <- cpopvar:::ui_read_csv_safe(st$input_files$main_data)
        if (is.null(df) || !nrow(df) || !"species" %in% names(df)) {
          NA_integer_
        } else {
          sp <- unique(as.character(df$species))
          sp <- sp[!is.na(sp) & nzchar(sp)]
          if (!length(sp)) NA_integer_ else length(sp)
        }
      }, error = function(e) NA_integer_)
      cpopvar:::ui_prep_summary_text(v, nsp)
    })
    output$p01_table <- shiny::renderUI({
      st <- data_mod$state()
      gr <- cpopvar:::ui_read_csv_safe(st$input_files$genome_regions)
      if (is.null(gr)) return(shiny::p("Load genome regions in Input & QC to see LSC / IR / SSC coordinates."))
      shiny::div(class = "cpop-table-scroll", cpop_html_table(gr, n_cols = 8L))
    })
    shiny::outputOptions(output, "p01_table", suspendWhenHidden = FALSE)
    output$dl_config <- shiny::downloadHandler(
      filename = function() "cpopvar_preprocessing.yml",
      content = function(file) {
        st <- data_mod$state()
        built <- cpopvar:::ui_form_to_config(
          "preprocessing", st$input_files, list(),
          prep = values(),
          settings = cpopvar::ui_settings_read(out_dir()),
          column_mappings = st$column_mappings,
          qc_copy = st$qc_copy
        )
        cpopvar::ui_save_config_yaml(built$config, file)
      }
    )
    shiny::observeEvent(input$run, {
      cpopvar:::ui_safely({
        st <- data_mod$state()
        if (is.null(st$input_files$main_data) || !nzchar(st$input_files$main_data %||% "")) {
          shiny::showNotification("Point to input files in Input & QC first.", type = "error")
          return()
        }
        apply_prep(live_values())
        start_job("preprocessing", list(), live_values())
      }, session, "prep_run", out_dir())
    })
    list(values = values)
  })
}
