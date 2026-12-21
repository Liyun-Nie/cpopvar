mod_settings_ui <- function(id) {
  ns <- shiny::NS(id)
  palettes <- c("npg", "aaas", "lancet", "jco", "d3")
  shiny::tagList(
    cpop_page_header(
      "PREF", "Preferences",
      "Figure style for later runs. Analysis settings stay on each tool form.",
      tools = shiny::tagList(
        shiny::actionButton(ns("reset"), "Reset to defaults", class = "btn btn-outline-secondary btn-sm"),
        shiny::actionButton(ns("save"), "Save", class = "btn btn-primary btn-sm")
      )
    ),
    cpop_panel(
      title = "Figures",
      shiny::selectInput(ns("palette"), "Group colours", choices = palettes, selected = "npg"),
      shiny::helpText("Used for your own grouping factors; region and variant-type colours are fixed."),
      shiny::uiOutput(ns("swatch")),
      shiny::sliderInput(ns("base_size"), "Base font size", min = 9, max = 14, value = 11, step = 1),
      shiny::tags$p("Heatmap & density colours (low / mid / high)"),
      shiny::uiOutput(ns("seq_pickers")),
      shiny::uiOutput(ns("seq_preview")),
      shiny::tags$p("Correlation colours (low / mid / high)"),
      shiny::uiOutput(ns("div_pickers")),
      shiny::uiOutput(ns("div_preview")),
      shiny::helpText("Missing values are always grey.")
    ),
    shiny::textOutput(ns("saved"))
  )
}

mod_settings_server <- function(id, output_dir = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    out_dir <- function() output_dir %||% getOption("cpopvar.output_dir", tempdir())
    note <- shiny::reactiveVal("")
    loaded <- shiny::reactiveVal(FALSE)
    picker_tick <- shiny::reactiveVal(0L)
    hex_or <- function(val, fallback) {
      cpopvar:::cpop_style_html_hex(val %||% fallback)
    }
    color_row <- function(ids, labels, values) {
      shiny::div(
        class = "cpop-color-row",
        style = "display:flex;gap:12px;align-items:flex-end;flex-wrap:wrap;",
        lapply(seq_along(ids), function(i) {
          shiny::div(
            shiny::tags$label(labels[[i]], `for` = ns(ids[[i]])),
            shiny::tags$input(
              type = "color",
              id = ns(ids[[i]]),
              value = values[[i]],
              oninput = sprintf(
                "Shiny.setInputValue('%s', this.value, {priority: 'event'})",
                ns(ids[[i]])
              )
            )
          )
        })
      )
    }
    current_settings <- function() {
      st <- cpopvar::ui_settings_read(out_dir())
      st
    }
    shiny::observe({
      cpopvar:::ui_safely({
        shiny::req(!isTRUE(loaded()))
        st <- current_settings()
        loaded(TRUE)
        shiny::updateSelectInput(session, "palette", selected = st$palette)
        shiny::updateSliderInput(session, "base_size", value = st$base_size)
        picker_tick(picker_tick() + 1L)
      }, session, "settings_load", out_dir())
    })
    output$swatch <- shiny::renderUI({
      html <- cpopvar:::cpop_palette_swatch_html(input$palette %||% "npg", 8L)
      shiny::HTML(html)
    })
    output$seq_pickers <- shiny::renderUI({
      picker_tick()
      st <- current_settings()
      color_row(
        c("gradient_low", "gradient_mid", "gradient_high"),
        c("low", "mid", "high"),
        c(
          hex_or(st$gradient_low, st$gradient_low),
          hex_or(st$gradient_mid, st$gradient_mid),
          hex_or(st$gradient_high, st$gradient_high)
        )
      )
    })
    output$div_pickers <- shiny::renderUI({
      picker_tick()
      st <- current_settings()
      color_row(
        c("diverging_low", "diverging_mid", "diverging_high"),
        c("low", "mid", "high"),
        c(
          hex_or(st$diverging_low, st$diverging_low),
          hex_or(st$diverging_mid, st$diverging_mid),
          hex_or(st$diverging_high, st$diverging_high)
        )
      )
    })
    output$seq_preview <- shiny::renderUI({
      defs <- cpopvar:::ui_settings_defaults()
      shiny::HTML(cpopvar:::cpop_gradient_preview_html(
        input$gradient_low %||% defs$gradient_low,
        input$gradient_mid %||% defs$gradient_mid,
        input$gradient_high %||% defs$gradient_high
      ))
    })
    output$div_preview <- shiny::renderUI({
      defs <- cpopvar:::ui_settings_defaults()
      shiny::HTML(cpopvar:::cpop_gradient_preview_html(
        input$diverging_low %||% defs$diverging_low,
        input$diverging_mid %||% defs$diverging_mid,
        input$diverging_high %||% defs$diverging_high
      ))
    })
    collect_settings <- function() {
      cur <- current_settings()
      cur$palette <- input$palette %||% cur$palette
      if (!is.null(input$base_size)) cur$base_size <- as.numeric(input$base_size)
      gkeys <- c(
        "gradient_low", "gradient_mid", "gradient_high",
        "diverging_low", "diverging_mid", "diverging_high"
      )
      for (nm in gkeys) {
        if (!is.null(input[[nm]])) cur[[nm]] <- input[[nm]]
      }
      cur
    }
    shiny::observeEvent(input$save, {
      cpopvar:::ui_safely({
        cur <- collect_settings()
        gkeys <- c(
          "gradient_low", "gradient_mid", "gradient_high",
          "diverging_low", "diverging_mid", "diverging_high"
        )
        cols <- unlist(cur[gkeys], use.names = FALSE)
        if (cpopvar:::cpop_colors_too_close_to_missing(cols)) {
          note("Too close to the missing-value colour (grey75).")
          return(invisible(NULL))
        }
        cpopvar::ui_settings_write(out_dir(), cur)
        note("Applies to runs started after saving.")
      }, session, "settings_save", out_dir())
    })
    shiny::observeEvent(input$reset, {
      cpopvar:::ui_safely({
        defs <- cpopvar:::ui_settings_defaults()
        cpopvar::ui_settings_write(out_dir(), defs)
        shiny::updateSelectInput(session, "palette", selected = defs$palette)
        shiny::updateSliderInput(session, "base_size", value = defs$base_size)
        picker_tick(picker_tick() + 1L)
        note("Applies to runs started after saving.")
      }, session, "settings_reset", out_dir())
    })
    output$saved <- shiny::renderText({
      cpopvar:::ui_safely(note(), session, "settings_saved", out_dir())
    })
    list(settings = shiny::reactive(cpopvar::ui_settings_read(out_dir())))
  })
}
