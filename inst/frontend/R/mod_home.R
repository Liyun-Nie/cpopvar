mod_home_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(
    shiny::div(
      class = "cpop-hero",
      shiny::div(
        shiny::h1("cpopvar"),
        shiny::p(
          class = "exp",
          shiny::HTML("<b>c</b>hloroplast genome <b>pop</b>ulation <b>var</b>iation")
        ),
        shiny::p("Many individuals per species, several species at once — from per-sample variant calls to tested comparisons.")
      )
    ),
    shiny::div(
      class = "cpop-band",
      shiny::div(
        class = "cpop-bh",
        shiny::span(class = "num", "1"),
        shiny::h3("Input data and curation"),
        cpop_help("Point to per-sample Snippy folders or a merged variant table, then run quality checks. Nothing is changed until you confirm."),
        shiny::actionButton(ns("open_input"), "Open Input & QC", class = "btn btn-primary go")
      ),
      shiny::div(
        class = "cpop-bb",
        shiny::div(
          class = "cpop-ill",
          style = "flex:1.45",
          shiny::div(class = "cap", "Population plastomes across species"),
          shiny::HTML(cpop_svg_home_plastomes())
        ),
        shiny::div(
          class = "cpop-ill",
          shiny::div(class = "cap", "Merge and annotation QC"),
          shiny::HTML(cpop_svg_home_qc())
        )
      )
    ),
    shiny::div(class = "cpop-chev", shiny::HTML('<svg viewBox="0 0 40 14" width="40" height="14"><polygon points="0,0 40,0 20,14" fill="#8CC7C0"/></svg>')),
    shiny::div(
      class = "cpop-band",
      shiny::div(
        class = "cpop-bh",
        shiny::span(class = "num", "2"),
        shiny::h3("Preprocessing"),
        cpop_help("One set of settings for the whole project: genome regions and IR, population-support filter, and length normalisation. Every analysis tool uses this result."),
        shiny::actionButton(ns("open_prep"), "Open Preprocessing", class = "btn btn-primary go")
      ),
      shiny::div(
        class = "cpop-bb",
        shiny::div(class = "cpop-ill", shiny::div(class = "cap", shiny::HTML("<span>P01</span>Regions & IR")), shiny::HTML(cpop_svg_home_p01())),
        shiny::div(class = "cpop-ill", shiny::div(class = "cap", shiny::HTML("<span>P02</span>Population-support filter")), shiny::HTML(cpop_svg_home_p02())),
        shiny::div(class = "cpop-ill", shiny::div(class = "cap", shiny::HTML("<span>P03</span>Length normalization")), shiny::HTML(cpop_svg_home_p03()))
      )
    ),
    shiny::div(class = "cpop-chev", shiny::HTML('<svg viewBox="0 0 40 14" width="40" height="14"><polygon points="0,0 40,0 20,14" fill="#8CC7C0"/></svg>')),
    shiny::div(
      class = "cpop-band",
      shiny::div(
        class = "cpop-bh",
        shiny::span(class = "num", "3"),
        shiny::h3("Analyses"),
        cpop_help("Each analysis module has its own form and runs on its own. Reusing a finished preprocessing session skips P01–P03."),
        shiny::span(class = "sub small", style = "margin-left:6px", "each runs on its own")
      ),
      shiny::div(
        class = "cpop-acards",
        cpop_home_tool_card(ns, "m01", "M01", "Distribution", "Where is the variation, and what kind?", cpop_svg_home_m01()),
        cpop_home_tool_card(ns, "m02", "M02", "Group comparison", "Does it differ between contexts or groups?", cpop_svg_home_m02()),
        cpop_home_tool_card(ns, "hotspots", "M03 · M04", "Hotspots", "Which loci are hypervariable, and shared?", cpop_svg_home_hot()),
        cpop_home_tool_card(ns, "m05", "M05", "Hotspot atlas", "Where do candidates lie on each plastome?", cpop_svg_home_m05())
      )
    )
  )
}

cpop_home_tool_card <- function(ns, id, code, name, question, svg) {
  shiny::div(
    class = "cpop-acard",
    shiny::div(
      class = "ah",
      shiny::span(class = "code", code),
      shiny::tags$b(name),
      cpop_help(question)
    ),
    shiny::div(class = "aq", question),
    shiny::HTML(svg),
    shiny::actionButton(ns(paste0("open_", id)), "Open", class = "btn btn-primary")
  )
}

mod_home_server <- function(id, navigate) {
  shiny::moduleServer(id, function(input, output, session) {
    shiny::observeEvent(input$open_input, navigate("input"))
    shiny::observeEvent(input$open_prep, navigate("prep"))
    shiny::observeEvent(input$open_m01, navigate("m01"))
    shiny::observeEvent(input$open_m02, navigate("m02"))
    shiny::observeEvent(input$open_hotspots, navigate("hotspots"))
    shiny::observeEvent(input$open_m05, navigate("m05"))
  })
}

