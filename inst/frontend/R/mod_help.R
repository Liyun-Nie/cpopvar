help_input_format_table <- function(file_type) {
  desc <- cpopvar::get_field_descriptions(file_type)
  header <- shiny::tags$tr(
    shiny::tags$th("Standard field"),
    shiny::tags$th("Example column"),
    shiny::tags$th("Meaning"),
    shiny::tags$th("Example"),
    shiny::tags$th("Required")
  )
  rows <- lapply(names(desc), function(nm) {
    d <- desc[[nm]]
    ex_col <- d$example_column
    if (is.null(ex_col) || !nzchar(as.character(ex_col)[1])) ex_col <- nm
    req <- d$requirement
    if (is.null(req) || !nzchar(as.character(req)[1])) {
      req <- if (isTRUE(d$required)) "Required" else "Optional"
    }
    ex <- d$examples
    if (is.null(ex)) ex <- ""
    shiny::tags$tr(
      shiny::tags$td(shiny::tags$code(nm)),
      shiny::tags$td(ex_col),
      shiny::tags$td(d$description),
      shiny::tags$td(ex),
      shiny::tags$td(req)
    )
  })
  shiny::tags$table(class = "table", shiny::tags$thead(header), shiny::tags$tbody(rows))
}

mod_help_ui <- function(id) {
  ns <- shiny::NS(id)
  g <- cpopvar::ui_question_guide()
  header <- shiny::tags$tr(
    shiny::tags$th("If you are asking…"),
    shiny::tags$th("Turn on"),
    shiny::tags$th("Outputs to look at")
  )
  rows <- lapply(seq_len(nrow(g)), function(i) {
    shiny::tags$tr(
      shiny::tags$td(g$question[[i]]),
      shiny::tags$td(g$turn_on_label[[i]]),
      shiny::tags$td(g$outputs[[i]])
    )
  })
  shiny::div(
    class = "cpop-card",
    shiny::h4("Which tool answers which question"),
    shiny::tags$table(class = "table", shiny::tags$thead(header), shiny::tags$tbody(rows)),
    shiny::div(
      class = "cpop-card",
      id = "help-input-formats",
      shiny::h4("Input formats"),
      shiny::p(
        class = "cpop-help",
        "Examples come from the packaged six-species set (cpopvar_example_data()). Column names in your files may differ; map them to the standard fields on Input & QC."
      ),
      shiny::h5("Merged variant table (main data, CSV)"),
      shiny::p(
        class = "cpop-help",
        "One row is one sample at one reference position. When merging Snippy snps.tab, V2–V15 match the 14 snps.tab columns in order."
      ),
      help_input_format_table("main_data"),
      shiny::h5("Reference annotation table (CSV)"),
      shiny::p(class = "cpop-help", "One row is one annotated feature. Preprocessing builds CDS, intron, RNA, and intergenic coordinates from this table."),
      help_input_format_table("annotations"),
      shiny::h5("Genome-region table (CSV)"),
      shiny::p(class = "cpop-help", "One row per species. Coordinates must match the reference used for variant calling."),
      help_input_format_table("genome_regions"),
      shiny::h5("Species grouping table (CSV)"),
      shiny::p(class = "cpop-help", "One row per species. Extra columns are optional comparison factors."),
      help_input_format_table("group_info"),
      shiny::h5("Species display-order table (CSV)"),
      help_input_format_table("species_order"),
      shiny::h5("Gene-function mapping table (CSV)"),
      shiny::p(class = "cpop-help", "Used by M03 functional-category enrichment."),
      help_input_format_table("gene_function_mapping")
    ),
    shiny::div(
      class = "cpop-card",
      id = "help-example",
      shiny::h4("Example data"),
      shiny::p(
        class = "cpop-help",
        "Six public species (two rice, two soybean, two cotton). In R run cpopvar_example_data() to copy the files, then paste the paths or use Browse on Input & QC."
      )
    ),
    shiny::div(
      class = "cpop-card",
      shiny::h4("Where results are saved"),
      shiny::p(
        class = "cpop-help",
        shiny::HTML("Each run writes to the project folder under sessions/&lt;job&gt;/results/. Figures are PDF (edit in Inkscape or Illustrator). Tick runs on Recent results to download them.")
      )
    )
  )
}

mod_help_server <- function(id) {
  shiny::moduleServer(id, function(input, output, session) {
    invisible(NULL)
  })
}
