mod_data_ui <- function(id) {
  ns <- shiny::NS(id)
  pre <- cpopvar:::ui_data_prefill()
  v <- function(key) cpopvar:::ui_text_or_empty(pre[[key]])
  hints <- cpopvar:::ui_input_path_hints()
  # A line under the box saying that a file (not a folder) is wanted, with the
  # path it has in the example data (cpopvar_example_data()).
  file_hint <- function(input_id) {
    shiny::div(
      class = "cpop-path-hint",
      "Select a file, not a folder. Example: ", shiny::tags$code(hints[[input_id]])
    )
  }
  path_row <- function(label, input_id, browse_id, ph, extra = NULL, hint = NULL) {
    shiny::div(
      class = "cpop-path-row",
      shiny::div(class = "cpop-lab", label),
      shiny::textInput(ns(input_id), NULL, value = v(input_id), width = "100%", placeholder = ph),
      shiny::div(
        shiny::actionButton(ns(browse_id), "Browse…", class = "btn btn-outline-secondary btn-sm"),
        extra
      ),
      hint
    )
  }
  shiny::tagList(
    shiny::uiOutput(ns("data_notices")),
    shiny::div(
      class = "cpop-choose",
      shiny::actionButton(
        ns("src_snippy"),
        shiny::tagList(shiny::div(class = "t", "From Snippy results"), shiny::div("A folder with one sub-folder per sample (snps.tab).")),
        class = "cpop-ch"
      ),
      shiny::actionButton(
        ns("src_merged"),
        shiny::tagList(shiny::div(class = "t", "From a merged variant table"), shiny::div("One CSV with one row per sample × variant.")),
        class = "cpop-ch on"
      )
    ),
    shiny::div(
      style = "display:none",
      shiny::radioButtons(ns("input_source"), NULL, choices = c("snippy", "merged"), selected = "merged", inline = TRUE)
    ),
    cpop_panel(
      title = "1. Input files",
      right = shiny::span("column mapping detected automatically · show", shiny::checkboxInput(ns("show_mapping"), NULL, value = FALSE, width = "auto")),
      shiny::conditionalPanel(
        condition = sprintf("input['%s'] == 'snippy'", ns("input_source")),
        path_row("Snippy results folder", "snippy_root", "browse_snippy", "Folder of sample sub-folders",
          hint = shiny::div(class = "cpop-path-hint", "Select the folder that contains one sub-folder per sample (each with a snps.tab), not a single file.")),
        shiny::actionButton(ns("open_snippy"), "Advanced Snippy tools…", class = "btn btn-link btn-sm")
      ),
      shiny::conditionalPanel(
        condition = sprintf("input['%s'] == 'merged'", ns("input_source")),
        path_row("Merged variant table", "main_data", "browse_main", "Path to variants CSV", hint = file_hint("main_data"))
      ),
      path_row("Annotations", "annotations", "browse_ann", "annotations.csv", hint = file_hint("annotations")),
      path_row("Genome regions", "genome_regions", "browse_gr", "genome_regions.csv", hint = file_hint("genome_regions")),
      path_row("Groups", "group_info", "browse_groups", "group_info.csv (optional, needed for M02)", hint = file_hint("group_info")),
      shiny::div(
        class = "cpop-more-inputs",
        shiny::checkboxInput(ns("show_more"), "More inputs (species order · gene function mapping)", value = FALSE)
      ),
      shiny::conditionalPanel(
        condition = sprintf("input['%s']", ns("show_more")),
        path_row("Species order", "species_order", "browse_species_order", "species_order.csv", hint = file_hint("species_order")),
        path_row("Gene function mapping", "gene_function_mapping", "browse_gfm", "gene_function_map.csv", hint = file_hint("gene_function_mapping"))
      ),
      shiny::conditionalPanel(
        condition = sprintf("input['%s']", ns("show_mapping")),
        shiny::div(
          shiny::p(class = "cpop-help", "Merged variant table (main_data)"),
          shiny::textInput(ns("map_sample_id"), "sample_id column", "sample_id"),
          shiny::textInput(ns("map_species"), "species column", "species"),
          shiny::textInput(ns("map_position"), "position column", "position"),
          shiny::textInput(ns("map_var_type"), "var_type column", "var_type"),
          shiny::textInput(ns("map_ref_allele"), "ref_allele column", "ref_allele"),
          shiny::textInput(ns("map_alt_allele"), "alt_allele column", "alt_allele"),
          shiny::textInput(ns("map_region_type"), "region_type column", "region_type"),
          shiny::textInput(ns("map_functional_annotation"), "functional_annotation column", "functional_annotation"),
          shiny::textInput(ns("map_gene"), "gene column", "gene"),
          shiny::p(class = "cpop-help", "Genome regions table"),
          shiny::textInput(ns("map_gr_species"), "species column", "species"),
          shiny::textInput(ns("map_gr_lsc_start"), "lsc_start column", "lsc_start"),
          shiny::textInput(ns("map_gr_lsc_end"), "lsc_end column", "lsc_end"),
          shiny::textInput(ns("map_gr_ir_start"), "ir_start column", "ir_start"),
          shiny::textInput(ns("map_gr_ir_end"), "ir_end column", "ir_end"),
          shiny::textInput(ns("map_gr_ssc_start"), "ssc_start column", "ssc_start"),
          shiny::textInput(ns("map_gr_ssc_end"), "ssc_end column", "ssc_end"),
          shiny::textInput(ns("map_gr_total_length"), "total_length column", "total_length"),
          shiny::textInput(ns("map_gr_special_handling"), "special_handling column", "special_handling")
        )
      ),
      shiny::textOutput(ns("preflight_line"))
    ),
    shiny::p(
      class = "cpop-help",
      "Example data: copy paths with cpopvar_example_data() or see ",
      shiny::actionLink(ns("help_example"), "Help › Example data"),
      "."
    ),
    shiny::p(
      class = "cpop-help",
      "QC checks errors, warnings, fixes and notes on the Quality check report page."
    ),
    shiny::div(
      class = "cpop-runbar",
      shiny::actionButton(ns("run_qc"), "Run quality check →", class = "btn cpop-btn-go"),
      shiny::span(class = "say", "Check the files against the annotation, genome-regions and groups tables. The report opens on its own page.")
    ),
    shiny::checkboxInput(ns("show_preflight"), "Show preflight details", value = FALSE),
    shiny::conditionalPanel(
      condition = sprintf("input['%s']", ns("show_preflight")),
      shiny::verbatimTextOutput(ns("preflight_details"))
    ),
    shiny::uiOutput(ns("snippy_panel"))
  )
}

mod_data_server <- function(id, navigate = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    snippy_open <- shiny::reactiveVal(isTRUE(getOption("cpopvar.start_snippy", FALSE)))
    snippy <- if (exists("mod_snippy_server", mode = "function", inherits = TRUE)) {
      mod_snippy_server("snippy")
    } else {
      list(use_path = shiny::reactiveVal(NULL))
    }

    output$snippy_panel <- shiny::renderUI({
      cpopvar:::ui_safely({
        if (isTRUE(snippy_open())) {
          shiny::div(
            class = "cpop-slot",
            shiny::h4("Build from Snippy results"),
            shiny::p("cpopvar does not run Snippy. Point this page at existing snps.tab folders."),
            mod_snippy_ui(ns("snippy"))
          )
        }
      }, session, "snippy_panel", getOption("cpopvar.output_dir", tempdir()))
    })

    open_browser <- cpop_file_browser_attach(input, output, session)
    set_path <- function(id, directory = FALSE) {
      open_browser(target = id, current_path = input[[id]] %||% "", directory = directory)
    }

    shiny::observeEvent(input$browse_main, {
      cpopvar:::ui_safely(set_path("main_data"), session, "browse_main", getOption("cpopvar.output_dir", tempdir()))
    })
    shiny::observeEvent(input$browse_ann, {
      cpopvar:::ui_safely(set_path("annotations"), session, "browse_ann", getOption("cpopvar.output_dir", tempdir()))
    })
    shiny::observeEvent(input$browse_gr, {
      cpopvar:::ui_safely(set_path("genome_regions"), session, "browse_gr", getOption("cpopvar.output_dir", tempdir()))
    })
    shiny::observeEvent(input$browse_groups, {
      cpopvar:::ui_safely(set_path("group_info"), session, "browse_groups", getOption("cpopvar.output_dir", tempdir()))
    })
    shiny::observeEvent(input$browse_species_order, {
      cpopvar:::ui_safely(set_path("species_order"), session, "browse_species_order", getOption("cpopvar.output_dir", tempdir()))
    })
    shiny::observeEvent(input$browse_gfm, {
      cpopvar:::ui_safely(set_path("gene_function_mapping"), session, "browse_gfm", getOption("cpopvar.output_dir", tempdir()))
    })
    shiny::observeEvent(input$open_snippy, {
      cpopvar:::ui_safely(snippy_open(TRUE), session, "open_snippy", getOption("cpopvar.output_dir", tempdir()))
    })
    shiny::observe({
      cpopvar:::ui_safely({
        if (isTRUE(getOption("cpopvar.start_snippy", FALSE))) {
          snippy_open(TRUE)
        }
      }, session, "start_snippy", getOption("cpopvar.output_dir", tempdir()))
    })

    prefill_done <- shiny::reactiveVal(FALSE)
    hydrated <- shiny::reactiveVal(FALSE)
    explicit_clears <- shiny::reactiveVal(character())
    data_notices <- shiny::reactiveVal(character())
    qc_copy <- shiny::reactiveVal(NULL)

    persist_qc_copy <- function(info) {
      qc_copy(info)
      out <- getOption("cpopvar.output_dir", tempdir())
      cpopvar:::ui_state_patch(out, list(qc_copy = info %||% list()))
    }
    clear_qc_copy <- function() {
      out <- getOption("cpopvar.output_dir", tempdir())
      cpopvar:::ui_clear_qc_corrected_copy(out)
      persist_qc_copy(NULL)
    }

    current_paths <- function() {
      list(
        main_data = input$main_data,
        annotations = input$annotations,
        genome_regions = input$genome_regions,
        group_info = input$group_info,
        species_order = input$species_order,
        gene_function_mapping = input$gene_function_mapping
      )
    }

    apply_reconcile <- function(files) {
      rec <- cpopvar:::ui_reconcile_example_paths(files)
      if (length(rec$cleared) > 0L) {
        if ("species_order" %in% rec$cleared) {
          shiny::updateTextInput(session, "species_order", value = rec$input_files$species_order %||% "")
        }
        if ("gene_function_mapping" %in% rec$cleared) {
          shiny::updateTextInput(
            session, "gene_function_mapping",
            value = rec$input_files$gene_function_mapping %||% ""
          )
        }
        shiny::updateCheckboxInput(session, "show_more", value = TRUE)
        data_notices(rec$notices)
      }
      rec
    }
    shiny::observe({
      cpopvar:::ui_safely({
        shiny::req(!isTRUE(prefill_done()))
        pre <- getOption("cpopvar.prefill_inputs", NULL)
        if (!is.list(pre)) {
          st <- cpopvar::ui_state_read(getOption("cpopvar.output_dir", tempdir()))
          pre <- st$data
        }
        prefill_done(TRUE)
        if (is.list(pre)) {
          rec <- cpopvar:::ui_reconcile_example_paths(pre)
          pre <- rec$input_files
          if (!is.null(pre$main_data) && nzchar(as.character(pre$main_data)[1])) {
            shiny::updateTextInput(session, "main_data", value = pre$main_data)
          }
          if (!is.null(pre$annotations) && nzchar(as.character(pre$annotations)[1])) {
            shiny::updateTextInput(session, "annotations", value = pre$annotations)
          }
          if (!is.null(pre$genome_regions) && nzchar(as.character(pre$genome_regions)[1])) {
            shiny::updateTextInput(session, "genome_regions", value = pre$genome_regions)
          }
          if (!is.null(pre$group_info) && nzchar(as.character(pre$group_info)[1])) {
            shiny::updateTextInput(session, "group_info", value = pre$group_info)
          }
          so <- pre$species_order %||% ""
          shiny::updateTextInput(session, "species_order", value = so)
          gfm <- pre$gene_function_mapping %||% ""
          shiny::updateTextInput(session, "gene_function_mapping", value = gfm)
          if (length(rec$cleared) > 0L) {
            shiny::updateCheckboxInput(session, "show_more", value = TRUE)
            data_notices(rec$notices)
          }
        }
        st0 <- cpopvar::ui_state_read(getOption("cpopvar.output_dir", tempdir()))
        src0 <- as.character(st0$input_source %||% "")[1]
        if (identical(src0, "snippy") || identical(src0, "merged")) {
          shiny::updateRadioButtons(session, "input_source", selected = src0)
        }
        if (is.list(st0$qc_copy) && nzchar(as.character(st0$qc_copy$copy_path %||% "")[1])) {
          qc_copy(st0$qc_copy)
        }
        hydrated(TRUE)
      }, session, "prefill", getOption("cpopvar.output_dir", tempdir()))
    })
    lapply(
      c("main_data", "annotations", "genome_regions", "group_info", "species_order", "gene_function_mapping"),
      function(id) {
        shiny::observeEvent(input[[id]], {
          cpopvar:::ui_safely({
            shiny::req(isTRUE(hydrated()))
            val <- input[[id]] %||% ""
            cur <- explicit_clears()
            if (!nzchar(as.character(val)[1])) {
              explicit_clears(union(cur, id))
            } else {
              explicit_clears(setdiff(cur, id))
            }
          }, session, paste0("clear_", id), getOption("cpopvar.output_dir", tempdir()))
        }, ignoreInit = TRUE)
      }
    )

    shiny::observeEvent(input$main_data, {
      cpopvar:::ui_safely({
        shiny::req(isTRUE(hydrated()))
        info <- qc_copy()
        cur_md <- as.character(input$main_data %||% "")[1]
        orig <- as.character(info$original_path %||% "")[1]
        copy <- as.character(info$copy_path %||% "")[1]
        if (!is.null(info) && nzchar(cur_md) &&
            !identical(normalizePath(cur_md, winslash = "/", mustWork = FALSE),
                       normalizePath(orig, winslash = "/", mustWork = FALSE)) &&
            !identical(normalizePath(cur_md, winslash = "/", mustWork = FALSE),
                       normalizePath(copy, winslash = "/", mustWork = FALSE))) {
          clear_qc_copy()
        }
        apply_reconcile(current_paths())
      }, session, "reconcile_example", getOption("cpopvar.output_dir", tempdir()))
    }, ignoreInit = TRUE)

    shiny::observeEvent(snippy$use_path(), {
      cpopvar:::ui_safely({
        path <- snippy$use_path()
        if (!is.null(path) && nzchar(path)) {
          shiny::updateTextInput(session, "main_data", value = path)
          snippy_open(FALSE)
        }
      }, session, "snippy_use", getOption("cpopvar.output_dir", tempdir()))
    }, ignoreInit = TRUE)

    apply_guessed_maps <- function(guess) {
      m <- guess$mappings %||% list()
      shiny::updateTextInput(session, "map_sample_id", value = m$sample_id %||% "sample_id")
      shiny::updateTextInput(session, "map_species", value = m$species %||% "species")
      shiny::updateTextInput(session, "map_position", value = m$position %||% "position")
      shiny::updateTextInput(session, "map_var_type", value = m$var_type %||% "var_type")
      shiny::updateTextInput(session, "map_ref_allele", value = m$ref_allele %||% "ref_allele")
      shiny::updateTextInput(session, "map_alt_allele", value = m$alt_allele %||% "alt_allele")
      shiny::updateTextInput(session, "map_region_type", value = m$region_type %||% "region_type")
      shiny::updateTextInput(session, "map_functional_annotation", value = m$functional_annotation %||% "functional_annotation")
      shiny::updateTextInput(session, "map_gene", value = m$gene %||% "gene")
      g <- guess$genome_regions %||% list()
      shiny::updateTextInput(session, "map_gr_species", value = g$species %||% "species")
      shiny::updateTextInput(session, "map_gr_lsc_start", value = g$lsc_start %||% "lsc_start")
      shiny::updateTextInput(session, "map_gr_lsc_end", value = g$lsc_end %||% "lsc_end")
      shiny::updateTextInput(session, "map_gr_ir_start", value = g$ir_start %||% "ir_start")
      shiny::updateTextInput(session, "map_gr_ir_end", value = g$ir_end %||% "ir_end")
      shiny::updateTextInput(session, "map_gr_ssc_start", value = g$ssc_start %||% "ssc_start")
      shiny::updateTextInput(session, "map_gr_ssc_end", value = g$ssc_end %||% "ssc_end")
      shiny::updateTextInput(session, "map_gr_total_length", value = g$total_length %||% "total_length")
      shiny::updateTextInput(session, "map_gr_special_handling", value = g$special_handling %||% "special_handling")
    }

    shiny::observe({
      cpopvar:::ui_safely({
        guess <- cpopvar:::ui_guess_column_mappings(input$main_data, input$genome_regions)
        apply_guessed_maps(guess)
        if (isTRUE(guess$ok)) {
          shiny::updateCheckboxInput(session, "show_mapping", value = FALSE)
        } else if (!is.null(input$main_data) && nzchar(input$main_data)) {
          shiny::updateCheckboxInput(session, "show_mapping", value = TRUE)
        }
      }, session, "guess_mapping", getOption("cpopvar.output_dir", tempdir()))
    })

    current_state <- shiny::reactive({
      info <- qc_copy()
      md <- input$main_data
      copy <- as.character(info$copy_path %||% "")[1]
      if (nzchar(copy) && file.exists(copy)) {
        md <- copy
      }
      list(
        input_files = list(
          main_data = md,
          annotations = input$annotations,
          genome_regions = input$genome_regions,
          group_info = input$group_info,
          species_order = input$species_order,
          gene_function_mapping = input$gene_function_mapping
        ),
        qc_copy = info,
        column_mappings = list(
          main_data = cpopvar:::ui_keep_mappings_in_header(
            list(
              sample_id = input$map_sample_id %||% "sample_id",
              species = input$map_species %||% "species",
              position = input$map_position %||% "position",
              var_type = input$map_var_type %||% "var_type",
              ref_allele = input$map_ref_allele %||% "ref_allele",
              alt_allele = input$map_alt_allele %||% "alt_allele",
              region_type = input$map_region_type %||% "region_type",
              functional_annotation = input$map_functional_annotation %||% "functional_annotation",
              gene = input$map_gene %||% "gene"
            ),
            md
          ),
          genome_regions = cpopvar:::ui_keep_mappings_in_header(
            list(
              species = input$map_gr_species %||% "species",
              lsc_start = input$map_gr_lsc_start %||% "lsc_start",
              lsc_end = input$map_gr_lsc_end %||% "lsc_end",
              ir_start = input$map_gr_ir_start %||% "ir_start",
              ir_end = input$map_gr_ir_end %||% "ir_end",
              ssc_start = input$map_gr_ssc_start %||% "ssc_start",
              ssc_end = input$map_gr_ssc_end %||% "ssc_end",
              total_length = input$map_gr_total_length %||% "total_length",
              special_handling = input$map_gr_special_handling %||% "special_handling"
            ),
            input$genome_regions
          )
        ),
        tasks = c("preprocessing", "filtering", "normalization")
      )
    })

    preflight <- shiny::reactive({
      md <- input$main_data
      facts <- character()
      rows <- NA_integer_
      if (is.null(md) || !nzchar(md)) {
        return(list(line = "Preflight: missing variants path.", details = "No variants file.", rows = rows))
      }
      if (!file.exists(md)) {
        return(list(line = "Preflight: variants file not found.", details = md, rows = rows))
      }
      n <- cpopvar:::ui_count_variant_samples(md)
      facts <- c(facts, sprintf("%s samples with ≥1 variant", n))
      guess <- cpopvar:::ui_guess_column_mappings(md, input$genome_regions)
      if (!isTRUE(guess$ok)) {
        facts <- c(facts, guess$reason %||% "column mapping failed")
      }
      if (length(guess$notices) > 0L) {
        facts <- c(facts, guess$notices)
      }
      rows <- cpopvar:::ui_count_csv_data_rows(md)
      if (!is.na(rows)) {
        facts <- c(facts, sprintf("%s variant rows", rows))
      }
      checked <- tryCatch(
        cpopvar::ui_validate_for_display(current_state()),
        error = function(e) list(valid = FALSE, error_count = 1L, warning_count = 0L,
                                 issues = list(list(severity = "error", message = e$message)))
      )
      line <- sprintf(
        "Preflight: %s. %s error(s), %s warning(s). %s",
        if (isTRUE(checked$valid)) "ready" else "not ready",
        checked$error_count %||% 0L,
        checked$warning_count %||% 0L,
        paste(facts, collapse = "; ")
      )
      details <- paste(
        vapply(checked$issues, function(x) paste(x$severity, x$message, sep = ": "), character(1)),
        collapse = "\n"
      )
      list(line = line, details = details, rows = rows)
    })

    output$data_notices <- shiny::renderUI({
      cpopvar:::ui_safely({
        msgs <- data_notices()
        if (is.null(msgs) || length(msgs) == 0L) {
          return(NULL)
        }
        shiny::div(
          class = "cpop-notice",
          lapply(as.character(msgs), function(m) shiny::p(m))
        )
      }, session, "data_notices", getOption("cpopvar.output_dir", tempdir()))
    })
    output$preflight_line <- shiny::renderText({
      cpopvar:::ui_safely(preflight()$line, session, "preflight_line", getOption("cpopvar.output_dir", tempdir()))
    })
    output$preflight_details <- shiny::renderText({
      cpopvar:::ui_safely(preflight()$details, session, "preflight_details", getOption("cpopvar.output_dir", tempdir()))
    })

    shiny::observeEvent(input$help_example, {
      if (is.function(navigate)) {
        navigate("help")
        session$sendCustomMessage("cpop-scroll", "help-example")
      }
    })

    qc_request <- shiny::reactiveVal(0L)
    shiny::observeEvent(input$src_snippy, {
      shiny::updateRadioButtons(session, "input_source", selected = "snippy")
    })
    shiny::observeEvent(input$src_merged, {
      shiny::updateRadioButtons(session, "input_source", selected = "merged")
    })
    shiny::observeEvent(input$input_source, {
      session$sendCustomMessage("cpop-choose", input$input_source)
      cpopvar:::ui_state_patch(
        getOption("cpopvar.output_dir", tempdir()),
        list(input_source = input$input_source)
      )
    }, ignoreNULL = TRUE)
    shiny::observeEvent(input$browse_snippy, {
      cpopvar:::ui_safely(set_path("snippy_root", directory = TRUE), session, "browse_snippy", getOption("cpopvar.output_dir", tempdir()))
    })
    shiny::observeEvent(input$run_qc, {
      cpopvar:::ui_safely({
        out <- getOption("cpopvar.output_dir", tempdir())
        st <- current_state()
        files <- st$input_files
        files$main_data <- input$main_data
        cpopvar:::ui_save_current_project(
          out,
          data = files,
          column_mappings = st$column_mappings,
          prep = cpopvar::ui_state_read(out)$prep
        )
      }, session, "autosave_project", getOption("cpopvar.output_dir", tempdir()))
      qc_request(shiny::isolate(qc_request()) + 1L)
    })

    list(
      open_snippy = snippy_open,
      state = current_state,
      preflight = preflight,
      hydrated = hydrated,
      explicit_clears = explicit_clears,
      qc_request = qc_request,
      snippy_root = shiny::reactive(input$snippy_root),
      input_source = shiny::reactive(input$input_source),
      user_main_data = shiny::reactive(input$main_data),
      qc_copy = qc_copy,
      set_qc_copy = persist_qc_copy,
      clear_qc_copy = clear_qc_copy
    )
  })
}
