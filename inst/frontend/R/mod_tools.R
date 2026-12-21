cpop_species_choices <- function(path, mappings = list()) {
  df <- cpopvar:::ui_read_csv_safe(path)
  if (is.null(df)) return(character())
  sp <- cpopvar:::ui_map_col(df, mappings, "species", c("species", "Species", "V2"))
  sp <- unique(as.character(sp[!is.na(sp) & nzchar(sp)]))
  sort(sp)
}

cpop_fig_card <- function(ns, id, title, desc, checked = TRUE, locked = FALSE, thumb = "bars", table_only = FALSE) {
  shiny::div(
    class = paste("cpop-fig", if (checked) "on", if (locked) "lock"),
    shiny::div(class = "cpop-fig-top",
      shiny::div(class = "th", cpop_fig_thumb(thumb)),
      if (locked) {
        shiny::div(class = "ck", shiny::checkboxInput(ns(id), NULL, value = TRUE), shiny::tags$small("always drawn"))
      } else {
        shiny::div(
          class = "ck", shiny::checkboxInput(ns(id), NULL, value = checked),
          # an analysis that writes tables and is not counted in "N figures"
          if (isTRUE(table_only)) shiny::tags$small(class = "cpop-table-only", "table only")
        )
      }
    ),
    shiny::div(class = "bd", shiny::div(class = "nm", title), shiny::div(class = "ds", desc))
  )
}

cpop_part_toggle <- function(id) {
  shiny::div(class = "cpop-part-toggle", shiny::checkboxInput(id, "Include", value = TRUE))
}

cpop_selected_species <- function(data_mod, input) {
  picked <- as.character(input$species %||% character())
  picked[nzchar(picked)]
}

mod_tool_form_ui <- function(id, kind) {
  ns <- shiny::NS(id)
  titles <- list(
    m01 = list(code = "M01", title = "Variant distribution", sub = "Where are the variants — by region type, along the genome, and what kind of changes are they?"),
    m02 = list(code = "M02", title = "Group comparison", sub = "Test whether variant density differs between groups. Choose the test, then what to compare."),
    hotspots = list(code = "M03", title = "Hotspots", sub = "Find the most variable genes (CDS) or intergenic spacers (IGS) in each species, and the hotspots shared across species."),
    m05 = list(code = "M05", title = "Hotspot atlas", sub = "Draw hotspots on genome maps of all species. Uses hotspot results you have already produced — nothing is re-analysed.")
  )
  meta <- titles[[kind]]
  shiny::tagList(
    cpop_page_header(
      meta$code, meta$title, meta$sub,
      tools = shiny::tagList(
        shiny::actionButton(ns("reset"), "Reset to defaults", class = "btn btn-outline-secondary btn-sm"),
        shiny::downloadButton(ns("dl_config"), "Download config", class = "btn btn-outline-secondary btn-sm")
      )
    ),
    if (identical(kind, "hotspots")) shiny::radioButtons(ns("hot_tab"), NULL, inline = TRUE, choices = c("CDS hotspots · M03" = "m03", "IGS hotspots · M04" = "m04"), selected = "m03"),
    cpop_panel(
      title = "1. Preprocessed data",
      right = "finished P01–P03 session",
      shiny::uiOutput(ns("data_box"))
    ),
    cpop_panel(title = "2. Analysis targets", shiny::uiOutput(ns("targets"))),
    shiny::uiOutput(ns("options")),
    shiny::div(
      class = "cpop-runbar",
      shiny::actionButton(ns("run"), paste("Run", toupper(kind)), class = "btn cpop-btn-go"),
      shiny::span(class = "say", shiny::textOutput(ns("say"), inline = TRUE))
    ),
    shiny::div(class = "cpop-local", shiny::span("Run on your own R or server:"), shiny::tags$code(shiny::textOutput(ns("cmd"), inline = TRUE))),
    shiny::p(class = "cpop-help", "This job uses a finished preprocessing session and does not re-run P01–P03.")
  )
}

mod_tool_form_server <- function(id, kind, data_mod, prep_mod, navigate, start_job, output_dir,
                                 current_page = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    open_browser <- cpop_file_browser_attach(input, output, session)
    out_dir <- function() output_dir %||% getOption("cpopvar.output_dir", tempdir())
    module_id <- shiny::reactive({
      if (identical(kind, "hotspots")) {
        if (identical(input$hot_tab, "m04")) "M04_igs_hotspot" else "M03_hotspot"
      } else if (identical(kind, "m01")) {
        "M01_distribution"
      } else if (identical(kind, "m02")) {
        "M02_comparative"
      } else {
        "M05_hotspot_ideogram"
      }
    })

    pre_list <- shiny::reactiveVal(list())
    refresh_pre <- function() {
      pre_list(tryCatch(cpopvar::ui_list_complete_pre_sessions(out_dir()), error = function(e) list()))
    }
    shiny::observeEvent(
      if (is.function(current_page)) current_page() else kind,
      {
        page_id <- if (identical(kind, "hotspots")) "hotspots" else kind
        vis <- TRUE
        if (is.function(current_page)) {
          vis <- identical(current_page(), page_id)
        }
        if (isTRUE(vis)) {
          refresh_pre()
          refresh_mod_sessions()
        }
      },
      ignoreNULL = FALSE
    )
    pre_sessions <- shiny::reactive(pre_list())
    browse_pre <- shiny::reactiveVal(NULL)
    mod_sessions <- shiny::reactiveVal(list(m03 = list(), m04 = list()))
    refresh_mod_sessions <- function() {
      listed <- tryCatch(cpopvar::ui_list_sessions(out_dir()), error = function(e) list())
      mod_sessions(list(
        m03 = tryCatch(cpopvar::ui_filter_sessions_by_module(listed, "M03_hotspot"), error = function(e) list()),
        m04 = tryCatch(cpopvar::ui_filter_sessions_by_module(listed, "M04_igs_hotspot"), error = function(e) list())
      ))
    }

    output$data_box <- shiny::renderUI({
      listed <- tryCatch(pre_sessions(), error = function(e) list())
      extra <- browse_pre()
      ids <- vapply(listed, function(s) s$session_id, character(1))
      labs <- vapply(listed, function(s) s$label, character(1))
      if (!is.null(extra) && isTRUE(extra$ok)) {
        if (!extra$session_id %in% ids) {
          ids <- c(extra$session_id, ids)
          labs <- c(extra$label %||% extra$session_id, labs)
        }
      }
      default_id <- if (length(ids)) ids[[1]] else ""
      picked <- shiny::isolate(input$pre_source) %||% default_id
      if (!length(picked) || !picked %in% ids) picked <- default_id
      hit <- Filter(function(s) identical(s$session_id, picked), listed)
      if (!length(hit) && !is.null(extra) && identical(extra$session_id, picked)) {
        hit <- list(extra)
      }
      summary_txt <- if (length(hit)) cpopvar:::ui_pre_readonly_summary(hit[[1]]) else ""
      shiny::tagList(
        if (length(ids) == 0L) {
          shiny::div(
            class = "cpop-stale",
            shiny::p("Run preprocessing first."),
            shiny::actionButton(ns("to_prep"), "Go to Preprocessing", class = "btn btn-sm btn-primary")
          )
        } else {
          shiny::tagList(
            shiny::selectizeInput(
              ns("pre_source"), "Preprocessed data",
              choices = stats::setNames(ids, labs), selected = picked, width = "100%",
              options = list(maxItems = 1, dropdownParent = "body")
            ),
            shiny::actionButton(ns("browse_pre"), "Browse…", class = "btn btn-sm btn-outline-secondary"),
            if (nzchar(summary_txt)) {
              shiny::tagList(
                shiny::p(class = "cpop-help", summary_txt),
                shiny::actionLink(ns("open_pre"), sprintf("Open preprocessing %s", picked))
              )
            }
          )
        },
        if (!is.null(extra) && !isTRUE(extra$ok)) {
          shiny::p(class = "cpop-help", extra$message %||% "That folder is not a complete preprocessing session.")
        }
      )
    })
    shiny::observeEvent(input$to_input, navigate("input"))
    shiny::observeEvent(input$to_prep, navigate("prep"))
    shiny::observeEvent(input$change, navigate("input"))
    shiny::observeEvent(input$browse_pre, {
      cpopvar:::ui_safely({
        open_browser(
          directory = TRUE,
          current_path = "",
          on_select = function(path) {
            if (is.na(path) || !nzchar(path)) {
              return()
            }
            chk <- cpopvar::ui_validate_pre_session(path)
            if (isTRUE(chk$ok)) {
              sp <- cpopvar:::ui_pre_species_from_processed(chk$path)
              chk$n_species <- length(sp)
              chk$species <- sp
              chk$completed <- cpopvar:::ui_pre_completed_time(chk$path)
              chk$label <- cpopvar:::ui_pre_choice_label(chk)
              chk$config <- cpopvar:::ui_session_config(chk$path)
            }
            browse_pre(chk)
            if (isTRUE(chk$ok)) {
              shiny::updateSelectizeInput(session, "pre_source", selected = chk$session_id)
            }
          }
        )
      }, session, "browse_pre", out_dir())
    })
    shiny::observeEvent(input$open_pre, {
      sid <- input$pre_source
      if (!is.null(sid) && nzchar(sid)) {
        navigate("result", job = sid)
      }
    })

    selected_pre <- shiny::reactive({
      listed <- tryCatch(pre_sessions(), error = function(e) list())
      extra <- browse_pre()
      sid <- input$pre_source
      hit <- Filter(function(s) identical(s$session_id, sid), listed)
      if (length(hit)) return(hit[[1]])
      if (!is.null(extra) && isTRUE(extra$ok) && (is.null(sid) || identical(extra$session_id, sid))) {
        return(extra)
      }
      if (length(listed)) listed[[1]] else NULL
    })

    species_pool <- shiny::reactive({
      pre <- selected_pre()
      if (!is.null(pre$path)) {
        sp <- pre$species %||% cpopvar:::ui_pre_species_from_processed(pre$path)
        if (length(sp)) return(sort(unique(as.character(sp))))
      }
      st <- data_mod$state()
      cpop_species_choices(st$input_files$main_data, st$column_mappings %||% list())
    })

    observed_types <- shiny::reactive({
      pre <- selected_pre()
      if (!is.null(pre$path)) {
        return(cpopvar::ui_pre_observed_types(pre$path))
      }
      list(
        var_types = cpopvar:::ui_form_var_types(),
        region_types = cpopvar:::ui_form_region_types(),
        genome_regions = cpopvar:::ui_form_genome_regions()
      )
    })

    output$targets <- shiny::renderUI({
      sp <- species_pool()
      obs <- observed_types()
      def_vt <- cpopvar:::ui_default_var_types_for_module(module_id())
      if (length(def_vt) == 0L) def_vt <- cpopvar:::ui_form_var_types()
      vt_choices <- unique(c(intersect(cpopvar:::ui_form_var_types(), obs$var_types %||% character()), obs$var_types %||% character()))
      if (length(vt_choices) == 0L) vt_choices <- cpopvar:::ui_form_var_types()
      vt_sel <- intersect(def_vt, vt_choices)
      rt_choices <- unique(c(obs$region_types %||% character(), cpopvar:::ui_form_region_types()))
      if (length(rt_choices) == 0L) rt_choices <- cpopvar:::ui_form_region_types()
      gr_choices <- unique(c(obs$genome_regions %||% character(), cpopvar:::ui_form_genome_regions()))
      hint <- cpopvar::ui_unknown_type_hint(obs$var_types, obs$region_types)
      shiny::tagList(
        shiny::selectizeInput(
          ns("species"), "Species",
          choices = sp, selected = sp, multiple = TRUE, width = "100%",
          options = list(plugins = list("remove_button"), hideSelected = FALSE, closeAfterSelect = FALSE)
        ),
        shiny::div(
          class = "cpop-sp-head",
          shiny::span(class = "cpop-sp-count", shiny::textOutput(ns("sp_count"), inline = TRUE)),
          shiny::actionLink(ns("sp_all"), "Select all"),
          shiny::span(" · "),
          shiny::actionLink(ns("sp_clear"), "Clear")
        ),
        if (!identical(kind, "m05")) shiny::checkboxGroupInput(ns("var_types"), "Variant types", inline = TRUE, choices = vt_choices, selected = vt_sel),
        if (identical(kind, "m01")) shiny::checkboxGroupInput(
          ns("region_types"), "Region types", inline = TRUE,
          choices = rt_choices,
          selected = intersect(c("CDS", "IGS", "intron", "RNA"), rt_choices)
        ),
        if (identical(kind, "m02")) shiny::tagList(
          shiny::checkboxGroupInput(
            ns("region_types"), "Region types", inline = TRUE,
            choices = rt_choices,
            selected = intersect(c("CDS", "IGS", "intron"), rt_choices)
          ),
          shiny::checkboxGroupInput(
            ns("genome_regions"), "Genome regions", inline = TRUE,
            choices = gr_choices,
            selected = intersect(c("LSC", "IRA", "SSC"), gr_choices)
          ),
          shiny::span(
            shiny::radioButtons(ns("pool_types"), NULL, inline = TRUE, choices = c("Pool all types" = "pool", "Each type separately" = "each"), selected = "pool"),
            cpop_help("Pool all types: merge variant types into one density before the test. Each type separately: run the same test once per variant type.")
          )
        ),
        if (identical(kind, "hotspots") && identical(input$hot_tab, "m04")) shiny::p("Region: IGS (fixed for this tab)"),
        if (identical(kind, "hotspots") && !identical(input$hot_tab, "m04")) shiny::p("Region: CDS (fixed for this tab)"),
        if (nzchar(hint)) shiny::p(class = "cpop-help", hint)
      )
    })
    output$sp_count <- shiny::renderText({
      pool <- species_pool()
      nsp <- length(pool)
      picked <- as.character(input$species %||% character())
      picked <- picked[nzchar(picked)]
      sprintf("%s / %s selected", length(picked), nsp)
    })
    shiny::observeEvent(input$sp_all, {
      sp <- species_pool()
      shiny::updateSelectizeInput(session, "species", selected = sp)
    })
    shiny::observeEvent(input$sp_clear, shiny::updateSelectizeInput(session, "species", selected = character()))
    shiny::observe({
      if (!identical(kind, "hotspots")) return()
      n_avail <- length(cpop_selected_species(data_mod, input))
      max_n <- max(1L, n_avail)
      cur <- shiny::isolate(input$min_species)
      if (is.null(cur)) return()
      val <- min(as.numeric(cur), max_n)
      if (!is.finite(val)) val <- min(3, max_n)
      shiny::updateSliderInput(session, "min_species", max = max_n, value = val)
    })
    output$shared_rule_slider <- shiny::renderUI({
      n_avail <- length(cpop_selected_species(data_mod, input))
      max_n <- max(1L, n_avail)
      mode <- input$threshold_mode %||% "absolute"
      if (identical(mode, "ratio")) {
        shiny::sliderInput(
          ns("min_species_ratio"),
          "P % of selected species",
          min = 0.05, max = 1, value = 0.25, step = 0.05
        )
      } else {
        shiny::sliderInput(
          ns("min_species"),
          "N species",
          min = 1, max = max_n, value = min(3L, max_n), step = 1
        )
      }
    })

    output$options <- shiny::renderUI({
      if (identical(kind, "m01")) {
        return(shiny::tagList(
          cpop_panel(title = "Region overview", number = "A", right = cpop_part_toggle(ns("part_a")),
            shiny::p("How variant density differs among CDS, IGS, intron and RNA, in each species."),
            shiny::div(class = "cpop-gal",
              cpop_fig_card(ns, "fig_region_density", "Density by region", "density curves per region type", thumb = "bars"),
              cpop_fig_card(ns, "fig_region_boxplot_composite", "Box plots", "density per region, all species", thumb = "box"),
              cpop_fig_card(ns, "fig_histogram", "Histogram", "how often each density value occurs", thumb = "hist"),
              cpop_fig_card(ns, "fig_enhanced_pie_matrix", "Composition pies", "share of variant types per species × region", thumb = "pie")
            ),
            shiny::selectInput(
              ns("outlier_rule"),
              "Outlier rule",
              choices = c("IQR 1.5×" = "IQR_1.5", "modified Z 3.5" = "modified_Z_3.5", "Z 3" = "Z_3"),
              selected = "IQR_1.5"
            ),
            shiny::p(class = "cpop-help", "Outliers are only marked on plots; they are never removed from any test.")
          ),
          cpop_panel(title = "Genome map and neighbours", number = "B", right = cpop_part_toggle(ns("part_b")),
            shiny::p("Where variants cluster along the plastome, and whether a gene and its neighbouring IGS vary together."),
            shiny::div(class = "cpop-gal",
              cpop_fig_card(ns, "fig_chromosome_distribution", "Variant density map", "snp vs INDEL · snp vs regions · INDEL vs regions", thumb = "map"),
              cpop_fig_card(ns, "fig_poigs_gene_correlation", "Gene–neighbour correlation", "CDS vs adjacent IGS density", thumb = "corr")
            ),
            shiny::radioButtons(ns("window_size"), "Window size", inline = TRUE, choices = c("500" = 500, "1000" = 1000, "2000" = 2000, "5000" = 5000), selected = "2000"),
            shiny::sliderInput(ns("min_pairs"), "Min. gene–IGS pairs per species", min = 1, max = 20, value = 1)
          ),
          cpop_panel(title = "Variant features", number = "C", right = cpop_part_toggle(ns("part_c")),
            shiny::p("Synonymous vs non-synonymous SNPs in CDS, INDEL length and sharing in IGS, and differences among LSC / IR / SSC."),
            shiny::div(class = "cpop-gal",
              cpop_fig_card(ns, "fig_cds_snp_annotation", "Synonymous / non-syn. SNPs", "S/N per gene and species", thumb = "snp"),
              cpop_fig_card(ns, "fig_igs_variant_features", "IGS INDEL features", "length and species sharing of INDELs", thumb = "bars"),
              cpop_fig_card(ns, "fig_genome_region_stats", "LSC / IR / SSC statistics", "variant density by genome region", thumb = "map")
            ),
            shiny::sliderInput(ns("min_sites"), "Min. SNP sites per gene for S/N", min = 1, max = 20, value = 1),
            shiny::sliderInput(ns("min_shared_indel"), "Min. species for a shared INDEL", min = 1, max = 20, value = 3)
          ),
          bslib::accordion(bslib::accordion_panel("Advanced parameters",
            shiny::sliderInput(
              ns("majority"),
              shiny::span(
                "majority rule",
                cpop_help("At a CDS SNP site, the synonymous or non-synonymous label is kept only when that annotation reaches this fraction of individuals; otherwise the site is treated as mixed. The same threshold is used for S/N ratios in CDS SNP annotation and in LSC/IR/SSC (Part C) statistics.")
              ),
              min = 0.5, max = 1, value = 0.65, step = 0.01
            ),
            shiny::sliderInput(
              ns("min_indel_len"),
              shiny::span(
                "min. INDEL length",
                cpop_help("INDELs shorter than this length are omitted from IGS INDEL length statistics (the filtered length distribution and boxplots).")
              ),
              min = 1, max = 10, value = 1
            )
          ))
        ))
      }
      if (identical(kind, "m02")) {
        return(shiny::tagList(
          cpop_panel(
            title = "3. Test design", key = TRUE,
            shiny::radioButtons(ns("m02_mode"), "Test", inline = TRUE, choices = c("Single-factor" = "single", "Two-factor" = "dual", "Both" = "both"), selected = "single"),
            shiny::uiOutput(ns("m02_flow")),
            shiny::uiOutput(ns("m02_settings")),
            shiny::radioButtons(ns("alpha"), "Significance level α", inline = TRUE, choices = c("0.01" = 0.01, "0.05" = 0.05, "0.10" = 0.10), selected = "0.05")
          ),
          cpop_panel(
            title = "4. Outputs",
            shiny::p(class = "cpop-help", "Always written: statistics report (txt) and machine-readable test / post-hoc tables (CSV)."),
            shiny::div(class = "cpop-gal",
              cpop_fig_card(ns, "fig_m02_box", "Box plots with significance", "always drawn; stars mark significant pairs", locked = TRUE, thumb = "test")
            )
          )
        ))
      }
      if (identical(kind, "hotspots")) {
        plots <- if (identical(input$hot_tab, "m04")) {
          shiny::tagList(
            cpop_fig_card(ns, "fig_m04_heat", "Global heatmap", "always drawn for IGS", locked = TRUE, thumb = "heatmap"),
            cpop_fig_card(ns, "fig_m04_core", "Core heatmap", "always drawn for IGS", locked = TRUE, thumb = "heatmap"),
            cpop_fig_card(ns, "fig_upset", "UpSet", "which hotspots are shared by which species", thumb = "upset"),
            cpop_fig_card(ns, "fig_stat", "Sharing test", "species-stratified permutation: is recurrence higher than within-species random assignment", thumb = "test"),
            cpop_fig_card(ns, "fig_rank_concordance", "Threshold-free rank test", "within-species rank-label permutation without a hotspot threshold", thumb = "test")
          )
        } else {
          shiny::tagList(
            cpop_fig_card(ns, "fig_global_heatmap", "Global heatmap", "density of every gene in every species", thumb = "heatmap"),
            cpop_fig_card(ns, "fig_global_pca", "PCA", "species grouped by gene-density profile", thumb = "pca"),
            cpop_fig_card(ns, "fig_upset", "UpSet", "which hotspots are shared by which species", checked = TRUE, thumb = "upset"),
            cpop_fig_card(ns, "fig_hotspot_correlation", "Hotspot correlation", "do hotspot genes vary together across species", checked = FALSE, thumb = "corr"),
            cpop_fig_card(ns, "fig_dual_enrichment", "Function enrichment", "gene categories over-represented among hotspots; a figure is added only when one is significant", thumb = "enrich", table_only = TRUE),
            cpop_fig_card(ns, "fig_statistical_test", "Sharing test", "species-stratified permutation: is recurrence higher than within-species random assignment", thumb = "test"),
            cpop_fig_card(ns, "fig_rank_concordance", "Threshold-free rank test", "within-species rank-label permutation without a hotspot threshold", thumb = "test")
          )
        }
        n_pool <- length(shiny::isolate(species_pool()))
        max_n <- max(1L, n_pool)
        return(shiny::tagList(
          cpop_panel(title = "3. Hotspot rule",
            shiny::sliderInput(ns("top_pct"), "Candidate: top X % of genes in each species", min = 5, max = 50, value = 25),
            cpop_help("Each species’ genes are ranked by density; the top X % become candidates."),
            shiny::radioButtons(
              ns("threshold_mode"),
              "Shared if found in at least",
              choices = c("N species" = "absolute", "P % of species" = "ratio"),
              selected = "absolute"
            ),
            shiny::uiOutput(ns("shared_rule_slider"))
          ),
          cpop_panel(title = "4. Figures to draw", key = TRUE, shiny::div(class = "cpop-gal", plots)),
          bslib::accordion(bslib::accordion_panel("Advanced parameters",
            shiny::numericInput(ns("n_permutations"), "Permutations (B)", value = 9999, min = 99, max = 99999, step = 1),
            shiny::numericInput(ns("permutation_seed"), "Permutation seed", value = 20251104, min = 1, step = 1),
            shiny::numericInput(ns("rank_permutation_seed"), "Rank-test seed", value = 20260915, min = 1, step = 1),
            cpop_help("The two seeds are fixed values in the default configuration so a run can be reproduced. Change them only to check whether conclusions stay stable."),
            cpop_help("H0: within each species, hotspot labels are randomly reassigned among nonzero-frequency loci, keeping that species' hotspot count. Species do not exchange data. The smallest possible p is 1/(B+1).")
          ))
        ))
      }
      sessions_m03 <- mod_sessions()$m03
      sessions_m04 <- mod_sessions()$m04
      lab3 <- if (length(sessions_m03)) vapply(sessions_m03, function(s) s$session_id, character(1)) else character()
      lab4 <- if (length(sessions_m04)) vapply(sessions_m04, function(s) s$session_id, character(1)) else character()
      shiny::tagList(
        cpop_panel(
          title = "3. Hotspots to draw", key = TRUE,
          shiny::radioButtons(ns("hotspot_sources"), "Draw", choices = c("CDS hotspots only" = "CDS", "IGS hotspots only" = "IGS", "CDS + IGS" = "both"), selected = "CDS"),
          shiny::selectInput(ns("m03_run"), "CDS hotspots from a finished M03 run", choices = lab3, selected = if (length(lab3)) lab3[[1]] else NULL),
          shiny::selectInput(ns("m04_run"), "IGS hotspots from a finished M04 run", choices = lab4, selected = if (length(lab4)) lab4[[1]] else NULL),
          if (length(lab3) == 0L) shiny::p("No M03 run yet — ", shiny::actionLink(ns("to_hot"), "run CDS hotspots")),
          shiny::checkboxInput(ns("show_ir"), "Show LSC / IR / SSC boundaries", value = TRUE),
          shiny::uiOutput(ns("source_stale")),
          shiny::p(class = "cpop-help", "Not the same as M01’s variant density map: M01 shows where variants are dense along the genome; M05 shows where the hotspot genes / spacers are."),
          cpop_help("M05 plots hotspot coordinates from the chosen M03/M04 runs. If those runs are Modified, remap after re-running them.")
        ),
        cpop_panel(
          title = "4. Figures",
          shiny::div(class = "cpop-gal",
            cpop_fig_card(ns, "fig_m05_atlas", "Hotspot atlas", "one bar per species; hotspots as markers, regions shaded", locked = TRUE, thumb = "atlas"),
            cpop_fig_card(ns, "fig_m05_table", "Hotspot table", "coordinates of every plotted hotspot (CSV)", locked = TRUE, thumb = "table")
          )
        )
      )
    })

    output$m02_flow <- shiny::renderUI({
      a <- as.numeric(input$alpha %||% 0.05)
      if (!is.finite(a)) a <- 0.05
      shiny::div(
        class = "cpop-flow",
        shiny::div(
          class = "cpop-flow-step",
          shiny::div(class = "cpop-flow-n", "1. Check assumptions"),
          shiny::p(sprintf("Shapiro–Wilk (normality in each group) and Levene (equal variances). A group fails if its Shapiro p < α or Levene p < α (α = %s).", a))
        ),
        shiny::div(
          class = "cpop-flow-step",
          shiny::div(class = "cpop-flow-n", "2. Choose test"),
          shiny::p(sprintf("All groups pass → ANOVA. Any Shapiro p < %s or Levene p < %s → Kruskal–Wallis.", a, a))
        ),
        shiny::div(
          class = "cpop-flow-step",
          shiny::div(class = "cpop-flow-n", "3. Post-hoc"),
          shiny::p(sprintf("If p < %s and there are more than 2 groups: Tukey HSD (parametric) or Dunn with BH correction (non-parametric).", a))
        )
      )
    })

    output$m02_settings <- shiny::renderUI({
      gi <- tryCatch(data_mod$state()$input_files$group_info, error = function(e) NULL)
      ch <- cpopvar:::ui_compare_by_choices(gi)
      mode <- input$m02_mode %||% "single"
      shiny::tagList(
        if (mode %in% c("single", "both")) shiny::checkboxGroupInput(
          ns("m02_factors"), "Factors (one test each)", inline = TRUE,
          choices = ch, selected = setdiff(ch, "var_type")
        ),
        if (mode %in% c("dual", "both")) shiny::div(
          class = "cpop-pair-builder",
          shiny::div(
            class = "cpop-pair-build-left",
            shiny::tags$h4("Factor pairs"),
            shiny::div(
              class = "cpop-pair-selects",
              shiny::selectInput(ns("pair_a"), "Primary (x-axis)", choices = ch, selected = if ("Phylogeny" %in% ch) "Phylogeny" else ch[[1]]),
              shiny::selectInput(ns("pair_b"), "Secondary (colour)", choices = ch, selected = if ("genome_region" %in% ch) "genome_region" else ch[[min(2L, length(ch))]])
            ),
            shiny::uiOutput(ns("m02_add_btn"))
          ),
          shiny::div(
            class = "cpop-pair-build-right",
            shiny::uiOutput(ns("pair_chips")),
            shiny::div(
              class = "cpop-pair-actions",
              shiny::actionButton(ns("add_all_pairs"), "Add all valid pairs", class = "btn btn-sm btn-outline-secondary"),
              shiny::actionButton(ns("clear_pairs"), "Clear", class = "btn btn-sm btn-outline-secondary")
            )
          )
        ),
        if (mode %in% c("dual", "both")) shiny::p(
          class = "cpop-help",
          "Two-factor tests compare the primary factor inside each level of the secondary factor. Pairwise p-values are BH-adjusted across the whole figure; overall tests are BH-adjusted within the figure. Interaction is not tested."
        ),
        shiny::tagList(
          shiny::radioButtons(
            ns("test_framework"),
            "Test framework",
            choices = c("Standard (records as independent)" = "standard"),
            selected = "standard"
          ),
          shiny::tags$div(
            class = "radio disabled cpop-coming-soon",
            shiny::tags$label(
              shiny::tags$input(type = "radio", disabled = "disabled"),
              "Phylogeny-aware (PGLS; requires a species tree) — coming soon"
            )
          )
        )
      )
    })
    output$m02_add_btn <- shiny::renderUI({
      same <- identical(input$pair_a %||% "", input$pair_b %||% "")
      shiny::actionButton(ns("add_pair"), "Add", class = "btn btn-sm btn-primary", disabled = isTRUE(same))
    })

    m02_pairs <- shiny::reactiveVal(cpopvar:::ui_m02_baseline_pairs())
    shiny::observeEvent(input$add_pair, {
      gi <- tryCatch(data_mod$state()$input_files$group_info, error = function(e) NULL)
      ch <- cpopvar:::ui_compare_by_choices(gi)
      m02_pairs(cpopvar:::ui_m02_add_pair(m02_pairs(), input$pair_a, input$pair_b, ch))
    })
    shiny::observeEvent(input$add_all_pairs, {
      gi <- tryCatch(data_mod$state()$input_files$group_info, error = function(e) NULL)
      ch <- cpopvar:::ui_compare_by_choices(gi)
      m02_pairs(cpopvar:::ui_m02_all_valid_pairs(ch))
    })
    shiny::observeEvent(input$clear_pairs, {
      m02_pairs(list())
    })
    shiny::observeEvent(input$rm_pair, {
      m02_pairs(cpopvar:::ui_m02_remove_pair(m02_pairs(), input$rm_pair))
    })
    output$pair_chips <- shiny::renderUI({
      pool <- identical(input$pool_types %||% "pool", "pool")
      pr <- m02_pairs()
      n <- cpopvar:::ui_count_active_m02_tests("dual", character(), pr, pool)
      shiny::tagList(
        shiny::tags$h4(sprintf("Pairs to test (%s)", n$dual)),
        if (length(pr) == 0L) shiny::p(class = "cpop-help", "No pairs listed."),
        shiny::div(lapply(seq_along(pr), function(i) {
          p <- pr[[i]]
          skipped <- pool && cpopvar:::ui_pair_uses_var_type(p)
          cls <- if (skipped) "cpop-pair-chip dim" else "cpop-pair-chip"
          note <- if (skipped) shiny::tags$small(" skipped while variant types are pooled") else NULL
          shiny::span(
            class = cls,
            paste(p[[1]], "\u00d7", p[[2]]),
            note,
            shiny::tags$button(
              type = "button",
              class = "cpop-pair-x",
              onclick = sprintf("Shiny.setInputValue('%s', %s, {priority:'event'})", ns("rm_pair"), i),
              "\u2715"
            )
          )
        }))
      )
    })

    shiny::observeEvent(list(input$species, data_mod$state()), {
      n <- length(cpop_selected_species(data_mod, input))
      if (n < 1L) n <- 1L
      cur <- as.integer(input$min_species %||% min(3L, n))
      shiny::updateSliderInput(session, "min_species", min = 1, max = n, value = min(cur, n))
    }, ignoreNULL = FALSE)

    collect_form <- function() {
      figs_m01 <- c(
        if (isTRUE(input$fig_region_density)) "region_density",
        if (isTRUE(input$fig_region_boxplot_composite)) "region_boxplot_composite",
        if (isTRUE(input$fig_histogram)) "histogram",
        if (isTRUE(input$fig_enhanced_pie_matrix)) "enhanced_pie_matrix",
        if (isTRUE(input$fig_chromosome_distribution)) "chromosome_distribution",
        if (isTRUE(input$fig_poigs_gene_correlation)) "poigs_gene_correlation",
        if (isTRUE(input$fig_cds_snp_annotation)) "cds_snp_annotation",
        if (isTRUE(input$fig_igs_variant_features)) "igs_variant_features",
        if (isTRUE(input$fig_genome_region_stats)) "genome_region_stats"
      )
      m03_plots <- c(
        if (isTRUE(input$fig_global_heatmap) || is.null(input$fig_global_heatmap)) "global_heatmap",
        if (isTRUE(input$fig_global_pca) || is.null(input$fig_global_pca)) "global_pca",
        if (isTRUE(input$fig_upset) || is.null(input$fig_upset)) "upset",
        if (isTRUE(input$fig_hotspot_correlation)) "hotspot_correlation",
        if (isTRUE(input$fig_dual_enrichment) || is.null(input$fig_dual_enrichment)) "dual_enrichment",
        if (isTRUE(input$fig_statistical_test) || is.null(input$fig_statistical_test)) "statistical_test",
        if (isTRUE(input$fig_rank_concordance) || is.null(input$fig_rank_concordance)) "rank_concordance"
      )
      m04_plots <- c(
        if (isTRUE(input$fig_upset) || is.null(input$fig_upset)) "upset",
        if (isTRUE(input$fig_stat) || is.null(input$fig_stat)) "statistical_test",
        if (isTRUE(input$fig_rank_concordance) || is.null(input$fig_rank_concordance)) "rank_concordance"
      )
      m03_path <- NULL
      m04_path <- NULL
      if (!is.null(input$m03_run) && nzchar(input$m03_run %||% "")) {
        hits <- mod_sessions()$m03
        hit <- Filter(function(s) identical(s$session_id, input$m03_run), hits)
        if (length(hit)) {
          m03_path <- file.path(hit[[1]]$path, "results", "plots", "M03_hotspot", "M03_hotspot", "M03_core_shared_hotspots.csv")
        }
      }
      if (!is.null(input$m04_run) && nzchar(input$m04_run %||% "")) {
        hits <- mod_sessions()$m04
        hit <- Filter(function(s) identical(s$session_id, input$m04_run), hits)
        if (length(hit)) {
          m04_path <- file.path(hit[[1]]$path, "results", "plots", "M04_poigs_hotspot_engine", "M04_igs_hotspot", "M04_core_shared_poigs_hotspots.csv")
        }
      }
      list(
        species = cpop_selected_species(data_mod, input),
        var_types = as.character(input$var_types %||% character()),
        region_types = as.character(input$region_types %||% character()),
        genome_regions = as.character(input$genome_regions %||% character()),
        m01_parts = c(if (isTRUE(input$part_a) || is.null(input$part_a)) "A", if (isTRUE(input$part_b) || is.null(input$part_b)) "B", if (isTRUE(input$part_c) || is.null(input$part_c)) "C"),
        m01_figures = figs_m01,
        window_size = as.integer(input$window_size %||% 2000),
        min_pairs_per_species = as.integer(input$min_pairs %||% 1),
        min_sites_per_gene = as.integer(input$min_sites %||% 1),
        min_species_shared_indel = as.integer(input$min_shared_indel %||% 3),
        majority_rule_threshold = as.numeric(input$majority %||% 0.65),
        min_indel_length = as.integer(input$min_indel_len %||% 1),
        outlier_rule = as.character(input$outlier_rule %||% "IQR_1.5")[1],
        outlier_detection = TRUE,
        pool_types = input$pool_types %||% "pool",
        m02_mode = input$m02_mode %||% "single",
        m02_factors = {
          fac <- as.character(input$m02_factors %||% character())
          if (length(fac) == 0L && (input$m02_mode %||% "single") %in% c("single", "both")) {
            fac <- c("region_type", "genome_region", "Phylogeny", "Life_form", "Status")
          }
          fac
        },
        m02_pairs = m02_pairs(),
        alpha = as.numeric(input$alpha %||% 0.05),
        test_framework = {
          tf <- as.character(input$test_framework %||% "standard")[1]
          if (!identical(tf, "standard")) "standard" else tf
        },
        top_pct = as.numeric(input$top_pct %||% 25),
        min_species = as.integer(input$min_species %||% 3),
        threshold_mode = input$threshold_mode %||% "absolute",
        min_species_ratio = as.numeric(input$min_species_ratio %||% 0.25),
        n_permutations = as.integer(input$n_permutations %||% 9999),
        permutation_seed = as.integer(input$permutation_seed %||% 20251104),
        rank_permutation_seed = as.integer(input$rank_permutation_seed %||% 20260915),
        m03_plots = m03_plots,
        m04_plots = m04_plots,
        hotspot_sources = input$hotspot_sources %||% "CDS",
        m03_hotspots_path = m03_path,
        m04_hotspots_path = m04_path,
        show_ir_boundaries = isTRUE(input$show_ir %||% TRUE),
        skip_preprocess = !is.null(selected_pre()$path),
        pre_session_id = selected_pre()$session_id %||% NULL,
        pre_session_path = selected_pre()$path %||% NULL
      )
    }

    output$say <- shiny::renderText({
      form <- collect_form()
      nsp <- length(form$species)
      if (identical(kind, "m05")) {
        return(sprintf("Draw %s hotspots on genome maps of %s species, with LSC / IR / SSC boundaries %s.",
          form$hotspot_sources, nsp, if (form$show_ir_boundaries) "on" else "off"))
      }
      if (identical(kind, "m02")) {
        n <- cpopvar:::ui_count_active_m02_tests(form$m02_mode, form$m02_factors, form$m02_pairs, identical(form$pool_types, "pool"))
        extra <- if (identical(form$m02_mode, "dual") || identical(form$m02_mode, "both")) {
          sprintf(" %s of %s listed pairs after dropping var_type while pooling.", n$dual, length(form$m02_pairs))
        } else {
          ""
        }
        return(sprintf("For %s species, pooled variant types: %s tests at α = %s, post-hoc where significant.%s", nsp, n$total, form$alpha, extra))
      }
      if (identical(kind, "hotspots")) {
        return(sprintf("In %s species, use %s to find each species’ top %s %% genes; shared if in ≥%s species; will run %s.",
          nsp, paste(form$var_types, collapse = ", "), form$top_pct, form$min_species,
          cpopvar:::ui_form_work_phrase(module_id(), form)))
      }
      nfig <- cpopvar:::ui_count_form_figure_views("M01_distribution", form)
      sprintf(
        "For %s species, describe %s variant types: will run %s (%s key figures + %s alternative views).",
        nsp, length(form$var_types), cpopvar:::ui_form_work_phrase("M01_distribution", form), nfig$core, nfig$alt
      )
    })
    output$cmd <- shiny::renderText(cpopvar:::ui_local_run_command(module_id()))

    shiny::observeEvent(input$to_hot, navigate("hotspots"))
    shiny::observe({
      pre <- tryCatch(selected_pre(), error = function(e) NULL)
      ready <- !is.null(pre$path)
      page_id <- if (identical(kind, "hotspots")) "hotspots" else kind
      vis <- TRUE
      if (is.function(current_page)) {
        vis <- identical(current_page(), page_id)
      }
      if (identical(kind, "m05")) {
        form <- tryCatch(collect_form(), error = function(e) NULL)
        src <- form$hotspot_sources %||% "CDS"
        if (src %in% c("CDS", "both") && (is.null(form$m03_hotspots_path) || !nzchar(form$m03_hotspots_path %||% ""))) {
          ready <- FALSE
        }
        if (src %in% c("IGS", "both") && (is.null(form$m04_hotspots_path) || !nzchar(form$m04_hotspots_path %||% ""))) {
          ready <- FALSE
        }
      }
      shiny::updateActionButton(session, "run", disabled = !isTRUE(ready && vis))
    })
    shiny::observeEvent(input$run, {
      cpopvar:::ui_safely({
        form0 <- collect_form()
        if (!nzchar(form0$pre_session_path %||% "")) {
          shiny::showNotification("Run preprocessing first.", type = "error")
          return()
        }
        if (length(form0$species) == 0L) {
          shiny::showNotification("Select at least one species.", type = "error")
          return()
        }
        if (identical(kind, "m05")) {
          form <- collect_form()
          need_cds <- form$hotspot_sources %in% c("CDS", "both")
          if (need_cds && !nzchar(form$m03_hotspots_path %||% "")) {
            shiny::showNotification("Pick a finished M03 run first.", type = "error")
            return()
          }
        }
        start_job(module_id(), collect_form(), if (!is.null(prep_mod)) prep_mod$values() else list())
      }, session, paste0(kind, "_run"), out_dir())
    })

    output$source_stale <- shiny::renderUI({
      if (!identical(kind, "m05")) return(NULL)
      fp <- cpopvar:::ui_current_project_fingerprint(out_dir())
      msgs <- character()
      if (!is.null(input$m03_run) && nzchar(input$m03_run %||% "")) {
        hits <- mod_sessions()$m03
        hit <- Filter(function(s) identical(s$session_id, input$m03_run), hits)
        if (length(hit) && isTRUE(cpopvar::ui_session_is_stale(hit[[1]]$path, fp))) {
          msgs <- c(msgs, "来源结果已过期")
        }
      }
      if (!is.null(input$m04_run) && nzchar(input$m04_run %||% "")) {
        hits <- mod_sessions()$m04
        hit <- Filter(function(s) identical(s$session_id, input$m04_run), hits)
        if (length(hit) && isTRUE(cpopvar::ui_session_is_stale(hit[[1]]$path, fp))) {
          msgs <- c(msgs, "来源结果已过期")
        }
      }
      if (!length(msgs)) return(NULL)
      shiny::div(class = "cpop-stale", cpop_status_label("warn", unique(msgs)[[1]]))
    })

    shiny::observe({
      st <- tryCatch(cpopvar::ui_state_read(out_dir()), error = function(e) NULL)
      job <- st$restore_job %||% ""
      if (!nzchar(as.character(job)[1])) return()
      page_id <- if (identical(kind, "hotspots")) "hotspots" else kind
      if (is.function(current_page) && !identical(current_page(), page_id)) return()
      dir <- file.path(cpopvar:::ui_session_root(out_dir()), job)
      if (!dir.exists(dir)) return()
      hit <- list(cpopvar::ui_read_session_status(dir))
      if (!length(hit) || is.null(hit[[1]]$config)) return()
      form <- cpopvar::ui_form_from_config(hit[[1]]$config, st$restore_module %||% module_id())
      if (identical(kind, "hotspots") && identical(form$module, "M04_igs_hotspot")) {
        shiny::updateRadioButtons(session, "hot_tab", selected = "m04")
      }
      if (length(form$species)) shiny::updateSelectizeInput(session, "species", selected = form$species)
      if (length(form$var_types)) shiny::updateCheckboxGroupInput(session, "var_types", selected = form$var_types)
      if (!is.null(form$top_pct)) shiny::updateSliderInput(session, "top_pct", value = form$top_pct)
      if (!is.null(form$min_species)) shiny::updateSliderInput(session, "min_species", value = form$min_species)
      if (!is.null(form$n_permutations)) shiny::updateNumericInput(session, "n_permutations", value = form$n_permutations)
      if (!is.null(form$permutation_seed)) shiny::updateNumericInput(session, "permutation_seed", value = form$permutation_seed)
      if (!is.null(form$rank_permutation_seed)) shiny::updateNumericInput(session, "rank_permutation_seed", value = form$rank_permutation_seed)
      cpopvar:::ui_state_patch(out_dir(), list(restore_job = "", restore_module = ""))
    })

    output$dl_config <- shiny::downloadHandler(
      filename = function() paste0("cpopvar_", module_id(), ".yml"),
      content = function(file) {
        st <- data_mod$state()
        built <- cpopvar:::ui_form_to_config(
          module_id(), st$input_files, collect_form(),
          prep = if (!is.null(prep_mod)) prep_mod$values() else list(),
          settings = cpopvar::ui_settings_read(out_dir()),
          column_mappings = st$column_mappings,
          qc_copy = st$qc_copy
        )
        cpopvar::ui_save_config_yaml(cpopvar:::ui_config_for_export(built$config), file)
      }
    )
  })
}
