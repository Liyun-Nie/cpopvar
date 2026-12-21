#' UI project settings (palette, theme, base_size; P03 fingerprint)

#' @param output_dir Project output directory (the folder that holds `app_data/`).
ui_settings_file <- function(output_dir) {
  file.path(output_dir, "app_data", "ui_settings.yml")
}

ui_settings_defaults <- function() {
  dseq <- cpop_style_default_seq()
  ddiv <- cpop_style_default_div()
  list(
    frequency_unit = 1000,
    rna_aggregation = TRUE,
    palette = cpop_style_default_palette(),
    theme = cpop_style_default_theme(),
    base_size = cpop_style_default_base_size(),
    gradient_low = unname(dseq[["low"]]),
    gradient_mid = unname(dseq[["mid"]]),
    gradient_high = unname(dseq[["high"]]),
    diverging_low = unname(ddiv[["low"]]),
    diverging_mid = unname(ddiv[["mid"]]),
    diverging_high = unname(ddiv[["high"]])
  )
}

#' Read Project > Settings from the output directory
#'
#' @export
#' @param output_dir Project output directory (the folder that holds `app_data/`).
ui_settings_read <- function(output_dir) {
  defs <- ui_settings_defaults()
  path <- ui_settings_file(output_dir)
  if (!file.exists(path)) {
    return(defs)
  }
  raw <- tryCatch(yaml::read_yaml(path), error = function(e) list())
  if (!is.list(raw)) {
    return(defs)
  }
  for (nm in names(defs)) {
    if (!is.null(raw[[nm]])) {
      defs[[nm]] <- raw[[nm]]
    }
  }
  defs$frequency_unit <- as.numeric(defs$frequency_unit)[1]
  defs$rna_aggregation <- isTRUE(defs$rna_aggregation)
  pal <- as.character(defs$palette)[1]
  if (!pal %in% cpop_style_allowed_palettes()) {
    pal <- cpop_style_default_palette()
  }
  defs$palette <- pal
  th <- as.character(defs$theme)[1]
  if (!th %in% cpop_style_allowed_themes()) {
    th <- cpop_style_default_theme()
  }
  defs$theme <- th
  bs <- suppressWarnings(as.numeric(defs$base_size)[1])
  if (!is.finite(bs)) {
    bs <- cpop_style_default_base_size()
  }
  defs$base_size <- bs
  gkeys <- c(
    "gradient_low", "gradient_mid", "gradient_high",
    "diverging_low", "diverging_mid", "diverging_high"
  )
  gdefs <- ui_settings_defaults()
  for (nm in gkeys) {
    defs[[nm]] <- cpop_style_normalize_color(defs[[nm]], gdefs[[nm]])
  }
  if (cpop_colors_too_close_to_missing(unlist(defs[gkeys], use.names = FALSE))) {
    for (nm in gkeys) {
      defs[[nm]] <- gdefs[[nm]]
    }
  }
  defs
}

#' Write Project > Settings
#'
#' @export
#' @param output_dir Project output directory (the folder that holds `app_data/`).
#' @param settings Settings list to write.
ui_settings_write <- function(output_dir, settings) {
  path <- ui_settings_file(output_dir)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  cur <- ui_settings_defaults()
  for (nm in names(cur)) {
    if (!is.null(settings[[nm]])) {
      cur[[nm]] <- settings[[nm]]
    }
  }
  yaml::write_yaml(cur, path)
  ui_sync_settings_into_state(output_dir, cur)
  invisible(path)
}

ui_p03_fingerprint <- function(settings_or_config) {
  if (is.null(settings_or_config)) {
    return(NA_character_)
  }
  fu <- settings_or_config$frequency_unit
  ra <- settings_or_config$rna_aggregation
  if (is.null(fu) && is.list(settings_or_config$analysis_tasks)) {
    p <- settings_or_config$analysis_tasks$normalization$parameters
    fu <- p$frequency_unit
    ra <- p$rna_aggregation
  }
  sprintf("%s|%s", as.character(fu %||% ""), as.character(isTRUE(ra)))
}

#' Whether a session's P03 settings differ from current Project settings
#'
#' @export
#' @param session_dir Path to one session directory.
#' @param settings Current project settings list, compared with the settings recorded for the session.
ui_session_needs_rerun <- function(session_dir, settings) {
  cfg_path <- file.path(session_dir, "results", "config_used.yml")
  cfg <- ui_safe_read_yaml(cfg_path)
  if (is.null(cfg)) {
    return(FALSE)
  }
  !identical(ui_p03_fingerprint(cfg), ui_p03_fingerprint(settings))
}

ui_settings_to_visualization <- function(settings) {
  pal <- settings$palette %||% cpop_style_default_palette()
  th <- settings$theme %||% cpop_style_default_theme()
  bs <- settings$base_size %||% cpop_style_default_base_size()
  dseq <- cpop_style_default_seq()
  ddiv <- cpop_style_default_div()
  list(
    palette = pal,
    theme = th,
    base_size = bs,
    gradient_low = settings$gradient_low %||% unname(dseq[["low"]]),
    gradient_mid = settings$gradient_mid %||% unname(dseq[["mid"]]),
    gradient_high = settings$gradient_high %||% unname(dseq[["high"]]),
    diverging_low = settings$diverging_low %||% unname(ddiv[["low"]]),
    diverging_mid = settings$diverging_mid %||% unname(ddiv[["mid"]]),
    diverging_high = settings$diverging_high %||% unname(ddiv[["high"]]),
    color_system = list(
      default_palette = list(selected = pal)
    ),
    output = list(
      export_formats = "png",
      png_dpi = 300L,
      png_bg = "white"
    ),
    theme_and_sizing = list(
      theme = th,
      base_size = bs
    )
  )
}

#' Convert a session's PDFs to PNG using the exported converter
#'
#' @param session_dir One session directory.
#' @param settings Output of [ui_settings_read()].
#' @return The list returned by [convert_plots_for_reporting()], plus `message`.
#' @export
ui_convert_session_plots <- function(session_dir, settings = NULL) {
  settings <- settings %||% ui_settings_defaults()
  plots_dir <- file.path(session_dir, "results", "plots")
  config <- list(
    visualization_settings = list(
      output = list(
        export_formats = "png",
        png_dpi = 300L,
        png_bg = "white"
      )
    )
  )
  res <- tryCatch(
    convert_plots_for_reporting(plots_dir, config, session_id = basename(session_dir)),
    error = function(e) list(success = FALSE, total_converted = 0, total_failed = 1, error = e$message)
  )
  res$message <- res$error %||% res$message %||% sprintf(
    "PNG conversion: %s converted, %s failed",
    res$total_converted %||% 0, res$total_failed %||% 0
  )
  res
}

ui_latest_png <- function(output_dir, module = "M03") {
  ui_module_figure_path(output_dir, module)
}

#' Whether an SVG file declares the SVG namespace (browsers need this to render)
#' @param path SVG file path.
ui_svg_has_namespace <- function(path) {
  if (is.null(path) || !nzchar(as.character(path)[1]) || !file.exists(path)) {
    return(FALSE)
  }
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  raw <- readBin(con, what = "raw", n = 2048L)
  if (length(raw) == 0L) {
    return(FALSE)
  }
  head <- rawToChar(raw[raw < 128])
  grepl("xmlns\\s*=\\s*['\"]https?://www\\.w3\\.org/2000/svg['\"]", head, ignore.case = TRUE, perl = TRUE)
}

#' Plot files for a module: prefixed artifacts plus png/pdf/svg in the same folders
#' @param session_dir Path to one session directory.
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_figure_files_for_module <- function(session_dir, module) {
  arts <- ui_list_module_artifacts(session_dir, module)
  plots <- arts[arts$kind %in% c("png", "pdf", "svg"), , drop = FALSE]
  files <- as.character(plots$path)
  dirs <- unique(dirname(files))
  extra <- unlist(lapply(dirs, function(d) {
    if (!dir.exists(d)) {
      return(character())
    }
    list.files(d, pattern = "(?i)\\.(png|pdf|svg)$", full.names = TRUE)
  }), use.names = FALSE)
  unique(c(files, extra))
}

#' Main figure for one session: PNG, then PDF, then SVG that has an xmlns
#' @param session_dir Path to one session directory.
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_pick_main_figure <- function(session_dir, module) {
  files <- ui_figure_files_for_module(session_dir, module)
  if (length(files) == 0L) {
    return(NULL)
  }
  prefix <- switch(
    ui_canonical_module(module),
    M01_distribution = "M01_",
    M02_comparative = "M02_",
    M03_hotspot = "M03_",
    M04_igs_hotspot = "M04_",
    M05_hotspot_ideogram = "M05_",
    ""
  )
  rank_name <- function(paths) {
    bn <- basename(paths)
    pref <- if (nzchar(prefix)) as.integer(!startsWith(bn, prefix)) else 0L
    order(pref, bn)
  }
  pngs <- files[grepl("\\.png$", files, ignore.case = TRUE)]
  if (length(pngs) > 0L) {
    pngs <- pngs[rank_name(pngs)]
    return(list(path = pngs[[1]], kind = "png"))
  }
  pdfs <- files[grepl("\\.pdf$", files, ignore.case = TRUE)]
  if (length(pdfs) > 0L) {
    pdfs <- pdfs[rank_name(pdfs)]
    return(list(path = pdfs[[1]], kind = "pdf"))
  }
  svgs <- files[grepl("\\.svg$", files, ignore.case = TRUE)]
  svgs <- svgs[vapply(svgs, ui_svg_has_namespace, logical(1))]
  if (length(svgs) > 0L) {
    svgs <- svgs[rank_name(svgs)]
    return(list(path = svgs[[1]], kind = "svg"))
  }
  NULL
}

#' Main figure (PNG/PDF/namespaced SVG) for the newest session of one module
#' @param output_dir Project output directory (the folder that holds `app_data/`).
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_module_main_figure <- function(output_dir, module) {
  module <- ui_canonical_module(module)
  sessions <- ui_filter_sessions_by_module(ui_list_sessions(output_dir), module)
  if (length(sessions) == 0L) {
    return(NULL)
  }
  ui_pick_main_figure(sessions[[1]]$path, module)
}

#' PNG path for the newest session of one module, or NULL
#'
#' Sessions that did not enable `module` are ignored. Prefers a PNG in the
#' module plot folder even when the basename lacks the `M0x_` prefix (for
#' example `chromosome.png` next to `M05_*.svg`).
#' @param output_dir Project output directory (the folder that holds `app_data/`).
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_module_figure_path <- function(output_dir, module) {
  fig <- ui_module_main_figure(output_dir, module)
  if (is.null(fig) || !identical(fig$kind, "png")) {
    return(NULL)
  }
  fig$path
}

#' Four-row Help > Question guide (English)
#'
#' @export
ui_question_guide <- function() {
  data.frame(
    question = c(
      "Where does variation sit in each species, and what kind is it?",
      "Does the level of variation differ between genome contexts or species groups?",
      "Which genes or spacers are highly variable within each species, and which are shared across species?",
      "Where do the candidates lie on the plastome?"
    ),
    turn_on = c("M01", "M02", "M03", "M05"),
    turn_on_label = c(
      "M01",
      "M02 + groups table",
      "M03, M04",
      "M05 (M03 and M04 in the same run)"
    ),
    outputs = c(
      "Composition by feature, structural region, and variant type; synonymous / non-synonymous sites; INDEL length; neighbouring CDS\u2013IGS coupling",
      "Per-kb variant frequency by factor; dual-factor plots; test tables",
      "Per-species candidate lists; shared and single-species candidates; frequency heatmap",
      "Linear plastome map of candidate positions"
    ),
    stringsAsFactors = FALSE
  )
}
