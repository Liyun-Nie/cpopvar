############################################################
#### summary_figure.R - four-question summary figures ####
############################################################
#
# One print-ready summary figure, built only from tables that M01-M05 (and P02)
# have already written, reading from question 1 down to question 4. No test or
# statistic is computed here. Colours come from cpop_style(); species labels
# from species_short_labels(). Page: A4 portrait, 3 mm margins; text is Arial
# (or a fallback), never bold: panel letters 12 pt, axis titles 7 pt, all other
# text 6 pt.

summary_page_width_mm <- function() 210
summary_page_height_mm <- function() 297
summary_margin_mm <- function() 3
summary_content_width_mm <- function() summary_page_width_mm() - 2 * summary_margin_mm()
summary_content_height_mm <- function() summary_page_height_mm() - 2 * summary_margin_mm()
summary_font_pt <- function() 6
summary_title_pt <- function() 7
summary_tag_pt <- function() 12
# Space above each panel for its letter.
summary_tag_mm <- function() 5.5

# Arial, else Liberation Sans, else Helvetica (with a warning).
summary_font_family <- function() {
  cand <- c("Arial", "Liberation Sans", "Helvetica")
  have <- NULL
  if (requireNamespace("systemfonts", quietly = TRUE)) {
    have <- tryCatch(unique(systemfonts::system_fonts()$family), error = function(e) NULL)
  }
  if (is.null(have)) {
    return(cand[1])
  }
  hit <- cand[cand %in% have]
  if (!length(hit)) {
    warning("Summary figure: no Arial, Liberation Sans or Helvetica found; using the device default font.",
            call. = FALSE)
    return("sans")
  }
  if (hit[1] != "Arial") {
    warning(sprintf("Summary figure: Arial not found; using %s.", hit[1]), call. = FALSE)
  }
  hit[1]
}

#' Build the four-question summary figure
#'
#' Reads the result tables of P02 and M01-M05 and draws one summary figure on
#' A4 portrait pages (210 x 297 mm, 3 mm margins; text in Arial, 6-7 pt, panel
#' letters 12 pt): question 1 (variation), question 2 (M02 comparisons),
#' question 3 (M03/M04 hotspots) and question 4 (M05 map), top to bottom. When
#' the panels do not fit on one page the figure continues on a second page
#' (`summary_figure_p2`). Nothing is recomputed: every panel plots columns of
#' a table that a module has already written. The figure is built only for the
#' complete workflow: finished results of all of M01-M05 are required, and the
#' function stops with a list of the missing modules otherwise. A preprocessing
#' job is optional.
#'
#' @param sessions Character vector of session directories. Either one
#'   command-line session holding all module results under `results/`, or
#'   several app jobs (one per module, each with `ui_run.yml`).
#' @param output_dir Directory for the figures and their companion files.
#' @param m02_single Within-species factors for the M02 single-factor panels.
#'   `NULL` uses `region_type` and `genome_region` when present.
#' @param m02_dual Length-2 character vector `c(primary, secondary)` for the
#'   M02 dual-factor panel (or one string such as
#'   `"genome_region x region_type"`). `NULL` picks the first present of
#'   `genome_region x region_type` and `region_type x genome_region`;
#'   `FALSE` or `character()` omits the panel.
#' @param highlight_loci Optional genes or intervals to highlight. Interval
#'   names accept either gene order (`accD-psaI` equals `psaI-accD`).
#' @param max_loci Maximum number of loci shown in each M03/M04 bar chart and
#'   heatmap.
#' @param config Optional run config (or visualization settings) for colours.
#'   `NULL` reads `results/config_used.yml` of the first source session.
#' @return A named list of output file paths (`figure_pdf`, `figure_png`,
#'   `figure_p2_*` for a second page, sources table, legend draft, settings).
#'   Attribute `figure_info` gives page and content sizes.
#' @export
#' @examples
#' \dontrun{
#' # A finished command-line session (all of M01-M05 under results/)
#' build_summary_figures(
#'   sessions = "output/session_20260101_120000",
#'   output_dir = "summary_report",
#'   highlight_loci = c("rps16", "accD-psaI")
#' )
#' }
build_summary_figures <-function(sessions, output_dir, m02_single = NULL, m02_dual = NULL,
                                  highlight_loci = NULL, max_loci = 40, config = NULL) {
  sessions <- as.character(unlist(sessions))
  sessions <- sessions[!is.na(sessions) & nzchar(sessions)]
  if (!length(sessions)) {
    stop("build_summary_figures(): `sessions` is empty.", call. = FALSE)
  }
  missing_dirs <- sessions[!dir.exists(sessions)]
  if (length(missing_dirs)) {
    stop(sprintf("Summary figures: session folder(s) not found:\n%s",
                 paste("  -", missing_dirs, collapse = "\n")), call. = FALSE)
  }
  max_loci <- suppressWarnings(as.integer(max_loci)[1])
  if (is.na(max_loci) || max_loci < 1L) {
    stop("build_summary_figures(): `max_loci` must be a positive integer.", call. = FALSE)
  }
  highlight_loci <- unique(trimws(as.character(unlist(highlight_loci))))
  highlight_loci <- highlight_loci[!is.na(highlight_loci) & nzchar(highlight_loci)]

  src <- summary_collect_sources(sessions)
  summary_validate_sources(src)
  if (is.null(config)) {
    config <- summary_read_config(summary_first_source(src))
  }
  st <- cpop_style(config)
  m02 <- summary_m02_choice(src$M02, m02_single, m02_dual)
  sp <- summary_species(src)
  family <- summary_font_family()
  ctx <- list(
    src = src, st = st, sp = sp, highlight = highlight_loci, max_loci = max_loci,
    family = family, theme = summary_theme(st, family), m02 = m02
  )

  fig <- summary_figure_build(ctx)

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  out <- list()
  info <- list()
  pages <- summary_paginate(fig$rows)
  for (pi in seq_along(pages)) {
    stem <- if (pi == 1L) "summary_figure" else sprintf("summary_figure_p%d", pi)
    saved <- summary_save_page(pages[[pi]], output_dir, stem, family)
    key <- if (pi == 1L) "figure" else sprintf("figure_p%d", pi)
    out[[paste0(key, "_pdf")]] <- saved$pdf
    out[[paste0(key, "_png")]] <- saved$png
    info[[length(info) + 1L]] <- data.frame(
      figure = "summary", page = pi, pdf = saved$pdf, png = saved$png,
      width_mm = summary_page_width_mm(), height_mm = summary_page_height_mm(),
      content_mm = round(pages[[pi]]$height, 1), stringsAsFactors = FALSE
    )
  }
  info <- do.call(rbind, info)

  src_path <- file.path(output_dir, "summary_figure_sources.csv")
  utils::write.csv(fig$sources, src_path, row.names = FALSE)
  out$sources <- src_path

  legend_path <- file.path(output_dir, "summary_figure_legend.txt")
  summary_write_legend(legend_path, fig, info)
  out$legend <- legend_path

  cfg_path <- file.path(output_dir, "summary_config_used.yml")
  summary_write_config(cfg_path, src, ctx, info, config)
  out$config <- cfg_path
  attr(out, "figure_info") <- info
  out
}

# ---------------------------------------------------------------------------
# Sources: find jobs, tables and settings
# ---------------------------------------------------------------------------

summary_module_keys <- function() {
  c(
    preprocessing = "preprocessing",
    M01_distribution = "M01",
    M02_comparative = "M02",
    M03_hotspot = "M03",
    M04_igs_hotspot = "M04",
    M05_hotspot_ideogram = "M05"
  )
}

# One signature file per module, matched by file name under the session.
summary_signature_files <- function() {
  list(
    P02 = "filtering_species_stats.csv",
    M01 = "M01_region_composition.csv",
    M02 = "M02_raw_data_for_plotting.csv",
    M03 = "M03_candidate_hotspots.csv",
    M04 = "M04_candidate_poigs_hotspots.csv",
    M05 = "M05_hotspot_markers_sorted.csv"
  )
}

summary_read_ui_run <- function(dir) {
  p <- file.path(dir, "ui_run.yml")
  if (!file.exists(p)) {
    return(NULL)
  }
  tryCatch(yaml::read_yaml(p), error = function(e) list(status = "unreadable"))
}

summary_collect_sources <- function(sessions) {
  keys <- summary_module_keys()
  sig <- summary_signature_files()
  providers <- list()
  jobs <- list()
  for (dir in sessions) {
    dir <- normalizePath(dir, winslash = "/", mustWork = TRUE)
    files <- list.files(dir, recursive = TRUE)
    run <- summary_read_ui_run(dir)
    job <- list(
      dir = dir,
      id = basename(dir),
      files = files,
      ui = !is.null(run),
      status = if (is.null(run)) NA_character_ else as.character(run$status %||% "unknown")[1],
      module = if (is.null(run)) NA_character_ else ui_canonical_module(run$module %||% ""),
      fingerprint = if (is.null(run)) NA_character_ else
        as.character(run$pre_fingerprint %||% run$fingerprint %||% NA_character_)[1]
    )
    has <- vapply(sig, function(fn) any(basename(files) == fn), logical(1))
    if (isTRUE(job$ui)) {
      mod_key <- if (!is.na(job$module) && job$module %in% names(keys)) keys[[job$module]] else NA_character_
      provides <- if (is.na(mod_key)) character() else mod_key
    } else {
      provides <- names(has)[has & names(has) != "P02"]
      if (isTRUE(has[["P02"]])) {
        provides <- c("preprocessing", provides)
      }
    }
    job$provides <- provides
    jobs[[job$id]] <- job
    for (k in provides) {
      providers[[k]] <- c(providers[[k]], job$id)
    }
  }
  src <- list(jobs = jobs, providers = providers)
  pick <- function(k) {
    ids <- providers[[k]]
    if (length(ids) == 1L) jobs[[ids]] else NULL
  }
  for (k in c("preprocessing", "M01", "M02", "M03", "M04", "M05")) {
    src[[k]] <- pick(k)
  }
  # P02 comes from the M01 job (each app job carries its own processed_data);
  # otherwise from the preprocessing job, otherwise any job that has it.
  p02 <- NULL
  for (cand in list(src$M01, src$preprocessing)) {
    if (!is.null(cand) && any(basename(cand$files) == sig$P02)) {
      p02 <- cand
      break
    }
  }
  if (is.null(p02)) {
    for (j in jobs) {
      if (any(basename(j$files) == sig$P02)) {
        p02 <- j
        break
      }
    }
  }
  src$P02 <- p02
  src
}

summary_first_source <- function(src) {
  for (k in c("M01", "M02", "M03", "M04", "M05", "preprocessing")) {
    if (!is.null(src[[k]])) return(src[[k]])
  }
  src$jobs[[1]]
}

# The summary figure serves the complete M01-M05 workflow only.
summary_required_modules <- function() {
  c("M01", "M02", "M03", "M04", "M05")
}

summary_missing_modules <- function(provided) {
  setdiff(summary_required_modules(), provided)
}

summary_validate_sources <- function(src) {
  problems <- character()
  absent <- summary_missing_modules(names(src$providers))
  if (length(absent)) {
    problems <- c(problems, sprintf(
      "Missing module(s): %s. The summary figure needs a finished job for each of M01\u2013M05.",
      paste(absent, collapse = ", ")
    ))
  }
  for (k in names(src$providers)) {
    ids <- src$providers[[k]]
    if (length(ids) > 1L) {
      problems <- c(problems, sprintf(
        "More than one job for %s: %s. Give one job per module.", k, paste(ids, collapse = ", ")
      ))
    }
  }
  ui_jobs <- Filter(function(j) isTRUE(j$ui), src$jobs)
  bad <- Filter(function(j) !identical(tolower(j$status), "complete"), ui_jobs)
  if (length(bad)) {
    problems <- c(problems, sprintf(
      "Job(s) not complete: %s.",
      paste(vapply(bad, function(j) sprintf("%s (status: %s)", j$id, j$status), character(1)), collapse = ", ")
    ))
  }
  fps <- vapply(ui_jobs, function(j) j$fingerprint %||% NA_character_, character(1))
  fps <- fps[!is.na(fps) & nzchar(fps)]
  if (length(unique(fps)) > 1L) {
    problems <- c(problems, sprintf(
      "Jobs use different preprocessing (pre_fingerprint): %s. Use jobs built on the same preprocessing.",
      paste(sprintf("%s = %s", names(fps), fps), collapse = "; ")
    ))
  }
  if (!is.null(src$M05) && (!is.null(src$M03) || !is.null(src$M04))) {
    diff <- summary_m05_mismatch(src)
    if (length(diff)) {
      ids <- unique(c(src$M05$id, src$M03$id, src$M04$id))
      problems <- c(problems, sprintf(
        "M05 markers (%s) do not match the core-shared loci of %s: %s. Re-run M05 with the same hotspot settings.",
        src$M05$id, paste(setdiff(ids, src$M05$id), collapse = " / "), paste(diff, collapse = "; ")
      ))
    }
  }
  if (length(problems)) {
    stop(paste(c("Summary figures cannot be built:", paste("  -", problems)), collapse = "\n"),
         call. = FALSE)
  }
  invisible(TRUE)
}

summary_locus_key <- function(x) {
  poigs_canonical_pair(as.character(x))
}

summary_m05_mismatch <- function(src) {
  mk <- summary_read_table(src$M05, "M05_hotspot_markers_sorted.csv")$data
  out <- character()
  if (is.null(mk)) {
    return("M05_hotspot_markers_sorted.csv unreadable")
  }
  type <- as.character(mk$hotspot_type)
  if (!is.null(src$M03)) {
    core <- summary_read_table(src$M03, "M03_core_shared_hotspots.csv")$data
    want <- if (is.null(core)) character() else unique(as.character(core$gene))
    have <- unique(as.character(mk$gene_or_region[type == "CDS"]))
    miss <- setdiff(want, have)
    extra <- setdiff(have, want)
    if (length(miss)) out <- c(out, paste("CDS missing in M05:", paste(miss, collapse = ", ")))
    if (length(extra)) out <- c(out, paste("CDS not core-shared in M03:", paste(extra, collapse = ", ")))
  }
  if (!is.null(src$M04)) {
    core <- summary_read_table(src$M04, "M04_core_shared_poigs_hotspots.csv")$data
    want <- if (is.null(core)) character() else unique(summary_locus_key(core$poiGS_ID))
    have <- unique(summary_locus_key(mk$gene_or_region[type %in% c("poiGS", "IGS")]))
    miss <- setdiff(want, have)
    extra <- setdiff(have, want)
    if (length(miss)) out <- c(out, paste("IGS missing in M05:", paste(miss, collapse = ", ")))
    if (length(extra)) out <- c(out, paste("IGS not core-shared in M04:", paste(extra, collapse = ", ")))
  }
  out
}

summary_find_file <- function(job, filename) {
  if (is.null(job)) {
    return(NA_character_)
  }
  hit <- job$files[basename(job$files) == filename]
  if (!length(hit)) {
    return(NA_character_)
  }
  hit[order(nchar(hit))][1]
}

summary_read_table <- function(job, filename) {
  rel <- summary_find_file(job, filename)
  if (is.na(rel)) {
    return(list(data = NULL, rel = NA_character_, job = job))
  }
  path <- file.path(job$dir, rel)
  df <- tryCatch({
    if (grepl("[.]txt$|[.]tsv$", filename)) {
      utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
    } else {
      utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    }
  }, error = function(e) NULL)
  list(data = df, rel = rel, job = job)
}

summary_read_config <- function(job) {
  if (is.null(job)) {
    return(NULL)
  }
  rel <- summary_find_file(job, "config_used.yml")
  if (is.na(rel)) {
    return(NULL)
  }
  tryCatch(yaml::read_yaml(file.path(job$dir, rel)), error = function(e) NULL)
}

summary_task_params <- function(job, task) {
  cfg <- summary_read_config(job)
  if (is.null(cfg)) {
    return(list())
  }
  cfg$analysis_tasks[[task]]$parameters %||% list()
}

summary_species <- function(src) {
  order_df <- NULL
  for (k in c("M01", "M02", "M03", "M04", "M05", "preprocessing")) {
    tab <- summary_read_table(src[[k]], "species_label_order.csv")
    if (!is.null(tab$data) && nrow(tab$data) > 0L) {
      order_df <- tab$data
      break
    }
  }
  present <- character()
  add <- function(job, file, col = "species") {
    d <- summary_read_table(job, file)$data
    if (!is.null(d) && col %in% names(d)) {
      present <<- c(present, as.character(d[[col]]))
    }
  }
  add(src$P02, "filtering_species_stats.csv")
  add(src$M01, "M01_region_composition.csv")
  add(src$M02, "M02_raw_data_for_plotting.csv")
  add(src$M03, "M03_hotspot_data_cleaned.csv")
  add(src$M04, "M04_poigs_frequencies.csv")
  add(src$M05, "M05_hotspot_markers_sorted.csv")
  present <- unique(present[!is.na(present) & nzchar(present)])
  ord <- character()
  custom <- NULL
  if (!is.null(order_df)) {
    ord <- as.character(order_df[[1]])
    if ("custom_label" %in% names(order_df)) {
      custom <- stats::setNames(as.character(order_df$custom_label), ord)
    }
  }
  species <- c(ord[ord %in% present], sort(setdiff(present, ord)))
  # Auto labels split genus and epithet on spaces; table names use underscores.
  spaced <- gsub("_", " ", species, fixed = TRUE)
  if (!is.null(custom)) {
    names(custom) <- gsub("_", " ", names(custom), fixed = TRUE)
  }
  labels <- unname(species_short_labels(spaced, custom)[spaced])
  # Summary figure only: "O.ruf" is drawn as "O. ruf".
  labels <- sub("^([[:alpha:]]+[.])([^[:space:]])", "\\1 \\2", labels)
  labels <- stats::setNames(labels, species)
  list(species = species, labels = unname(labels[species]), map = labels, n = length(species))
}

# ---------------------------------------------------------------------------
# Shared drawing helpers
# ---------------------------------------------------------------------------

summary_theme <- function(st, family = "Arial") {
  ink <- st$observe
  fs <- summary_font_pt()
  txt <- function(size = fs, ...) {
    ggplot2::element_text(family = family, face = "plain", size = size, colour = ink, ...)
  }
  ggplot2::theme_classic(base_size = fs, base_family = family) +
    ggplot2::theme(
      text = txt(),
      axis.text = txt(),
      axis.title = txt(summary_title_pt()),
      axis.line = ggplot2::element_line(linewidth = 0.3, colour = ink),
      axis.ticks = ggplot2::element_line(linewidth = 0.3, colour = ink),
      axis.ticks.length = grid::unit(0.8, "mm"),
      legend.text = txt(),
      legend.title = txt(),
      legend.key.size = grid::unit(2.4, "mm"),
      legend.key.spacing = grid::unit(1, "mm"),
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      legend.box.spacing = grid::unit(0.8, "mm"),
      legend.position = "bottom",
      legend.justification = "left",
      strip.background = ggplot2::element_blank(),
      strip.text = txt(),
      plot.tag = txt(summary_tag_pt(), hjust = 0, vjust = 1, margin = ggplot2::margin(b = 0.5, unit = "mm")),
      plot.tag.position = "top",
      plot.tag.location = "margin",
      plot.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),
      plot.caption = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(t = 0.5, r = 2, b = 0.5, l = 0.5, unit = "mm")
    )
}

summary_text_size <- function(pt = summary_font_pt()) {
  pt / ggplot2::.pt
}

summary_species_axis <- function(ctx) {
  ggplot2::scale_y_discrete(limits = rev(ctx$sp$labels), drop = FALSE)
}

summary_species_y <- function(ctx, species) {
  lab <- ctx$sp$map[as.character(species)]
  factor(unname(lab), levels = rev(ctx$sp$labels))
}

summary_species_num <- function(ctx, species) {
  idx <- match(as.character(species), ctx$sp$species)
  ctx$sp$n - idx + 1
}

summary_species_num_axis <- function(ctx, extra = 0) {
  ggplot2::scale_y_continuous(
    breaks = seq_len(ctx$sp$n), labels = rev(ctx$sp$labels),
    limits = c(1 - 0.6 - extra, ctx$sp$n + 0.6 + extra), expand = c(0, 0)
  )
}

summary_species_theme <- function() {
  ggplot2::theme(axis.text.y = ggplot2::element_text(face = "italic"))
}

# Per-label colours for rotated italic x-axis labels (vectorised element_text,
# which ggplot2 supports but warns about).
summary_label_colours <- function(colours) {
  withCallingHandlers(
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5,
                                                       face = "italic", colour = colours)),
    warning = function(w) {
      if (grepl("Vectorized input", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
    },
    message = function(m) {
      if (grepl("Vectorized input|Results may be unexpected", conditionMessage(m))) invokeRestart("muffleMessage")
    }
  )
}

summary_placeholder <- function(ctx, label) {
  ggplot2::ggplot() +
    ggplot2::annotate("text", x = 0.5, y = 0.5, label = label, family = ctx$family, fontface = "plain",
                      size = summary_text_size(), colour = ctx$st$accent) +
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::theme_void(base_family = ctx$family) +
    ggplot2::theme(
      panel.background = ggplot2::element_rect(fill = ctx$st$neutral$empty, colour = NA),
      plot.tag = ggplot2::element_text(family = ctx$family, face = "plain", size = summary_tag_pt(),
                                       colour = ctx$st$observe, hjust = 0, vjust = 1,
                                       margin = ggplot2::margin(b = 0.5, unit = "mm")),
      plot.tag.position = "top",
      plot.tag.location = "margin",
      plot.margin = ggplot2::margin(t = 0.5, r = 2, b = 0.5, l = 0.5, unit = "mm")
    )
}

summary_genome_label <- function(x) {
  x <- as.character(x)
  x[x == "IRA"] <- "IRa"
  x[x == "IRB"] <- "IRb"
  x
}

summary_natural_levels <- function(factor_name, values, preferred = NULL) {
  values <- unique(as.character(values[!is.na(values)]))
  nat <- switch(
    factor_name,
    region_type = c("CDS", "IGS", "intron", "RNA"),
    genome_region = c("LSC", "IRA", "IRa", "IRB", "IRb", "SSC"),
    var_type = c("snp", "SNP", "INDEL", "complex", "mnp", "MNP"),
    character()
  )
  pref <- as.character(unlist(preferred %||% character()))
  ord <- c(pref[pref %in% values], nat[nat %in% values & !nat %in% pref])
  c(ord, sort(setdiff(values, ord)))
}

summary_source_row <- function(figure, panel_key, question, module, job, rel, columns, filter = "") {
  data.frame(
    figure = figure,
    panel_key = panel_key,
    question = question,
    module = module,
    source_job = if (is.null(job)) "not available" else job$id,
    source_file = if (is.null(job) || is.na(rel)) "" else rel,
    source_session_dir = if (is.null(job)) "" else job$dir,
    columns = columns,
    filter = filter,
    status = if (is.null(job)) "not available" else if (is.na(rel)) "missing" else "used",
    stringsAsFactors = FALSE
  )
}

summary_panel <- function(plot, key, question, module, sources, legend, width = 1) {
  list(plot = plot, key = key, question = question, module = module,
       sources = sources, legend = legend, width = width)
}

summary_missing_panel <- function(ctx, figure, key, question, module, label = NULL, width = 1) {
  label <- label %||% sprintf("%s table missing", module)
  summary_panel(
    summary_placeholder(ctx, label), key, question, module,
    summary_source_row(figure, key, question, module, NULL, NA_character_, ""),
    sprintf("%s table(s) not found in the source job; panel left empty.", module),
    width
  )
}

summary_fmt_int <- function(x) {
  formatC(as.numeric(x), format = "d", big.mark = ",")
}

# ---------------------------------------------------------------------------
# Question 1 panels
# ---------------------------------------------------------------------------

summary_species_height <- function(ctx) {
  max(16, 3.2 * ctx$sp$n)
}

summary_panel_p02_counts <- function(ctx, fig) {
  key <- "P02_counts"
  tab <- summary_read_table(ctx$src$P02, "filtering_species_stats.csv")
  cols <- c(SNP = "filtered_snp", INDEL = "filtered_INDEL", complex = "filtered_complex", MNP = "filtered_mnp")
  if (is.null(tab$data)) {
    return(summary_missing_panel(ctx, fig, key, 1L, "P02", "P02 not available", width = 40))
  }
  df <- tab$data
  use <- cols[cols %in% names(df)]
  long <- do.call(rbind, lapply(names(use), function(k) {
    data.frame(species = df$species, type = k, n = suppressWarnings(as.numeric(df[[use[[k]]]])),
               stringsAsFactors = FALSE)
  }))
  long <- long[long$species %in% ctx$sp$species, , drop = FALSE]
  long$type <- factor(long$type, levels = names(use))
  long$y <- summary_species_y(ctx, long$species)
  fills <- vapply(names(use), function(k) cpop_class_color(ctx$st, k), character(1))
  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$n, y = .data$y, fill = .data$type)) +
    ggplot2::geom_col(width = 0.7, position = ggplot2::position_stack(reverse = TRUE)) +
    summary_species_axis(ctx) +
    ggplot2::scale_fill_manual(values = fills, name = NULL) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(x = "Retained variants", y = NULL) +
    ctx$theme + summary_species_theme() +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1))
  thr <-summary_task_params(ctx$src$P02, "filtering")$thresholds
  thr_txt <- if (length(thr)) {
    paste(sprintf("%s %s", names(thr), vapply(thr, function(v) as.character(v)[1], character(1))), collapse = ", ")
  } else {
    "as set in the run"
  }
  tot <- if ("filtered_variants_IRA_only" %in% names(df)) {
    stats::setNames(suppressWarnings(as.numeric(df$filtered_variants_IRA_only)), df$species)
  } else {
    NULL
  }
  bar_sum <- tapply(long$n, long$species, sum, na.rm = TRUE)
  check <- ""
  if (!is.null(tot)) {
    bad <- names(bar_sum)[abs(bar_sum - tot[names(bar_sum)]) > 0.5]
    check <- if (length(bad)) {
      sprintf(" Bar totals differ from filtered_variants_IRA_only for: %s.", paste(bad, collapse = ", "))
    } else {
      " Bar totals equal filtered_variants_IRA_only."
    }
  }
  legend <- sprintf(paste0(
    "Variants retained after filtering, per species, stacked by variant type (P02 filtering summary; ",
    "IRa analysis scope).%s Filtering thresholds (minimum samples per variant type): %s. Sum over species: %s."
  ), check, thr_txt, summary_fmt_int(sum(long$n, na.rm = TRUE)))
  summary_panel(p, key, 1L, "P02",
                summary_source_row(fig, key, 1L, "P02", tab$job, tab$rel,
                                   paste(c("species", unname(use)), collapse = ";")),
                legend, width = 40)
}

summary_panel_m01_composition <- function(ctx, fig) {
  key <- "M01_composition"
  tab <- summary_read_table(ctx$src$M01, "M01_region_composition.csv")
  if (is.null(tab$data)) {
    return(summary_missing_panel(ctx, fig, key, 1L, "M01", width = 56))
  }
  df <- tab$data
  df <- df[df$species %in% ctx$sp$species, , drop = FALSE]
  vt <- as.character(df$var_type)
  vt[tolower(vt) == "snp"] <- "SNP"
  vt[tolower(vt) == "mnp"] <- "MNP"
  vt[tolower(vt) == "indel"] <- "INDEL"
  df$type <- factor(vt, levels = intersect(c("SNP", "INDEL", "complex", "MNP"), unique(vt)))
  df$n <- suppressWarnings(as.numeric(df$n))
  tot <- stats::ave(df$n, df$species, df$type, FUN = function(v) sum(v, na.rm = TRUE))
  df$share <- ifelse(tot > 0, 100 * df$n / tot, NA_real_)
  df <- df[is.finite(df$share) & df$n > 0, , drop = FALSE]
  rlev <- intersect(c("CDS", "IGS", "intron", "RNA"), unique(df$region_type))
  rlev <- c(rlev, setdiff(sort(unique(df$region_type)), rlev))
  df$region_type <- factor(df$region_type, levels = rlev)
  df$y <- summary_species_y(ctx, df$species)
  fills <- cpop_colors_for_levels(ctx$st, rlev)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$share, y = .data$y, fill = .data$region_type)) +
    ggplot2::geom_col(width = 0.7, position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::facet_grid(cols = ggplot2::vars(.data$type)) +
    summary_species_axis(ctx) +
    ggplot2::scale_fill_manual(values = fills, name = NULL) +
    ggplot2::scale_x_continuous(breaks = c(0, 100), limits = c(0, 100.01), expand = c(0, 0)) +
    ggplot2::labs(x = "Composition of variants (%)", y = NULL) +
    ctx$theme + summary_species_theme() +
    ggplot2::theme(panel.spacing.x = grid::unit(3.5, "mm")) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1))
  p02 <- summary_read_table(ctx$src$P02, "filtering_species_stats.csv")$data
  p02_sum <- NA_real_
  if (!is.null(p02)) {
    cols <- intersect(c("filtered_snp", "filtered_INDEL", "filtered_complex", "filtered_mnp"), names(p02))
    p02_sum <- sum(as.matrix(p02[p02$species %in% ctx$sp$species, cols, drop = FALSE]), na.rm = TRUE)
  }
  legend <- sprintf(paste0(
    "Functional-region composition of the M01 variant set, per species and variant type: share of the ",
    "variants of that type in CDS, IGS, intron and RNA (M01 composition table, column n). Empty cells: no ",
    "variant of that type in that species. Counting basis of the M01 composition table; sum of n over all ",
    "species and types: %s (sum of panel a: %s)."
  ), summary_fmt_int(sum(tab$data$n, na.rm = TRUE)), if (is.finite(p02_sum)) summary_fmt_int(p02_sum) else "NA")
  summary_panel(p, key, 1L, "M01",
                summary_source_row(fig, key, 1L, "M01", tab$job, tab$rel, "species;region_type;var_type;n"),
                legend, width = 56)
}

summary_panel_m01_density <- function(ctx, fig) {
  key <- "M01_density"
  job <- ctx$src$M01
  snp <- summary_read_table(job, "M01_snp_density.csv")
  ind <- summary_read_table(job, "M01_indel_density.csv")
  mk <- summary_read_table(job, "M01_region_markers.csv")
  mp <- summary_read_table(job, "M01_species_chromosome_mapping.txt")
  if (is.null(snp$data) || is.null(ind$data) || is.null(mp$data)) {
    return(summary_missing_panel(ctx, fig, key, 1L, "M01", width = 87))
  }
  map <- mp$data
  map$Chr <- as.character(map$Chr)
  map <- map[map$Species_Name %in% ctx$sp$species, , drop = FALSE]
  map$y <- summary_species_num(ctx, map$Species_Name)
  dens <- rbind(
    data.frame(snp$data[, c("Chr", "Start", "End", "Value")], type = "SNP", stringsAsFactors = FALSE),
    data.frame(ind$data[, c("Chr", "Start", "End", "Value")], type = "INDEL", stringsAsFactors = FALSE)
  )
  dens$Chr <- as.character(dens$Chr)
  dens <- merge(dens, map[, c("Chr", "y", "Karyotype_Length")], by = "Chr")
  dens$Value <- suppressWarnings(as.numeric(dens$Value))
  vmax <- tapply(dens$Value, dens$type, max, na.rm = TRUE)
  dens$rel <- ifelse(vmax[dens$type] > 0, dens$Value / vmax[dens$type], 0)
  dens$End <- pmin(dens$End + 1, dens$Karyotype_Length)
  dens$yc <- ifelse(dens$type == "SNP", dens$y + 0.18, dens$y - 0.18)
  dens$type <- factor(dens$type, levels = c("SNP", "INDEL"))
  dens <- dens[dens$rel > 0, , drop = FALSE]
  fills <- c(SNP = cpop_class_color(ctx$st, "SNP"), INDEL = cpop_class_color(ctx$st, "INDEL"))
  p <- ggplot2::ggplot() +
    ggplot2::geom_rect(
      data = map,
      ggplot2::aes(xmin = 0, xmax = .data$Karyotype_Length / 1e3, ymin = .data$y - 0.38, ymax = .data$y + 0.38),
      fill = NA, colour = ctx$st$neutral$line, linewidth = 0.2
    ) +
    ggplot2::geom_rect(
      data = dens,
      ggplot2::aes(xmin = .data$Start / 1e3, xmax = .data$End / 1e3,
                   ymin = .data$yc - 0.16, ymax = .data$yc + 0.16, fill = .data$type, alpha = .data$rel)
    )
  if (!is.null(mk$data) && nrow(mk$data) > 0L) {
    ir <- mk$data[as.character(mk$data$Type) == "IR", , drop = FALSE]
    ir$Chr <- as.character(ir$Chr)
    ir <- merge(ir, map[, c("Chr", "y")], by = "Chr")
    if (nrow(ir) > 0L) {
      p <- p + ggplot2::geom_segment(
        data = ir,
        ggplot2::aes(x = .data$Start / 1e3, xend = .data$Start / 1e3, y = .data$y - 0.45, yend = .data$y + 0.45),
        colour = ctx$st$observe, linewidth = 0.35
      )
    }
  }
  p <- p +
    ggplot2::scale_fill_manual(values = fills, name = NULL) +
    ggplot2::scale_alpha_continuous(range = c(0.08, 1), limits = c(0, 1), breaks = c(0.1, 1),
                                    labels = c("low", "high"), name = "Density") +
    summary_species_num_axis(ctx) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.01, 0.02))) +
    ggplot2::labs(x = "Position (kb)", y = NULL) +
    ctx$theme + summary_species_theme() +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank()) +
    ggplot2::guides(
      fill = ggplot2::guide_legend(order = 1),
      alpha = ggplot2::guide_legend(order = 2, override.aes = list(fill = ctx$st$observe))
    )
  win <- stats::median(snp$data$End - snp$data$Start + 1, na.rm = TRUE)
  modes <- unique(as.character(map$Display_Mode))
  legend <- sprintf(paste0(
    "Genome-wide SNP (upper track) and INDEL (lower track) density in %s-bp windows along each plastome ",
    "(display mode: %s). Opacity: window density relative to the highest window of that variant type across ",
    "all species; empty windows are not drawn. Vertical ticks: LSC/IRa and IRa/SSC boundaries (M01 region ",
    "markers). Outline: genome length shown."
  ), summary_fmt_int(win), paste(modes, collapse = ", "))
  rows <- rbind(
    summary_source_row(fig, key, 1L, "M01", job, snp$rel, "Chr;Start;End;Value"),
    summary_source_row(fig, key, 1L, "M01", job, ind$rel, "Chr;Start;End;Value"),
    summary_source_row(fig, key, 1L, "M01", job, mk$rel, "Type;Chr;Start", "Type == IR"),
    summary_source_row(fig, key, 1L, "M01", job, mp$rel, "Chr;Species_Name;Karyotype_Length;Display_Mode")
  )
  summary_panel(p, key, 1L, "M01", rows, legend, width = 87)
}

summary_panel_m01_cds <- function(ctx, fig) {
  key <- "M01_cds_effect"
  tab <- summary_read_table(ctx$src$M01, "M01_cds_snp_species_stats.csv")
  if (is.null(tab$data)) {
    return(summary_missing_panel(ctx, fig, key, 1L, "M01"))
  }
  df <- tab$data[tab$data$species %in% ctx$sp$species, , drop = FALSE]
  cls <- c("synonymous", "nonsynonymous", "mixed")
  cls <- cls[cls %in% names(df)]
  if ("mixed" %in% cls && !any(suppressWarnings(as.numeric(df$mixed)) > 0, na.rm = TRUE)) {
    cls <- setdiff(cls, "mixed")
  }
  long <- do.call(rbind, lapply(cls, function(k) {
    data.frame(species = df$species, cls = k, n = suppressWarnings(as.numeric(df[[k]])), stringsAsFactors = FALSE)
  }))
  labs <- c(synonymous = "synonymous", nonsynonymous = "non-synonymous", mixed = "mixed")
  long$cls <- factor(long$cls, levels = cls)
  long$y <- summary_species_y(ctx, long$species)
  fills <- vapply(cls, function(k) cpop_class_color(ctx$st, k), character(1))
  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$n, y = .data$y, fill = .data$cls)) +
    ggplot2::geom_col(width = 0.7, position = ggplot2::position_stack(reverse = TRUE)) +
    summary_species_axis(ctx) +
    ggplot2::scale_fill_manual(values = fills, labels = labs[cls], name = NULL) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(x = "CDS SNP sites", y = NULL) +
    ctx$theme + summary_species_theme() +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2))
  legend <- paste0(
    "CDS SNP sites per species classified as synonymous or non-synonymous",
    if ("mixed" %in% cls) " (mixed: both effects among samples)" else "",
    " (M01 CDS SNP annotation; unit: distinct sites)."
  )
  summary_panel(p, key, 1L, "M01",
                summary_source_row(fig, key, 1L, "M01", tab$job, tab$rel, paste(c("species", cls), collapse = ";")),
                legend)
}

summary_find_param <- function(x, name) {
  if (!is.list(x)) {
    return(NULL)
  }
  if (!is.null(x[[name]]) && !is.list(x[[name]])) {
    return(x[[name]])
  }
  for (el in x) {
    hit <- summary_find_param(el, name)
    if (!is.null(hit)) return(hit)
  }
  NULL
}

summary_panel_m01_ratio <- function(ctx, fig) {
  key <- "M01_snp_indel_ratio"
  tab <- summary_read_table(ctx$src$M01, "M01_genome_region_snp_indel_ratio.csv")
  if (is.null(tab$data)) {
    return(summary_missing_panel(ctx, fig, key, 1L, "M01"))
  }
  df <- tab$data[tab$data$species %in% ctx$sp$species, , drop = FALSE]
  df$ratio <- suppressWarnings(as.numeric(df$snp_indel_ratio))
  df <- df[is.finite(df$ratio) & df$ratio > 0, , drop = FALSE]
  glev <- summary_natural_levels("genome_region", df$genome_region)
  k <- length(glev)
  off <- if (k > 1L) seq(0.22, -0.22, length.out = k) else 0
  df$y <- summary_species_num(ctx, df$species) + off[match(df$genome_region, glev)]
  df$region <- factor(summary_genome_label(df$genome_region), levels = summary_genome_label(glev))
  cols <- stats::setNames(
    vapply(glev, function(g) {
      col <- cpop_class_color(ctx$st, g)
      if (is.na(col)) ctx$st$accent else col
    }, character(1)),
    summary_genome_label(glev)
  )
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$ratio, y = .data$y, colour = .data$region)) +
    ggplot2::geom_point(size = 1.1) +
    summary_species_num_axis(ctx) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::labs(x = "SNP : INDEL sites", y = NULL) +
    ctx$theme + summary_species_theme() +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 1))
  pc <- summary_find_param(summary_task_params(ctx$src$M01, "M01_distribution")$sequence_variants$genome_region_stats,
                           "pseudocount")
  legend <- sprintf(paste0(
    "SNP : INDEL site ratio per species and genome region (LSC, IRa, SSC), log scale, as written by M01: ",
    "(SNP sites + pseudocount) / (INDEL sites + pseudocount), pseudocount = %s. Unit: distinct sites."
  ), if (is.null(pc)) "as set in the M01 run (default 1)" else as.character(pc)[1])
  summary_panel(p, key, 1L, "M01",
                summary_source_row(fig, key, 1L, "M01", tab$job, tab$rel, "species;genome_region;snp_indel_ratio"),
                legend)
}

summary_panel_m01_igs_length <- function(ctx, fig) {
  key <- "M01_igs_indel_length"
  tab <- summary_read_table(ctx$src$M01, "M01_igs_indel_species_stats_all.csv")
  if (is.null(tab$data)) {
    return(summary_missing_panel(ctx, fig, key, 1L, "M01"))
  }
  df <- tab$data[tab$data$species %in% ctx$sp$species, , drop = FALSE]
  df$y <- summary_species_y(ctx, df$species)
  p <- ggplot2::ggplot(df, ggplot2::aes(y = .data$y)) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data$min_length, xmax = .data$max_length),
                            colour = ctx$st$observe, linewidth = 0.35) +
    ggplot2::geom_point(ggplot2::aes(x = .data$median_length), shape = 21, size = 1.3, stroke = 0.3,
                        fill = cpop_class_color(ctx$st, "INDEL"), colour = ctx$st$observe) +
    summary_species_axis(ctx) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.03, 0.05))) +
    ggplot2::labs(x = "IGS INDEL length (bp)", y = NULL) +
    ctx$theme + summary_species_theme()
  legend <- paste0(
    "Length of IGS INDELs per species: line = minimum to maximum, point = median ",
    "(M01 IGS INDEL statistics, all lengths; unit: sample records, so a variant carried by several ",
    "samples counts once per sample)."
  )
  summary_panel(p, key, 1L, "M01",
                summary_source_row(fig, key, 1L, "M01", tab$job, tab$rel,
                                   "species;min_length;max_length;median_length"),
                legend)
}

summary_panel_m01_zero <- function(ctx, fig) {
  key <- "M01_zero_pattern"
  tab <- summary_read_table(ctx$src$M01, "M01_zero_pattern_summary.csv")
  if (is.null(tab$data)) {
    return(summary_missing_panel(ctx, fig, key, 1L, "M01"))
  }
  df <- tab$data[tab$data$species %in% ctx$sp$species, , drop = FALSE]
  levs <- c("both_zero", "gene_only", "poiGS_only", "neither_zero")
  labs <- c(both_zero = "both zero", gene_only = "gene only", poiGS_only = "IGS only", neither_zero = "both non-zero")
  levs <- c(levs[levs %in% df$zero_pattern], setdiff(unique(df$zero_pattern), levs))
  df$z <- factor(df$zero_pattern, levels = levs)
  df$count <- suppressWarnings(as.numeric(df$count))
  df$y <- summary_species_y(ctx, df$species)
  fills <- vapply(levs, function(k) {
    col <- cpop_class_color(ctx$st, k)
    if (is.na(col)) ctx$st$accent else col
  }, character(1))
  lab_vals <- ifelse(levs %in% names(labs), labs[levs], levs)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$count, y = .data$y, fill = .data$z)) +
    ggplot2::geom_col(width = 0.7, position = ggplot2::position_fill(reverse = TRUE)) +
    summary_species_axis(ctx) +
    ggplot2::scale_fill_manual(values = fills, labels = lab_vals, name = NULL) +
    ggplot2::scale_x_continuous(labels = function(x) x * 100, breaks = c(0, 0.5, 1), expand = c(0, 0)) +
    ggplot2::labs(x = "Gene\u2013IGS pairs (%)", y = NULL) +
    ctx$theme + summary_species_theme() +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2))
  legend <- paste0(
    "Zero-variant patterns of adjacent gene\u2013IGS pairs per species: both without variants, variants in ",
    "the gene only, in the IGS only, or in both (M01 gene\u2013IGS zero-pattern summary; share of pairs)."
  )
  summary_panel(p, key, 1L, "M01",
                summary_source_row(fig, key, 1L, "M01", tab$job, tab$rel, "species;zero_pattern;count"),
                legend)
}

summary_panel_m01_rho <- function(ctx, fig) {
  key <- "M01_within_species_rho"
  tab <- summary_read_table(ctx$src$M01, "M01_within_species_correlation.csv")
  if (is.null(tab$data)) {
    return(summary_missing_panel(ctx, fig, key, 1L, "M01"))
  }
  df <- tab$data[tab$data$species %in% ctx$sp$species, , drop = FALSE]
  df$y <- summary_species_y(ctx, df$species)
  npairs <- stats::setNames(as.character(df$n_pairs), as.character(ctx$sp$map[df$species]))
  limits <- rev(ctx$sp$labels)
  sec_labels <- ifelse(limits %in% names(npairs), npairs[limits], "")
  p <- ggplot2::ggplot(df, ggplot2::aes(y = .data$y)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.25, colour = ctx$st$neutral$line) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data$spearman_ci_low, xmax = .data$spearman_ci_high),
                            colour = ctx$st$observe, linewidth = 0.35, na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(x = .data$spearman_r), size = 1.1, colour = ctx$st$observe, na.rm = TRUE) +
    ggplot2::scale_y_discrete(limits = limits, drop = FALSE,
                              sec.axis = ggplot2::dup_axis(name = "Gene pairs", labels = unname(sec_labels))) +
    ggplot2::scale_x_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1)) +
    ggplot2::labs(x = "Spearman \u03c1 (95% CI)", y = NULL) +
    ctx$theme + summary_species_theme() +
    ggplot2::theme(axis.text.y.right = ggplot2::element_text(face = "plain"))
  legend <- paste0(
    "Within-species Spearman correlation between gene and adjacent IGS variant density: point = \u03c1, ",
    "line = 95% confidence interval; right axis = number of gene\u2013IGS pairs used (M01 within-species ",
    "correlation table). Dashed line: \u03c1 = 0."
  )
  summary_panel(p, key, 1L, "M01",
                summary_source_row(fig, key, 1L, "M01", tab$job, tab$rel,
                                   "species;spearman_r;spearman_ci_low;spearman_ci_high;n_pairs"),
                legend)
}

# ---------------------------------------------------------------------------
# M02 panels (question 2)
# ---------------------------------------------------------------------------

summary_parse_dual <- function(m02_dual) {
  if (is.null(m02_dual)) {
    return(NULL)
  }
  if (isFALSE(m02_dual) || length(m02_dual) == 0L) {
    return(character())
  }
  x <- as.character(unlist(m02_dual))
  if (length(x) == 1L) {
    if (tolower(x) %in% c("none", "")) {
      return(character())
    }
    x <- trimws(strsplit(x, "\\s+x\\s+|\u00d7|\\s*\\|\\s*", perl = TRUE)[[1]])
  }
  if (length(x) != 2L || any(!nzchar(x))) {
    stop("Summary figures: m02_dual must name two factors, e.g. c(\"genome_region\", \"region_type\").",
         call. = FALSE)
  }
  x
}

summary_m02_choice <- function(job, m02_single, m02_dual) {
  dual_req <- summary_parse_dual(m02_dual)
  if (is.null(job)) {
    return(list(single = character(), dual = character(), alpha = 0.05))
  }
  raw <- summary_read_table(job, "M02_raw_data_for_plotting.csv")$data
  tests <- summary_read_table(job, "M02_test_results.csv")$data
  ids <- if (is.null(tests)) character() else unique(as.character(tests$analysis_id))
  within <- function(f) {
    if (is.null(raw) || !f %in% names(raw)) {
      return(FALSE)
    }
    v <- raw[!is.na(raw[[f]]), c("species", f), drop = FALSE]
    any(tapply(v[[f]], v$species, function(z) length(unique(z)) > 1L))
  }
  reject <- function(f) {
    stop(sprintf(paste0(
      "Summary figures: M02 factor '%s' does not vary within species (species-level factor). ",
      "Only within-species factors such as region_type or genome_region can be used."
    ), f), call. = FALSE)
  }
  if (is.null(m02_single)) {
    single <- c("region_type", "genome_region")
    single <- single[paste0("single_", single) %in% ids & vapply(single, within, logical(1))]
  } else {
    single <- unique(as.character(unlist(m02_single)))
    single <- single[!is.na(single) & nzchar(single)]
    for (f in single) {
      if (!within(f)) reject(f)
      if (!paste0("single_", f) %in% ids) {
        stop(sprintf("Summary figures: M02 job %s has no single-factor result for '%s'.", job$id, f),
             call. = FALSE)
      }
    }
  }
  if (is.null(dual_req)) {
    dual <- character()
    for (cand in list(c("genome_region", "region_type"), c("region_type", "genome_region"))) {
      if (paste0("dual_", cand[1], "_", cand[2]) %in% ids && all(vapply(cand, within, logical(1)))) {
        dual <- cand
        break
      }
    }
  } else {
    dual <- dual_req
    if (length(dual)) {
      for (f in dual) if (!within(f)) reject(f)
      if (!paste0("dual_", dual[1], "_", dual[2]) %in% ids) {
        stop(sprintf("Summary figures: M02 job %s has no dual-factor result for %s x %s.",
                     job$id, dual[1], dual[2]), call. = FALSE)
      }
    }
  }
  alpha <- 0.05
  if (!is.null(tests) && "alpha" %in% names(tests)) {
    a <- suppressWarnings(as.numeric(tests$alpha))
    a <- a[is.finite(a)]
    if (length(a)) alpha <- a[1]
  }
  list(single = single, dual = dual, alpha = alpha)
}

summary_m02_levels <- function(ctx, f, values) {
  ds <- summary_task_params(ctx$src$M02, "M02_comparative")$data_scoping %||% list()
  pref <- switch(f,
    region_type = ds$target_region_types,
    genome_region = ds$target_genome_regions,
    var_type = ds$target_var_types,
    NULL
  )
  summary_natural_levels(f, values, pref)
}

summary_m02_colours <- function(ctx, levels) {
  cols <- cpop_colors_for_levels(ctx$st, levels)
  cols[levels]
}

summary_factor_title <- function(f) {
  switch(f,
    region_type = "Region type",
    genome_region = "Genome region",
    var_type = "Variant type",
    tools::toTitleCase(gsub("_", " ", f))
  )
}

summary_panels_m02 <- function(ctx, fig) {
  job <- ctx$src$M02
  raw_tab <- summary_read_table(job, "M02_raw_data_for_plotting.csv")
  ph_tab <- summary_read_table(job, "M02_posthoc_comparisons.csv")
  raw <- raw_tab$data
  ph <- ph_tab$data
  out <- list()
  for (f in ctx$m02$single) {
    out[[length(out) + 1L]] <- summary_panel_m02_single(ctx, fig, f, raw_tab, ph_tab)
  }
  if (length(ctx$m02$dual) == 2L) {
    out[[length(out) + 1L]] <- summary_panel_m02_dual(ctx, fig, ctx$m02$dual, raw_tab, ph_tab)
  }
  if (!length(out)) {
    out <- list(summary_missing_panel(ctx, fig, "M02", 2L, "M02",
                                      label = "No within-species M02 factor selected"))
  }
  out
}

summary_m02_points <- function(raw, factors) {
  d <- raw
  for (f in factors) {
    d <- d[!is.na(d[[f]]) & nzchar(as.character(d[[f]])), , drop = FALSE]
  }
  d$frequency_per_kb <- suppressWarnings(as.numeric(d$frequency_per_kb))
  d[is.finite(d$frequency_per_kb) & d$frequency_per_kb > 0, , drop = FALSE]
}

summary_m02_counts_text <- function(d, f, levels, labeller = identity) {
  n <- table(factor(as.character(d[[f]]), levels = levels))
  paste(sprintf("%s n = %s", labeller(names(n)), as.integer(n)), collapse = ", ")
}

summary_panel_m02_single <- function(ctx, fig, f, raw_tab, ph_tab) {
  key <- paste0("M02_single_", f)
  d <- summary_m02_points(raw_tab$data, f)
  levs <- summary_m02_levels(ctx, f, d[[f]])
  lab_fun <- if (identical(f, "genome_region")) summary_genome_label else identity
  d$g <- factor(as.character(d[[f]]), levels = levs)
  cols <- summary_m02_colours(ctx, levs)
  aid <- paste0("single_", f)
  rows <- NULL
  if (!is.null(ph_tab$data)) {
    rows <- ph_tab$data[as.character(ph_tab$data$analysis_id) == aid, , drop = FALSE]
  }
  y_max <- max(d$frequency_per_kb, na.rm = TRUE)
  spec <- m02_posthoc_bracket_spec(rows, y_max = y_max, alpha = ctx$m02$alpha, x_levels = levs)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$g, y = .data$frequency_per_kb)) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$g), size = 0.35, alpha = 0.45, shape = 16,
                        position = ggplot2::position_jitter(width = 0.22, height = 0, seed = 1)) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = .data$g), outlier.shape = NA, width = 0.55, alpha = 0.35,
                          linewidth = 0.3, colour = ctx$st$observe) +
    ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::scale_colour_manual(values = cols, guide = "none") +
    ggplot2::scale_x_discrete(labels = lab_fun) +
    ggplot2::labs(x = summary_factor_title(f), y = "Variants per kb") +
    ctx$theme
  bracket_note <- "No pair is significant; no brackets."
  if (!is.null(spec$data) && nrow(spec$data) > 0L) {
    p <- p +
      m02_bracket_layers(spec$data$xmin, spec$data$xmax, spec$data$y.position, spec$data$p.signif,
                         colour = ctx$st$observe, tip_length = 0.015 * max(spec$data$y.position),
                         text_size = summary_text_size(), linewidth = 0.3, family = ctx$family) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.03, 0.08)))
    bracket_note <- "Brackets join pairs with adjusted p below the significance level."
  } else if (!is.null(spec$overflow_note)) {
    bracket_note <- "Brackets omitted because more than six pairs are significant (see the M02 post-hoc table)."
  }
  method <- if (!is.null(rows) && nrow(rows) > 0L) unique(as.character(rows$method)) else character()
  legend <- sprintf(paste0(
    "M02 single-factor comparison of %s: variant density (variants per kb) of each species \u00d7 gene/region ",
    "record with non-zero density, pooled over species (%s; %d records from %d species). Boxes: median and ",
    "interquartile range; points: records (horizontal jitter). %s%s Stars: adjusted p < %s (*), < 0.01 (**), ",
    "< 0.001 (***). No phylogenetic correction is applied."
  ),
  f, summary_m02_counts_text(d, f, levs, lab_fun), nrow(d), length(unique(d$species)),
  if (length(method)) sprintf("Post-hoc: %s. ", paste(method, collapse = "/")) else "",
  bracket_note, format(ctx$m02$alpha))
  src_rows <- rbind(
    summary_source_row(fig, key, 2L, "M02", raw_tab$job, raw_tab$rel, paste("species", f, "frequency_per_kb", sep = ";"),
                       sprintf("frequency_per_kb > 0; %s not NA", f)),
    summary_source_row(fig, key, 2L, "M02", ph_tab$job, ph_tab$rel, "analysis_id;group1;group2;p_adj",
                       sprintf("analysis_id == %s", aid))
  )
  summary_panel(p, key, 2L, "M02", src_rows, legend, width = max(2, length(levs)))
}

summary_panel_m02_dual <- function(ctx, fig, dual, raw_tab, ph_tab) {
  pf <- dual[1]
  sf <- dual[2]
  key <- sprintf("M02_dual_%s_x_%s", pf, sf)
  d <- summary_m02_points(raw_tab$data, c(pf, sf))
  plev <- summary_m02_levels(ctx, pf, d[[pf]])
  slev <- summary_m02_levels(ctx, sf, d[[sf]])
  plab <- if (identical(pf, "genome_region")) summary_genome_label else identity
  slab <- if (identical(sf, "genome_region")) summary_genome_label else identity
  d$p <- factor(as.character(d[[pf]]), levels = plev)
  d$s <- factor(as.character(d[[sf]]), levels = slev)
  cols <- summary_m02_colours(ctx, slev)
  aid <- paste0("dual_", pf, "_", sf)
  rows <- NULL
  if (!is.null(ph_tab$data)) {
    rows <- ph_tab$data[as.character(ph_tab$data$analysis_id) == aid, , drop = FALSE]
  }
  y_max <- max(d$frequency_per_kb, na.rm = TRUE)
  spec <- m02_simple_effect_brackets(rows, slev, plev, cols, y_max, alpha = ctx$m02$alpha)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$p, y = .data$frequency_per_kb, fill = .data$s, colour = .data$s)) +
    ggplot2::geom_point(size = 0.35, alpha = 0.45, shape = 16,
                        position = ggplot2::position_jitterdodge(dodge.width = 0.8, jitter.width = 0.2,
                                                                 jitter.height = 0, seed = 1)) +
    ggplot2::geom_boxplot(outlier.shape = NA, width = 0.7, alpha = 0.35, linewidth = 0.3,
                          colour = ctx$st$observe, position = ggplot2::position_dodge(0.8)) +
    ggplot2::scale_fill_manual(values = cols, labels = slab, name = summary_factor_title(sf), drop = FALSE) +
    ggplot2::scale_colour_manual(values = cols, labels = slab, name = summary_factor_title(sf), drop = FALSE) +
    ggplot2::scale_x_discrete(labels = plab) +
    ggplot2::labs(x = summary_factor_title(pf), y = "Variants per kb") +
    ctx$theme +
    ggplot2::theme(legend.position = "inside", legend.position.inside = c(1, 1),
                   legend.justification.inside = c(1, 1), legend.direction = "horizontal",
                   legend.title.position = "left", legend.background = ggplot2::element_blank()) +
    ggplot2::guides(colour = "none",
                    fill = ggplot2::guide_legend(nrow = 1, override.aes = list(alpha = 0.6)))
  bracket_note <- "No pair is significant within any level; no brackets."
  if (!is.null(spec$data) && nrow(spec$data) > 0L) {
    p <- p +
      m02_bracket_layers(spec$data$xmin, spec$data$xmax, spec$data$y.position, spec$data$p.signif,
                         colour = spec$data$colour, tip_length = 0.015 * max(spec$data$y.position),
                         text_size = summary_text_size(), linewidth = 0.3, family = ctx$family) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.03, 0.08)))
    bracket_note <- paste0(
      "Brackets mark only pairs that differ significantly within one level of ", sf,
      "; bracket colour = that level."
    )
  }
  method <- if (!is.null(rows) && nrow(rows) > 0L) unique(as.character(rows$method)) else character()
  legend <- sprintf(paste0(
    "M02 dual-factor comparison: %s compared within each level of %s (simple effects; interaction is not ",
    "tested). Variant density of each species \u00d7 gene/region record with non-zero density, pooled over ",
    "species (%d records from %d species). Boxes: median and interquartile range; colour = %s level. %s",
    "BH adjustment across all pairs in this comparison. %s Stars: adjusted p < %s (*), < 0.01 (**), < 0.001 (***). ",
    "No phylogenetic correction is applied."
  ),
  pf, sf, nrow(d), length(unique(d$species)), sf,
  if (length(method)) sprintf("Post-hoc: %s; ", paste(method, collapse = "/")) else "",
  bracket_note, format(ctx$m02$alpha))
  src_rows <- rbind(
    summary_source_row(fig, key, 2L, "M02", raw_tab$job, raw_tab$rel,
                       paste("species", pf, sf, "frequency_per_kb", sep = ";"),
                       sprintf("frequency_per_kb > 0; %s and %s not NA", pf, sf)),
    summary_source_row(fig, key, 2L, "M02", ph_tab$job, ph_tab$rel,
                       "analysis_id;fixed_level;level1;level2;p_adj", sprintf("analysis_id == %s", aid))
  )
  summary_panel(p, key, 2L, "M02", src_rows, legend, width = max(3, length(plev) * 1.3 + 1.2))
}

# ---------------------------------------------------------------------------
# Question 3 and 4 panels
# ---------------------------------------------------------------------------

summary_hotspot_rule <- function(job, task, n_species) {
  p <- summary_task_params(job, task)
  hp <- p$hotspot_parameters %||% list()
  get <- function(k) p[[k]] %||% hp[[k]]
  pct <- suppressWarnings(as.numeric(get("frequency_percentile") %||% 0.75)[1])
  num <- get("min_species_number")
  ratio <- suppressWarnings(as.numeric(get("min_species_ratio") %||% 0.25)[1])
  mode <- as.character(get("threshold_mode") %||% "ratio")[1]
  absolute <- identical(mode, "absolute") || (identical(task, "M03_hotspot") && !is.null(num))
  thr <- if (absolute && !is.null(num)) {
    as.integer(num)[1]
  } else {
    as.integer(ceiling(n_species * ratio))
  }
  list(top_pct = round((1 - pct) * 100), thr = thr, absolute = absolute, ratio = ratio)
}

summary_highlight_match <- function(loci, highlight, interval = FALSE) {
  if (!length(highlight) || !length(loci)) {
    return(rep(FALSE, length(loci)))
  }
  if (isTRUE(interval)) {
    summary_locus_key(loci) %in% summary_locus_key(highlight)
  } else {
    as.character(loci) %in% highlight
  }
}

summary_locus_labels <- function(loci, interval) {
  lab <- as.character(loci)
  if (isTRUE(interval)) {
    lab <- gsub("-", "\u2013", sub("^(poiGS|IGS)_", "", lab), fixed = TRUE)
  }
  lab
}

summary_locus_block <- function(ctx, fig, which) {
  is_m03 <- identical(which, "M03")
  job <- ctx$src[[which]]
  keys <- if (is_m03) c("M03_sharing", "M03_heatmap") else c("M04_sharing", "M04_heatmap")
  cand_tab <- summary_read_table(job, if (is_m03) "M03_candidate_hotspots.csv" else "M04_candidate_poigs_hotspots.csv")
  freq_tab <- summary_read_table(job, if (is_m03) "M03_hotspot_data_cleaned.csv" else "M04_poigs_frequencies.csv")
  loc_col <- if (is_m03) "gene" else "poiGS_ID"
  task <- if (is_m03) "M03_hotspot" else "M04_igs_hotspot"
  cls <- if (is_m03) "CDS" else "IGS"
  hi_col <- cpop_class_color(ctx$st, cls)
  cand <- cand_tab$data
  if (is.null(cand) || is.null(freq_tab$data)) {
    return(list(
      bar = summary_missing_panel(ctx, fig, keys[1], 3L, which, sprintf("%s tables missing", which)),
      heat = summary_missing_panel(ctx, fig, keys[2], 3L, which, sprintf("%s tables missing", which)),
      n = 10L
    ))
  }
  if ("is_potential_hotspot" %in% names(cand)) {
    cand <- cand[as.logical(cand$is_potential_hotspot) %in% TRUE, , drop = FALSE]
  }
  cand <- cand[cand$species %in% ctx$sp$species, , drop = FALSE]
  cand$loc <- as.character(cand[[loc_col]])
  cand$frequency_per_kb <- suppressWarnings(as.numeric(cand$frequency_per_kb))
  share <- tapply(cand$species, cand$loc, function(s) length(unique(s)))
  avg <- tapply(cand$frequency_per_kb, cand$loc, mean, na.rm = TRUE)
  loci <- names(share)
  ord <- loci[order(-share[loci], -avg[loci], loci)]
  n_all <- length(ord)
  shown <- utils::head(ord, ctx$max_loci)
  rule <- summary_hotspot_rule(job, task, length(unique(cand$species)))
  interval <- !is_m03
  hl <- summary_highlight_match(shown, ctx$highlight, interval)
  labels <- summary_locus_labels(shown, interval)

  bar_df <- data.frame(loc = factor(shown, levels = shown), n_sp = as.numeric(share[shown]),
                       core = ifelse(as.numeric(share[shown]) >= rule$thr, "core", "other"),
                       hl = hl, stringsAsFactors = FALSE)
  bar_df$core <- factor(bar_df$core, levels = c("core", "other"))
  ymax <- max(c(bar_df$n_sp, rule$thr), na.rm = TRUE)
  bar <- ggplot2::ggplot(bar_df, ggplot2::aes(x = .data$loc, y = .data$n_sp, fill = .data$core)) +
    ggplot2::geom_col(width = 0.75) +
    ggplot2::geom_col(data = bar_df[bar_df$hl, , drop = FALSE], width = 0.75, fill = NA,
                      colour = ctx$st$accent, linewidth = 0.45) +
    ggplot2::geom_hline(yintercept = rule$thr - 0.5, linetype = "dashed", linewidth = 0.25,
                        colour = ctx$st$neutral$line) +
    ggplot2::scale_fill_manual(values = c(core = hi_col, other = ctx$st$neutral$missing),
                               labels = c(core = "core-shared", other = "other"), name = NULL, drop = FALSE) +
    ggplot2::scale_y_continuous(breaks = function(l) unique(floor(pretty(c(0, l[2])))),
                                limits = c(0, ymax), expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::scale_x_discrete(expand = c(0, 0.5)) +
    ggplot2::labs(x = NULL, y = "Species") +
    ctx$theme +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(),
                   axis.line.x = ggplot2::element_blank(), legend.position = "right",
                   legend.justification = "center")

  fr <- freq_tab$data
  fr$loc <- as.character(fr[[loc_col]])
  fr$frequency_per_kb <- suppressWarnings(as.numeric(fr$frequency_per_kb))
  fr <- fr[fr$loc %in% shown & fr$species %in% ctx$sp$species, , drop = FALSE]
  split_note <- ""
  if (any(duplicated(fr[, c("species", "loc")]))) {
    if ("genome_region" %in% names(fr) && "genome_region" %in% names(cand)) {
      cg <- stats::setNames(as.character(cand$genome_region), paste(cand$species, cand$loc))
      keyv <- paste(fr$species, fr$loc)
      keep_cand <- !is.na(cg[keyv]) & as.character(fr$genome_region) == cg[keyv]
      fr <- fr[order(!keep_cand, -fr$frequency_per_kb), , drop = FALSE]
    } else {
      fr <- fr[order(-fr$frequency_per_kb), , drop = FALSE]
    }
    dup_loci <- unique(fr$loc[duplicated(fr[, c("species", "loc")])])
    fr <- fr[!duplicated(fr[, c("species", "loc")]), , drop = FALSE]
    split_note <- sprintf(paste0(
      " Loci recorded in more than one genome region (%s): the cell shows the candidate's region, ",
      "otherwise the higher region-level value."
    ), paste(dup_loci, collapse = ", "))
  }
  grid_df <- expand.grid(species = ctx$sp$species, loc = shown, stringsAsFactors = FALSE)
  grid_df <- merge(grid_df, fr[, c("species", "loc", "frequency_per_kb")], by = c("species", "loc"), all.x = TRUE)
  grid_df$y <- summary_species_y(ctx, grid_df$species)
  grid_df$x <- factor(grid_df$loc, levels = shown)
  low <- ctx$st$seq(hi_col)[1]
  grad <- c(low, cpop_mix_color(hi_col, low, 0.55), hi_col)
  box <- cand[cand$loc %in% shown, c("species", "loc"), drop = FALSE]
  box$y <- summary_species_y(ctx, box$species)
  box$x <- factor(box$loc, levels = shown)
  heat <- ggplot2::ggplot(grid_df, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$frequency_per_kb), width = 0.94, height = 0.92) +
    ggplot2::geom_tile(data = box, fill = NA, colour = ctx$st$observe, linewidth = 0.35,
                       width = 0.9, height = 0.88) +
    ggplot2::scale_fill_gradientn(colours = grad, na.value = ctx$st$neutral$missing,
                                  transform = "sqrt", breaks = function(l) pretty(l, n = 3),
                                  name = "Variants\nper kb") +
    summary_species_axis(ctx) +
    ggplot2::scale_x_discrete(labels = labels, expand = c(0, 0.5)) +
    ggplot2::labs(x = NULL, y = NULL) +
    ctx$theme + summary_species_theme() +
    summary_label_colours(ifelse(hl, ctx$st$accent, ctx$st$observe)) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
      legend.position = "right", legend.justification = "center",
      legend.key.width = grid::unit(1.6, "mm"), legend.key.height = grid::unit(3, "mm")
    )
  trunc_note <- if (n_all > length(shown)) {
    sprintf(" Showing %d of %d candidate loci (ranked by number of species, then mean candidate density).",
            length(shown), n_all)
  } else {
    sprintf(" All %d candidate loci shown, ranked by number of species, then mean candidate density.", n_all)
  }
  rule_txt <- if (rule$absolute) {
    sprintf("at least %d species", rule$thr)
  } else {
    sprintf("at least %d species (%s of species)", rule$thr, format(rule$ratio))
  }
  what <- if (is_m03) "CDS gene (M03; SNP density in CDS)" else "intergenic spacer (M04; poiGS interval, gene order ignored)"
  hl_found <- shown[hl]
  hl_txt <- if (length(ctx$highlight)) {
    sprintf(" Outlined bars and labels in the accent colour: highlighted loci (%s).",
            if (length(hl_found)) paste(summary_locus_labels(hl_found, interval), collapse = ", ") else "none of the requested loci shown")
  } else {
    ""
  }
  bar_legend <- sprintf(paste0(
    "Number of species in which each candidate %s is a hotspot. Candidate: top %d%% of loci by density within ",
    "a species. Coloured bars: core-shared loci (%s; dashed line), passed to M05; grey: other candidates.%s%s"
  ), what, rule$top_pct, rule_txt, trunc_note, hl_txt)
  heat_legend <- sprintf(paste0(
    "Density (variants per kb, square-root colour scale) of the loci in the panel above (same column order) ",
    "in each species. Outlined cells: candidate in that species. Grey: no record of the locus in that species.%s"
  ), split_note)
  cand_cols <- paste(c("species", loc_col, "frequency_per_kb"), collapse = ";")
  bar_rows <- summary_source_row(fig, keys[1], 3L, which, job, cand_tab$rel, cand_cols,
                                 if ("is_potential_hotspot" %in% names(cand_tab$data)) "is_potential_hotspot == TRUE" else "")
  cfg_rel <- summary_find_file(job, "config_used.yml")
  bar_rows <- rbind(bar_rows, summary_source_row(fig, keys[1], 3L, which, job, cfg_rel,
                                                 "frequency_percentile;threshold_mode;min_species_number;min_species_ratio",
                                                 sprintf("analysis_tasks.%s.parameters", task)))
  heat_rows <- rbind(
    summary_source_row(fig, keys[2], 3L, which, job, freq_tab$rel, cand_cols),
    summary_source_row(fig, keys[2], 3L, which, job, cand_tab$rel, paste(c("species", loc_col), collapse = ";"),
                       "candidate outline")
  )
  list(
    bar = summary_panel(bar, keys[1], 3L, which, bar_rows, bar_legend, width = length(shown)),
    heat = summary_panel(heat, keys[2], 3L, which, heat_rows, heat_legend, width = length(shown)),
    n = length(shown)
  )
}

summary_panel_m05 <- function(ctx, fig) {
  key <- "M05_linear_map"
  job <- ctx$src$M05
  mk_tab <- summary_read_table(job, "M05_hotspot_markers_sorted.csv")
  ir_tab <- summary_read_table(job, "M05_hotspot_markers.csv")
  mp_tab <- summary_read_table(job, "M05_species_chromosome_mapping.txt")
  if (is.null(mk_tab$data) || is.null(mp_tab$data)) {
    return(summary_missing_panel(ctx, fig, key, 4L, "M05", "M05 tables missing"))
  }
  map <- mp_tab$data
  map$Chr <- as.character(map$Chr)
  map <- map[map$Species_Name %in% ctx$sp$species, , drop = FALSE]
  map$y <- summary_species_num(ctx, map$Species_Name)
  mk <- mk_tab$data
  mk <- mk[as.character(mk$hotspot_type) != "IR" & mk$species %in% ctx$sp$species, , drop = FALSE]
  mk$kind <- ifelse(as.character(mk$hotspot_type) == "CDS", "CDS", "IGS")
  mk$y <- summary_species_num(ctx, mk$species)
  mk$yy <- ifelse(mk$kind == "CDS", mk$y + 0.2, mk$y - 0.2)
  mk$x <- suppressWarnings(as.numeric(mk$position)) / 1e3
  mk$hl <- ifelse(mk$kind == "CDS",
                  summary_highlight_match(mk$gene_or_region, ctx$highlight, FALSE),
                  summary_highlight_match(mk$gene_or_region, ctx$highlight, TRUE))
  ir <- NULL
  if (!is.null(ir_tab$data)) {
    ir <- ir_tab$data[as.character(ir_tab$data$Type) == "IR", , drop = FALSE]
    ir$Chr <- as.character(ir$Chr)
    ir <- merge(ir, map[, c("Chr", "y")], by = "Chr")
  }
  kinds <- c(CDS = cpop_class_color(ctx$st, "CDS"), IGS = cpop_class_color(ctx$st, "IGS"))
  mk$kind <- factor(mk$kind, levels = c("CDS", "IGS"))
  p <- ggplot2::ggplot() +
    ggplot2::geom_rect(
      data = map,
      ggplot2::aes(xmin = 0, xmax = .data$Karyotype_Length / 1e3, ymin = .data$y - 0.09, ymax = .data$y + 0.09),
      fill = ctx$st$neutral$empty, colour = ctx$st$neutral$line, linewidth = 0.2
    )
  if (!is.null(ir) && nrow(ir) > 0L) {
    p <- p + ggplot2::geom_point(
      data = ir, ggplot2::aes(x = .data$Start / 1e3, y = .data$y), shape = 17, size = 1.1,
      colour = ctx$st$observe
    )
  }
  p <- p +
    ggplot2::geom_point(data = mk, ggplot2::aes(x = .data$x, y = .data$yy, colour = .data$kind),
                        shape = 16, size = 1.2)
  lab_df <- NULL
  if (any(mk$hl)) {
    h <- mk[mk$hl, , drop = FALSE]
    p <- p + ggplot2::geom_point(data = h, ggplot2::aes(x = .data$x, y = .data$yy), shape = 21, size = 2.4,
                                 stroke = 0.45, colour = ctx$st$accent, fill = NA)
    h$key <- ifelse(h$kind == "CDS", as.character(h$gene_or_region), summary_locus_key(h$gene_or_region))
    lab_df <- do.call(rbind, lapply(split(h, h$key), function(g) {
      top <- if (g$kind[1] == "CDS") max(g$y) else min(g$y)
      gg <- g[g$y == top, , drop = FALSE]
      data.frame(
        x = mean(gg$x),
        y = if (gg$kind[1] == "CDS") top + 0.45 else top - 0.45,
        vjust = if (gg$kind[1] == "CDS") 0 else 1,
        label = summary_locus_labels(gg$gene_or_region[1], gg$kind[1] == "IGS"),
        stringsAsFactors = FALSE
      )
    }))
    p <- p + ggplot2::geom_text(data = lab_df, ggplot2::aes(x = .data$x, y = .data$y, label = .data$label,
                                                            vjust = .data$vjust),
                                size = summary_text_size(), family = ctx$family, fontface = "italic",
                                colour = ctx$st$accent)
  }
  n_cds <- sum(mk$kind == "CDS")
  n_igs <- sum(mk$kind == "IGS")
  p <- p +
    ggplot2::scale_colour_manual(values = kinds, labels = c(CDS = "CDS hotspot", IGS = "IGS hotspot"),
                                 name = NULL, drop = FALSE) +
    summary_species_num_axis(ctx, extra = 0.3) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.01, 0.02))) +
    ggplot2::labs(x = "Position (kb)", y = NULL) +
    ctx$theme + summary_species_theme() +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   legend.position = "right", legend.justification = "center")
  hl_loci <- if (!is.null(lab_df)) lab_df$label else character()
  missing_hl <- setdiff(summary_locus_key(ctx$highlight), unique(c(
    as.character(mk$gene_or_region[mk$kind == "CDS"]), summary_locus_key(mk$gene_or_region[mk$kind == "IGS"])
  )))
  legend <- sprintf(paste0(
    "Linear plastome map of the core-shared hotspots from M03 (CDS, above the line; %d markers) and M04 ",
    "(IGS, below the line; %d markers) placed on each species' genome (M05). Triangles: IR boundaries. Bar ",
    "length: genome length shown (display mode: %s).%s%s"
  ), n_cds, n_igs, paste(unique(as.character(map$Display_Mode)), collapse = ", "),
  if (length(hl_loci)) sprintf(" Ringed: highlighted loci (%s), labelled once.", paste(hl_loci, collapse = ", ")) else "",
  if (length(ctx$highlight) && length(missing_hl)) sprintf(" Not among M05 markers: %s.", paste(missing_hl, collapse = ", ")) else "")
  rows <- rbind(
    summary_source_row(fig, key, 4L, "M05", job, mk_tab$rel, "Chr;position;species;hotspot_type;gene_or_region",
                       "hotspot_type != IR"),
    summary_source_row(fig, key, 4L, "M05", job, ir_tab$rel, "Type;Chr;Start", "Type == IR"),
    summary_source_row(fig, key, 4L, "M05", job, mp_tab$rel, "Chr;Species_Name;Karyotype_Length;Display_Mode")
  )
  summary_panel(p, key, 4L, "M05", rows, legend)
}

summary_figure_build <- function(ctx) {
  fig <- "summary"
  hs <- summary_species_height(ctx)
  tag <- summary_tag_mm()
  row1 <- list(
    summary_panel_p02_counts(ctx, fig),
    summary_panel_m01_composition(ctx, fig),
    summary_panel_m01_density(ctx, fig)
  )
  row2 <- list(
    summary_panel_m01_cds(ctx, fig),
    summary_panel_m01_ratio(ctx, fig),
    summary_panel_m01_igs_length(ctx, fig),
    summary_panel_m01_zero(ctx, fig),
    summary_panel_m01_rho(ctx, fig)
  )
  row3 <- summary_panels_m02(ctx, fig)
  b3 <- summary_locus_block(ctx, fig, "M03")
  b4 <- summary_locus_block(ctx, fig, "M04")
  e <- summary_panel_m05(ctx, fig)
  # Side by side while both loci sets fit the page width (about 2.2 mm per column).
  side <- (b3$n + b4$n) <= 56L
  # One lettered block = sharing bars on top, density heatmap below (no letter of its own).
  bar_h <- 12 + tag
  gap <- 2
  heat_h <- hs + 14 + gap
  loci_row <- function(blocks) {
    list(blocks = blocks, height = bar_h + heat_h)
  }
  rows <- list(
    list(panels = row1, height = hs + tag + 13.3),
    list(panels = row2, height = hs + tag + 14.3),
    list(panels = row3, height = 27 + tag + 12.5)
  )
  rows <- c(rows, if (side) list(loci_row(list(b3, b4))) else list(loci_row(list(b3)), loci_row(list(b4))))
  rows <- c(rows, list(list(panels = list(e), height = max(24, 4.6 * ctx$sp$n) + tag + 9)))
  summary_finish_figure(fig, rows, bar_h)
}

# ---------------------------------------------------------------------------
# Assembly, letters, pages and files
# ---------------------------------------------------------------------------

summary_row_panels <- function(row) {
  if (!is.null(row$panels)) {
    return(row$panels)
  }
  unlist(lapply(row$blocks, function(b) list(b$bar, b$heat)), recursive = FALSE)
}

# One letter sequence over the whole figure: (a), (b), ... A hotspot block
# (bars + heatmap) carries one letter.
summary_finish_figure <- function(fig, rows, bar_h) {
  k <- 0L
  next_letter <- function() {
    k <<- k + 1L
    sprintf("(%s)", c(letters, paste0(letters, letters))[k])
  }
  for (ri in seq_along(rows)) {
    rows[[ri]]$bar_h <- bar_h
    if (!is.null(rows[[ri]]$panels)) {
      for (pi in seq_along(rows[[ri]]$panels)) {
        rows[[ri]]$panels[[pi]]$letter <- next_letter()
      }
    } else {
      for (b in seq_along(rows[[ri]]$blocks)) {
        lt <- next_letter()
        rows[[ri]]$blocks[[b]]$letter <- lt
        rows[[ri]]$blocks[[b]]$bar$letter <- lt
        rows[[ri]]$blocks[[b]]$heat$letter <- lt
      }
    }
  }
  sources <- list()
  legends <- list()
  for (row in rows) {
    units <- if (!is.null(row$panels)) {
      lapply(row$panels, function(pn) list(pn))
    } else {
      lapply(row$blocks, function(b) list(b$bar, b$heat))
    }
    for (u in units) {
      for (pn in u) {
        s <- pn$sources
        s$panel <- pn$letter
        sources[[length(sources) + 1L]] <- s
      }
      legends[[length(legends) + 1L]] <- data.frame(
        panel = u[[1]]$letter, question = u[[1]]$question,
        text = paste(vapply(u, function(pn) pn$legend, character(1)), collapse = " Lower part: "),
        stringsAsFactors = FALSE
      )
    }
  }
  src <- do.call(rbind, sources)
  src <- src[, c("figure", "panel", "question", "module", "source_job", "source_file", "columns",
                 "filter", "status", "panel_key", "source_session_dir")]
  list(figure = fig, rows = rows, sources = src, legends = do.call(rbind, legends))
}

summary_tagged <- function(pn) {
  pn$plot + ggplot2::labs(tag = pn$letter)
}

summary_row_plot <- function(row) {
  if (!is.null(row$panels)) {
    plots <- lapply(row$panels, summary_tagged)
    widths <- vapply(row$panels, function(p) as.numeric(p$width), numeric(1))
    return(patchwork::wrap_plots(plots, nrow = 1, widths = widths))
  }
  cols <- lapply(row$blocks, function(b) {
    heat <- b$heat$plot +
      ggplot2::theme(plot.margin = ggplot2::margin(t = 2, r = 2, b = 0.5, l = 0.5, unit = "mm"))
    patchwork::wrap_plots(list(summary_tagged(b$bar), heat), ncol = 1,
                          heights = c(row$bar_h, as.numeric(row$height) - row$bar_h))
  })
  if (length(cols) == 1L) {
    return(cols[[1]])
  }
  widths <- vapply(row$blocks, function(b) b$n + 9, numeric(1))
  patchwork::wrap_plots(cols, nrow = 1, widths = widths)
}

# Rows go onto pages in order; a new page starts when the next row no longer fits.
summary_paginate <- function(rows) {
  limit <- summary_content_height_mm()
  pages <- list()
  cur <- list()
  used <- 0
  for (row in rows) {
    h <- as.numeric(row$height)
    if (length(cur) && used + h > limit) {
      pages[[length(pages) + 1L]] <- list(rows = cur, height = used)
      cur <- list()
      used <- 0
    }
    cur[[length(cur) + 1L]] <- row
    used <- used + h
  }
  pages[[length(pages) + 1L]] <- list(rows = cur, height = used)
  pages
}

# Each row is drawn into its own viewport of exact height, stacked from the top
# of the content area; unused space stays blank at the bottom.
summary_draw_page <- function(page) {
  m <- summary_margin_mm()
  grid::grid.newpage()
  top <- summary_page_height_mm() - m
  for (row in page$rows) {
    h <- as.numeric(row$height)
    grid::pushViewport(grid::viewport(
      x = grid::unit(m, "mm"), y = grid::unit(top, "mm"),
      width = grid::unit(summary_content_width_mm(), "mm"), height = grid::unit(h, "mm"),
      just = c("left", "top")
    ))
    p <- summary_row_plot(row) +
      patchwork::plot_annotation(theme = ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0)))
    grid::grid.draw(patchwork::patchworkGrob(p))
    grid::popViewport()
    top <- top - h
  }
}

summary_save_page <- function(page, output_dir, stem, family = "Arial") {
  w <- summary_page_width_mm() / 25.4
  h <- summary_page_height_mm() / 25.4
  pdf_path <- file.path(output_dir, paste0(stem, ".pdf"))
  png_path <- file.path(output_dir, paste0(stem, ".png"))
  grDevices::cairo_pdf(pdf_path, width = w, height = h, family = family)
  tryCatch(summary_draw_page(page), finally = grDevices::dev.off())
  grDevices::png(png_path, width = summary_page_width_mm(), height = summary_page_height_mm(), units = "mm",
                 res = 300, type = "cairo", bg = "white", family = family)
  tryCatch(summary_draw_page(page), finally = grDevices::dev.off())
  # The thumbnail the app shows in its figure list (only inside a session's
  # results/plots), written here so the app does not have to scale images.
  thumb <- cpop_thumb_path(png_path)
  if (!is.null(thumb)) {
    dir.create(dirname(thumb), recursive = TRUE, showWarnings = FALSE)
    tw <- cpop_thumb_width_px()
    grDevices::png(thumb, width = tw, height = round(tw * summary_page_height_mm() / summary_page_width_mm()),
                   units = "px", res = tw / w, type = "cairo", bg = "white", family = family)
    tryCatch(summary_draw_page(page), finally = grDevices::dev.off())
  }
  list(pdf = pdf_path, png = png_path)
}

summary_write_legend <- function(path, fig, info) {
  lines <- c(
    "Summary figure (question 1: what variation is there; question 2: does it differ among genome features; question 3: where are the hotspots; question 4: where do they sit on the genome)",
    sprintf("Size: %s.", paste(sprintf("page %d %s x %s mm (A4 portrait, 3 mm margins; content height %s mm)",
                                       info$page, info$width_mm, info$height_mm, info$content_mm),
                               collapse = "; "))
  )
  for (i in seq_len(nrow(fig$legends))) {
    lines <- c(lines, sprintf("%s %s", fig$legends$panel[i], fig$legends$text[i]))
  }
  lines <- c(lines, "",
    "Draft legend generated from the module result tables; it names what is drawn and how, not results.",
    "Sources of every panel: summary_figure_sources.csv."
  )
  con <- file(path, open = "w", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  writeLines(lines, con)
  invisible(path)
}

summary_git_hash <- function() {
  desc <- tryCatch(utils::packageDescription("cpopvar"), error = function(e) NULL)
  sha <- if (is.list(desc)) desc$RemoteSha %||% desc$GithubSHA1 else NULL
  if (!is.null(sha) && nzchar(sha)) {
    return(substr(sha, 1L, 7L))
  }
  root <- tryCatch(find.package("cpopvar"), error = function(e) "")
  head <- file.path(root, ".git", "HEAD")
  if (!nzchar(root) || !file.exists(head)) {
    return(NA_character_)
  }
  ref <- trimws(readLines(head, n = 1L, warn = FALSE))
  if (!startsWith(ref, "ref:")) {
    return(substr(ref, 1L, 7L))
  }
  ref <- trimws(sub("^ref:", "", ref))
  loose <- file.path(root, ".git", ref)
  if (file.exists(loose)) {
    return(substr(trimws(readLines(loose, n = 1L, warn = FALSE)), 1L, 7L))
  }
  packed <- file.path(root, ".git", "packed-refs")
  if (file.exists(packed)) {
    pl <- readLines(packed, warn = FALSE)
    hit <- pl[endsWith(pl, paste0(" ", ref))]
    if (length(hit)) {
      return(substr(hit[1], 1L, 7L))
    }
  }
  NA_character_
}

summary_write_config <- function(path, src, ctx, info, config) {
  jobs <- lapply(c("preprocessing", "P02", "M01", "M02", "M03", "M04", "M05"), function(k) {
    j <- src[[k]]
    if (is.null(j)) {
      return(list(source = k, job = "not provided"))
    }
    list(source = k, job = j$id, path = j$dir, layout = if (isTRUE(j$ui)) "app job" else "command-line session",
         status = if (isTRUE(j$ui)) j$status else NULL)
  })
  fps <- unique(stats::na.omit(vapply(src$jobs, function(j) j$fingerprint %||% NA_character_, character(1))))
  ver <- tryCatch(as.character(utils::packageVersion("cpopvar")), error = function(e) NA_character_)
  out <- list(
    generated = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    function_call = "build_summary_figures",
    sources = jobs,
    pre_fingerprint = if (length(fps)) as.list(fps) else "not recorded (command-line session)",
    parameters = list(
      m02_single = as.list(ctx$m02$single),
      m02_dual = if (length(ctx$m02$dual)) paste(ctx$m02$dual, collapse = " x ") else "none",
      m02_alpha = ctx$m02$alpha,
      highlight_loci = as.list(ctx$highlight),
      max_loci = ctx$max_loci,
      palette = ctx$st$palette,
      page_width_mm = summary_page_width_mm(),
      page_height_mm = summary_page_height_mm(),
      margin_mm = summary_margin_mm(),
      font_family = ctx$family,
      font_pt = list(panel_letter = summary_tag_pt(), axis_title = summary_title_pt(),
                     other_text = summary_font_pt())
    ),
    species_order = as.list(ctx$sp$species),
    species_labels = as.list(ctx$sp$labels),
    pages = lapply(seq_len(nrow(info)), function(i) {
      list(figure = info$figure[i], page = info$page[i], pdf = basename(info$pdf[i]),
           png = basename(info$png[i]), width_mm = info$width_mm[i], height_mm = info$height_mm[i],
           content_height_mm = info$content_mm[i])
    }),
    package_version = ver,
    git_short_hash = summary_git_hash()
  )
  yaml::write_yaml(out, path)
  invisible(path)
}
