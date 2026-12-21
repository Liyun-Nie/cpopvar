ui_as_item_list <- function(x) {
  if (is.null(x) || length(x) == 0L) {
    return(list())
  }
  if (is.list(x) && !is.null(x$id) && is.null(x[[1]]$id)) {
    return(list(x))
  }
  if (is.list(x) && !is.null(x$file) && is.null(x[[1]]$file)) {
    return(list(x))
  }
  if (is.list(x) && !is.null(x$label) && is.null(x[[1]]$label)) {
    return(list(x))
  }
  if (is.list(x) && !is.null(x$rule) && is.null(x[[1]]$rule)) {
    return(list(x))
  }
  x
}

#' Catalog result-table list on a figure slot (new name, with R5b fallback)
#' @param it Catalog item (a list).
ui_catalog_result_tables <- function(it) {
  ui_as_item_list(it$result_tables %||% it$figure_tables)
}

ui_catalog_data_tables <- function(it) {
  as.character(unlist(it$data_tables %||% character()))
}

ui_catalog_run_details <- function(it) {
  ui_as_item_list(it$run_details)
}

ui_values_equal <- function(col, want) {
  if (is.logical(want) && length(want) == 1L) {
    if (is.logical(col)) {
      return(col == want & !is.na(col))
    }
    return(tolower(as.character(col)) %in% if (isTRUE(want)) c("true", "1") else c("false", "0"))
  }
  as.character(col) == as.character(want)[1]
}

ui_table_filter_mask <- function(df, filt) {
  n <- nrow(df)
  if (is.null(filt) || !length(filt) || !is.list(filt)) {
    return(rep(TRUE, n))
  }
  if (!is.null(filt$any_true)) {
    cols <- intersect(as.character(unlist(filt$any_true)), names(df))
    if (length(cols) == 0L) {
      return(rep(FALSE, n))
    }
    m <- rep(FALSE, n)
    for (cn in cols) {
      x <- df[[cn]]
      hit <- if (is.logical(x)) {
        x %in% TRUE
      } else {
        tolower(as.character(x)) %in% c("true", "1")
      }
      m <- m | hit
    }
    return(m)
  }
  pairs <- filt
  nms <- names(pairs)
  if (!is.null(nms) && all(nms %in% c("column", "value")) &&
      !is.null(filt$column) && !is.null(filt$value)) {
    pairs <- stats::setNames(list(filt$value), as.character(filt$column)[1])
    nms <- names(pairs)
  }
  nms <- setdiff(nms, c("any_true", "column", "value"))
  nms <- nms[nzchar(nms)]
  mask <- rep(TRUE, n)
  for (nm in nms) {
    if (!nm %in% names(df)) {
      return(rep(FALSE, n))
    }
    mask <- mask & ui_values_equal(df[[nm]], pairs[[nm]])
  }
  mask
}

ui_config_param_candidates <- function(config, path) {
  raw <- as.character(unlist(path))
  raw <- raw[nzchar(raw)]
  extra <- raw
  tasks <- names(config$analysis_tasks %||% list())
  for (p in raw) {
    extra <- c(extra, paste0("parameters.", p), paste0("hotspot_parameters.", p))
    for (tn in tasks) {
      extra <- c(
        extra,
        sprintf("analysis_tasks.%s.parameters.%s", tn, p),
        sprintf("analysis_tasks.%s.parameters.hotspot_parameters.%s", tn, p)
      )
    }
  }
  unique(extra)
}

ui_config_param_value <- function(config, path) {
  for (p in ui_config_param_candidates(config, path)) {
    v <- ui_config_pluck(config, p)
    if (is.null(v)) {
      next
    }
    if (is.list(v) && !is.data.frame(v)) {
      if (length(v) == 0L) {
        next
      }
      if (!is.null(names(v)) && any(nzchar(names(v)))) {
        next
      }
      v <- unlist(v, use.names = FALSE)
    }
    if (length(v) >= 1L && !is.list(v)) {
      return(v)
    }
  }
  NULL
}

ui_top_n_count_spec <- function(spec) {
  if (is.null(spec) || !is.list(spec)) {
    return(NULL)
  }
  n <- spec$n
  if (is.null(n)) {
    n <- spec[["FALSE"]] %||% spec[["TRUE"]]
  }
  n
}

ui_table_top_n_rows <- function(df, spec, config = NULL) {
  if (is.null(spec) || !is.list(spec) || is.null(spec$by)) {
    return(df[FALSE, , drop = FALSE])
  }
  by <- as.character(unlist(spec$by, use.names = FALSE))
  by <- by[nzchar(by)]
  n <- ui_top_n_count_spec(spec)
  if (is.list(n) && !is.null(n$param)) {
    n <- ui_config_param_value(config, n$param)
  }
  n <- suppressWarnings(as.integer(n)[1])
  dec <- spec$decreasing
  if (is.null(dec)) {
    dec <- TRUE
  }
  dec <- as.logical(unlist(dec, use.names = FALSE))
  if (length(dec) == 1L && length(by) > 1L) {
    dec <- rep(dec, length(by))
  }
  if (length(dec) < length(by)) {
    dec <- c(dec, rep(FALSE, length(by) - length(dec)))
  }
  if (length(by) == 0L || !all(by %in% names(df)) || !is.finite(n) || n < 1L) {
    return(df[FALSE, , drop = FALSE])
  }
  keys <- lapply(seq_along(by), function(i) {
    x <- df[[by[[i]]]]
    if (isTRUE(dec[[i]])) {
      if (is.numeric(x) || is.integer(x)) {
        return(-x)
      }
      return(-xtfrm(x))
    }
    x
  })
  ord <- do.call(order, c(keys, list(na.last = TRUE)))
  df[ord[seq_len(min(n, length(ord)))], , drop = FALSE]
}

ui_apply_result_table_subset <- function(df, spec, config = NULL) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return(df)
  }
  has_f <- !is.null(spec$filter)
  has_t <- !is.null(spec$top_n)
  if (!has_f && !has_t) {
    return(df)
  }
  df$.__row <- seq_len(nrow(df))
  picked <- integer()
  if (has_f) {
    picked <- c(picked, df$.__row[ui_table_filter_mask(df, spec$filter)])
  }
  if (has_t) {
    top <- ui_table_top_n_rows(df, spec$top_n, config)
    if (nrow(top) > 0L) {
      picked <- c(picked, top$.__row)
    }
  }
  picked <- unique(picked)
  out <- df[df$.__row %in% picked, , drop = FALSE]
  out$.__row <- NULL
  out
}

ui_session_config_safe <- function(session_dir) {
  tryCatch(ui_session_config(session_dir), error = function(e) list())
}

ui_module_csv_stems <- function(session_dir, module) {
  arts <- tryCatch(ui_list_module_artifacts(session_dir, module), error = function(e) NULL)
  stems <- character()
  if (!is.null(arts) && nrow(arts) > 0L) {
    csv <- arts[arts$kind == "csv", , drop = FALSE]
    if (nrow(csv) > 0L) {
      stems <- ui_catalog_stem(csv$name)
    }
  }
  extra <- list.files(file.path(session_dir, "results"), pattern = "\\.csv$", recursive = TRUE, full.names = FALSE)
  extra <- extra[!grepl("processed_data", extra, ignore.case = TRUE)]
  prefix <- ui_catalog_module_prefix(module)
  bn <- basename(extra)
  if (nzchar(prefix)) {
    bn <- bn[startsWith(bn, prefix)]
  }
  unique(c(as.character(stems), vapply(bn, ui_catalog_stem, character(1), USE.NAMES = FALSE)))
}

#' Module-wide Table 1..N index for existing CSVs (catalog order, then Other)
#' @param module Module id or alias, for example `"M03_hotspot"`.
#' @param session_dir Path to one session directory.
ui_module_table_index <- function(module, session_dir) {
  present <- ui_module_csv_stems(session_dir, module)
  referenced <- ui_catalog_referenced_table_stems(module)
  cat_tabs <- ui_catalog_flatten(module, "tables")
  registered <- if (length(cat_tabs)) {
    unique(vapply(cat_tabs, function(it) ui_catalog_stem(it$file), character(1)))
  } else {
    character()
  }
  if (length(referenced) == 0L) {
    referenced <- registered
  }
  ordered <- registered[registered %in% present & registered %in% referenced]
  extra <- setdiff(referenced[referenced %in% present], ordered)
  stems <- c(ordered, extra)
  if (length(stems) == 0L) {
    return(integer())
  }
  stats::setNames(seq_along(stems), stems)
}

ui_table_number <- function(module, session_dir, stem) {
  idx <- ui_module_table_index(module, session_dir)
  st <- ui_catalog_stem(stem)
  if (!st %in% names(idx)) {
    return(NA_integer_)
  }
  unname(idx[[st]])
}

ui_table_display_label <- function(module, session_dir, stem, title = NULL) {
  n <- ui_table_number(module, session_dir, stem)
  if (is.na(n)) {
    return("")
  }
  ttl <- ui_catalog_opt_chr(title)
  if (!nzchar(ttl)) {
    return(sprintf("Table %s", n))
  }
  sprintf("Table %s. %s", n, ttl)
}

ui_table_ref_with_stem <- function(module, session_dir, stem) {
  n <- ui_table_number(module, session_dir, stem)
  if (is.na(n)) {
    return("")
  }
  sprintf("Table %s (%s)", n, ui_catalog_stem(stem))
}

ui_read_session_table <- function(session_dir, stem) {
  path <- ui_m02_find_csv(session_dir, ui_catalog_stem(stem))
  if (!nzchar(path) || !file.exists(path)) {
    return(NULL)
  }
  tryCatch(
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )
}

ui_run_detail_format <- function(value, fmt = NULL) {
  if (is.null(value) || length(value) == 0L) {
    return("")
  }
  if (length(value) > 1L) {
    parts <- vapply(seq_along(value), function(i) ui_run_detail_format(value[[i]], fmt), character(1))
    parts <- parts[nzchar(parts)]
    return(paste(parts, collapse = ", "))
  }
  v <- value[[1]]
  if (is.null(v) || (length(v) == 1L && is.na(v))) {
    return("")
  }
  if (isTRUE(v) || identical(v, FALSE)) {
    return(tolower(as.character(v)))
  }
  fmt <- as.character(fmt %||% "")[1]
  if (identical(fmt, "plain")) {
    if (is.numeric(v) && length(v) == 1L) {
      if (abs(v - round(v)) < 1e-8) {
        return(format(as.integer(round(v)), scientific = FALSE, big.mark = ""))
      }
      return(format(v, scientific = FALSE, trim = TRUE, big.mark = ""))
    }
    return(paste(as.character(v), collapse = ", "))
  }
  if (identical(fmt, "percent_from_quantile")) {
    q <- suppressWarnings(as.numeric(v)[1])
    if (is.finite(q)) {
      return(sprintf("%s%%", format(round((1 - q) * 100), trim = TRUE)))
    }
  }
  if (is.numeric(v) && length(v) == 1L) {
    if (abs(v - round(v)) < 1e-8) {
      return(format(as.integer(round(v)), scientific = FALSE, big.mark = ","))
    }
    return(format(v, scientific = FALSE, trim = TRUE))
  }
  paste(as.character(v), collapse = ", ")
}

ui_run_detail_line <- function(item, session_dir, config) {
  label <- ui_catalog_opt_chr(item$label)
  rule <- as.character(item$rule %||% "")[1]
  if (!nzchar(label) || !nzchar(rule)) {
    return(NULL)
  }
  skip <- function(why) {
    invisible(why)
    return(NULL)
  }
  if (identical(rule, "param")) {
    paths <- item$path %||% item$paths
    val <- ui_config_param_value(config, paths)
    txt <- ui_run_detail_format(val, item$format)
    if (!nzchar(txt)) {
      return(skip(paste(as.character(unlist(paths)), collapse = ",")))
    }
    return(sprintf("%s: %s", label, txt))
  }
  if (identical(rule, "n_distinct") || identical(rule, "n_rows")) {
    stem <- as.character(item$table %||% "")[1]
    df <- ui_read_session_table(session_dir, stem)
    if (is.null(df)) {
      return(skip(paste("missing table", stem)))
    }
    if (!is.null(item$filter)) {
      df <- df[ui_table_filter_mask(df, item$filter), , drop = FALSE]
    }
    if (identical(rule, "n_rows")) {
      return(sprintf("%s: %s", label, format(nrow(df), scientific = FALSE, big.mark = ",")))
    }
    col <- as.character(item$column %||% "")[1]
    if (!nzchar(col) || !col %in% names(df)) {
      return(skip(paste("missing column", col)))
    }
    n <- length(unique(df[[col]][!is.na(df[[col]]) & nzchar(as.character(df[[col]]))]))
    return(sprintf("%s: %s", label, format(n, scientific = FALSE, big.mark = ",")))
  }
  if (identical(rule, "file_text")) {
    stem <- as.character(item$table %||% "")[1]
    hits <- list.files(
      file.path(session_dir, "results"),
      pattern = paste0("^", stem, "\\.(txt|md)$"),
      recursive = TRUE,
      full.names = TRUE
    )
    if (!length(hits) || !file.exists(hits[[1]])) {
      return(skip(paste("missing text", stem)))
    }
    lines <- readLines(hits[[1]], warn = FALSE)
    lines <- lines[nzchar(trimws(lines))]
    if (!length(lines)) {
      return(skip("empty text"))
    }
    return(sprintf("%s: %s", label, paste(lines, collapse = " ")))
  }
  if (identical(rule, "species_key")) {
    map_hits <- list.files(
      file.path(session_dir, "results"),
      pattern = "species_chromosome_mapping\\.txt$",
      recursive = TRUE,
      full.names = TRUE
    )
    if (length(map_hits)) {
      mp <- utils::read.delim(map_hits[[1]], stringsAsFactors = FALSE, check.names = FALSE)
      if (all(c("Chr", "Species_Name") %in% names(mp))) {
        ord <- suppressWarnings(order(as.numeric(mp$Chr), mp$Chr))
        mp <- mp[ord, , drop = FALSE]
        lab <- if ("Short_label" %in% names(mp)) mp$Short_label else mp$Chr
        key <- paste(sprintf("%s = %s", lab, mp$Species_Name), collapse = "; ")
        return(sprintf("%s: %s", label, key))
      }
    }
    stem <- as.character(item$table %||% "")[1]
    col <- as.character(item$column %||% "species")[1]
    df <- ui_read_session_table(session_dir, stem)
    if (is.null(df) || !col %in% names(df)) {
      return(skip(paste("missing table/column", stem, col)))
    }
    sp <- unique(as.character(df[[col]]))
    sp <- sp[!is.na(sp) & nzchar(sp)]
    if (length(sp) == 0L) {
      return(skip("no species"))
    }
    key <- paste(sprintf("%s = %s", seq_along(sp), sp), collapse = "; ")
    return(sprintf("%s: %s", label, key))
  }
  skip(paste("unknown rule", rule))
}

ui_run_details_text <- function(spec, session_dir, config = NULL) {
  items <- ui_as_item_list(spec)
  if (length(items) == 0L) {
    return(character())
  }
  if (is.null(config)) {
    config <- ui_session_config_safe(session_dir)
  }
  lines <- unlist(lapply(items, function(it) {
    tryCatch(ui_run_detail_line(it, session_dir, config), error = function(e) {
      warning(sprintf("run_details skipped: %s", conditionMessage(e)), call. = FALSE)
      NULL
    })
  }))
  as.character(lines)
}

ui_m02_posthoc_method_sentence <- function(posthoc, dual = FALSE) {
  if (is.null(posthoc) || !is.data.frame(posthoc) || nrow(posthoc) == 0L) {
    return(NULL)
  }
  methods <- unique(stats::na.omit(as.character(posthoc$method)))
  methods <- methods[nzchar(methods)]
  if (!length(methods)) {
    return(NULL)
  }
  is_dunn <- any(grepl("dunn", methods, ignore.case = TRUE))
  is_tukey <- any(grepl("tukey", methods, ignore.case = TRUE))
  if (isTRUE(dual)) {
    if (is_dunn && !is_tukey) {
      return("Post-hoc: Dunn's test, BH-adjusted across all pairs in this figure.")
    }
    if (is_tukey && !is_dunn) {
      return("Post-hoc: Tukey HSD, BH-adjusted across all pairs in this figure.")
    }
    return(sprintf(
      "Post-hoc: %s, BH-adjusted across all pairs in this figure.",
      paste(methods, collapse = " / ")
    ))
  }
  if (is_dunn && !is_tukey) {
    return("Post-hoc: Dunn's test, BH-adjusted within this factor.")
  }
  if (is_tukey && !is_dunn) {
    return("Post-hoc: Tukey HSD.")
  }
  sprintf("Post-hoc: %s.", paste(methods, collapse = " / "))
}

ui_m02_legend_from_tables <- function(tests, posthoc, dual) {
  sig_line <- "Sig.: * p (adj.) < 0.05, ** < 0.01, *** < 0.001."
  if (isTRUE(dual)) {
    sig_line <- "Sig.: * p (BH) < 0.05, ** < 0.01, *** < 0.001."
  }
  if (isTRUE(dual)) {
    tm <- unique(stats::na.omit(as.character(tests$test_method)))
    tm <- tm[nzchar(tm)]
    test <- if (length(tm)) paste(tm, collapse = " / ") else "NA"
    bits <- c(
      "Boxes show the median and interquartile range; colour = secondary factor level.",
      "Primary factor compared within each level of the secondary factor; interaction is not tested.",
      sprintf("Overall test per level: %s, BH-adjusted across levels in this figure.", test)
    )
    ng <- if (!is.null(tests) && "n_groups" %in% names(tests)) {
      suppressWarnings(as.numeric(tests$n_groups))
    } else {
      NA_real_
    }
    two <- !is.na(ng) & ng == 2
    more <- !is.na(ng) & ng > 2
    if (any(two) && !any(more)) {
      return(paste(c(bits, "Two levels; no post-hoc comparison."), collapse = " "))
    }
    ph_df <- posthoc
    if (any(two) && !is.null(tests) && "secondary_level" %in% names(tests) &&
        !is.null(posthoc) && is.data.frame(posthoc) && "fixed_level" %in% names(posthoc)) {
      hide <- unique(as.character(tests$secondary_level[two]))
      hide <- hide[!is.na(hide) & nzchar(hide)]
      if (length(hide)) {
        ph_df <- posthoc[!as.character(posthoc$fixed_level) %in% hide, , drop = FALSE]
      }
    }
    if (any(two) && any(more)) {
      bits <- c(bits, "Two levels; no post-hoc comparison.")
    }
    ph <- ui_m02_posthoc_method_sentence(ph_df, dual = TRUE)
    if (!is.null(ph)) {
      bits <- c(
        bits, ph,
        "Brackets mark only pairs that differ significantly within one level of the secondary factor; bracket colour = that level.",
        sig_line
      )
    }
    return(paste(bits, collapse = " "))
  }
  method <- if (!is.null(tests) && nrow(tests) > 0L && "test_method" %in% names(tests)) {
    as.character(tests$test_method[[1]])
  } else {
    "NA"
  }
  n_groups <- if (!is.null(tests) && "n_groups" %in% names(tests)) {
    suppressWarnings(as.numeric(tests$n_groups[[1]]))
  } else {
    NA_real_
  }
  overall_sig <- if (!is.null(tests) && "significant" %in% names(tests)) {
    isTRUE(tests$significant[[1]]) || identical(as.character(tests$significant[[1]]), "TRUE")
  } else {
    FALSE
  }
  bits <- c(
    "Boxes show the median and interquartile range.",
    sprintf("Overall test: %s.", method)
  )
  if (isTRUE(n_groups == 2)) {
    return(paste(c(bits, "Two levels; no post-hoc comparison."), collapse = " "))
  }
  if (!isTRUE(overall_sig)) {
    return(paste(c(bits, "Overall test not significant; no post-hoc comparison."), collapse = " "))
  }
  ph <- ui_m02_posthoc_method_sentence(posthoc, dual = FALSE)
  if (!is.null(ph)) {
    bits <- c(bits, ph, sig_line)
  }
  paste(bits, collapse = " ")
}

#' Drop post-hoc UI groups whose primary factor has only two levels
#'
#' CSV pairwise rows are unchanged; this only hides the on-screen table.
#'
#' @keywords internal
ui_m02_drop_two_level_posthoc_groups <- function(groups, tests) {
  if (is.null(groups) || !length(groups)) {
    return(groups)
  }
  if (is.null(tests) || !is.data.frame(tests) || !"n_groups" %in% names(tests)) {
    return(groups)
  }
  ng <- suppressWarnings(as.numeric(tests$n_groups))
  two <- !is.na(ng) & ng == 2
  more <- !is.na(ng) & ng > 2
  if (!any(two)) {
    return(groups)
  }
  if (!any(more)) {
    return(list())
  }
  hide <- character()
  if ("secondary_level" %in% names(tests)) {
    hide <- unique(as.character(tests$secondary_level[two]))
    hide <- hide[!is.na(hide) & nzchar(hide)]
  }
  Filter(function(g) {
    fl <- NA_character_
    if (!is.null(g$rows) && is.data.frame(g$rows) && nrow(g$rows) > 0L &&
        "fixed_level" %in% names(g$rows)) {
      fl <- as.character(g$rows$fixed_level[[1]])[1]
    }
    is.na(fl) || !nzchar(fl) || !fl %in% hide
  }, groups)
}

ui_legend_note_text <- function(module, session_dir, plot_name = NULL) {
  if (identical(ui_canonical_module(module), "reporting")) {
    # The summary job's draft legend, one line per panel.
    p <- file.path(session_dir, "results", "plots", "summary_report", "summary_figure_legend.txt")
    if (!file.exists(p)) {
      return("")
    }
    return(paste(readLines(p, warn = FALSE, encoding = "UTF-8"), collapse = "\n"))
  }
  cat <- ui_load_figure_catalog()
  key <- ui_catalog_module_key(module)
  tpl <- as.character(cat[[key]]$legend_note %||% cat[[key]]$test_caveat %||% "")[1]
  n_obs <- "NA"
  n_species <- "NA"
  tabs <- tryCatch(ui_m02_read_test_tables(session_dir), error = function(e) NULL)
  rows <- if (!is.null(tabs) && is.data.frame(tabs$tests)) tabs$tests else NULL
  posthoc <- if (!is.null(tabs) && is.data.frame(tabs$posthoc)) tabs$posthoc else NULL
  if (!is.null(rows) && nrow(rows) > 0L && !is.null(plot_name)) {
    aid <- ui_m02_analysis_id_from_plot(plot_name)
    png <- paste0(ui_catalog_stem(plot_name), ".png")
    hit <- rows[as.character(rows$analysis_id) == aid | as.character(rows$plot_file) == png, , drop = FALSE]
    if (nrow(hit) > 0L) {
      rows <- hit
    }
    if (!is.null(posthoc) && nrow(posthoc) > 0L && "analysis_id" %in% names(posthoc)) {
      ph <- posthoc[as.character(posthoc$analysis_id) == aid, , drop = FALSE]
      if (nrow(ph) > 0L) posthoc <- ph
    }
  }
  if (!is.null(rows) && nrow(rows) > 0L) {
    if ("n_obs" %in% names(rows)) n_obs <- as.character(rows$n_obs[[1]])
    if ("n_species" %in% names(rows)) n_species <- as.character(rows$n_species[[1]])
  }
  if (nzchar(tpl)) {
    tpl <- gsub("{n_species}", n_species, gsub("{n_obs}", n_obs, tpl, fixed = TRUE), fixed = TRUE)
  }
  extra <- ""
  if (!is.null(plot_name) && grepl("_single_|_dual_", plot_name) &&
      identical(ui_canonical_module(module), "M02_comparative")) {
    extra <- ui_m02_legend_from_tables(rows, posthoc, grepl("_dual_", plot_name))
  }
  trimws(paste(tpl, extra))
}

ui_data_table_links <- function(stems, module, session_dir) {
  stems <- as.character(unlist(stems %||% character()))
  out <- list()
  for (st in stems) {
    n <- ui_table_number(module, session_dir, st)
    if (is.na(n)) {
      next
    }
    out[[length(out) + 1L]] <- list(stem = ui_catalog_stem(st), n = n, label = sprintf("Table %s", n))
  }
  out
}

ui_build_figure_legends <- function(module, session_dir) {
  copies <- tryCatch({
    arts <- ui_list_module_artifacts(session_dir, module)
    pngs <- arts[arts$kind == "png", , drop = FALSE]
    lapply(seq_len(nrow(pngs)), function(i) {
      list(name = pngs$name[[i]], display = pngs$path[[i]], kind = "png")
    })
  }, error = function(e) list())
  copies <- ui_catalog_order_copies(module, copies)
  groups <- ui_catalog_view_groups(module, copies)
  cfg <- ui_session_config_safe(session_dir)
  rows <- list()
  for (g in groups) {
    for (v in g$views) {
      if (isTRUE(v$missing)) {
        next
      }
      rd <- ui_run_details_text(g$run_details %||% list(), session_dir, cfg)
      rts <- ui_catalog_result_tables(g)
      dts <- ui_catalog_data_tables(g)
      rt_lab <- vapply(rts, function(sp) {
        ui_table_ref_with_stem(module, session_dir, sp$file)
      }, character(1))
      rt_lab <- rt_lab[nzchar(rt_lab)]
      dt_lab <- vapply(dts, function(st) ui_table_ref_with_stem(module, session_dir, st), character(1))
      dt_lab <- dt_lab[nzchar(dt_lab)]
      note <- ui_legend_note_text(module, session_dir, v$file %||% v$copy$name)
      cap <- ui_catalog_opt_chr(v$caption)
      if (nzchar(note)) {
        cap <- paste(note, cap, sep = " ")
      }
      rows[[length(rows) + 1L]] <- data.frame(
        module = ui_canonical_module(module),
        figure_number = v$display_code %||% g$display_code,
        code = as.character(v$code %||% g$core_code)[1],
        file = ui_catalog_stem(v$file %||% v$copy$name %||% ""),
        view_label = ui_catalog_opt_chr(v$view_label),
        caption = cap,
        run_details = paste(rd, collapse = " | "),
        result_tables = paste(rt_lab, collapse = "; "),
        data_tables = paste(dt_lab, collapse = "; "),
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) == 0L) {
    return(data.frame(
      module = character(), figure_number = character(), code = character(),
      file = character(), view_label = character(), caption = character(),
      run_details = character(), result_tables = character(), data_tables = character(),
      stringsAsFactors = FALSE
    ))
  }
  do.call(rbind, rows)
}

ui_m02_standard_caveat <- function() {
  "Standard test: each data point is the variant frequency of one species \u00d7 gene/region record within a factor level (n = {n_obs} records from {n_species} species). No phylogenetic correction is applied. Brackets join significantly different pairs (adjusted p)."
}
