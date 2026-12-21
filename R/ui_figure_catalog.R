ui_figure_catalog_path <- function() {
  p <- system.file("config", "ui_figure_catalog.yml", package = "cpopvar")
  if (!nzchar(p) || !file.exists(p)) {
    p <- file.path("inst", "config", "ui_figure_catalog.yml")
  }
  p
}

ui_figure_catalog_cache <- new.env(parent = emptyenv())

# The catalog is read many times per page (once per figure file); parse the
# YAML once and again only when the file changes.
ui_load_figure_catalog <- function() {
  path <- ui_figure_catalog_path()
  if (!file.exists(path)) {
    return(list())
  }
  info <- file.info(path)
  stamp <- paste(normalizePath(path, winslash = "/", mustWork = FALSE), info$mtime, info$size)
  if (!identical(ui_figure_catalog_cache$stamp, stamp)) {
    ui_figure_catalog_cache$value <- yaml::read_yaml(path)
    ui_figure_catalog_cache$stamp <- stamp
  }
  ui_figure_catalog_cache$value
}

ui_catalog_stem <- function(name) {
  tools::file_path_sans_ext(basename(as.character(name)[1]))
}

ui_catalog_module_key <- function(module) {
  ui_canonical_module(module)
}

ui_catalog_module_prefix <- function(module) {
  switch(
    ui_canonical_module(module),
    M01_distribution = "M01_",
    M02_comparative = "M02_",
    M03_hotspot = "M03_",
    M04_igs_hotspot = "M04_",
    M05_hotspot_ideogram = "M05_",
    reporting = "summary_figure",
    ""
  )
}

ui_catalog_keep_figure_file <- function(module, name) {
  stem <- ui_catalog_stem(name)
  prefix <- ui_catalog_module_prefix(module)
  if (identical(ui_canonical_module(module), "M02_comparative") &&
      grepl("composite", stem, ignore.case = TRUE)) {
    return(FALSE)
  }
  items <- ui_catalog_flatten(module, "figures")
  registered <- any(vapply(items, function(it) {
    identical(ui_catalog_stem(it$file), stem)
  }, logical(1)))
  if (isTRUE(registered)) {
    return(TRUE)
  }
  if (identical(ui_canonical_module(module), "M02_comparative")) {
    return(any(startsWith(stem, c("M02_comparative_plot_single_", "M02_comparative_plot_dual_"))))
  }
  nzchar(prefix) && startsWith(stem, prefix)
}

ui_m02_factor_label <- function(name) {
  nm <- gsub("_", " ", as.character(name)[1])
  if (!nzchar(nm) || is.na(nm)) {
    return("")
  }
  paste0(toupper(substring(nm, 1L, 1L)), substring(nm, 2L))
}

ui_m02_split_dual_rest <- function(rest) {
  bits <- strsplit(as.character(rest)[1], "_", fixed = TRUE)[[1]]
  bits <- bits[nzchar(bits)]
  if (length(bits) < 2L) {
    return(character())
  }
  best <- c(bits[[1]], paste(bits[-1], collapse = "_"))
  best_score <- min(nchar(best[[1]]), nchar(best[[2]]))
  if (length(bits) >= 3L) {
    for (i in seq_len(length(bits) - 1L)) {
      left <- paste(bits[seq_len(i)], collapse = "_")
      right <- paste(bits[(i + 1L):length(bits)], collapse = "_")
      score <- min(nchar(left), nchar(right))
      if (score > best_score) {
        best_score <- score
        best <- c(left, right)
      }
    }
  }
  best
}

ui_m02_figure_title <- function(stem) {
  stem <- ui_catalog_stem(stem)
  if (startsWith(stem, "M02_comparative_plot_single_")) {
    return(ui_m02_factor_label(sub("^M02_comparative_plot_single_", "", stem)))
  }
  if (startsWith(stem, "M02_comparative_plot_dual_")) {
    parts <- ui_m02_split_dual_rest(sub("^M02_comparative_plot_dual_", "", stem))
    if (length(parts) == 2L) {
      return(paste(ui_m02_factor_label(parts[[1]]), ui_m02_factor_label(parts[[2]]), sep = " \u00d7 "))
    }
  }
  gsub("_", " ", sub("^[A-Z0-9]+_", "", stem))
}

ui_catalog_flatten <- function(module, kind = c("figures", "tables")) {
  kind <- match.arg(kind)
  cat <- ui_load_figure_catalog()
  mod <- cat[[ui_catalog_module_key(module)]]
  if (is.null(mod) || is.null(mod$sections)) {
    return(list())
  }
  out <- list()
  for (sec in mod$sections) {
    items <- sec[[kind]] %||% list()
    if (is.null(names(items)) && length(items) > 0L && is.list(items[[1]])) {
      # already a list of entries
    } else if (is.list(items) && !is.null(items$file)) {
      items <- list(items)
    }
    for (it in items) {
      if (is.null(it$file)) next
      it$section_id <- sec$id %||% "other"
      it$section_title <- sec$title %||% "Other"
      it$section_question <- ui_catalog_opt_chr(sec$question)
      out[[length(out) + 1L]] <- it
    }
  }
  out
}

ui_catalog_prefixes <- function(module) {
  cat <- ui_load_figure_catalog()
  mod <- cat[[ui_catalog_module_key(module)]]
  if (is.null(mod) || is.null(mod$sections)) {
    return(list())
  }
  lapply(mod$sections, function(sec) {
    list(id = sec$id %||% "other", title = sec$title %||% "Other",
         prefixes = as.character(sec$prefixes %||% character()))
  })
}

ui_catalog_match_one <- function(module, filename, kind = c("figures", "tables")) {
  kind <- match.arg(kind)
  stem <- ui_catalog_stem(filename)
  items <- ui_catalog_flatten(module, kind)
  for (it in items) {
    if (identical(ui_catalog_stem(it$file), stem)) {
      return(it)
    }
  }
  for (sec in ui_catalog_prefixes(module)) {
    if (length(sec$prefixes) == 0L) next
    if (any(startsWith(stem, sec$prefixes))) {
      title <- if (identical(ui_canonical_module(module), "M02_comparative")) {
        ui_m02_figure_title(stem)
      } else {
        gsub("_", " ", sub("^[A-Z0-9]+_", "", stem))
      }
      return(list(
        file = stem,
        code = NULL,
        title = title,
        caption = "",
        section_id = sec$id,
        section_title = sec$title,
        core = FALSE,
        alt_of = NULL,
        view_label = "",
        hint = ""
      ))
    }
  }
  list(
    file = stem,
    code = NULL,
    title = stem,
    caption = "",
    section_id = "other",
    section_title = "Other",
    core = FALSE,
    alt_of = NULL,
    view_label = "",
    hint = ""
  )
}

ui_catalog_opt_chr <- function(x) {
  v <- as.character(x %||% "")[1]
  if (length(v) == 0L || is.na(v)) "" else v
}

ui_catalog_alt_of <- function(it) {
  a <- ui_catalog_opt_chr(it$alt_of)
  if (!nzchar(a)) NULL else a
}

ui_catalog_assign_codes <- function(rows) {
  if (length(rows) == 0L) {
    return(rows)
  }
  counters <- list()
  for (i in seq_along(rows)) {
    if (!is.null(rows[[i]]$code) && nzchar(as.character(rows[[i]]$code)[1])) {
      next
    }
    sid <- rows[[i]]$section_id %||% "other"
    n <- (counters[[sid]] %||% 0L) + 1L
    counters[[sid]] <- n
    prefix <- if (identical(sid, "other")) "O" else toupper(substr(sid, 1, 1))
    rows[[i]]$code <- paste0(prefix, n)
  }
  rows
}

ui_catalog_prefer_png_preview <- function(copies) {
  if (length(copies) <= 1L) {
    return(copies)
  }
  stems <- vapply(copies, function(x) ui_catalog_stem(x$name), character(1))
  rank <- vapply(copies, function(x) {
    nm <- tolower(as.character(x$name)[1])
    if (endsWith(nm, ".png")) 1L else if (endsWith(nm, ".pdf")) 2L else if (endsWith(nm, ".svg")) 3L else 9L
  }, integer(1))
  ord <- order(stems, rank, seq_along(copies))
  copies <- copies[ord]
  stems <- stems[ord]
  copies[!duplicated(stems)]
}

ui_catalog_order_copies <- function(module, copies) {
  if (length(copies) == 0L) {
    return(list())
  }
  copies <- Filter(function(x) ui_catalog_keep_figure_file(module, x$name), copies)
  copies <- ui_catalog_prefer_png_preview(copies)
  if (length(copies) == 0L) {
    return(list())
  }
  annotated <- lapply(seq_along(copies), function(i) {
    meta <- ui_catalog_match_one(module, copies[[i]]$name, kind = "figures")
    copies[[i]]$code <- meta$code
    copies[[i]]$title <- meta$title %||% tools::file_path_sans_ext(copies[[i]]$name)
    copies[[i]]$caption <- meta$caption %||% ""
    copies[[i]]$section_id <- meta$section_id
    copies[[i]]$section_title <- meta$section_title
    copies[[i]]$core <- isTRUE(meta$core)
    copies[[i]]$alt_of <- ui_catalog_alt_of(meta)
    copies[[i]]$view_label <- ui_catalog_opt_chr(meta$view_label)
    copies[[i]]$hint <- ui_catalog_opt_chr(meta$hint)
    copies[[i]]
  })
  annotated <- ui_catalog_assign_codes(annotated)
  cat <- ui_load_figure_catalog()
  mod <- cat[[ui_catalog_module_key(module)]]
  sec_ids <- if (is.null(mod$sections)) character() else vapply(mod$sections, function(s) s$id %||% "", character(1))
  sec_ids <- c(sec_ids, "other")
  stems_by_sec <- lapply(mod$sections %||% list(), function(sec) {
    figs <- sec$figures %||% list()
    if (length(figs) == 0L) {
      return(character())
    }
    vapply(figs, function(it) ui_catalog_stem(it$file %||% ""), character(1))
  })
  names(stems_by_sec) <- vapply(mod$sections %||% list(), function(s) s$id %||% "", character(1))
  ord <- order(match(vapply(annotated, function(x) x$section_id, character(1)), sec_ids, nomatch = 99L),
               vapply(annotated, function(x) {
                 sid <- x$section_id
                 stems <- stems_by_sec[[sid]]
                 if (is.null(stems) || length(stems) == 0L) {
                   return(99L)
                 }
                 m <- match(ui_catalog_stem(x$name), stems, nomatch = 99L)
                 as.integer(m)
               }, integer(1)),
               vapply(annotated, function(x) x$name, character(1)))
  annotated[ord]
}

ui_catalog_referenced_table_stems <- function(module) {
  stems <- character()
  cat <- ui_load_figure_catalog()
  mod <- cat[[ui_catalog_module_key(module)]]
  for (sec in mod$sections %||% list()) {
    for (fig in sec$figures %||% list()) {
      for (rt in ui_catalog_result_tables(fig)) {
        stems <- c(stems, ui_catalog_stem(rt$file))
      }
      stems <- c(stems, ui_catalog_data_tables(fig))
    }
    for (rt in ui_as_item_list(sec$result_tables)) {
      stems <- c(stems, ui_catalog_stem(rt$file))
    }
    stems <- c(stems, as.character(unlist(sec$data_tables %||% character())))
  }
  unique(as.character(stems[nzchar(as.character(stems))]))
}

ui_catalog_order_tables <- function(module, files_df) {
  if (is.null(files_df) || nrow(files_df) == 0L) {
    return(list())
  }
  keep_stems <- ui_catalog_referenced_table_stems(module)
  if (length(keep_stems) > 0L) {
    stems_now <- vapply(files_df$name, ui_catalog_stem, character(1), USE.NAMES = FALSE)
    files_df <- files_df[stems_now %in% keep_stems, , drop = FALSE]
  }
  if (nrow(files_df) == 0L) {
    return(list())
  }
  catalog_tabs <- ui_catalog_flatten(module, "tables")
  registered <- if (length(catalog_tabs)) {
    vapply(catalog_tabs, function(it) ui_catalog_stem(it$file), character(1))
  } else {
    character()
  }
  rows <- lapply(seq_len(nrow(files_df)), function(i) {
    meta <- ui_catalog_match_one(module, files_df$name[[i]], kind = "tables")
    stem <- ui_catalog_stem(files_df$name[[i]])
    listed <- stem %in% registered
    list(
      path = files_df$path[[i]],
      name = files_df$name[[i]],
      stem = stem,
      code = if (listed) meta$code else stem,
      title = if (listed) (meta$title %||% files_df$name[[i]]) else files_df$name[[i]],
      caption = if (listed) (meta$caption %||% "") else "",
      section_id = if (listed) meta$section_id else "other",
      section_title = if (listed) meta$section_title else "Other",
      registered = listed
    )
  })
  cat <- ui_load_figure_catalog()
  mod <- cat[[ui_catalog_module_key(module)]]
  sec_ids <- if (is.null(mod$sections)) character() else vapply(mod$sections, function(s) s$id %||% "", character(1))
  stems_by_sec <- lapply(mod$sections %||% list(), function(sec) {
    tabs <- sec$tables %||% list()
    if (length(tabs) == 0L) {
      return(character())
    }
    vapply(tabs, function(it) ui_catalog_stem(it$file %||% ""), character(1))
  })
  names(stems_by_sec) <- vapply(mod$sections %||% list(), function(s) s$id %||% "", character(1))
  ord <- order(
    ifelse(vapply(rows, function(x) isTRUE(x$registered), logical(1)), 0L, 1L),
    match(vapply(rows, function(x) x$section_id, character(1)), c(sec_ids, "other"), nomatch = 99L),
    vapply(rows, function(x) {
      stems <- stems_by_sec[[x$section_id]]
      if (is.null(stems) || length(stems) == 0L) return(99L)
      as.integer(match(ui_catalog_stem(x$name), stems, nomatch = 99L))
    }, integer(1)),
    vapply(rows, function(x) x$name, character(1))
  )
  rows <- rows[ord]
  lapply(seq_along(rows), function(i) {
    r <- rows[[i]]
    r$table_n <- i
    r$display_code <- sprintf("Table %s", i)
    r
  })
}

ui_catalog_view_groups <- function(module, copies) {
  copies <- copies %||% list()
  items <- ui_catalog_flatten(module, "figures")
  stem_of <- function(x) ui_catalog_stem(x$name %||% x$file %||% "")
  copy_map <- list()
  if (length(copies) > 0L) {
    for (cp in copies) {
      copy_map[[stem_of(cp)]] <- cp
    }
  }
  as_view <- function(it, copy) {
    label <- ui_catalog_opt_chr(it$view_label)
    if (!nzchar(label)) {
      label <- ui_catalog_opt_chr(it$title)
    }
    list(
      code = it$code,
      title = it$title,
      caption = it$caption %||% "",
      view_label = label,
      hint = ui_catalog_opt_chr(it$hint),
      basis = ui_catalog_opt_chr(it$basis),
      missing = is.null(copy),
      copy = copy,
      section_id = it$section_id,
      section_title = it$section_title,
      stem = ui_catalog_stem(it$file %||% copy$name %||% ""),
      run_details = ui_catalog_run_details(it)
    )
  }
  used_stems <- character()
  groups <- list()
  cores <- Filter(function(it) isTRUE(it$core), items)
  alts <- Filter(function(it) !is.null(ui_catalog_alt_of(it)), items)
  for (core in cores) {
    core_code <- as.character(core$code)[1]
    views_cat <- c(
      list(core),
      Filter(function(a) identical(ui_catalog_alt_of(a), core_code), alts)
    )
    views <- lapply(views_cat, function(it) {
      as_view(it, copy_map[[ui_catalog_stem(it$file)]])
    })
    present <- vapply(views, function(v) !isTRUE(v$missing), logical(1))
    used_stems <- c(used_stems, vapply(views, function(v) v$stem, character(1)))
    if (!any(present)) {
      next
    }
    groups[[length(groups) + 1L]] <- list(
      id = core_code,
      core_code = core_code,
      title = core$title,
      question = ui_catalog_opt_chr(core$question),
      order = suppressWarnings(as.integer(core$order %||% 99L)[1]),
      hint = ui_catalog_opt_chr(core$hint),
      basis = ui_catalog_opt_chr(core$basis),
      figure_tables = ui_catalog_result_tables(core),
      result_tables = ui_catalog_result_tables(core),
      data_tables = ui_catalog_data_tables(core),
      run_details = ui_catalog_run_details(core),
      findings = list(),
      section_id = core$section_id,
      section_title = core$section_title,
      section_question = ui_catalog_opt_chr(core$section_question %||% NULL),
      views = views,
      default_idx = as.integer(which(present)[[1]])
    )
  }
  leftover <- copies
  if (length(leftover) > 0L && length(used_stems) > 0L) {
    leftover <- Filter(function(cp) !(stem_of(cp) %in% used_stems), leftover)
  }
  for (cp in leftover) {
    meta <- list(
      code = cp$code,
      title = cp$title,
      caption = cp$caption %||% "",
      view_label = cp$view_label %||% cp$title %||% cp$code,
      hint = "",
      file = cp$name,
      section_id = cp$section_id,
      section_title = cp$section_title
    )
    groups[[length(groups) + 1L]] <- list(
      id = cp$code %||% stem_of(cp),
      core_code = cp$code,
      title = cp$title,
      question = "",
      order = 99L,
      hint = "",
      basis = "",
      figure_tables = ui_catalog_result_tables(cp),
      result_tables = ui_catalog_result_tables(cp),
      data_tables = ui_catalog_data_tables(cp),
      run_details = ui_catalog_run_details(cp),
      findings = list(),
      section_id = cp$section_id %||% "other",
      section_title = cp$section_title %||% "Other",
      section_question = "",
      views = list(as_view(meta, cp)),
      default_idx = 1L
    )
  }
  sec_meta <- ui_catalog_section_meta(module)
  for (i in seq_along(groups)) {
    sid <- groups[[i]]$section_id
    hit <- Filter(function(s) identical(s$id, sid), sec_meta)
    if (!length(hit)) {
      next
    }
    if (length(groups[[i]]$result_tables %||% list()) == 0L) {
      groups[[i]]$result_tables <- hit[[1]]$result_tables
      groups[[i]]$figure_tables <- hit[[1]]$result_tables
    }
    if (length(groups[[i]]$data_tables %||% character()) == 0L) {
      groups[[i]]$data_tables <- hit[[1]]$data_tables
    }
    if (length(groups[[i]]$run_details %||% list()) == 0L) {
      groups[[i]]$run_details <- hit[[1]]$run_details
    }
  }
  ui_catalog_assign_display_codes(module, groups)
}

#' Display number for a visible core slot (Figure A1, or Figure A2 - Density view)
#'
#' @keywords internal
ui_figure_display_code <- function(section_id, seq, view_label = NULL, core_missing = FALSE) {
  letter <- toupper(substr(as.character(section_id %||% "X")[1], 1L, 1L))
  if (!nzchar(letter)) letter <- "X"
  base <- sprintf("Figure %s%s", letter, as.integer(seq)[1])
  if (isTRUE(core_missing) && nzchar(as.character(view_label %||% "")[1])) {
    return(paste0(base, " \u00b7 ", as.character(view_label)[1], " view"))
  }
  base
}

ui_table_display_code <- function(figure_display, index = 1L) {
  sprintf("Table %s", as.integer(index)[1])
}

ui_figure_table_heading <- function(figure_display, index, spec, module = NULL, session_dir = NULL) {
  title <- ui_catalog_opt_chr(spec$title)
  if (!nzchar(title)) {
    title <- ui_catalog_stem(spec$file %||% "")
  }
  if (!is.null(module) && !is.null(session_dir)) {
    lab <- ui_table_display_label(module, session_dir, spec$file, title)
    if (nzchar(lab)) {
      return(lab)
    }
  }
  sprintf("Table %s. %s", as.integer(index)[1], title)
}

ui_catalog_section_meta <- function(module) {
  cat <- ui_load_figure_catalog()
  mod <- cat[[ui_catalog_module_key(module)]]
  secs <- mod$sections %||% list()
  lapply(secs, function(sec) {
    list(
      id = sec$id %||% "other",
      title = sec$title %||% "Other",
      question = ui_catalog_opt_chr(sec$question),
      result_tables = ui_catalog_result_tables(sec),
      data_tables = ui_catalog_data_tables(sec),
      run_details = ui_catalog_run_details(sec)
    )
  })
}

ui_catalog_assign_display_codes <- function(module, groups) {
  if (length(groups) == 0L) {
    return(groups)
  }
  sec_meta <- ui_catalog_section_meta(module)
  sec_ids <- vapply(sec_meta, function(s) s$id, character(1))
  sec_q <- stats::setNames(vapply(sec_meta, function(s) s$question, character(1)), sec_ids)
  sid <- vapply(groups, function(g) g$section_id %||% "other", character(1))
  ord <- vapply(groups, function(g) {
    v <- suppressWarnings(as.integer(g$order %||% 99L)[1])
    if (is.na(v)) 99L else v
  }, integer(1))
  sec_rank <- match(sid, c(sec_ids, "other"), nomatch = 99L)
  groups <- groups[order(sec_rank, ord, seq_along(groups))]
  counters <- list()
  for (i in seq_along(groups)) {
    s <- groups[[i]]$section_id %||% "other"
    counters[[s]] <- (counters[[s]] %||% 0L) + 1L
    core_view <- groups[[i]]$views[[1]]
    core_missing <- isTRUE(core_view$missing)
    def_i <- groups[[i]]$default_idx %||% 1L
    def_view <- groups[[i]]$views[[def_i]]
    groups[[i]]$display_seq <- counters[[s]]
    groups[[i]]$display_code <- ui_figure_display_code(
      s, counters[[s]],
      view_label = def_view$view_label,
      core_missing = core_missing
    )
    groups[[i]]$section_question <- sec_q[[s]] %||% groups[[i]]$section_question %||% ""
    for (vi in seq_along(groups[[i]]$views)) {
      v <- groups[[i]]$views[[vi]]
      own <- ui_catalog_opt_chr(v$hint)
      if (nzchar(own)) {
        v$resolved_hint <- own
      } else if (nzchar(groups[[i]]$hint %||% "")) {
        v$resolved_hint <- paste0("Default view: ", groups[[i]]$hint)
      } else {
        v$resolved_hint <- ""
      }
      v$display_code <- if (identical(vi, 1L) && !isTRUE(v$missing)) {
        ui_figure_display_code(s, counters[[s]])
      } else if (isTRUE(core_missing) && identical(vi, def_i)) {
        groups[[i]]$display_code
      } else {
        ui_figure_display_code(s, counters[[s]], v$view_label, core_missing = !identical(vi, 1L) && isTRUE(core_missing) && identical(vi, def_i))
      }
      groups[[i]]$views[[vi]] <- v
    }
  }
  groups
}

ui_catalog_group <- function(items) {
  if (length(items) == 0L) {
    return(list())
  }
  ids <- vapply(items, function(x) x$section_id %||% "other", character(1))
  titles <- vapply(items, function(x) x$section_title %||% "Other", character(1))
  keep <- !duplicated(ids)
  lapply(which(keep), function(i) {
    sid <- ids[[i]]
    list(
      id = sid,
      title = titles[[i]],
      items = items[ids == sid]
    )
  })
}

ui_preview_csv_head <- function(path, n = 200L) {
  n <- as.integer(n)[1]
  if (is.na(n) || n < 1L) n <- 50L
  path <- as.character(path)[1]
  if (!nzchar(path) || !file.exists(path)) {
    return(list(ok = FALSE, data = NULL, truncated = FALSE, n_shown = 0L, error = "file not found"))
  }
  df <- tryCatch(
    utils::read.csv(path, nrows = n, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )
  if (is.null(df)) {
    return(list(ok = FALSE, data = NULL, truncated = FALSE, n_shown = 0L, error = "could not read table"))
  }
  extra <- tryCatch(
    length(readLines(path, n = n + 2L, warn = FALSE)) > (n + 1L),
    error = function(e) nrow(df) >= n
  )
  list(ok = TRUE, data = df, truncated = isTRUE(extra), n_shown = nrow(df), error = NULL)
}

ui_plot_stems_present <- function(session_dir) {
  plots <- file.path(session_dir, "results", "plots")
  if (!dir.exists(plots)) {
    return(character())
  }
  files <- list.files(plots, recursive = TRUE, full.names = FALSE)
  files <- files[grepl("\\.(png|pdf|svg)$", files, ignore.case = TRUE)]
  unique(vapply(files, ui_catalog_stem, character(1), USE.NAMES = FALSE))
}

ui_expected_catalog_stems <- function(config, module) {
  module <- ui_canonical_module(module)
  items <- ui_catalog_flatten(module, "figures")
  stems <- if (length(items) == 0L) {
    character()
  } else {
    unique(vapply(items, function(it) ui_catalog_stem(it$file), character(1)))
  }
  p <- config$analysis_tasks[[module]]$parameters %||% list()
  if (identical(module, "M02_comparative")) {
    pool <- identical(p$analysis_mode %||% "", "by_all_types")
    fac <- as.character(unlist(p$single_factor %||% character()))
    if (isTRUE(pool)) {
      fac <- setdiff(fac, "var_type")
    }
    keep <- character()
    if (length(fac) > 0L) {
      keep <- paste0("M02_comparative_plot_single_", fac)
    }
    pairs <- ui_normalize_dual_factor_pairs(p$dual_factor %||% list())
    if (isTRUE(pool)) {
      pairs <- Filter(function(x) !ui_pair_uses_var_type(x), pairs)
    }
    if (length(pairs) > 0L) {
      keep <- c(keep, vapply(pairs, function(pr) {
        paste0("M02_comparative_plot_dual_", pr[[1]], "_", pr[[2]])
      }, character(1)))
    }
    return(unique(keep))
  }
  if (length(items) == 0L) {
    return(character())
  }
  if (identical(module, "M01_distribution")) {
    keep <- character()
    plot_types <- as.character(p$plot_types %||% character())
    a_map <- c(
      region_density = "M01_distribution_region_density",
      region_boxplot_composite = "M01_distribution_region_boxplot_composite",
      histogram = "M01_distribution_histogram",
      enhanced_pie_matrix = "M01_distribution_enhanced_pie_matrix"
    )
    keep <- c(keep, unname(a_map[intersect(names(a_map), plot_types)]))
    if (isTRUE(p$structural_relational$chromosome_distribution$enabled %||% FALSE)) {
      keep <- c(keep, stems[startsWith(stems, "M01_distribution_snp_") | startsWith(stems, "M01_distribution_indel_")])
    }
    if (isTRUE(p$structural_relational$poigs_gene_correlation$enabled %||% FALSE)) {
      keep <- c(keep, stems[startsWith(stems, "M01_poigs_") | startsWith(stems, "M01_species_correlation") |
                             startsWith(stems, "M01_zero_") | startsWith(stems, "M01_histogram_density_")])
    }
    if (isTRUE(p$sequence_variants$cds_snp_annotation$enabled %||% FALSE)) {
      keep <- c(keep, "M01_site_type_composition", "M01_syn_vs_nonsyn_scatter", "M01_cds_sn_ratio_barplot")
    }
    if (isTRUE(p$sequence_variants$igs_variant_features$enabled %||% FALSE)) {
      keep <- c(
        keep,
        stems[startsWith(stems, "M01_igs_") |
          stems %in% c("M01_shared_indel_upset", "M01_species_clustering_dendrogram")]
      )
    }
    if (isTRUE(p$sequence_variants$genome_region_stats$enabled %||% FALSE)) {
      keep <- c(keep, stems[startsWith(stems, "M01_genome_region_")])
    }
    return(unique(intersect(stems, keep)))
  }
  if (identical(module, "M03_hotspot")) {
    types <- as.character(p$plot_types %||% character())
    keep <- character()
    if ("global_heatmap" %in% types) keep <- c(keep, stems[startsWith(stems, "M03_global_freq")])
    if ("global_pca" %in% types) keep <- c(keep, stems[startsWith(stems, "M03_global_pca")])
    if ("upset" %in% types) keep <- c(keep, stems[grepl("upset", stems, ignore.case = TRUE)])
    if ("hotspot_correlation" %in% types) keep <- c(keep, stems[grepl("correlation", stems, ignore.case = TRUE)])
    if ("dual_enrichment" %in% types) keep <- c(keep, stems[grepl("enrichment", stems, ignore.case = TRUE)])
    if ("statistical_test" %in% types) keep <- c(keep, stems[grepl("locus_observed_vs_null", stems, ignore.case = TRUE)])
    if ("rank_concordance" %in% types) keep <- c(keep, stems[startsWith(stems, "M03_rank_")])
    return(unique(intersect(stems, keep)))
  }
  if (identical(module, "M04_igs_hotspot")) {
    types <- as.character(p$plot_types %||% character())
    keep <- character()
    if ("global_heatmap" %in% types) keep <- c(keep, stems[grepl("global_poigs", stems)])
    if ("core_heatmap" %in% types) keep <- c(keep, stems[grepl("core_igs", stems)])
    if ("upset" %in% types) keep <- c(keep, stems[grepl("upset", stems, ignore.case = TRUE)])
    if ("statistical_test" %in% types) keep <- c(keep, stems[grepl("locus_observed_vs_null", stems, ignore.case = TRUE)])
    if ("rank_concordance" %in% types) keep <- c(keep, stems[startsWith(stems, "M04_rank_")])
    return(unique(intersect(stems, keep)))
  }
  stems
}

#' Count catalog figures that the current form would produce
#' @param module Module id or alias, for example `"M03_hotspot"`.
#' @param form Form values list.
ui_count_form_figures <- function(module, form = list()) {
  ui_count_form_figure_views(module, form)$total
}

#' Count core vs alternative catalog figures for the current form
#' @param module Module id or alias, for example `"M03_hotspot"`.
#' @param form Form values list.
ui_count_form_figure_views <- function(module, form = list()) {
  module <- ui_canonical_module(module)
  opts <- ui_form_to_task_options(module, form)
  cfg <- list(analysis_tasks = list())
  cfg$analysis_tasks[[module]] <- list(parameters = opts[[module]] %||% list())
  stems <- ui_expected_catalog_stems(cfg, module)
  items <- ui_catalog_flatten(module, "figures")
  item_stem <- if (length(items) == 0L) {
    character()
  } else {
    vapply(items, function(it) ui_catalog_stem(it$file), character(1))
  }
  n_core <- 0L
  n_alt <- 0L
  for (st in stems) {
    i <- match(st, item_stem)
    if (is.na(i)) next
    it <- items[[i]]
    if (isTRUE(it$core)) {
      n_core <- n_core + 1L
    } else if (!is.null(ui_catalog_alt_of(it))) {
      n_alt <- n_alt + 1L
    }
  }
  list(core = n_core, alt = n_alt, total = length(stems))
}

ui_log_explains_missing_figure <- function(log_text, stem) {
  log_text <- paste(as.character(log_text %||% ""), collapse = "\n")
  if (!nzchar(log_text)) {
    return(FALSE)
  }
  stem <- as.character(stem)[1]
  if (grepl("dual", stem, ignore.case = TRUE) &&
      grepl("No dual factor|Skipping dual|dual factor", log_text, ignore.case = TRUE)) {
    return(TRUE)
  }
  if (grepl("enrichment", stem, ignore.case = TRUE) &&
      grepl("enrichment|private_dual", log_text, ignore.case = TRUE) &&
      grepl("skip|not |cannot|no data", log_text, ignore.case = TRUE)) {
    return(TRUE)
  }
  grepl(paste0("(Skipping|not generated|cannot perform).{0,80}", gsub("_", "[_ ]", stem)),
        log_text, ignore.case = TRUE)
}

#' Expected catalog figures vs files on disk for the enabled analysis module
#' @param session_dir Path to one session directory.
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_session_artifact_gaps <- function(session_dir, module = NULL) {
  cfg <- ui_session_config(session_dir)
  if (is.null(module) || !nzchar(as.character(module)[1])) {
    rec <- ui_read_run_record(session_dir)
    module <- rec$module %||% NA_character_
    if (is.na(module) || !nzchar(as.character(module)[1])) {
      tasks <- ui_enabled_analysis_modules(cfg)
      analysis <- setdiff(as.character(tasks), c("preprocessing", "filtering", "normalization"))
      module <- if (length(analysis)) analysis[[1]] else "preprocessing"
    }
  }
  module <- ui_canonical_module(module)
  if (identical(module, "preprocessing") || identical(module, "reporting") || is.na(module)) {
    return(list(module = module, expected = character(), missing = character(), not_produced = character()))
  }
  expected <- ui_expected_catalog_stems(cfg, module)
  present <- ui_plot_stems_present(session_dir)
  missing <- setdiff(expected, present)
  log_path <- file.path(session_dir, "logs")
  log_text <- ""
  if (dir.exists(log_path)) {
    logs <- list.files(log_path, pattern = "\\.log$", full.names = TRUE)
    if (length(logs)) {
      log_text <- paste(readLines(logs[[1]], warn = FALSE), collapse = "\n")
    }
  }
  not_produced <- missing[vapply(missing, function(st) ui_log_explains_missing_figure(log_text, st), logical(1))]
  missing <- setdiff(missing, not_produced)
  list(module = module, expected = expected, missing = unname(missing), not_produced = unname(not_produced))
}

ui_m02_stars <- function(p, alpha = 0.05) {
  p_to_stars(p, alpha = alpha, nonsignificant = "ns")
}

ui_m02_find_csv <- function(session_dir, stem) {
  hits <- list.files(
    file.path(session_dir, "results"),
    pattern = paste0("^", stem, "\\.csv$"),
    recursive = TRUE,
    full.names = TRUE
  )
  if (length(hits)) hits[[1]] else ""
}

ui_m02_read_test_tables <- function(session_dir) {
  tr <- ui_m02_find_csv(session_dir, "M02_test_results")
  ph <- ui_m02_find_csv(session_dir, "M02_posthoc_comparisons")
  tests <- if (nzchar(tr) && file.exists(tr)) {
    tryCatch(utils::read.csv(tr, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
  } else {
    NULL
  }
  post <- if (nzchar(ph) && file.exists(ph)) {
    tryCatch(utils::read.csv(ph, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
  } else {
    NULL
  }
  list(tests = tests, posthoc = post, present = !is.null(tests))
}

ui_m02_analysis_id_from_plot <- function(plot_name) {
  stem <- ui_catalog_stem(plot_name)
  sub("^M02_comparative_plot_", "", stem)
}

ui_m02_path_line <- function(rows) {
  if (is.null(rows) || nrow(rows) == 0L) {
    return(character())
  }
  alpha <- if ("alpha" %in% names(rows)) suppressWarnings(as.numeric(rows$alpha[[1]])) else NA_real_
  if (length(alpha) == 0L || is.na(alpha)) alpha <- 0.05
  lev <- suppressWarnings(as.numeric(rows$levene_p[[1]]))
  lev_txt <- if (is.na(lev)) {
    "Levene p = NA"
  } else {
    sprintf("Levene p = %s (%s)", ui_format_pvalue(lev), if (lev < alpha) "unequal" else "equal")
  }
  shap <- as.character(rows$shapiro_groups_failed[[1]])
  shap_txt <- if (!nzchar(shap) || is.na(shap)) {
    "Shapiro n/a"
  } else {
    sprintf("Shapiro %s groups non-normal", shap)
  }
  lines <- character()
  for (i in seq_len(nrow(rows))) {
    r <- rows[i, , drop = FALSE]
    method <- as.character(r$test_method)[1]
    stat_nm <- if (identical(as.character(r$pathway)[1], "parametric")) "F" else "H"
    stat <- suppressWarnings(as.numeric(r$statistic)[1])
    pval <- suppressWarnings(as.numeric(r$p_value)[1])
    post <- if (identical(as.character(r$pathway)[1], "parametric")) "Tukey HSD" else "Dunn (BH)"
    effect <- as.character(r$effect)[1]
    prefix <- if (identical(effect, "overall") && nrow(rows) == 1L) {
      ""
    } else {
      paste0(effect, ": ")
    }
    lines <- c(lines, sprintf(
      "%s%s = %s, p = %s %s",
      prefix,
      paste(method, stat_nm),
      if (is.na(stat)) "NA" else format(stat, digits = 3, nsmall = 1),
      ui_format_pvalue(pval),
      ui_m02_stars(pval, alpha)
    ))
  }
  last_path <- as.character(rows$pathway[[nrow(rows)]])
  post <- if (identical(last_path, "parametric")) "Tukey HSD" else "Dunn (BH)"
  paste(c(paste(lev_txt, shap_txt, sep = " \u00b7 "), paste(lines, collapse = " \u00b7 "), post), collapse = " \u2192 ")
}

ui_m02_posthoc_for_card <- function(posthoc, alpha = 0.05) {
  if (is.null(posthoc) || !is.data.frame(posthoc) || nrow(posthoc) == 0L) {
    return(list(rows = posthoc, note = NULL, n = 0L, n_sig = 0L, truncated = FALSE, groups = list(), n_crossed = 0L))
  }
  n <- nrow(posthoc)
  sig <- vapply(seq_len(n), function(i) {
    isTRUE(posthoc$significant[[i]]) || identical(as.character(posthoc$significant[[i]]), "TRUE")
  }, logical(1))
  n_sig <- as.integer(sum(sig))
  n_crossed <- if ("scope" %in% names(posthoc)) {
    as.integer(sum(as.character(posthoc$scope) == "crossed", na.rm = TRUE))
  } else {
    0L
  }
  vis <- posthoc
  if ("scope" %in% names(vis)) {
    vis <- vis[as.character(vis$scope) != "crossed", , drop = FALSE]
  }
  note <- NULL
  truncated <- FALSE
  groups <- ui_m02_posthoc_groups(vis)
  if (n_crossed > 0L) {
    extra <- sprintf("%d crossed pairs in CSV", n_crossed)
    note <- if (is.null(note)) extra else paste(note, extra, sep = " \u00b7 ")
  }
  list(
    rows = vis,
    note = note,
    n = n,
    n_sig = n_sig,
    truncated = truncated,
    groups = groups,
    n_crossed = n_crossed
  )
}

ui_m02_posthoc_groups <- function(posthoc) {
  if (is.null(posthoc) || nrow(posthoc) == 0L) {
    return(list())
  }
  if (!all(c("compared_factor", "fixed_factor", "fixed_level") %in% names(posthoc))) {
    return(list(list(title = NULL, rows = posthoc)))
  }
  key <- paste(
    as.character(posthoc$compared_factor),
    as.character(posthoc$fixed_factor),
    as.character(posthoc$fixed_level),
    sep = "\r"
  )
  split_ix <- split(seq_len(nrow(posthoc)), key, drop = TRUE)
  lapply(split_ix, function(ix) {
    r0 <- posthoc[ix[[1]], , drop = FALSE]
    cf <- as.character(r0$compared_factor[[1]])
    ff <- as.character(r0$fixed_factor[[1]])
    fl <- as.character(r0$fixed_level[[1]])
    title <- if (!nzchar(ff) || is.na(ff) || identical(fl, "pooled") || identical(as.character(r0$scope[[1]]), "main")) {
      sprintf("%s: pairwise comparisons", cf)
    } else {
      sprintf("%s within %s = %s", cf, ff, fl)
    }
    if (!nzchar(cf) || is.na(cf)) {
      title <- as.character(r0$effect[[1]])
    }
    list(title = title, compared_factor = cf, rows = posthoc[ix, , drop = FALSE])
  })
}

ui_is_pvalue_column <- function(nm) {
  raw <- tolower(as.character(nm)[1])
  if (!nzchar(raw) || is.na(raw)) {
    return(FALSE)
  }
  if (grepl("\\bbh\\b", raw)) {
    return(TRUE)
  }
  key <- gsub("[^a-z0-9]+", "_", raw)
  key <- gsub("^_|_$", "", key)
  if (identical(key, "p") || identical(key, "pvalue")) {
    return(TRUE)
  }
  grepl("(^p_|_p$|_p_|p_value|p_adj|p_unadj|p_fdr|p_maxt)", key)
}

ui_format_table_display <- function(df) {
  if (is.null(df) || !is.data.frame(df) || ncol(df) == 0L) {
    return(df)
  }
  nms <- names(df)
  p_like <- vapply(nms, ui_is_pvalue_column, logical(1))
  ratio_like <- grepl("(^r$|_r$|ratio|spearman_r|pearson_r|_ci_|\\bci\\b|ci_low|ci_high)", nms, ignore.case = TRUE)
  pct_like <- grepl("pct|percent", nms, ignore.case = TRUE) & !ratio_like
  for (i in seq_along(df)) {
    raw <- df[[i]]
    num <- suppressWarnings(as.numeric(raw))
    if (all(is.na(num))) {
      next
    }
    fmt_one <- function(j, fun) {
      if (is.na(num[[j]])) as.character(raw[[j]])[1] else fun(num[[j]])
    }
    if (isTRUE(p_like[[i]])) {
      df[[i]] <- vapply(seq_along(num), function(j) {
        if (is.na(num[[j]])) {
          as.character(raw[[j]])[1]
        } else {
          v <- ui_format_pvalue(num[[j]])
          if (is.na(v)) as.character(raw[[j]])[1] else v
        }
      }, character(1))
    } else if (isTRUE(ratio_like[[i]])) {
      df[[i]] <- vapply(seq_along(num), function(j) {
        fmt_one(j, function(x) sprintf("%.2f", x))
      }, character(1))
    } else if (isTRUE(pct_like[[i]])) {
      df[[i]] <- vapply(seq_along(num), function(j) {
        fmt_one(j, function(x) sprintf("%.1f", x))
      }, character(1))
    } else {
      finite <- is.finite(num)
      if (any(finite) && all(abs(num[finite] - round(num[finite])) < 1e-8)) {
        next
      }
      df[[i]] <- vapply(seq_along(num), function(j) {
        fmt_one(j, function(x) format(signif(x, 3), scientific = FALSE, trim = TRUE))
      }, character(1))
    }
  }
  df
}

#' Subset, sort, and optionally widen a catalog figure table
#'
#' @keywords internal
ui_prepare_figure_table <- function(df, spec, warnings = character(), config = NULL) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    return(list(data = df, warnings = warnings, truncated = FALSE, n_total = 0L))
  }
  if (all(c("secondary_level", "secondary_factor") %in% names(df))) {
    sl <- as.character(df$secondary_level)
    sf <- as.character(df$secondary_factor)
    df$secondary_level <- ifelse(
      is.na(sl) | !nzchar(sl),
      NA_character_,
      paste(sf, "=", sl)
    )
  }
  df <- ui_apply_result_table_subset(df, spec, config)
  if (is.null(df) || nrow(df) == 0L) {
    return(list(data = df, warnings = warnings, truncated = FALSE, n_total = 0L))
  }
  cols <- spec$columns
  if (is.list(cols) && length(cols) > 0L) {
    want <- names(cols)
    if (is.null(want) || !any(nzchar(want))) {
      want <- as.character(unlist(cols))
    }
    missing <- setdiff(want, names(df))
    if (length(missing)) {
      warnings <- c(warnings, sprintf("skipped missing columns: %s", paste(missing, collapse = ", ")))
    }
    keep <- intersect(want, names(df))
    if (length(keep)) {
      df <- df[, keep, drop = FALSE]
      df <- ui_format_table_display(df)
      labs <- unlist(cols)[keep]
      if (!is.null(labs) && length(labs) == length(keep) && !is.null(names(cols))) {
        names(df) <- as.character(labs)
      }
    }
  }
  wide_by <- spec$wide_by %||% NULL
  if (is.list(wide_by) && !is.null(wide_by$key) && !is.null(wide_by$value)) {
    id_cols <- as.character(unlist(wide_by$id %||% setdiff(names(df), c(wide_by$key, wide_by$value))))
    k <- as.character(wide_by$key)[1]
    v <- as.character(wide_by$value)[1]
    if (k %in% names(df) && v %in% names(df)) {
      df <- tryCatch({
        tidyr::pivot_wider(df, id_cols = id_cols, names_from = k, values_from = v)
      }, error = function(e) df)
    }
  }
  sort_spec <- spec$sort %||% NULL
  if (!is.null(sort_spec)) {
    scols <- as.character(unlist(sort_spec$columns %||% sort_spec))
    scols <- intersect(scols, names(df))
    if (length(scols)) {
      decreasing <- isTRUE(sort_spec$decreasing)
      df <- df[do.call(order, c(df[scols], list(decreasing = decreasing))), , drop = FALSE]
    }
  }
  n_total <- nrow(df)
  max_rows <- suppressWarnings(as.integer(spec$max_rows %||% n_total)[1])
  truncated <- FALSE
  if (is.finite(max_rows) && max_rows > 0L && n_total > max_rows) {
    df <- df[seq_len(max_rows), , drop = FALSE]
    truncated <- TRUE
  }
  list(data = ui_format_table_display(df), warnings = warnings, truncated = truncated, n_total = n_total)
}

ui_m02_caveat_text <- function(session_dir, plot_name) {
  cat <- ui_load_figure_catalog()
  tpl <- as.character(cat$M02_comparative$legend_note %||% cat$M02_comparative$test_caveat %||% "")[1]
  if (!nzchar(tpl)) {
    tpl <- ui_m02_standard_caveat()
  }
  info <- tryCatch(ui_m02_card_for_plot(session_dir, plot_name), error = function(e) NULL)
  n_obs <- "NA"
  n_species <- "NA"
  if (!is.null(info) && is.data.frame(info$rows) && nrow(info$rows) > 0L) {
    n_obs <- as.character(info$rows$n_obs[[1]])
    if ("n_species" %in% names(info$rows)) {
      n_species <- as.character(info$rows$n_species[[1]])
    }
  }
  gsub("{n_species}", n_species, gsub("{n_obs}", n_obs, tpl, fixed = TRUE), fixed = TRUE)
}

ui_m02_card_for_plot <- function(session_dir, plot_name) {
  tabs <- ui_m02_read_test_tables(session_dir)
  if (!isTRUE(tabs$present)) {
    return(list(ok = FALSE, missing = TRUE, path_line = "Test details are in the statistics report (download).", posthoc = NULL))
  }
  aid <- ui_m02_analysis_id_from_plot(plot_name)
  stem <- ui_catalog_stem(plot_name)
  png <- paste0(stem, ".png")
  rows <- tabs$tests
  hit <- rows[as.character(rows$analysis_id) == aid | as.character(rows$plot_file) == png, , drop = FALSE]
  if (nrow(hit) == 0L) {
    return(list(ok = FALSE, missing = TRUE, path_line = "Test details are in the statistics report (download).", posthoc = NULL))
  }
  post <- NULL
  if (!is.null(tabs$posthoc) && nrow(tabs$posthoc) > 0L) {
    post <- tabs$posthoc[as.character(tabs$posthoc$analysis_id) == aid, , drop = FALSE]
  }
  list(ok = TRUE, missing = FALSE, path_line = ui_m02_path_line(hit), posthoc = post, rows = hit)
}
