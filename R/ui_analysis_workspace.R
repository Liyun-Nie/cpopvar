#' Analysis workspace helpers (no Shiny dependency)

ui_analysis_module_info <- function() {
  data.frame(
    module = c(
      "M01_distribution", "M02_comparative", "M03_hotspot",
      "M04_igs_hotspot", "M05_hotspot_ideogram"
    ),
    label = c(
      "Variant distribution", "Group comparison", "CDS hotspots",
      "IGS hotspots", "Hotspot map"
    ),
    short = c("M01", "M02", "M03", "M04", "M05"),
    stringsAsFactors = FALSE
  )
}

#' Map a short card id (`M03`) or a canonical task name to the task name.
#'
#' The Analysis UI stores canonical names internally. Entry points also accept
#' the short ids shown on cards so Tune, history, and key numbers stay in sync.
#'
#' @param module Character id from the UI, a URL, or a session record.
#' @return Canonical task name, or `NA_character_` if empty.
#' @keywords internal
ui_canonical_module <- function(module) {
  if (is.null(module) || length(module) == 0L) {
    return(NA_character_)
  }
  m <- as.character(module[[1]])
  if (!nzchar(m) || is.na(m)) {
    return(NA_character_)
  }
  aliases <- c(
    M01 = "M01_distribution",
    M01_distribution = "M01_distribution",
    M02 = "M02_comparative",
    M02_comparative = "M02_comparative",
    M03 = "M03_hotspot",
    M03_hotspot = "M03_hotspot",
    M04 = "M04_igs_hotspot",
    M04_igs = "M04_igs_hotspot",
    M04_igs_hotspot = "M04_igs_hotspot",
    M05 = "M05_hotspot_ideogram",
    M05_hotspot_ideogram = "M05_hotspot_ideogram",
    PRE = "preprocessing",
    preprocessing = "preprocessing",
    REP = "reporting",
    reporting = "reporting"
  )
  if (m %in% names(aliases)) {
    return(unname(aliases[[m]]))
  }
  m
}

ui_module_short_id <- function(module) {
  can <- ui_canonical_module(module)
  info <- ui_analysis_module_info()
  hit <- info$short[info$module == can]
  if (length(hit) == 1L) {
    return(hit)
  }
  if (identical(can, "reporting")) {
    return("REP")
  }
  can
}

ui_module_label <- function(module) {
  can <- ui_canonical_module(module)
  info <- ui_analysis_module_info()
  hit <- info$label[info$module == can]
  if (length(hit) == 1L) {
    return(hit)
  }
  can
}

#' Tasks enabled for a module run
#'
#' Always includes P01-P03 plus the selected module unless `skip_preprocess`.
#' After U8a-0, M05 is plot-only and does not enable M03, M04, or M01.
#'
#' @param module Canonical task name or short id (`M03`).
#' @param skip_preprocess If `TRUE`, return only the analysis module (P01-P03
#'   are copied from a finished PRE session and disabled in the YAML).
#' @return Character vector of task names.
#' @export
ui_tasks_for_module_run <- function(module, skip_preprocess = FALSE) {
  module <- ui_canonical_module(module)
  base <- c("preprocessing", "filtering", "normalization")
  if (identical(module, "preprocessing") || identical(module, "prep")) {
    return(base)
  }
  if (isTRUE(skip_preprocess)) {
    return(module)
  }
  unique(c(base, module))
}

#' Catalog entries for one module
#'
#' @param module Canonical task name, short id (`M03`), or `data_scope`.
#' @param key_only If `TRUE`, keep `key: true` only.
#' @return List of catalog parameter entries.
#' @export
ui_catalog_entries_for_module <- function(module, key_only = TRUE) {
  if (!identical(module, "data_scope")) {
    module <- ui_canonical_module(module)
  }
  params <- ui_flatten_catalog_entries()
  keep <- vapply(params, function(p) identical(p$module, module), logical(1))
  params <- params[keep]
  if (isTRUE(key_only)) {
    params <- params[vapply(params, function(p) isTRUE(p$key), logical(1))]
  }
  params
}

ui_load_key_number_specs <- function(path = NULL) {
  if (is.null(path)) {
    path <- ui_package_file("config", "ui_key_numbers.yml")
  }
  yaml::read_yaml(path)
}

ui_first_glob <- function(session_dir, rel_glob) {
  pattern <- basename(rel_glob)
  matches <- list.files(
    session_dir,
    pattern = paste0("^", gsub("\\*", ".*", pattern), "$"),
    recursive = TRUE,
    full.names = TRUE
  )
  if (length(matches) == 0L) {
    return(NA_character_)
  }
  matches[[1]]
}

ui_format_pvalue <- function(p) {
  p <- suppressWarnings(as.numeric(p))[1]
  if (length(p) == 0L || is.na(p) || !is.finite(p)) {
    return("NA")
  }
  format(p, scientific = TRUE, digits = 3)
}

ui_parse_factor_pvalues <- function(path) {
  if (is.null(path) || is.na(path) || !file.exists(path)) {
    return(data.frame(factor = character(), p = numeric(), stringsAsFactors = FALSE))
  }
  lines <- readLines(path, warn = FALSE)
  rows <- list()
  current <- NA_character_
  for (line in lines) {
    m_f <- regexec("^Factor Analyzed:\\s*(.+)$", line)
    hit_f <- regmatches(line, m_f)[[1]]
    if (length(hit_f) >= 2L) {
      current <- trimws(hit_f[[2]])
      next
    }
    if (is.na(current)) {
      next
    }
    m_p <- regexec("^\\s+P-value:\\s*([0-9.eE+-]+)", line)
    hit_p <- regmatches(line, m_p)[[1]]
    if (length(hit_p) >= 2L) {
      rows[[length(rows) + 1L]] <- data.frame(
        factor = current,
        p = suppressWarnings(as.numeric(hit_p[[2]])),
        stringsAsFactors = FALSE
      )
      current <- NA_character_
    }
  }
  if (length(rows) == 0L) {
    return(data.frame(factor = character(), p = numeric(), stringsAsFactors = FALSE))
  }
  do.call(rbind, rows)
}

ui_top_pct_display <- function(df, spec) {
  gcol <- spec$group_column %||% spec$column
  vcol <- spec$value_column
  top_n <- as.integer(spec$top_n %||% 3L)
  if (is.null(gcol) || !gcol %in% names(df)) {
    return(list(value = NA_real_, display = NA_character_))
  }
  grp <- as.character(df[[gcol]])
  keep <- !is.na(grp) & nzchar(grp)
  df <- df[keep, , drop = FALSE]
  grp <- grp[keep]
  if (!is.null(vcol) && vcol %in% names(df)) {
    w <- suppressWarnings(as.numeric(df[[vcol]]))
    w[!is.finite(w)] <- 0
  } else {
    w <- rep(1, nrow(df))
  }
  tot <- sum(w)
  if (!is.finite(tot) || tot <= 0) {
    return(list(value = NA_real_, display = NA_character_))
  }
  sums <- tapply(w, grp, sum)
  sums <- sort(sums, decreasing = TRUE)
  n <- min(top_n, length(sums))
  pct <- round(100 * as.numeric(sums[seq_len(n)]) / tot)
  labs <- names(sums)[seq_len(n)]
  display <- paste(sprintf("%s %s%%", labs, pct), collapse = " \u00b7 ")
  list(value = as.numeric(pct[[1]]), display = display)
}

ui_factor_level_counts_display <- function(df, spec) {
  gcol <- spec$group_column %||% "analysis_factor"
  lcol <- spec$level_column %||% "level"
  if (!gcol %in% names(df)) {
    return(list(value = NA_real_, display = NA_character_))
  }
  factors <- unique(as.character(df[[gcol]][!is.na(df[[gcol]])]))
  n_fac <- length(factors)
  if (lcol %in% names(df)) {
    parts <- vapply(factors, function(f) {
      nlev <- length(unique(df[[lcol]][df[[gcol]] == f]))
      sprintf("%s %s levels", f, nlev)
    }, character(1))
    display <- paste0(n_fac, " factors compared (", paste(parts, collapse = ", "), ")")
  } else {
    display <- sprintf("%s factors compared", n_fac)
  }
  list(value = as.numeric(n_fac), display = display)
}

ui_apply_key_op <- function(df, spec) {
  op <- spec$op %||% "n_rows"
  col <- spec$column
  if (identical(op, "n_rows")) {
    return(nrow(df))
  }
  if (identical(op, "top_pct")) {
    return(ui_top_pct_display(df, spec)$value)
  }
  if (identical(op, "factor_level_counts")) {
    return(ui_factor_level_counts_display(df, spec)$value)
  }
  if (is.null(col) || !col %in% names(df)) {
    return(NA_real_)
  }
  if (identical(op, "n_distinct")) {
    return(length(unique(df[[col]][!is.na(df[[col]]) & nzchar(as.character(df[[col]]))])) )
  }
  if (identical(op, "min")) {
    v <- suppressWarnings(as.numeric(df[[col]]))
    v <- v[is.finite(v)]
    if (length(v) == 0L) {
      return(NA_real_)
    }
    return(min(v))
  }
  NA_real_
}

ui_apply_display_template <- function(spec, value, display) {
  tmpl <- spec$display %||% spec$display_template
  if (!is.null(tmpl) && nzchar(tmpl) && is.finite(value)) {
    return(gsub("{value}", as.character(value), tmpl, fixed = TRUE))
  }
  if (!is.null(display) && length(display) == 1L && !is.na(display) && nzchar(display)) {
    return(display)
  }
  if (is.finite(value)) {
    return(paste(value, spec$label %||% spec$id))
  }
  spec$label %||% spec$id
}

ui_eval_key_spec <- function(session_dir, spec) {
  path <- ui_first_glob(session_dir, spec$rel_glob)
  value <- NA_real_
  display <- NA_character_
  op <- spec$op %||% "n_rows"
  if (identical(op, "parse_dual_significant")) {
    if (is.null(path) || is.na(path) || !file.exists(path)) {
      return(list(value = NA_real_, display = NA_character_, path = path, column = NA_character_))
    }
    lines <- readLines(path, warn = FALSE)
    n_sig <- sum(grepl("\\|\\s*Significant", lines, ignore.case = TRUE))
    if (!is.finite(n_sig) || n_sig <= 0) {
      return(list(value = NA_real_, display = NA_character_, path = path, column = NA_character_))
    }
    display <- sprintf("%s significant two-factor effects", n_sig)
    return(list(value = as.numeric(n_sig), display = display, path = path, column = NA_character_))
  }
  if (identical(op, "parse_factor_pvalues")) {
    parsed <- ui_parse_factor_pvalues(path)
    if (nrow(parsed) > 0L) {
      display <- paste(
        sprintf("%s p = %s", parsed$factor, vapply(parsed$p, ui_format_pvalue, character(1))),
        collapse = " \u00b7 "
      )
      value <- parsed$p[[1]]
      return(list(value = value, display = display, path = path, column = NA_character_))
    }
    fb_glob <- spec$fallback_glob
    if (!is.null(fb_glob)) {
      path <- ui_first_glob(session_dir, fb_glob)
      op <- spec$fallback_op %||% "factor_level_counts"
    } else {
      return(list(value = NA_real_, display = NA_character_, path = path, column = NA_character_))
    }
  }
  df <- NULL
  if (!is.na(path) && file.exists(path)) {
    df <- tryCatch(
      utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
      error = function(e) NULL
    )
  }
  if (!is.null(df)) {
    if (identical(op, "top_pct")) {
      got <- ui_top_pct_display(df, spec)
      value <- got$value
      display <- got$display
      if (!is.null(spec$unit_note) && !is.na(display) && nzchar(display)) {
        display <- paste0(display, " (", spec$unit_note, ")")
      }
    } else if (identical(op, "factor_level_counts")) {
      got <- ui_factor_level_counts_display(df, spec)
      value <- got$value
      display <- got$display
    } else {
      value <- ui_apply_key_op(df, spec)
    }
  }
  display <- ui_apply_display_template(spec, value, display)
  list(
    value = as.numeric(value)[1],
    display = display,
    path = path,
    column = spec$column %||% spec$group_column %||% NA_character_
  )
}

#' Read configured key numbers from a session directory
#'
#' @param session_dir Path to one session.
#' @param module Canonical task name.
#' @return Data frame with `id`, `label`, `value`, `source_file`, `column`.
#' @export
ui_read_key_numbers <- function(session_dir, module) {
  module <- ui_canonical_module(module)
  specs <- ui_load_key_number_specs()
  items <- specs$modules[[module]]
  empty <- data.frame(
    id = character(), label = character(), value = numeric(),
    display = character(), source_file = character(), column = character(),
    stringsAsFactors = FALSE
  )
  if (is.null(items) || length(items) == 0L) {
    return(empty)
  }
  if (!is.null(names(items))) {
    items <- list(items)
  }
  rows <- lapply(items, function(spec) {
    got <- ui_eval_key_spec(session_dir, spec)
    data.frame(
      id = spec$id %||% NA_character_,
      label = spec$label %||% spec$id,
      value = as.numeric(got$value),
      display = as.character(got$display),
      source_file = if (is.na(got$path)) NA_character_ else got$path,
      column = got$column,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  keep <- is.finite(out$value) |
    (!is.na(out$display) & nzchar(out$display) & out$display != out$id & out$display != out$label)
  out[keep, , drop = FALSE]
}

#' One-line key numbers for cards and the Analysis bar
#'
#' @param kn Output of [ui_read_key_numbers()].
#' @param previous Optional previous-session key numbers for deltas.
#' @param with_delta If `TRUE`, append signed change versus `previous`.
#' @return A single character string.
#' @keywords internal
ui_format_key_line <- function(kn, previous = NULL, with_delta = FALSE) {
  if (is.null(kn) || nrow(kn) == 0L) {
    return("")
  }
  if (!"display" %in% names(kn)) {
    kn$display <- ifelse(
      is.na(kn$value),
      kn$label,
      paste(kn$value, kn$label)
    )
  }
  pieces <- vapply(seq_len(nrow(kn)), function(i) {
    text <- kn$display[[i]]
    if (!nzchar(as.character(text)[1]) || is.na(text)) {
      text <- paste(kn$value[[i]], kn$label[[i]])
    }
    if (isTRUE(with_delta) && !is.null(previous) && nrow(previous) > 0L &&
        "value" %in% names(previous) && is.finite(kn$value[[i]])) {
      hit <- previous[previous$id == kn$id[[i]], , drop = FALSE]
      if (nrow(hit) > 0L && is.finite(hit$value[[1]])) {
        delta <- kn$value[[i]] - hit$value[[1]]
        sign <- if (delta > 0) "+" else ""
        text <- sprintf("%s (%s%s vs previous)", text, sign, delta)
      }
    }
    text
  }, character(1))
  paste(pieces, collapse = " \u00b7 ")
}

#' List plot and table files that exist for a module
#'
#' PNG files are listed before PDF. Only paths that exist are returned.
#'
#' @export
#' @param session_dir Path to one session directory.
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_list_module_artifacts <- function(session_dir, module) {
  module <- ui_canonical_module(module)
  plots_root <- file.path(session_dir, "results", "plots")
  empty <- data.frame(
    path = character(), kind = character(), name = character(),
    stringsAsFactors = FALSE
  )
  if (!dir.exists(plots_root)) {
    return(empty)
  }
  prefix <- switch(
    module,
    M01_distribution = "M01_",
    M02_comparative = "M02_",
    M03_hotspot = "M03_",
    M04_igs_hotspot = "M04_",
    M05_hotspot_ideogram = "M05_",
    reporting = "summary_figure",
    "NOMATCH_"
  )
  all_files <- list.files(plots_root, recursive = TRUE, full.names = TRUE)
  bn <- basename(all_files)
  keep <- startsWith(bn, prefix)
  all_files <- all_files[keep]
  kind <- ifelse(grepl("\\.png$", all_files, ignore.case = TRUE), "png",
                 ifelse(grepl("\\.pdf$", all_files, ignore.case = TRUE), "pdf",
                        ifelse(grepl("\\.svg$", all_files, ignore.case = TRUE), "svg",
                               ifelse(grepl("\\.csv$", all_files, ignore.case = TRUE), "csv",
                                      ifelse(grepl("\\.txt$", all_files, ignore.case = TRUE), "txt",
                                             ifelse(grepl("\\.ya?ml$", all_files, ignore.case = TRUE), "yaml", "other"))))))
  out <- data.frame(
    path = all_files,
    kind = kind,
    name = basename(all_files),
    stringsAsFactors = FALSE
  )
  # Text files are listed for the summary job only (its draft legend).
  keep_kinds <- c("png", "pdf", "svg", "csv", if (identical(module, "reporting")) "txt")
  out <- out[out$kind %in% keep_kinds, , drop = FALSE]
  ord <- match(out$kind, c("png", "pdf", "svg", "csv", "txt"))
  out[order(ord, out$name), , drop = FALSE]
}

#' Map log progress to idle/queued/running/done/failed
#'
#' Incomplete sessions without a summary are never `done`.
#'
#' @export
#' @param session_status Session status list, or `NULL`.
#' @param progress Task progress read from the run log.
#' @param module Module id or alias, for example `"M03_hotspot"`.
ui_module_card_status <- function(session_status, progress, module) {
  module <- ui_canonical_module(module)
  if (is.null(session_status)) {
    return("idle")
  }
  st <- session_status$status %||% "unknown"
  if (identical(st, "failed") || identical(st, "interrupted")) {
    return("failed")
  }
  if (identical(st, "complete")) {
    errs <- ui_log_error_lines(session_status$log_path)
    missing <- session_status$artifact_gaps$missing %||% character()
    if (length(errs) > 0L || length(missing) > 0L) {
      return("warn")
    }
    return("done")
  }
  if (!is.null(progress) && nrow(progress) > 0L) {
    tasks <- vapply(progress$task, ui_canonical_module, character(1))
    mod_rows <- progress[tasks == module, , drop = FALSE]
    if (nrow(mod_rows) > 0L && any(mod_rows$event %in% c("failed", "error"))) {
      return("failed")
    }
    if (any(progress$event == "start")) {
      return("running")
    }
  }
  if (identical(st, "incomplete")) {
    return("running")
  }
  "queued"
}

ui_assign_catalog_value <- function(cfg, entry, value) {
  paths <- unique(c(entry$config_key_path, entry$apply_to %||% character(0)))
  if (ui_is_select_pairs_entry(entry)) {
    value <- ui_normalize_dual_factor_pairs(value)
  }
  for (path in paths) {
    cfg <- ui_config_assign(cfg, path, value)
  }
  cfg
}

ui_is_select_pairs_entry <- function(entry) {
  identical(entry$control %||% "", "select_pairs") ||
    identical(entry$id %||% "", "m02_dual_factor") ||
    grepl("(^|\\.)dual_factor$", entry$config_key_path %||% "")
}

ui_dual_factor_pair_token <- function(a, b) {
  paste(as.character(a)[1], as.character(b)[1], sep = "|")
}

ui_dual_factor_pair_label <- function(pair) {
  paste(pair[[1]], pair[[2]], sep = " \u00d7 ")
}

#' Normalise two-factor pairs for M02 (`dual_factor`)
#'
#' Accepts a list of length-2 character vectors, YAML nested lists, or a legacy
#' comma-separated string such as `"a, b, c, d"` (split into consecutive pairs).
#' Identical-factor pairs and duplicates are dropped. When `choices` is set,
#' pairs that use an unavailable factor are dropped.
#'
#' @param x Raw dual-factor value from the catalog widget, YAML, or saved state.
#' @param choices Optional character vector of allowed factor names.
#' @return A list of length-2 character vectors.
#' @keywords internal
ui_normalize_dual_factor_pairs <- function(x, choices = NULL) {
  pairs <- list()
  add_pair <- function(a, b) {
    a <- trimws(as.character(a)[1])
    b <- trimws(as.character(b)[1])
    if (!nzchar(a) || !nzchar(b) || identical(a, b)) {
      return(invisible(NULL))
    }
    if (!is.null(choices) && length(choices) > 0L) {
      ch <- as.character(choices)
      if (!a %in% ch || !b %in% ch) {
        return(invisible(NULL))
      }
    }
    token <- ui_dual_factor_pair_token(a, b)
    have <- vapply(pairs, function(p) ui_dual_factor_pair_token(p[[1]], p[[2]]), character(1))
    if (token %in% have) {
      return(invisible(NULL))
    }
    pairs <<- c(pairs, list(c(a, b)))
    invisible(NULL)
  }
  add_from_atomic <- function(vals) {
    vals <- trimws(as.character(unlist(vals, use.names = FALSE)))
    vals <- vals[!is.na(vals) & nzchar(vals)]
    if (length(vals) < 2L) {
      return(invisible(NULL))
    }
    if (length(vals) %% 2L == 1L) {
      vals <- vals[-length(vals)]
    }
    i <- 1L
    while (i < length(vals)) {
      add_pair(vals[[i]], vals[[i + 1L]])
      i <- i + 2L
    }
    invisible(NULL)
  }

  if (is.null(x) || length(x) == 0L) {
    return(pairs)
  }

  if (is.character(x) && length(x) == 1L) {
    raw <- trimws(x)
    if (!nzchar(raw)) {
      return(pairs)
    }
    if (grepl("|", raw, fixed = TRUE)) {
      bits <- strsplit(raw, ";", fixed = TRUE)[[1]]
      for (bit in bits) {
        ab <- strsplit(trimws(bit), "|", fixed = TRUE)[[1]]
        if (length(ab) >= 2L) {
          add_pair(ab[[1]], ab[[2]])
        }
      }
      return(pairs)
    }
    add_from_atomic(strsplit(raw, ",", fixed = TRUE)[[1]])
    return(pairs)
  }

  if (is.list(x)) {
    for (item in x) {
      vals <- unlist(item, use.names = FALSE)
      if (length(vals) >= 2L) {
        add_pair(vals[[1]], vals[[2]])
      } else if (is.character(item) && length(item) == 1L && grepl("[,|]", item)) {
        nested <- ui_normalize_dual_factor_pairs(item, choices = NULL)
        for (p in nested) {
          add_pair(p[[1]], p[[2]])
        }
      }
    }
    return(pairs)
  }

  add_from_atomic(x)
  pairs
}

ui_serialize_dual_factor_pairs <- function(x) {
  pairs <- ui_normalize_dual_factor_pairs(x)
  if (length(pairs) == 0L) {
    return("")
  }
  paste(vapply(pairs, function(p) ui_dual_factor_pair_token(p[[1]], p[[2]]), character(1)), collapse = ";")
}

ui_format_dual_factor_pairs <- function(x) {
  pairs <- ui_normalize_dual_factor_pairs(x)
  if (length(pairs) == 0L) {
    return("n/a")
  }
  paste(vapply(pairs, ui_dual_factor_pair_label, character(1)), collapse = "; ")
}

ui_dual_factor_choice_labels <- function(pairs) {
  pairs <- ui_normalize_dual_factor_pairs(pairs)
  if (length(pairs) == 0L) {
    return(character())
  }
  tokens <- vapply(pairs, function(p) ui_dual_factor_pair_token(p[[1]], p[[2]]), character(1))
  names(tokens) <- vapply(pairs, ui_dual_factor_pair_label, character(1))
  tokens
}
