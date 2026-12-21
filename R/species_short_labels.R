############################################################
#### species_short_labels.R - short names for chromosome maps ####
############################################################

#' Species short labels for ideogram axes
#'
#' Prefer `custom_label` from the species-order file. Otherwise genus initial
#' plus a period plus the first three letters of the specific epithet
#' (`G.bil`). Collisions are resolved by lengthening the epithet.
#'
#' @param species Character vector of full names (plot order).
#' @param custom_label_mapping Optional named vector of custom labels.
#' @return Named character vector (names = species).
#' @keywords internal
species_short_labels <- function(species, custom_label_mapping = NULL) {
  species <- as.character(species)
  species <- species[!is.na(species) & nzchar(species)]
  if (!length(species)) {
    return(setNames(character(), character()))
  }
  out <- character(length(species))
  names(out) <- species
  custom <- custom_label_mapping
  if (!is.null(custom)) {
    custom <- stats::setNames(as.character(custom), names(custom))
  }
  for (i in seq_along(species)) {
    sp <- species[[i]]
    lab <- NA_character_
    if (!is.null(custom) && sp %in% names(custom)) {
      cand <- as.character(custom[[sp]])[1]
      if (!is.na(cand) && nzchar(cand)) {
        lab <- cand
      }
    }
    if (is.na(lab)) {
      lab <- species_auto_short_label(sp, n_epithet = 3L)
    }
    out[[i]] <- lab
  }
  used <- out
  n_ep <- 3L
  while (any(duplicated(used)) && n_ep < 12L) {
    n_ep <- n_ep + 1L
    dups <- unique(used[duplicated(used) | duplicated(used, fromLast = TRUE)])
    for (sp in names(used)[used %in% dups]) {
      if (!is.null(custom) && sp %in% names(custom) &&
          nzchar(as.character(custom[[sp]])[1]) &&
          !used[[sp]] %in% dups[duplicated(dups)]) {
        next
      }
      used[[sp]] <- species_auto_short_label(sp, n_epithet = n_ep)
    }
  }
  if (any(duplicated(used))) {
    tab <- table(used)
    for (lab in names(tab)[tab > 1L]) {
      idx <- which(used == lab)
      used[idx] <- paste0(lab, seq_along(idx))
    }
  }
  used
}

species_auto_short_label <- function(species, n_epithet = 3L) {
  sp <- gsub("[[:space:]]+", " ", trimws(as.character(species)[1]))
  bits <- strsplit(sp, " ", fixed = TRUE)[[1]]
  bits <- bits[nzchar(bits)]
  if (!length(bits)) {
    return("sp")
  }
  genus <- bits[[1]]
  g <- toupper(substring(genus, 1L, 1L))
  epi <- if (length(bits) >= 2L) bits[[2]] else bits[[1]]
  epi <- gsub("[^A-Za-z]", "", epi)
  n <- max(1L, as.integer(n_epithet)[1])
  e <- substring(epi, 1L, min(n, nchar(epi)))
  paste0(g, ".", e)
}

#' Replace RIdeogram numeric chromosome labels with short names
#'
#' Input karyotype remains numeric. Only the SVG axis text is rewritten.
#' Labels are rotated -45 degrees so up to 17 names stay readable.
#'
#' @param svg_path Path to `chromosome.svg` (or equivalent).
#' @param id_to_label Named character vector: names are Chr IDs (`"1"`, `"2"`, ...).
#' @return `TRUE` if the file was rewritten.
#' @keywords internal
rideogram_relabel_svg <- function(svg_path, id_to_label) {
  if (!file.exists(svg_path) || is.null(id_to_label) || !length(id_to_label)) {
    return(FALSE)
  }
  txt <- readChar(svg_path, file.info(svg_path)$size, useBytes = TRUE)
  if (!nzchar(txt)) {
    return(FALSE)
  }
  ids <- as.character(names(id_to_label))
  ids <- ids[nzchar(ids)]
  ids <- ids[order(nchar(ids), as.integer(ids), decreasing = TRUE)]
  n <- length(ids)
  fs <- if (n > 12L) 7 else if (n > 8L) 8 else 9
  for (id in ids) {
    lab <- as.character(id_to_label[[id]])[1]
    if (is.na(lab) || !nzchar(lab)) {
      next
    }
    lab_esc <- gsub("&", "&amp;", lab, fixed = TRUE)
    lab_esc <- gsub("<", "&lt;", lab_esc, fixed = TRUE)
    lab_esc <- gsub(">", "&gt;", lab_esc, fixed = TRUE)
    pat <- sprintf(
      "<text x=\"([^\"]+)\" y=\"([^\"]+)\" font-size=\"[^\"]+\" font-family=\"([^\"]+)\" fill=\"([^\"]+)\" >%s</text>",
      id
    )
    repl <- sprintf(
      "<text x=\"\\1\" y=\"\\2\" font-size=\"%s\" font-family=\"\\3\" fill=\"\\4\" text-anchor=\"end\" transform=\"rotate(-45 \\1 \\2)\" >%s</text>",
      fs,
      lab_esc
    )
    txt <- gsub(pat, repl, txt, perl = TRUE)
  }
  con <- file(svg_path, "wb")
  on.exit(close(con), add = TRUE)
  writeChar(txt, con, eos = NULL, useBytes = TRUE)
  TRUE
}

#' Remove the RIdeogram overlaid-heatmap Low/High colour bar
#'
#' Used when the overlaid values are categorical (CDS vs poiGS), so a
#' continuous Low/High bar has no meaning. Marker legends are kept.
#'
#' @param svg_path Path to the RIdeogram SVG.
#' @return `TRUE` if the bar was found and removed.
#' @keywords internal
rideogram_drop_overlay_legend <- function(svg_path) {
  if (!file.exists(svg_path)) {
    return(FALSE)
  }
  txt <- readChar(svg_path, file.info(svg_path)$size, useBytes = TRUE)
  low_pat <- "<text x=\"([^\"]+)\" y=\"[^\"]+\" font-size=\"[^\"]+\" font-family=\"[^\"]+\" fill=\"[^\"]+\" >Low</text>"
  m <- regmatches(txt, regexec(low_pat, txt, perl = TRUE))[[1]]
  if (length(m) < 2L) {
    return(FALSE)
  }
  esc <- function(s) gsub("([.+*?^$(){}|\\[\\]\\\\])", "\\\\\\1", s, perl = TRUE)
  rect_pat <- sprintf(
    "<rect x=\"%s\" y=\"([^\"]+)\" width=\"([^\"]+)\" height=\"([^\"]+)\" style=\"fill:[^\";]*;stroke:none\"/>",
    esc(m[2])
  )
  r <- regmatches(txt, regexec(rect_pat, txt, perl = TRUE))[[1]]
  if (length(r) < 4L) {
    return(FALSE)
  }
  bar_pat <- sprintf(
    "<rect x=\"[^\"]+\" y=\"%s\" width=\"%s\" height=\"%s\" style=\"fill:[^\";]*;stroke:none\"/>\\s*",
    esc(r[2]), esc(r[3]), esc(r[4])
  )
  txt <- gsub(bar_pat, "", txt, perl = TRUE)
  txt <- gsub("<text [^>]*>(Low|High)</text>\\s*", "", txt, perl = TRUE)
  con <- file(svg_path, "wb")
  on.exit(close(con), add = TRUE)
  writeChar(txt, con, eos = NULL, useBytes = TRUE)
  TRUE
}

write_species_chromosome_mapping <- function(path, species, chr_ids, short_labels,
                                             karyotype_length = NA_real_,
                                             display_mode = "IRA_only") {
  df <- data.frame(
    Chr = as.character(chr_ids),
    Species_Name = as.character(species),
    Short_label = as.character(unname(short_labels[as.character(species)])),
    Karyotype_Length = karyotype_length,
    Display_Mode = display_mode,
    stringsAsFactors = FALSE
  )
  utils::write.table(df, file = path, sep = "\t", row.names = FALSE, quote = FALSE)
  invisible(df)
}
