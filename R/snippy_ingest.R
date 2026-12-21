#' Scan a Snippy output tree for per-sample `snps.tab` files
#'
#' Expected layout: `<root>/<species>/<sample>/snps.tab`. Species-level
#' `core.*` files are ignored. Sample identifiers are directory names kept as
#' character (leading zeros are preserved).
#'
#' @param root Root directory of Snippy results.
#' @return A data frame with `sample_id`, `species`, `path`, and `status`
#'   (`ok`, `empty_header_only`, or `missing`).
#' @export
scan_snippy_samples <- function(root) {
  if (missing(root) || !nzchar(as.character(root)[1])) {
    stop("`root` is required.", call. = FALSE)
  }
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  species_dirs <- list.dirs(root, recursive = FALSE, full.names = TRUE)
  species_dirs <- species_dirs[!grepl("(^|/)core", basename(species_dirs), ignore.case = TRUE)]
  rows <- list()
  for (sp_dir in species_dirs) {
    species <- basename(sp_dir)
    sample_dirs <- list.dirs(sp_dir, recursive = FALSE, full.names = TRUE)
    sample_dirs <- sample_dirs[!startsWith(basename(sample_dirs), "core")]
    if (length(sample_dirs) == 0L) {
      next
    }
    for (sm_dir in sample_dirs) {
      sample_id <- basename(sm_dir)
      tab_path <- file.path(sm_dir, "snps.tab")
      status <- "ok"
      if (!file.exists(tab_path)) {
        status <- "missing"
      } else {
        nline <- length(readLines(tab_path, warn = FALSE, n = 3L))
        if (nline <= 1L) {
          status <- "empty_header_only"
        }
      }
      rows[[length(rows) + 1L]] <- data.frame(
        sample_id = sample_id,
        species = species,
        path = tab_path,
        status = status,
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) == 0L) {
    return(data.frame(
      sample_id = character(),
      species = character(),
      path = character(),
      status = character(),
      stringsAsFactors = FALSE
    ))
  }
  do.call(rbind, rows)
}

snippy_tab_columns <- function() {
  c(
    "CHROM", "POS", "TYPE", "REF", "ALT", "EVIDENCE", "FTYPE", "STRAND",
    "NT_POS", "AA_POS", "EFFECT", "LOCUS_TAG", "GENE", "PRODUCT"
  )
}

snippy_output_columns <- function() {
  c(
    "sample_id", "species", "position", "var_type", "ref_allele", "alt_allele",
    "evidence", "region_type", "strand", "nt_pos", "aa_pos",
    "functional_annotation", "locus_tag", "gene", "product", "chrom"
  )
}

read_one_snps_tab <- function(path, sample_id, species) {
  cols <- snippy_tab_columns()
  if (!file.exists(path)) {
    return(NULL)
  }
  raw <- utils::read.delim(
    path,
    header = TRUE,
    sep = "\t",
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE,
    colClasses = "character",
    check.names = FALSE
  )
  if (nrow(raw) == 0L) {
    return(NULL)
  }
  missing <- setdiff(cols, names(raw))
  if (length(missing) > 0L) {
    for (nm in missing) raw[[nm]] <- NA_character_
  }
  data.frame(
    sample_id = as.character(sample_id),
    species = as.character(species),
    position = raw$POS,
    var_type = raw$TYPE,
    ref_allele = raw$REF,
    alt_allele = raw$ALT,
    evidence = raw$EVIDENCE,
    region_type = raw$FTYPE,
    strand = raw$STRAND,
    nt_pos = raw$NT_POS,
    aa_pos = raw$AA_POS,
    functional_annotation = raw$EFFECT,
    locus_tag = raw$LOCUS_TAG,
    gene = raw$GENE,
    product = raw$PRODUCT,
    chrom = raw$CHROM,
    stringsAsFactors = FALSE
  )
}

#' Merge per-sample Snippy `snps.tab` files
#'
#' Drops `CHROM` from the analysis table after storing it as `chrom` for N2.
#' Prepends `sample_id` and `species`. `ins`/`del` type labels are kept as-is.
#'
#' @param samples A sample table from [scan_snippy_samples()] or a root path.
#' @return A list with `data`, `sample_table`, and `species_summary`.
#' @export
merge_snippy_tabs <- function(samples) {
  if (is.character(samples) && length(samples) == 1L) {
    samples <- scan_snippy_samples(samples)
  }
  if (!is.data.frame(samples)) {
    stop("`samples` must be a data frame or a directory path.", call. = FALSE)
  }
  chunks <- list()
  for (i in seq_len(nrow(samples))) {
    row <- samples[i, ]
    if (!identical(row$status, "ok")) {
      next
    }
    piece <- read_one_snps_tab(row$path, row$sample_id, row$species)
    if (!is.null(piece) && nrow(piece) > 0L) {
      chunks[[length(chunks) + 1L]] <- piece
    }
  }
  data <- if (length(chunks) == 0L) {
    empty <- as.data.frame(
      stats::setNames(
        replicate(length(snippy_output_columns()), character(), simplify = FALSE),
        snippy_output_columns()
      ),
      stringsAsFactors = FALSE
    )
    empty
  } else {
    do.call(rbind, chunks)
  }
  summary <- samples %>%
    dplyr::group_by(.data$species) %>%
    dplyr::summarise(
      n_samples = dplyr::n(),
      n_zero_variant = sum(.data$status == "empty_header_only"),
      n_missing = sum(.data$status == "missing"),
      n_with_variants = sum(.data$status == "ok"),
      .groups = "drop"
    )
  list(
    data = data,
    sample_table = samples,
    species_summary = as.data.frame(summary)
  )
}

blank_to_na <- function(x) {
  x <- as.character(x)
  x[is.na(x) | trimws(x) == ""] <- NA_character_
  x
}

qc_log_row <- function(rule, original, new_value, n_rows, action, extra = "") {
  data.frame(
    rule = rule,
    original = if (is.null(original) || length(original) == 0L) NA_character_ else as.character(original)[1],
    new_value = if (is.null(new_value) || length(new_value) == 0L) NA_character_ else as.character(new_value)[1],
    n_rows = as.integer(n_rows),
    action = action,
    detail = extra,
    stringsAsFactors = FALSE
  )
}

normalize_gene_q6 <- function(gene) {
  g <- trimws(as.character(gene))
  g[is.na(g) | g == ""] <- NA_character_
  g <- gsub("[[:space:]]+$", "", g)
  g <- gsub(" tRNA$", "", g, ignore.case = TRUE)
  g <- gsub("-fragment$", "", g, ignore.case = TRUE)
  g <- gsub("^(rrn[0-9.]+)[Ss]$", "\\1", g)
  trn <- grepl("^trn", g)
  g[trn] <- vapply(g[trn], function(x) {
    parts <- strsplit(x, "-", fixed = TRUE)[[1]]
    if (length(parts) >= 2L) {
      parts[length(parts)] <- chartr("T", "U", parts[length(parts)])
      paste(parts, collapse = "-")
    } else {
      x
    }
  }, character(1))
  g
}

levenshtein1 <- function(a, b) {
  a <- as.character(a)
  b <- as.character(b)
  if (a == b) {
    return(TRUE)
  }
  if (abs(nchar(a) - nchar(b)) > 1L) {
    return(FALSE)
  }
  utils::adist(a, b)[1, 1] <= 1
}

default_gene_synonyms <- function() {
  c(pafI = "ycf3", pafII = "ycf4")
}

empty_q7_pairs <- function() {
  data.frame(
    gene_a = character(),
    gene_b = character(),
    type = character(),
    n_rows = integer(),
    species_a = character(),
    species_b = character(),
    one_click = logical(),
    stringsAsFactors = FALSE
  )
}

#' Standard plastid gene names used to block W2 edit-distance pairing
#'
#' Primary source: packaged `inst/config/gene_function_map.csv` (`gene_id`).
#' Extras: `inst/extdata/plastid_standard_gene_extras.txt` (synonyms and
#' rRNA S-suffix spellings not in the function map). tRNA names with an
#' anticodon (`trnD-GUC`) match if the `trnD` stem is in the table.
#'
#' @return Character vector of canonical names.
#' @keywords internal
load_standard_plastid_gene_names <- function() {
  map_path <- system.file("config", "gene_function_map.csv", package = "cpopvar")
  if (!nzchar(map_path) || !file.exists(map_path)) {
    map_path <- file.path("inst", "config", "gene_function_map.csv")
  }
  names_out <- character()
  if (file.exists(map_path)) {
    mp <- utils::read.csv(map_path, stringsAsFactors = FALSE)
    if ("gene_id" %in% names(mp)) {
      names_out <- c(names_out, blank_to_na(mp$gene_id))
    }
  }
  extra_path <- system.file("extdata", "plastid_standard_gene_extras.txt", package = "cpopvar")
  if (!nzchar(extra_path) || !file.exists(extra_path)) {
    extra_path <- file.path("inst", "extdata", "plastid_standard_gene_extras.txt")
  }
  if (file.exists(extra_path)) {
    extra <- readLines(extra_path, warn = FALSE)
    extra <- extra[!grepl("^\\s*#", extra)]
    extra <- trimws(extra)
    extra <- extra[nzchar(extra)]
    names_out <- c(names_out, extra)
  }
  unique(na.omit(names_out))
}

is_standard_plastid_gene <- function(name, standards) {
  name <- as.character(name)[1]
  if (is.na(name) || !nzchar(name)) {
    return(FALSE)
  }
  if (name %in% standards) {
    return(TRUE)
  }
  if (tolower(name) %in% tolower(standards)) {
    return(TRUE)
  }
  if (grepl("^trn[A-Za-z]", name)) {
    stem <- sub("-.*$", "", name)
    stem <- sub(" tRNA$", "", stem, ignore.case = TRUE)
    if (stem %in% standards || tolower(stem) %in% tolower(standards)) {
      return(TRUE)
    }
  }
  FALSE
}

q7_pair_id <- function(a, b) {
  paste(a, b, sep = "|")
}

find_q7_pairs <- function(data, standards = NULL) {
  out <- empty_q7_pairs()
  if (is.null(data) || nrow(data) == 0L || !"gene" %in% names(data)) {
    return(out)
  }
  standards <- standards %||% load_standard_plastid_gene_names()
  syn <- default_gene_synonyms()
  genes <- unique(na.omit(blank_to_na(data$gene)))
  if (length(genes) < 2L) {
    return(out)
  }
  species_of <- function(g) {
    unique(as.character(data$species[!is.na(data$gene) & data$gene == g]))
  }
  n_of <- function(g) {
    sum(!is.na(data$gene) & data$gene == g)
  }
  rows <- list()
  lower <- tolower(genes)
  for (i in seq_along(genes)) {
    for (j in seq_along(genes)) {
      if (j <= i) {
        next
      }
      gi <- genes[[i]]
      gj <- genes[[j]]
      sp_i <- species_of(gi)
      sp_j <- species_of(gj)
      if (length(intersect(sp_i, sp_j)) > 0L) {
        next
      }
      type <- NA_character_
      if (lower[[i]] == lower[[j]] && gi != gj) {
        type <- "case"
      } else if (gsub("[0-9]+$", "", gi) == gsub("[0-9]+$", "", gj) &&
                   gi != gj && grepl("[0-9]$", gi) != grepl("[0-9]$", gj)) {
        type <- "numeric_suffix"
      } else if ((gi %in% names(syn) && syn[[gi]] == gj) ||
                   (gj %in% names(syn) && syn[[gj]] == gi)) {
        type <- "synonym"
      } else if (levenshtein1(gi, gj)) {
        type <- "edit_distance"
      }
      if (is.na(type)) {
        next
      }
      if (identical(type, "edit_distance") &&
            is_standard_plastid_gene(gi, standards) &&
            is_standard_plastid_gene(gj, standards)) {
        next
      }
      rows[[length(rows) + 1L]] <- data.frame(
        gene_a = gi,
        gene_b = gj,
        type = type,
        n_rows = as.integer(n_of(gi) + n_of(gj)),
        species_a = paste(sp_i, collapse = ","),
        species_b = paste(sp_j, collapse = ","),
        one_click = type != "edit_distance",
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) == 0L) {
    return(out)
  }
  do.call(rbind, rows)
}

#' Run annotation QC on merged Snippy variants (E / W / F / N codes)
#'
#' @param data Merged table from [merge_snippy_tabs()].
#' @param sample_table Sample inventory from [scan_snippy_samples()].
#' @param apply_suggestions If `TRUE`, apply F4, F5, and one-click W2
#'   types (case, numeric suffix, synonym). Edit-distance W2 pairs are
#'   applied only when listed in `confirm_edit_distance`.
#' @param confirm_edit_distance Character vector of `gene_a|gene_b` ids to
#'   apply for W2 edit-distance pairs. Ignored unless `apply_suggestions`.
#' @param cds_span_bp W10 threshold for CDS coordinate span (default 20000).
#' @param genome_lengths Optional named numeric vector of species genome lengths for W7.
#' @return A list with `data`, `log`, `summary`, `q7_pairs`, and `species_counts`.
#' @export
qc_snippy_variants <- function(data,
                               sample_table = NULL,
                               apply_suggestions = FALSE,
                               confirm_edit_distance = character(),
                               cds_span_bp = 20000,
                               genome_lengths = NULL) {
  if (is.null(data) || nrow(data) == 0L) {
    empty_log <- qc_log_row("none", NA, NA, 0L, "none")
    empty_log <- empty_log[0, ]
    return(list(
      data = data,
      log = empty_log,
      summary = snippy_qc_summary_from_log(empty_log),
      q7_pairs = empty_q7_pairs(),
      species_counts = if (is.null(sample_table)) data.frame() else sample_table
    ))
  }
  out <- data
  out$region_type <- blank_to_na(out$region_type)
  out$gene <- blank_to_na(out$gene)
  out$functional_annotation <- blank_to_na(out$functional_annotation)
  logs <- list()

  if ("chrom" %in% names(out)) {
    chrom <- as.character(out$chrom)
    folder_species <- as.character(out$species)
    q1 <- !is.na(chrom) & !is.na(folder_species) & chrom != folder_species
    if (any(q1)) {
      orig <- unique(chrom[q1])
      logs[[length(logs) + 1L]] <- qc_log_row(
        "N2", paste(orig, collapse = ","), "sample-table species",
        sum(q1), "note",
        "CHROM truncated or case mismatch; species kept from sample folder"
      )
    }
  }

  logs[[length(logs) + 1L]] <- qc_log_row(
    "N3", NA, NA, nrow(out), "note",
    "sample_id kept as character (leading zeros preserved)"
  )

  q3 <- is.na(out$region_type)
  if (any(q3)) {
    logs[[length(logs) + 1L]] <- qc_log_row("F2", "<empty>", "intergenic", sum(q3), "auto")
    out$region_type[q3] <- "intergenic"
  }

  q4 <- !is.na(out$region_type) & out$region_type == "repeat_region" & is.na(out$gene)
  if (any(q4)) {
    logs[[length(logs) + 1L]] <- qc_log_row("F3", "repeat_region", "intergenic", sum(q4), "auto")
    out$region_type[q4] <- "intergenic"
  }

  q5a <- !is.na(out$region_type) & out$region_type == "intron" &
    !is.na(out$gene) & grepl("^trn", out$gene)
  if (any(q5a)) {
    logs[[length(logs) + 1L]] <- qc_log_row("F1", "intron", "tRNA-intron", sum(q5a), "auto")
    out$region_type[q5a] <- "tRNA-intron"
  }
  q5b <- !is.na(out$region_type) & out$region_type == "tRNA"
  if (any(q5b)) {
    logs[[length(logs) + 1L]] <- qc_log_row("F1", "tRNA", "tRNA-CDS", sum(q5b), "auto")
    out$region_type[q5b] <- "tRNA-CDS"
  }
  q5c <- !is.na(out$region_type) & out$region_type == "exon"
  if (any(q5c)) {
    new_rt <- ifelse(!is.na(out$gene[q5c]) & grepl("^trn", out$gene[q5c]), "tRNA-CDS", "CDS")
    n_trna <- sum(new_rt == "tRNA-CDS")
    n_cds <- sum(new_rt == "CDS")
    if (n_cds > 0L) {
      logs[[length(logs) + 1L]] <- qc_log_row("F1", "exon", "CDS", n_cds, "auto")
    }
    if (n_trna > 0L) {
      logs[[length(logs) + 1L]] <- qc_log_row("F1", "exon", "tRNA-CDS", n_trna, "auto")
    }
    out$region_type[q5c] <- new_rt
  }

  q6_new <- normalize_gene_q6(out$gene)
  q6 <- !is.na(out$gene) & !is.na(q6_new) & out$gene != q6_new
  if (any(q6)) {
    pairs <- unique(paste(out$gene[q6], q6_new[q6], sep = " -> "))
    logs[[length(logs) + 1L]] <- qc_log_row(
      "F4", paste(pairs, collapse = "; "), NA, sum(q6),
      if (isTRUE(apply_suggestions)) "applied" else "suggest"
    )
    if (isTRUE(apply_suggestions)) {
      out$gene[q6] <- q6_new[q6]
    }
  }

  syn <- default_gene_synonyms()
  q7_pairs <- find_q7_pairs(out)
  confirm_ids <- unique(as.character(confirm_edit_distance %||% character()))
  if (nrow(q7_pairs) > 0L) {
    for (k in seq_len(nrow(q7_pairs))) {
      pair <- q7_pairs[k, ]
      apply_this <- FALSE
      if (isTRUE(apply_suggestions)) {
        if (isTRUE(pair$one_click)) {
          apply_this <- TRUE
        } else {
          pid <- q7_pair_id(pair$gene_a, pair$gene_b)
          pid_rev <- q7_pair_id(pair$gene_b, pair$gene_a)
          apply_this <- pid %in% confirm_ids || pid_rev %in% confirm_ids
        }
      }
      logs[[length(logs) + 1L]] <- qc_log_row(
        "W2", pair$gene_a, pair$gene_b, pair$n_rows,
        if (apply_this) "applied" else "suggest",
        pair$type
      )
      if (apply_this) {
        keep <- pair$gene_a
        drop <- pair$gene_b
        if (drop %in% names(syn)) {
          keep <- syn[[drop]]
        } else if (keep %in% names(syn)) {
          keep <- syn[[keep]]
          drop <- pair$gene_a
        } else if (identical(pair$type, "edit_distance")) {
          std <- load_standard_plastid_gene_names()
          a_std <- is_standard_plastid_gene(pair$gene_a, std)
          b_std <- is_standard_plastid_gene(pair$gene_b, std)
          if (b_std && !a_std) {
            keep <- pair$gene_b
            drop <- pair$gene_a
          } else if (a_std && !b_std) {
            keep <- pair$gene_a
            drop <- pair$gene_b
          } else if (nchar(pair$gene_b) < nchar(pair$gene_a)) {
            keep <- pair$gene_b
            drop <- pair$gene_a
          }
        } else if (nchar(pair$gene_b) < nchar(pair$gene_a)) {
          keep <- pair$gene_b
          drop <- pair$gene_a
        }
        out$gene[out$gene == drop] <- keep
      }
    }
  }

  q8 <- !is.na(out$region_type) & out$region_type != "intergenic" & is.na(out$gene)
  if (any(q8)) {
    logs[[length(logs) + 1L]] <- qc_log_row(
      "W8", out$region_type[q8][1], NA, sum(q8), "warn",
      "non-intergenic FTYPE with empty GENE"
    )
  }

  q9 <- (is.na(out$region_type) | out$region_type == "intergenic") &
    !is.na(out$functional_annotation) &
    grepl("^intron_variant", out$functional_annotation)
  if (any(q9)) {
    logs[[length(logs) + 1L]] <- qc_log_row(
      "F5", "intron_variant", "intergenic_variant", sum(q9),
      if (isTRUE(apply_suggestions)) "applied" else "suggest"
    )
    if (isTRUE(apply_suggestions)) {
      out$functional_annotation[q9] <- sub(
        "^intron_variant", "intergenic_variant", out$functional_annotation[q9]
      )
    }
  }

  pos_num <- suppressWarnings(as.numeric(out$position))
  cds <- !is.na(out$region_type) & out$region_type == "CDS" & !is.na(out$gene)
  if (any(cds)) {
    span <- stats::aggregate(
      pos_num[cds],
      by = list(species = out$species[cds], gene = out$gene[cds]),
      FUN = function(z) {
        z <- z[is.finite(z)]
        if (length(z) == 0L) 0 else max(z) - min(z)
      }
    )
    names(span)[3] <- "span"
    wide <- span[span$span > cds_span_bp, , drop = FALSE]
    if (nrow(wide) > 0L) {
      logs[[length(logs) + 1L]] <- qc_log_row(
        "W10", paste(wide$gene, collapse = ","), NA, nrow(wide), "warn",
        sprintf("CDS variant span > %s bp", cds_span_bp)
      )
    }
  }

  key <- paste(out$species, out$position, sep = "\t")
  gene_ft <- paste(out$gene, out$region_type, sep = "\t")
  q11_n <- 0L
  if (length(key) > 0L) {
    split_ft <- split(gene_ft, key)
    q11_n <- sum(vapply(split_ft, function(v) length(unique(v)) > 1L, logical(1)))
  }
  if (q11_n > 0L) {
    logs[[length(logs) + 1L]] <- qc_log_row(
      "W4", NA, NA, q11_n, "warn",
      "same species+position has conflicting GENE/FTYPE across samples"
    )
  }

  dup_key <- paste(out$sample_id, out$position, out$ref_allele, out$alt_allele, sep = "\t")
  q12_dup <- duplicated(dup_key) | duplicated(dup_key, fromLast = TRUE)
  if (any(q12_dup)) {
    logs[[length(logs) + 1L]] <- qc_log_row(
      "W1", NA, NA, sum(q12_dup), "warn",
      "duplicate sample+position+REF+ALT"
    )
  }
  if (!is.null(genome_lengths)) {
    too_far <- is.finite(pos_num) & !is.na(out$species) &
      out$species %in% names(genome_lengths) &
      pos_num > as.numeric(genome_lengths[out$species])
    if (any(too_far)) {
      logs[[length(logs) + 1L]] <- qc_log_row(
        "W7", NA, NA, sum(too_far), "warn",
        "position exceeds reference length"
      )
    }
  }

  is_cds_row <- !is.na(out$region_type) & out$region_type == "CDS"
  if (!any(is_cds_row)) {
    n_sp <- length(unique(out$species[!is.na(out$species) & nzchar(as.character(out$species))]))
    logs[[length(logs) + 1L]] <- qc_log_row(
      "E2", NA, NA, max(n_sp, 1L), "error",
      "no CDS variants after term mapping"
    )
  }

  log_df <- if (length(logs) == 0L) {
    qc_log_row("none", NA, NA, 0L, "none")[0, ]
  } else {
    do.call(rbind, logs)
  }
  list(
    data = out,
    log = log_df,
    summary = snippy_qc_summary_from_log(log_df, sample_table),
    q7_pairs = q7_pairs,
    species_counts = if (is.null(sample_table)) NULL else {
      sample_table %>%
        dplyr::group_by(.data$species) %>%
        dplyr::summarise(
          n_samples = dplyr::n(),
          n_zero_variant = sum(.data$status == "empty_header_only"),
          n_missing = sum(.data$status == "missing"),
          .groups = "drop"
        )
    }
  )
}

snippy_qc_summary_from_log <- function(log_df, sample_table = NULL) {
  auto_fixed <- if (is.null(log_df) || nrow(log_df) == 0L) {
    0L
  } else {
    as.integer(sum(log_df$n_rows[log_df$rule %in% c("F1", "F2", "F3") &
                                   log_df$action == "auto"]))
  }
  gene_names <- if (is.null(log_df) || nrow(log_df) == 0L) {
    0L
  } else {
    as.integer(sum(log_df$n_rows[log_df$rule %in% c("F4", "W2", "F5")]))
  }
  e_rules <- if (is.null(log_df) || nrow(log_df) == 0L) {
    0L
  } else {
    as.integer(sum(log_df$n_rows[startsWith(as.character(log_df$rule), "E") |
                                   log_df$action == "error"]))
  }
  n_samples <- if (is.null(sample_table)) NA_integer_ else nrow(sample_table)
  n_zero <- if (is.null(sample_table)) {
    NA_integer_
  } else {
    sum(sample_table$status == "empty_header_only")
  }
  list(
    auto_fixed = auto_fixed,
    gene_names_to_confirm = gene_names,
    must_fix = e_rules,
    n_samples = n_samples,
    n_zero_variant = n_zero,
    can_use_as_main_data = e_rules == 0L
  )
}

#' Summarise QC counts for the Snippy UI
#'
#' @param qc Result of [qc_snippy_variants()].
#' @return Named list with `auto_fixed`, `gene_names_to_confirm`, `must_fix`.
#' @export
snippy_qc_summary <- function(qc) {
  qc$summary
}

#' Apply one-click QC suggestions (F4, W2 case/suffix/synonym, F5)
#'
#' Edit-distance W2 pairs are not applied unless passed in
#' `confirm_edit_distance`.
#'
#' @inheritParams qc_snippy_variants
#' @export
#' @param ... Currently unused; kept for compatibility.
apply_snippy_suggestions <- function(data,
                                     sample_table = NULL,
                                     confirm_edit_distance = character(),
                                     ...) {
  qc_snippy_variants(
    data,
    sample_table = sample_table,
    apply_suggestions = TRUE,
    confirm_edit_distance = confirm_edit_distance,
    ...
  )
}

drop_chrom_for_export <- function(data) {
  if ("chrom" %in% names(data)) {
    data$chrom <- NULL
  }
  data
}

#' Write a draft variants CSV plus a QC log CSV
#'
#' @param qc Result of [qc_snippy_variants()].
#' @param data_path Destination for the variants table.
#' @param report_path Destination for the QC log.
#' @return List of written paths.
#' @export
export_snippy_draft <- function(qc, data_path, report_path) {
  data <- drop_chrom_for_export(qc$data)
  dir.create(dirname(data_path), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(report_path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(data, data_path, row.names = FALSE)
  utils::write.csv(qc$log, report_path, row.names = FALSE)
  list(data_path = normalizePath(data_path, winslash = "/", mustWork = TRUE),
       report_path = normalizePath(report_path, winslash = "/", mustWork = TRUE))
}

#' Read a user-corrected variants table
#'
#' All columns are read as character so sample identifiers keep leading zeros.
#'
#' @param path CSV path.
#' @return A data frame.
#' @export
import_snippy_corrections <- function(path) {
  utils::read.csv(path, stringsAsFactors = FALSE, colClasses = "character")
}
