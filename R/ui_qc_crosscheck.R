#' Read-only cross-table QC checks for the local UI (U8a)
#'
#' Does not modify input files. Both Snippy and merged-table entry points
#' call [ui_run_quality_check()].

#' @param path CSV file path.
ui_read_csv_safe <- function(path) {
  if (is.null(path) || !nzchar(as.character(path)[1]) || !file.exists(path)) {
    return(NULL)
  }
  tryCatch(
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )
}

#' Read a CSV with every column as character (leading zeros in sample_id).
#' @param path CSV file path.
ui_read_csv_character <- function(path) {
  if (is.null(path) || !nzchar(as.character(path)[1]) || !file.exists(path)) {
    return(NULL)
  }
  tryCatch(
    utils::read.csv(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      colClasses = "character",
      na.strings = ""
    ),
    error = function(e) NULL
  )
}

ui_variant_col_fallbacks <- function() {
  list(
    sample_id = c("sample_id", "V1"),
    species = c("species", "Species", "V2"),
    position = c("position", "POS", "V3"),
    var_type = c("var_type", "V4"),
    ref_allele = c("ref_allele", "V5"),
    alt_allele = c("alt_allele", "V6"),
    region_type = c("region_type", "FTYPE", "V8"),
    gene = c("gene", "Gene", "GENE", "V14"),
    functional_annotation = c("functional_annotation", "V12")
  )
}

ui_source_col_name <- function(df, mappings, key) {
  maps <- mappings$main_data %||% mappings
  mapped <- NULL
  if (is.list(maps) && !is.null(maps[[key]])) {
    mapped <- as.character(maps[[key]])[1]
  }
  if (!is.null(mapped) && nzchar(mapped) && mapped %in% names(df)) {
    return(mapped)
  }
  hit <- intersect(ui_variant_col_fallbacks()[[key]] %||% key, names(df))
  if (length(hit) == 0L) {
    return(NULL)
  }
  hit[[1]]
}

ui_first_present <- function(df, candidates) {
  if (is.null(df)) {
    return(NULL)
  }
  hit <- intersect(candidates, names(df))
  if (length(hit) == 0L) {
    return(NULL)
  }
  df[[hit[[1]]]]
}

ui_map_col <- function(df, mappings, key, fallbacks) {
  maps <- mappings$main_data %||% mappings
  mapped <- NULL
  if (is.list(maps) && !is.null(maps[[key]])) {
    mapped <- as.character(maps[[key]])[1]
  }
  if (!is.null(mapped) && mapped %in% names(df)) {
    return(df[[mapped]])
  }
  ui_first_present(df, fallbacks)
}

#' Align Geneious / legacy annotation columns with P01 names (Species, Gene).
#'
#' Does not call backend loaders. Mirrors the Sequence Name -> Species rename
#' in P01, keeps tRNA/rRNA rows (QC must still see them), and strips `<>`.
#' @param df Data frame.
ui_standardize_annotations <- function(df) {
  if (is.null(df) || nrow(df) == 0L) {
    return(df)
  }
  nms <- names(df)
  if (!"Species" %in% nms && !"species" %in% nms) {
    seq_col <- intersect(c("Sequence Name", "SequenceName", "sequence_name"), nms)
    if (length(seq_col) > 0L) {
      df$Species <- as.character(df[[seq_col[[1]]]])
    }
  }
  if (!"Gene" %in% nms && "gene" %in% nms) {
    df$Gene <- as.character(df$gene)
  }
  if (!"Intervals" %in% names(df) && "# Intervals" %in% names(df)) {
    df$Intervals <- df[["# Intervals"]]
  }
  if ("Minimum" %in% names(df)) {
    df$Minimum <- suppressWarnings(as.numeric(gsub("[<>]", "", as.character(df$Minimum))))
  }
  if ("Maximum" %in% names(df)) {
    df$Maximum <- suppressWarnings(as.numeric(gsub("[<>]", "", as.character(df$Maximum))))
  }
  if (all(c("Minimum", "Maximum") %in% names(df))) {
    swap <- is.finite(df$Minimum) & is.finite(df$Maximum) & df$Minimum > df$Maximum
    if (any(swap)) {
      tmp <- df$Minimum[swap]
      df$Minimum[swap] <- df$Maximum[swap]
      df$Maximum[swap] <- tmp
    }
  }
  df
}

ui_norm_gene_for_qc <- function(x) {
  normalize_gene_q6(x)
}

#' Copy mapped / V-column fields onto the names `qc_snippy_variants()` expects.
#'
#' Tutorial merged tables use V2/V3/V8/V14. The backend QC function is not
#' changed; the UI adapter materialises standard columns before calling it.
#' @param df Data frame.
#' @param mappings Column mapping list.
ui_standardize_variant_table <- function(df, mappings = list()) {
  if (is.null(df) || nrow(df) == 0L) {
    return(df)
  }
  need <- ui_variant_col_fallbacks()
  for (key in names(need)) {
    if (key %in% names(df)) {
      next
    }
    src <- ui_map_col(df, mappings, key, need[[key]])
    if (!is.null(src) && length(src) == nrow(df)) {
      df[[key]] <- src
    }
  }
  df
}

ui_cds_outside_spans <- function(sp, gene, pos, rt, annotations) {
  n <- length(sp)
  bad <- rep(FALSE, n)
  annotations <- ui_standardize_annotations(annotations)
  if (is.null(annotations) || n == 0L || !all(c("Minimum", "Maximum") %in% names(annotations))) {
    return(bad)
  }
  is_cds <- !is.na(rt) & rt %in% c("CDS", "exon", "tRNA-CDS")
  keep <- which(is_cds & !is.na(gene) & nzchar(as.character(gene)) & !is.na(sp) & is.finite(pos))
  if (length(keep) == 0L) {
    return(bad)
  }
  ann_sp <- as.character(ui_first_present(annotations, c("Species", "species")))
  ann_ge <- ui_norm_gene_for_qc(ui_first_present(annotations, c("Gene", "gene")))
  typ <- as.character(ui_first_present(annotations, c("Type", "type")))
  lo <- suppressWarnings(as.numeric(annotations$Minimum))
  hi <- suppressWarnings(as.numeric(annotations$Maximum))
  use_ann <- is.finite(lo) & is.finite(hi)
  if (length(typ) == nrow(annotations)) {
    use_ann <- use_ann & (is.na(typ) | typ %in% c("CDS", "exon"))
  }
  a_key <- paste(ann_sp, ann_ge, sep = "\t")
  idx_split <- split(which(use_ann), a_key[use_ann])
  v_key <- paste(sp[keep], ui_norm_gene_for_qc(gene[keep]), sep = "\t")
  v_split <- split(keep, v_key)
  for (k in names(v_split)) {
    vi <- v_split[[k]]
    ai <- idx_split[[k]]
    if (is.null(ai) || length(ai) == 0L) {
      next
    }
    p <- pos[vi]
    ok <- rep(FALSE, length(p))
    lo_k <- lo[ai]
    hi_k <- hi[ai]
    for (j in seq_along(lo_k)) {
      ok <- ok | (p >= lo_k[[j]] & p <= hi_k[[j]])
    }
    bad[vi] <- !ok
  }
  bad
}

ui_is_rna_gene <- function(g) {
  g <- as.character(g)
  grepl("^(trn|rrn)", g, ignore.case = TRUE)
}

ui_qc_ann_has_cds <- function(annotations) {
  annotations <- ui_standardize_annotations(annotations)
  if (is.null(annotations) || nrow(annotations) == 0L) {
    return(FALSE)
  }
  typ <- as.character(ui_first_present(annotations, c("Type", "type")))
  if (length(typ) == nrow(annotations)) {
    return(any(!is.na(typ) & typ %in% c("CDS", "exon")))
  }
  ge <- as.character(ui_first_present(annotations, c("Gene", "gene")))
  any(!is.na(ge) & nzchar(ge) & !ui_is_rna_gene(ge))
}

ui_qc_row <- function(id, n, detail, n_unit, extra = list()) {
  cat <- ui_qc_catalog()
  hit <- cat[cat$id == id, , drop = FALSE]
  n <- as.integer(n)[1]
  if (identical(id, "N3")) {
    status <- "note"
  } else if (n > 0L) {
    status <- hit$category[[1]]
  } else {
    status <- "passed"
  }
  out <- data.frame(
    id = id,
    label = hit$label[[1]],
    category = hit$category[[1]],
    status = status,
    n = n,
    n_unit = n_unit,
    detail = as.character(detail)[1],
    edit_distance = isTRUE(extra$edit_distance),
    stringsAsFactors = FALSE
  )
  out
}

#' Cross-table QC checks that need annotation / groups / genome tables
#'
#' @return A data.frame with `id`, `label`, `category`, `status`, `n`, `n_unit`, `detail`.
#' @keywords internal
ui_qc_crosscheck <- function(variants, annotations, genome_regions, groups = NULL,
                             mappings = list()) {
  empty <- data.frame(
    id = character(), label = character(), category = character(),
    status = character(), n = integer(), n_unit = character(),
    detail = character(), stringsAsFactors = FALSE
  )
  if (is.null(variants) || nrow(variants) == 0L) {
    return(empty)
  }
  annotations <- ui_standardize_annotations(annotations)
  sp_var <- as.character(ui_map_col(
    variants, mappings, "species", c("species", "Species", "V2")
  ))
  gene_var <- as.character(ui_map_col(
    variants, mappings, "gene", c("gene", "Gene", "GENE", "V14")
  ))
  pos_var <- suppressWarnings(as.numeric(ui_map_col(
    variants, mappings, "position", c("position", "POS", "V3")
  )))
  rt_var <- as.character(ui_map_col(
    variants, mappings, "region_type", c("region_type", "FTYPE", "V8")
  ))

  rows <- list()
  sp_v <- unique(sp_var[!is.na(sp_var) & nzchar(sp_var)])
  sp_ann <- unique(as.character(ui_first_present(annotations, c("Species", "species"))))
  sp_ann <- sp_ann[!is.na(sp_ann) & nzchar(sp_ann)]
  sp_gr <- unique(as.character(ui_first_present(genome_regions, c("species", "Species"))))
  sp_gr <- sp_gr[!is.na(sp_gr) & nzchar(sp_gr)]
  sp_grp <- unique(as.character(ui_first_present(groups, c("species", "Species"))))
  sp_grp <- sp_grp[!is.na(sp_grp) & nzchar(sp_grp)]

  miss_ann <- if (length(sp_ann) > 0L) setdiff(sp_v, sp_ann) else character()
  miss_gr <- if (length(sp_gr) > 0L) setdiff(sp_v, sp_gr) else character()
  miss_core <- unique(c(miss_ann, miss_gr))
  e1_bits <- character()
  if (length(miss_ann) > 0L) {
    e1_bits <- c(e1_bits, sprintf("annotations missing: %s", paste(utils::head(miss_ann, 8), collapse = ", ")))
  }
  if (length(miss_gr) > 0L) {
    e1_bits <- c(e1_bits, sprintf("genome_regions missing: %s", paste(utils::head(miss_gr, 8), collapse = ", ")))
  }
  rows[[length(rows) + 1L]] <- ui_qc_row(
    "E1", length(miss_core),
    if (length(miss_core) == 0L) "Variant species are in the annotation and genome-region tables" else paste(e1_bits, collapse = " \u00b7 "),
    "species"
  )

  miss_grp <- if (length(sp_grp) > 0L) setdiff(sp_v, sp_grp) else character()
  rows[[length(rows) + 1L]] <- ui_qc_row(
    "W9", length(miss_grp),
    if (length(miss_grp) == 0L) {
      "Grouping table includes the variant species"
    } else {
      sprintf("groups missing: %s", paste(utils::head(miss_grp, 8), collapse = ", "))
    },
    "species"
  )

  genes_ann_raw <- ui_first_present(annotations, c("Gene", "gene"))
  genes_ann <- unique(ui_norm_gene_for_qc(genes_ann_raw))
  genes_ann <- genes_ann[!is.na(genes_ann) & nzchar(genes_ann)]
  genic <- !is.na(rt_var) & !rt_var %in% c("IGS", "intergenic", "repeat_region")
  genes_v <- unique(gene_var[genic & !is.na(gene_var) & nzchar(gene_var)])
  genes_v <- genes_v[!is.na(genes_v) & nzchar(genes_v)]
  missing_genes <- setdiff(ui_norm_gene_for_qc(genes_v), genes_ann)
  missing_genes <- missing_genes[!is.na(missing_genes) & nzchar(missing_genes)]
  miss_rna <- missing_genes[ui_is_rna_gene(missing_genes)]
  miss_prot <- missing_genes[!ui_is_rna_gene(missing_genes)]
  rows[[length(rows) + 1L]] <- ui_qc_row(
    "W6", length(miss_prot),
    if (length(miss_prot) == 0L) {
      "Protein genes in the variant table are in the annotation"
    } else {
      paste(utils::head(miss_prot, 12), collapse = ", ")
    },
    "genes"
  )
  rows[[length(rows) + 1L]] <- ui_qc_row(
    "N1", length(miss_rna),
    if (length(miss_rna) == 0L) {
      "No tRNA/rRNA gene names are missing from the annotation"
    } else {
      paste(
        "tRNA/rRNA not listed in the annotation (they are not used in hotspot analysis):",
        paste(utils::head(miss_rna, 12), collapse = ", ")
      )
    },
    "genes"
  )

  n_cds <- 0L
  cds_detail <- "CDS variants lie inside the gene annotation coordinates"
  if (!is.null(annotations) && all(c("Minimum", "Maximum") %in% names(annotations))) {
    bad <- ui_cds_outside_spans(sp_var, gene_var, pos_var, rt_var, annotations)
    n_cds <- sum(bad)
    if (n_cds > 0L) {
      cds_detail <- sprintf("%s CDS records outside annotated gene spans", n_cds)
    }
  }
  rows[[length(rows) + 1L]] <- ui_qc_row("W5", n_cds, cds_detail, "records")

  w3_n <- 0L
  w3_detail <- "Annotation gene names are consistent across species"
  if (!is.null(annotations) && length(genes_ann_raw) > 0L) {
    ann_sp <- as.character(ui_first_present(annotations, c("Species", "species")))
    ann_ge <- blank_to_na(as.character(genes_ann_raw))
    keep <- !is.na(ann_sp) & nzchar(ann_sp) & !is.na(ann_ge) & nzchar(ann_ge)
    if (any(keep)) {
      ann_pairs <- unique(data.frame(
        species = ann_sp[keep],
        gene = ann_ge[keep],
        stringsAsFactors = FALSE
      ))
      w3 <- find_q7_pairs(ann_pairs)
      w3_n <- nrow(w3)
      if (w3_n > 0L) {
        w3_detail <- paste(
          "Hotspot and shared-hotspot gene names come from the annotation table;",
          "different spellings of the same gene drop out of shared hotspots.",
          paste(sprintf("%s/%s (%s)", w3$gene_a, w3$gene_b, w3$type), collapse = "; ")
        )
      }
    }
  }
  rows[[length(rows) + 1L]] <- ui_qc_row("W3", w3_n, w3_detail, "pairs")

  is_cds <- !is.na(rt_var) & rt_var %in% c("CDS", "exon")
  if (any(!is.na(gene_var) & grepl("^trn", gene_var) & !is.na(rt_var) & rt_var == "exon")) {
    is_cds <- is_cds & !(rt_var == "exon" & !is.na(gene_var) & grepl("^trn", gene_var))
  }
  sp_no_cds <- character()
  if (length(sp_v) > 0L) {
    sp_with_cds <- unique(sp_var[is_cds & !is.na(sp_var) & nzchar(sp_var)])
    sp_no_cds <- setdiff(sp_v, sp_with_cds)
  }
  ann_has_cds <- ui_qc_ann_has_cds(annotations)
  no_var_cds <- !any(is_cds)
  if (no_var_cds || !ann_has_cds) {
    e2_n <- max(length(sp_v), 1L)
    e2_detail <- if (no_var_cds && !ann_has_cds) {
      "No CDS variants after term mapping, and the annotation table has no CDS intervals"
    } else if (no_var_cds) {
      "No CDS variants after term mapping (exon and other Snippy spellings counted as CDS where F1 would map them)"
    } else {
      "Annotation table has no CDS intervals; hotspot analysis cannot run"
    }
    rows[[length(rows) + 1L]] <- ui_qc_row("E2", e2_n, e2_detail, "species")
    rows[[length(rows) + 1L]] <- ui_qc_row(
      "W11", 0L, "Not used when the whole dataset has no CDS", "species"
    )
  } else {
    rows[[length(rows) + 1L]] <- ui_qc_row(
      "E2", 0L, "Dataset has CDS variants and annotation CDS intervals", "species"
    )
    rows[[length(rows) + 1L]] <- ui_qc_row(
      "W11", length(sp_no_cds),
      if (length(sp_no_cds) == 0L) {
        "Every species has CDS variants"
      } else {
        sprintf(
          "No CDS variants in %s (that species is omitted from hotspot analysis): %s",
          length(sp_no_cds), paste(sp_no_cds, collapse = ", ")
        )
      },
      "species"
    )
  }

  do.call(rbind, rows)
}

ui_qc_catalog <- function() {
  data.frame(
    id = c(
      "E1", "E2",
      "W1", "W2", "W3", "W4", "W5", "W6", "W7", "W8", "W9", "W10", "W11",
      "F1", "F2", "F3", "F4", "F5",
      "N1", "N2", "N3"
    ),
    category = c(
      "error", "error",
      "warning", "warning", "warning", "warning", "warning", "warning",
      "warning", "warning", "warning", "warning", "warning",
      "fix", "fix", "fix", "fix", "fix",
      "note", "note", "note"
    ),
    n_unit = c(
      "species", "species",
      "records", "pairs", "pairs", "positions", "records", "genes",
      "records", "records", "species", "species-gene pairs", "species",
      "records", "records", "records", "records", "records",
      "genes", "records", "records"
    ),
    label = c(
      "E1 Variant species missing from the annotation or genome-region table",
      "E2 No CDS variants in the whole dataset (or no CDS intervals in the annotation)",
      "W1 Duplicate records",
      "W2 Same gene spelled two ways / synonyms in the variant table",
      "W3 Annotation gene names inconsistent across species",
      "W4 Conflicting annotation at one position",
      "W5 CDS variants outside the gene's annotated coordinates",
      "W6 Protein gene in the variant table is missing from the annotation",
      "W7 Coordinates exceed genome length",
      "W8 Non-intergenic site has no gene name",
      "W9 Grouping table is missing a species",
      "W10 Same-named CDS variants more than 20 kb apart",
      "W11 A species has no CDS variants",
      "F1 Snippy wording mapped to cpopvar terms (exon / intron / tRNA)",
      "F2 Empty feature type recorded as intergenic",
      "F3 nameless repeat_region recorded as intergenic",
      "F4 Gene-name normalisation (T/U, rrn suffix, fragments)",
      "F5 Intron effect on an intergenic site recorded as intergenic effect",
      "N1 tRNA/rRNA not listed in the annotation (not used in hotspot analysis)",
      "N2 CHROM does not match the folder species; the folder name is kept",
      "N3 sample_id kept as text (leading zeros preserved)"
    ),
    stringsAsFactors = FALSE
  )
}

ui_qc_rule_class <- function(rule, action = NULL) {
  rule <- as.character(rule)[1]
  cat <- ui_qc_catalog()
  if (rule %in% cat$id) {
    return(cat$category[cat$id == rule][[1]])
  }
  if (identical(action, "error") || identical(action, "must_fix")) {
    return("error")
  }
  if (identical(action, "warn")) {
    return("warning")
  }
  if (identical(action, "suggest") || identical(action, "applied") || identical(action, "auto")) {
    return("fix")
  }
  "note"
}

ui_qc_labels <- function() {
  cat <- ui_qc_catalog()
  stats::setNames(cat$label, cat$id)
}

#' What the user should do about each QC check
#'
#' One short sentence or two per check id: whether to act, where to change it,
#' and whether it can be ignored. The wording follows the definition of the
#' check in `qc_snippy_variants()` and `ui_qc_crosscheck()`.
#'
#' @return A named character vector (names are the check ids).
#' @keywords internal
ui_qc_advice <- function() {
  c(
    E1 = paste(
      "Fix before continuing. Add the listed species to the annotation / genome-region table (or remove its records),",
      "and make sure the species names are spelled exactly as in the variant table. Next stays disabled until this passes."
    ),
    E2 = paste(
      "Fix before continuing. Check that the variant table marks coding records as CDS (Snippy's \"exon\" is mapped by F1),",
      "and that the annotation table has CDS rows (Type = CDS). Hotspot analysis needs CDS."
    ),
    W1 = paste(
      "Check. Repeated sample + position + REF + ALT rows count the same variant twice. If they are accidental,",
      "delete the extra rows in your file and re-run the check; ignore only if the repeats are intended. cpopvar does not remove them."
    ),
    W2 = paste(
      "Decide for each pair. If the two spellings are the same gene, tick \"apply\" to merge them (edit-distance pairs need your confirmation);",
      "if they are different genes, leave it unticked. Unmerged spellings are counted as separate genes and drop out of shared hotspots."
    ),
    W3 = paste(
      "Fix in the annotation table. Give the same gene the same name in every species, then re-run the check.",
      "Different spellings of one gene do not match across species and drop out of shared hotspots. Ignore only if the pair are really different genes."
    ),
    W4 = paste(
      "Check the source. The same species and position carries different gene / region labels in different samples,",
      "usually because samples were annotated with different versions. Download the list and make the labels consistent;",
      "a few such positions can be ignored (the labels are used as given)."
    ),
    W5 = paste(
      "Usually safe to ignore when only a handful of records are listed. These records are labelled CDS of a gene,",
      "but their position lies outside every interval of that gene in your annotation table.",
      "Typical cause: a truncated or duplicated copy of the gene (for example a pseudogene fragment) that carries the same gene name",
      "while the annotation table lists only the full-length copy. They stay in the analysis under that gene name; cpopvar does not remove them.",
      "If many records are listed, check that the variant table and the annotation table come from the same reference and version (Download list shows them)."
    ),
    W6 = paste(
      "Check the spelling against the annotation table (case, suffixes) or add the gene to the annotation.",
      "A protein gene that is missing from the annotation has no gene length or position, so analyses that need them, such as hotspots, cannot use it.",
      "Ignore only if you want those genes left out."
    ),
    W7 = paste(
      "Check the source. A position beyond total_length in the genome-region table usually means the wrong reference or a wrong total_length.",
      "Correct the table or the records and re-run the check; coordinates past the genome end are not meaningful."
    ),
    W8 = paste(
      "Fill in the gene name in your file if you know it. Records with a region type but no gene name cannot be assigned to a gene.",
      "A small number can be ignored."
    ),
    W9 = paste(
      "Add the species to the grouping table. Without a group, that species is left out of group comparisons (M02).",
      "Ignore only if you do not need it in them."
    ),
    W10 = paste(
      "Check the listed genes. CDS records of one gene name more than 20 kb apart usually mean two genes share a name or a label is wrong.",
      "Trans-spliced genes such as rps12 legitimately have exons far apart; those can be ignored."
    ),
    W11 = paste(
      "Ignore if you expect it (the species is simply left out of hotspot analysis).",
      "Otherwise check the region_type spelling of that species' records, for example CDS vs exon."
    ),
    F1 = paste(
      "Safe to leave ticked (default). Snippy's wording (exon, intron, tRNA) is mapped to cpopvar's terms in a corrected copy;",
      "your original file is not changed."
    ),
    F2 = "Safe to leave ticked (default). Records with an empty feature type are treated as intergenic in a corrected copy; your original file is not changed.",
    F3 = "Safe to leave ticked (default). A repeat_region record without a gene name is treated as intergenic in a corrected copy; your original file is not changed.",
    F4 = paste(
      "Optional, off by default. Tick \"apply\" if the new spelling in the Result column is what you want",
      "(T/U, rrn suffix, gene fragments). It applies this rule only and works on a corrected copy."
    ),
    F5 = paste(
      "Optional, off by default. Tick \"apply\" to rewrite the effect text of intergenic records from intron_variant to intergenic_variant.",
      "It only changes that text, in a corrected copy; leaving it unticked does not affect the counts."
    ),
    N1 = "No action needed. tRNA / rRNA genes are not used in hotspot analysis, so it does not matter that they are missing from the annotation.",
    N2 = "No action needed. The species name from the sample folder is used when CHROM is truncated or differs in case.",
    N3 = "No action needed. sample_id is read as text so that leading zeros are kept."
  )
}

#' Advice text for one check id (empty string when the id is unknown)
#'
#' @keywords internal
ui_qc_advice_for <- function(ids, status = NULL) {
  adv <- ui_qc_advice()
  out <- unname(adv[as.character(ids)])
  out[is.na(out)] <- ""
  if (!is.null(status)) {
    out[as.character(status) == "passed"] <- "Nothing to do."
  }
  out
}

ui_qc_status_for_n <- function(id, n) {
  if (identical(id, "N3")) {
    return("note")
  }
  if (as.integer(n)[1] > 0L) {
    return(ui_qc_rule_class(id))
  }
  "passed"
}

#' Run E/W/F/N QC plus cross-table checks without writing files
#'
#' @keywords internal
ui_run_quality_check <- function(input_files, mappings = list(),
                                 snippy_root = NULL, apply_suggestions = FALSE,
                                 confirm_edit_distance = character(),
                                 progress = NULL) {
  tick <- function(value, detail = NULL) {
    if (is.function(progress)) {
      progress(value, detail)
    }
  }
  t0 <- proc.time()[["elapsed"]]
  timings <- list()
  mark <- function(name) {
    t1 <- proc.time()[["elapsed"]]
    timings[[name]] <<- round(t1 - t0, 3)
    t0 <<- t1
  }
  tick(0.05, "Reading tables")
  variants <- NULL
  sample_table <- NULL
  source_path <- NULL
  if (!is.null(snippy_root) && nzchar(as.character(snippy_root)[1]) && dir.exists(snippy_root)) {
    sample_table <- scan_snippy_samples(snippy_root)
    merged <- merge_snippy_tabs(sample_table)
    variants <- merged$data
  } else {
    source_path <- as.character(input_files$main_data)[1]
    variants <- ui_read_csv_character(source_path)
  }
  source_raw <- variants
  variants <- ui_standardize_variant_table(variants, mappings)
  annotations <- ui_standardize_annotations(ui_read_csv_safe(input_files$annotations))
  genome_regions <- ui_read_csv_safe(input_files$genome_regions)
  groups <- ui_read_csv_safe(input_files$group_info)

  genome_lengths <- NULL
  if (!is.null(genome_regions) && "total_length" %in% names(genome_regions)) {
    sp <- as.character(ui_first_present(genome_regions, c("species", "Species")))
    genome_lengths <- stats::setNames(as.numeric(genome_regions$total_length), sp)
  }

  if (!is.null(variants)) {
    if (!"functional_annotation" %in% names(variants)) {
      variants$functional_annotation <- NA_character_
    }
    if (!"ref_allele" %in% names(variants)) {
      variants$ref_allele <- NA_character_
    }
    if (!"alt_allele" %in% names(variants)) {
      variants$alt_allele <- NA_character_
    }
    if (!"sample_id" %in% names(variants)) {
      variants$sample_id <- NA_character_
    }
  }
  mark("read_tables")
  tick(0.35, "Variant-table QC")
  qc <- qc_snippy_variants(
    variants,
    sample_table = sample_table,
    apply_suggestions = isTRUE(apply_suggestions),
    confirm_edit_distance = confirm_edit_distance,
    genome_lengths = genome_lengths
  )
  mark("qc_snippy_variants")
  tick(0.8, "Cross-table checks")
  x <- ui_qc_crosscheck(qc$data, annotations, genome_regions, groups, mappings)
  mark("ui_qc_crosscheck")
  tick(1, "Done")
  log_df <- qc$log
  cat <- ui_qc_catalog()
  labels <- ui_qc_labels()
  by_id <- list()
  if (!is.null(log_df) && nrow(log_df) > 0L) {
    for (i in seq_len(nrow(log_df))) {
      rule <- as.character(log_df$rule[[i]])
      n <- as.integer(log_df$n_rows[[i]])
      det <- paste(na.omit(c(log_df$original[[i]], log_df$new_value[[i]], log_df$detail[[i]])), collapse = " \u00b7 ")
      ed <- identical(log_df$detail[[i]], "edit_distance") || grepl("edit_distance", log_df$detail[[i]] %||% "")
      if (is.null(by_id[[rule]])) {
        by_id[[rule]] <- list(n = 0L, details = character(), edit_distance = FALSE, n_pairs = 0L)
      }
      if (identical(rule, "W2")) {
        by_id[[rule]]$n_pairs <- by_id[[rule]]$n_pairs + 1L
        by_id[[rule]]$n <- by_id[[rule]]$n_pairs
      } else {
        by_id[[rule]]$n <- by_id[[rule]]$n + n
      }
      by_id[[rule]]$details <- c(by_id[[rule]]$details, det)
      by_id[[rule]]$edit_distance <- isTRUE(by_id[[rule]]$edit_distance) || isTRUE(ed)
    }
  }
  if (!is.null(x) && nrow(x) > 0L) {
    for (i in seq_len(nrow(x))) {
      rule <- as.character(x$id[[i]])
      if (identical(rule, "E2") && !is.null(by_id[["E2"]]) && by_id[["E2"]]$n > 0L && x$n[[i]] > 0L) {
        by_id[["E2"]]$details <- unique(c(by_id[["E2"]]$details, x$detail[[i]]))
        next
      }
      if (identical(rule, "E2") && !is.null(by_id[["E2"]]) && by_id[["E2"]]$n > 0L && x$n[[i]] == 0L) {
        next
      }
      by_id[[rule]] <- list(
        n = as.integer(x$n[[i]]),
        details = x$detail[[i]],
        edit_distance = FALSE,
        n_pairs = NA_integer_
      )
    }
  }
  mk_row <- function(id, n, detail, edit_distance = FALSE) {
    i <- match(id, cat$id)
    data.frame(
      id = id,
      label = unname(labels[[id]]),
      category = cat$category[[i]],
      status = ui_qc_status_for_n(id, n),
      n = as.integer(n),
      n_unit = cat$n_unit[[i]],
      detail = as.character(detail)[1],
      edit_distance = isTRUE(edit_distance),
      stringsAsFactors = FALSE
    )
  }
  checks <- list()
  for (i in seq_len(nrow(cat))) {
    id <- cat$id[[i]]
    if (identical(id, "W2") && !is.null(qc$q7_pairs) && nrow(qc$q7_pairs) > 0L) {
      for (k in seq_len(nrow(qc$q7_pairs))) {
        p <- qc$q7_pairs[k, ]
        checks[[length(checks) + 1L]] <- mk_row(
          "W2", 1L,
          sprintf("%s \u2194 %s (%s)", p$gene_a, p$gene_b, p$type),
          identical(p$type, "edit_distance")
        )
      }
      next
    }
    hit <- by_id[[id]]
    n <- if (is.null(hit)) 0L else as.integer(hit$n)
    detail <- if (is.null(hit) || length(hit$details) == 0L) {
      "No findings"
    } else {
      paste(unique(hit$details[nzchar(hit$details)]), collapse = " \u00b7 ")
    }
    checks[[length(checks) + 1L]] <- mk_row(id, n, detail, isTRUE(hit$edit_distance))
  }
  chk <- do.call(rbind, checks)
  issue <- chk$id != "N3"
  n_err <- sum(chk$status == "error" & issue)
  n_warn <- sum(chk$status == "warning" & issue)
  n_fix <- sum(chk$status == "fix" & issue)
  n_note <- sum(chk$status == "note")
  n_pass <- sum(chk$status == "passed")
  list(
    qc = qc,
    cross = x,
    checks = chk,
    n_error = as.integer(n_err),
    n_warning = as.integer(n_warn),
    n_fix = as.integer(n_fix),
    n_suggest = as.integer(n_fix),
    n_review = as.integer(n_warn),
    n_note = as.integer(n_note),
    n_passed = as.integer(n_pass),
    n_species = length(unique(qc$data$species %||% character())),
    n_samples = length(unique(qc$data$sample_id %||% character())),
    n_records = nrow(qc$data %||% data.frame()),
    ready = n_err == 0L,
    q7_pairs = qc$q7_pairs,
    annotations = annotations,
    genome_regions = genome_regions,
    groups = groups,
    source_raw = source_raw,
    source_path = source_path,
    timings = timings
  )
}

ui_qc_write_full_export <- function(res, dest_zip) {
  tmp <- tempfile("qc_full_")
  dir.create(tmp)
  html <- file.path(tmp, "qc_report.html")
  csv <- file.path(tmp, "qc_report.csv")
  exp <- res$checks
  if (is.null(exp)) {
    exp <- data.frame(note = "No QC report.", stringsAsFactors = FALSE)
  }
  if (!"category" %in% names(exp) && "status" %in% names(exp)) {
    exp$category <- exp$status
  }
  utils::write.csv(exp, csv, row.names = FALSE)
  esc <- function(x) {
    x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    x
  }
  rows_html <- if (nrow(exp) > 0L) {
    paste0(
      "<tr><td>", esc(exp$id), "</td><td>", esc(exp$label),
      "</td><td>", esc(exp$status), "</td><td>", esc(exp$n), "</td><td>",
      esc(exp$detail), "</td><td>", esc(ui_qc_advice_for(exp$id, exp$status)), "</td></tr>",
      collapse = "\n"
    )
  } else {
    ""
  }
  writeLines(
    c(
      "<html><body><h1>cpopvar QC report</h1>",
      "<p>Codes: E error (blocks Next), W warning, F fix, N note.</p>",
      "<table border='1'><thead><tr><th>id</th><th>check</th><th>status</th><th>n</th><th>detail</th><th>what to do</th></tr></thead><tbody>",
      rows_html,
      "</tbody></table></body></html>"
    ),
    html
  )
  z <- ui_zip_directory(tmp, dest_zip)
  if (is.na(z) || !file.exists(dest_zip)) {
    file.copy(html, dest_zip, overwrite = TRUE)
  }
  invisible(dest_zip)
}

#' Variant rows that belong to one QC error check (for Download list)
#'
#' @keywords internal
ui_qc_error_table <- function(res, check_id) {
  v <- res$qc$data
  empty <- if (is.null(v)) {
    data.frame(note = "No variant table in this report.", stringsAsFactors = FALSE)
  } else {
    v[0, , drop = FALSE]
  }
  if (is.null(v) || nrow(v) == 0L) {
    return(empty)
  }
  id <- as.character(check_id)[1]
  if (identical(id, "W2")) {
    pairs <- res$q7_pairs
    if (is.null(pairs) || nrow(pairs) == 0L) {
      return(data.frame(check = "W2", note = "No pairing list.", stringsAsFactors = FALSE))
    }
    keep <- intersect(
      c("gene_a", "gene_b", "type", "n_rows", "species_a", "species_b", "one_click"),
      names(pairs)
    )
    return(pairs[, keep, drop = FALSE])
  }
  ann <- res$annotations
  gr <- res$genome_regions
  gp <- res$groups
  sp <- as.character(v$species)
  gene <- as.character(v$gene)
  pos <- suppressWarnings(as.numeric(v$position))
  rt <- as.character(v$region_type)
  genes_ann <- unique(ui_norm_gene_for_qc(ui_first_present(ann, c("Gene", "gene"))))
  genes_ann <- genes_ann[!is.na(genes_ann) & nzchar(genes_ann)]
  ng <- ui_norm_gene_for_qc(gene)
  genic <- !is.na(rt) & !rt %in% c("IGS", "intergenic", "repeat_region")
  keep <- switch(
    id,
    E1 = {
      sp_ann <- unique(as.character(ui_first_present(ann, c("Species", "species"))))
      sp_ann <- sp_ann[!is.na(sp_ann) & nzchar(sp_ann)]
      sp_gr <- unique(as.character(ui_first_present(gr, c("species", "Species"))))
      sp_gr <- sp_gr[!is.na(sp_gr) & nzchar(sp_gr)]
      miss <- rep(FALSE, nrow(v))
      if (length(sp_ann) > 0L) miss <- miss | !sp %in% sp_ann
      if (length(sp_gr) > 0L) miss <- miss | !sp %in% sp_gr
      miss
    },
    E2 = {
      is_cds <- !is.na(rt) & rt %in% c("CDS", "exon")
      if (any(is_cds)) {
        rep(FALSE, nrow(v))
      } else {
        rep(TRUE, nrow(v))
      }
    },
    W1 = {
      key <- paste(v$sample_id, v$position, v$ref_allele, v$alt_allele, sep = "\t")
      duplicated(key) | duplicated(key, fromLast = TRUE)
    },
    W5 = ui_cds_outside_spans(sp, gene, pos, rt, ann),
    W6 = {
      genic & !is.na(ng) & nzchar(ng) & !ng %in% genes_ann & !ui_is_rna_gene(ng)
    },
    N1 = {
      genic & !is.na(ng) & nzchar(ng) & !ng %in% genes_ann & ui_is_rna_gene(ng)
    },
    W7 = {
      if (is.null(gr) || !"total_length" %in% names(gr)) {
        rep(FALSE, nrow(v))
      } else {
        lens <- stats::setNames(
          as.numeric(gr$total_length),
          as.character(ui_first_present(gr, c("species", "Species")))
        )
        is.finite(pos) & !is.na(sp) & sp %in% names(lens) & pos > lens[sp]
      }
    },
    W8 = !is.na(rt) & rt != "intergenic" & (is.na(gene) | !nzchar(gene)),
    W9 = {
      sp_grp <- unique(as.character(ui_first_present(gp, c("species", "Species"))))
      sp_grp <- sp_grp[!is.na(sp_grp) & nzchar(sp_grp)]
      if (length(sp_grp) == 0L) {
        rep(FALSE, nrow(v))
      } else {
        !sp %in% sp_grp
      }
    },
    W10 = {
      cds <- !is.na(rt) & rt == "CDS" & !is.na(gene) & nzchar(gene)
      wide_key <- character()
      if (any(cds)) {
        span <- stats::aggregate(
          pos[cds],
          by = list(species = sp[cds], gene = gene[cds]),
          FUN = function(z) {
            z <- z[is.finite(z)]
            if (length(z) == 0L) 0 else max(z) - min(z)
          }
        )
        names(span)[3] <- "span"
        wide <- span[span$span > 20000, , drop = FALSE]
        if (nrow(wide) > 0L) {
          wide_key <- paste(wide$species, wide$gene)
        }
      }
      paste(sp, gene) %in% wide_key
    },
    W11 = {
      is_cds <- !is.na(rt) & rt == "CDS"
      sp_v <- unique(sp[!is.na(sp) & nzchar(sp)])
      no <- vapply(sp_v, function(s) !any(sp == s & is_cds), logical(1))
      sp %in% sp_v[no]
    },
    W3 = {
      genes_ann_raw <- ui_first_present(ann, c("Gene", "gene"))
      ann_sp <- as.character(ui_first_present(ann, c("Species", "species")))
      ann_ge <- blank_to_na(as.character(genes_ann_raw))
      keep_ann <- !is.na(ann_sp) & nzchar(ann_sp) & !is.na(ann_ge) & nzchar(ann_ge)
      if (!any(keep_ann)) {
        rep(FALSE, nrow(v))
      } else {
        ann_pairs <- unique(data.frame(
          species = ann_sp[keep_ann],
          gene = ann_ge[keep_ann],
          stringsAsFactors = FALSE
        ))
        w3 <- find_q7_pairs(ann_pairs)
        names_hit <- unique(c(w3$gene_a, w3$gene_b))
        !is.na(gene) & gene %in% names_hit
      }
    },
    W4 = {
      key <- paste(sp, pos, sep = "\t")
      gene_ft <- paste(gene, rt, sep = "\t")
      split_ft <- split(gene_ft, key)
      bad_keys <- names(split_ft)[vapply(split_ft, function(z) length(unique(z)) > 1L, logical(1))]
      key %in% bad_keys
    },
    rep(FALSE, nrow(v))
  )
  out <- v[keep, , drop = FALSE]
  if (nrow(out) == 0L) {
    return(data.frame(check = id, note = "No row-level records; see the summary line.", stringsAsFactors = FALSE))
  }
  out
}

#' Replace absolute paths in UI copy with a file name and optional session id.
#' @param text Text in which absolute paths are replaced.
ui_hide_abs_paths <- function(text) {
  text <- as.character(text)[1]
  if (is.na(text) || !nzchar(text)) {
    return(text)
  }
  m <- gregexpr("(?:[A-Za-z]:)?(?:/|\\\\)[^\\s,;]+", text, perl = TRUE)
  paths <- regmatches(text, m)[[1]]
  for (p in unique(paths)) {
    unix <- gsub("\\\\", "/", p)
    bn <- basename(unix)
    sess <- regmatches(unix, regexpr("ui_[A-Za-z0-9_]+", unix))
    repl <- if (length(sess) == 1L && nzchar(sess)) {
      sprintf("%s (%s)", bn, sess)
    } else {
      bn
    }
    text <- gsub(p, repl, text, fixed = TRUE)
  }
  text
}

ui_qc_copy_dir <- function(output_dir) {
  file.path(output_dir, "app_data", "qc_corrected")
}

ui_qc_copy_path <- function(output_dir, original_path) {
  stem <- tools::file_path_sans_ext(basename(as.character(original_path)[1]))
  if (!nzchar(stem) || identical(stem, ".")) {
    stem <- "main_data"
  }
  file.path(ui_qc_copy_dir(output_dir), paste0(stem, "_qc_corrected.csv"))
}

ui_qc_log_path <- function(output_dir) {
  file.path(output_dir, "app_data", "qc_log.csv")
}

ui_write_csv_character <- function(df, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(df, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

#' Apply ticked F/W2 rules with the same predicates as [qc_snippy_variants()].
#'
#' F1-F3 and F4 / F5 / W2 are independent. W2 applies only the pair ids in
#' `w2_pair_ids` (one-click and confirmed edit-distance).
#' @param data Variant table (a data frame).
#' @param apply_ids Ids of the QC fixes to apply.
#' @param w2_pair_ids Ids of the W2 species pairs to apply.
ui_apply_ticked_qc_fixes <- function(data, apply_ids = character(),
                                     w2_pair_ids = character()) {
  apply_ids <- unique(as.character(apply_ids %||% character()))
  w2_pair_ids <- unique(as.character(w2_pair_ids %||% character()))
  logs <- list()
  if (is.null(data) || nrow(data) == 0L) {
    empty <- qc_log_row("none", NA, NA, 0L, "none")[0, ]
    return(list(data = data, log = empty, n_applied = 0L))
  }
  out <- data
  if (!"region_type" %in% names(out)) {
    out$region_type <- NA_character_
  }
  if (!"gene" %in% names(out)) {
    out$gene <- NA_character_
  }
  if (!"functional_annotation" %in% names(out)) {
    out$functional_annotation <- NA_character_
  }
  out$region_type <- blank_to_na(as.character(out$region_type))
  out$gene <- blank_to_na(as.character(out$gene))
  out$functional_annotation <- blank_to_na(as.character(out$functional_annotation))

  if ("F2" %in% apply_ids) {
    q3 <- is.na(out$region_type)
    if (any(q3)) {
      logs[[length(logs) + 1L]] <- qc_log_row("F2", "<empty>", "intergenic", sum(q3), "applied")
      out$region_type[q3] <- "intergenic"
    }
  }
  if ("F3" %in% apply_ids) {
    q4 <- !is.na(out$region_type) & out$region_type == "repeat_region" & is.na(out$gene)
    if (any(q4)) {
      logs[[length(logs) + 1L]] <- qc_log_row("F3", "repeat_region", "intergenic", sum(q4), "applied")
      out$region_type[q4] <- "intergenic"
    }
  }
  if ("F1" %in% apply_ids) {
    q5a <- !is.na(out$region_type) & out$region_type == "intron" &
      !is.na(out$gene) & grepl("^trn", out$gene)
    if (any(q5a)) {
      logs[[length(logs) + 1L]] <- qc_log_row("F1", "intron", "tRNA-intron", sum(q5a), "applied")
      out$region_type[q5a] <- "tRNA-intron"
    }
    q5b <- !is.na(out$region_type) & out$region_type == "tRNA"
    if (any(q5b)) {
      logs[[length(logs) + 1L]] <- qc_log_row("F1", "tRNA", "tRNA-CDS", sum(q5b), "applied")
      out$region_type[q5b] <- "tRNA-CDS"
    }
    q5c <- !is.na(out$region_type) & out$region_type == "exon"
    if (any(q5c)) {
      new_rt <- ifelse(!is.na(out$gene[q5c]) & grepl("^trn", out$gene[q5c]), "tRNA-CDS", "CDS")
      n_trna <- sum(new_rt == "tRNA-CDS")
      n_cds <- sum(new_rt == "CDS")
      if (n_cds > 0L) {
        logs[[length(logs) + 1L]] <- qc_log_row("F1", "exon", "CDS", n_cds, "applied")
      }
      if (n_trna > 0L) {
        logs[[length(logs) + 1L]] <- qc_log_row("F1", "exon", "tRNA-CDS", n_trna, "applied")
      }
      out$region_type[q5c] <- new_rt
    }
  }
  if ("F4" %in% apply_ids) {
    q6_new <- normalize_gene_q6(out$gene)
    q6 <- !is.na(out$gene) & !is.na(q6_new) & out$gene != q6_new
    if (any(q6)) {
      pairs <- unique(paste(out$gene[q6], q6_new[q6], sep = " -> "))
      logs[[length(logs) + 1L]] <- qc_log_row(
        "F4", paste(pairs, collapse = "; "), NA, sum(q6), "applied"
      )
      out$gene[q6] <- q6_new[q6]
    }
  }
  if ("W2" %in% apply_ids && length(w2_pair_ids) > 0L) {
    syn <- default_gene_synonyms()
    q7_pairs <- find_q7_pairs(out)
    if (nrow(q7_pairs) > 0L) {
      for (k in seq_len(nrow(q7_pairs))) {
        pair <- q7_pairs[k, ]
        pid <- q7_pair_id(pair$gene_a, pair$gene_b)
        pid_rev <- q7_pair_id(pair$gene_b, pair$gene_a)
        apply_this <- pid %in% w2_pair_ids || pid_rev %in% w2_pair_ids
        if (!apply_this) {
          next
        }
        logs[[length(logs) + 1L]] <- qc_log_row(
          "W2", pair$gene_a, pair$gene_b, pair$n_rows, "applied", pair$type
        )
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
  if ("F5" %in% apply_ids) {
    q9 <- (is.na(out$region_type) | out$region_type == "intergenic") &
      !is.na(out$functional_annotation) &
      grepl("^intron_variant", out$functional_annotation)
    if (any(q9)) {
      logs[[length(logs) + 1L]] <- qc_log_row(
        "F5", "intron_variant", "intergenic_variant", sum(q9), "applied"
      )
      out$functional_annotation[q9] <- sub(
        "^intron_variant", "intergenic_variant", out$functional_annotation[q9]
      )
    }
  }

  log_df <- if (length(logs) == 0L) {
    qc_log_row("none", NA, NA, 0L, "none")[0, ]
  } else {
    do.call(rbind, logs)
  }
  n_applied <- if (nrow(log_df) == 0L) 0L else as.integer(sum(log_df$n_rows))
  list(data = out, log = log_df, n_applied = n_applied)
}

ui_write_fixes_onto_raw <- function(raw, fixed, mappings = list()) {
  out <- raw
  for (key in c("region_type", "gene", "functional_annotation")) {
    dest <- ui_source_col_name(raw, mappings, key)
    if (is.null(dest) || !key %in% names(fixed)) {
      next
    }
    out[[dest]] <- as.character(fixed[[key]])
    out[[dest]][is.na(out[[dest]])] <- ""
  }
  out[names(raw)]
}

ui_clear_qc_corrected_copy <- function(output_dir) {
  d <- ui_qc_copy_dir(output_dir)
  if (dir.exists(d)) {
    old <- list.files(d, pattern = "_qc_corrected[.]csv$", full.names = TRUE)
    if (length(old) > 0L) {
      unlink(old)
    }
  }
  invisible(NULL)
}

#' Write a session-local QC-corrected variants CSV if any ticked fix hits.
#'
#' Does not modify the user file. Returns `used_path` (copy or original).
#' @param source_raw Variant table as read from the original file, all columns as character.
#' @param original_path Path of the original variant table.
#' @param output_dir Project output directory (the folder that holds `app_data/`).
#' @param apply_ids Ids of the QC fixes to apply.
#' @param w2_pair_ids Ids of the W2 species pairs to apply.
#' @param mappings Column mapping list.
ui_materialize_qc_corrected_copy <- function(source_raw, original_path, output_dir,
                                            apply_ids = character(),
                                            w2_pair_ids = character(),
                                            mappings = list()) {
  original_path <- as.character(original_path %||% "")[1]
  apply_ids <- unique(as.character(apply_ids %||% character()))
  w2_pair_ids <- unique(as.character(w2_pair_ids %||% character()))
  std <- ui_standardize_variant_table(source_raw, mappings)
  applied <- ui_apply_ticked_qc_fixes(std, apply_ids, w2_pair_ids)
  log_df <- applied$log
  if (!is.null(original_path) && nzchar(original_path) && nrow(log_df) > 0L) {
    log_df$source_path <- original_path
  }
  if (applied$n_applied == 0L) {
    ui_clear_qc_corrected_copy(output_dir)
    return(list(
      used_path = if (nzchar(original_path)) original_path else NULL,
      copy_path = NULL,
      original_path = original_path,
      n_applied = 0L,
      rules = character(),
      log = log_df
    ))
  }
  if (is.null(source_raw)) {
    raw_out <- applied$data
    if ("chrom" %in% names(raw_out)) {
      raw_out$chrom <- NULL
    }
  } else {
    raw_out <- ui_write_fixes_onto_raw(source_raw, applied$data, mappings)
  }
  dest_base <- if (nzchar(original_path)) original_path else "main_data.csv"
  dest <- ui_qc_copy_path(output_dir, dest_base)
  copy_path <- ui_write_csv_character(raw_out, dest)
  if (nrow(log_df) > 0L) {
    log_df$copy_path <- copy_path
  }
  list(
    used_path = copy_path,
    copy_path = copy_path,
    original_path = original_path,
    n_applied = applied$n_applied,
    rules = unique(as.character(applied$log$rule)),
    log = log_df
  )
}

ui_write_qc_log <- function(output_dir, log_df) {
  path <- ui_qc_log_path(output_dir)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (is.null(log_df) || nrow(log_df) == 0L) {
    if (file.exists(path)) {
      unlink(path)
    }
    return(invisible(path))
  }
  utils::write.csv(log_df, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  invisible(path)
}
