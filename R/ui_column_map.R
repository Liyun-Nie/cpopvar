#' Infer column_mappings for the local UI from file headers.
#'
#' Backend M01-M05 read `column_mappings$main_data` through
#' `load_main_variant_data()` / `apply_column_mapping()`. Optional keys that
#' are omitted stay as V5/V6/V12 and then fail in M01 Part C with an empty
#' rlang message. Genome-region CSVs are read with original names; the YAML
#' still records the identity (or renamed) mapping for the same keys as the
#' packaged templates.

#' @param path CSV file path.
ui_csv_header <- function(path) {
  if (is.null(path) || !nzchar(as.character(path)[1]) || !file.exists(path)) {
    return(character())
  }
  names(utils::read.csv(path, nrows = 1, stringsAsFactors = FALSE, check.names = FALSE))
}

ui_pick_header_col <- function(hdr, candidates) {
  hdr <- as.character(hdr)
  for (cand in candidates) {
    hit <- hdr[tolower(hdr) == tolower(cand)]
    if (length(hit) > 0L) {
      return(hit[[1]])
    }
  }
  NULL
}

ui_main_data_mapping_spec <- function() {
  list(
    sample_id = list(
      aliases = c("sample_id", "V1"),
      required = TRUE,
      impact = "P01\u2013P03 sample counts and all modules that group by sample"
    ),
    species = list(
      aliases = c("species", "Species", "V2"),
      required = TRUE,
      impact = "every module (species grouping)"
    ),
    position = list(
      aliases = c("position", "POS", "V3"),
      required = TRUE,
      impact = "P01 genome-region assignment and M01 genome maps"
    ),
    var_type = list(
      aliases = c("var_type", "TYPE", "V4"),
      required = TRUE,
      impact = "filtering, M01\u2013M04 variant-type splits"
    ),
    ref_allele = list(
      aliases = c("ref_allele", "REF", "V5"),
      required = FALSE,
      impact = "QC duplicate-site checks (W1); allele context in sequence tables"
    ),
    alt_allele = list(
      aliases = c("alt_allele", "ALT", "V6"),
      required = FALSE,
      impact = "M01 Part C Variant features: CDS SNP annotation and C-3 Genome Region Statistics (S/N)"
    ),
    region_type = list(
      aliases = c("region_type", "FTYPE", "V8"),
      required = FALSE,
      impact = "M01 region overview, M02/M03/M04 region-type scoping"
    ),
    functional_annotation = list(
      aliases = c("functional_annotation", "EFFECT", "V12"),
      required = FALSE,
      impact = "M01 Part C Variant features: CDS synonymous/non-synonymous labels and C-3 Genome Region Statistics"
    ),
    gene = list(
      aliases = c("gene", "Gene", "GENE", "V14"),
      required = FALSE,
      impact = "M01 gene-level plots and M03 hotspot gene matching"
    )
  )
}

ui_genome_region_mapping_spec <- function() {
  list(
    species = list(aliases = c("species", "Species"), required = TRUE,
                   impact = "P01 genome-region assignment; M01 C-3; M05 ideogram"),
    lsc_start = list(aliases = c("lsc_start", "LSC_start"), required = TRUE,
                     impact = "P01 LSC annotation and M01 C-3"),
    lsc_end = list(aliases = c("lsc_end", "LSC_end"), required = TRUE,
                   impact = "P01 LSC annotation and M01 C-3"),
    ir_start = list(aliases = c("ir_start", "IR_start"), required = TRUE,
                    impact = "P01 IR annotation, IR coordinate conversion, M01 C-3"),
    ir_end = list(aliases = c("ir_end", "IR_end"), required = TRUE,
                  impact = "P01 IR annotation, IR coordinate conversion, M01 C-3"),
    ssc_start = list(aliases = c("ssc_start", "SSC_start"), required = TRUE,
                     impact = "P01 SSC annotation and M01 C-3"),
    ssc_end = list(aliases = c("ssc_end", "SSC_end"), required = TRUE,
                   impact = "P01 SSC annotation and M01 C-3"),
    total_length = list(aliases = c("total_length", "Total_length"), required = TRUE,
                        impact = "QC W7 (coordinates vs genome length); M01 maps; M05 ideogram"),
    special_handling = list(aliases = c("special_handling"), required = FALSE,
                            impact = "P01 IR-lacking genomes (optional)")
  )
}

ui_backend_column_mapping_keys <- function() {
  list(
    main_data = names(ui_main_data_mapping_spec()),
    genome_regions = names(ui_genome_region_mapping_spec()),
    cds_lengths = c("gene", "length"),
    region_info = c("species", "region_name", "region_type", "start_pos", "end_pos"),
    note = paste(
      "M01\u2013M05 do not call get_column_mapping().",
      "main_data is applied in load_main_variant_data() -> apply_column_mapping().",
      "genome_regions is read with original column names in task_dispatcher;",
      "the YAML mapping is still written for template parity.",
      "cds_lengths and region_info mappings exist in default_cpopvar_column_mappings",
      "but the UI uses annotations instead of those files.",
      "group_info and species_order must not be mapped (jurisdictional principle)."
    )
  )
}

ui_guess_mapping_from_header <- function(hdr, spec, v_style = NULL) {
  mappings <- list()
  missing <- character()
  notices <- character()
  v_hdr <- any(grepl("^V[0-9]+$", hdr))
  for (key in names(spec)) {
    aliases <- spec[[key]]$aliases
    if (isTRUE(v_hdr) && !is.null(v_style) && !is.null(v_style[[key]])) {
      aliases <- unique(c(v_style[[key]], aliases))
    }
    hit <- ui_pick_header_col(hdr, aliases)
    if (is.null(hit)) {
      missing <- c(missing, key)
      notices <- c(
        notices,
        sprintf(
          "Could not infer %s. Affected: %s.",
          key, spec[[key]]$impact
        )
      )
    } else {
      mappings[[key]] <- hit
    }
  }
  list(mappings = mappings, missing = missing, notices = notices)
}

ui_guess_genome_region_mappings <- function(path) {
  if (is.null(path) || !nzchar(as.character(path)[1]) || !file.exists(path)) {
    return(list(
      ok = FALSE, mappings = NULL, missing = names(ui_genome_region_mapping_spec()),
      notices = "genome_regions file not found; P01 cannot assign LSC/IR/SSC and M01 Part C-3 will fail.",
      reason = "genome_regions file not found"
    ))
  }
  hdr <- ui_csv_header(path)
  guessed <- ui_guess_mapping_from_header(hdr, ui_genome_region_mapping_spec())
  req <- names(Filter(function(x) isTRUE(x$required), ui_genome_region_mapping_spec()))
  ok <- length(intersect(guessed$missing, req)) == 0L
  list(
    ok = ok,
    mappings = guessed$mappings,
    missing = guessed$missing,
    notices = guessed$notices,
    reason = if (ok) NULL else "could not guess genome_regions columns"
  )
}

#' Guess main_data (and optionally genome_regions) column mappings from headers
#' @param path Path to the variant table.
#' @param genome_regions Path to the genome regions file, or `NULL`.
ui_guess_column_mappings <- function(path, genome_regions = NULL) {
  spec <- ui_main_data_mapping_spec()
  empty_main <- lapply(spec, function(x) x$aliases[[1]])
  if (is.null(path) || !nzchar(as.character(path)[1]) || !file.exists(path)) {
    out <- list(
      ok = FALSE, mappings = empty_main, reason = "file not found",
      missing = names(spec), notices = "variants file not found",
      genome_regions = NULL,
      column_mappings = list(main_data = empty_main)
    )
    if (!is.null(genome_regions)) {
      gr <- ui_guess_genome_region_mappings(genome_regions)
      out$genome_regions <- gr$mappings
      out$column_mappings$genome_regions <- gr$mappings
      out$notices <- c(out$notices, gr$notices)
    }
    return(out)
  }
  hdr <- ui_csv_header(path)
  v_style <- list(
    sample_id = if ("sample_id" %in% hdr) "sample_id" else "V1",
    species = "V2",
    position = "V3",
    var_type = "V4",
    ref_allele = "V5",
    alt_allele = "V6",
    region_type = "V8",
    functional_annotation = "V12",
    gene = "V14"
  )
  guessed <- ui_guess_mapping_from_header(hdr, spec, v_style = v_style)
  req <- names(Filter(function(x) isTRUE(x$required), spec))
  ok <- length(intersect(guessed$missing, req)) == 0L
  mappings <- guessed$mappings
  for (key in names(empty_main)) {
    if (is.null(mappings[[key]])) {
      mappings[[key]] <- empty_main[[key]]
    }
  }
  notices <- guessed$notices
  col_maps <- list(main_data = Filter(function(x) !is.null(x) && nzchar(x), guessed$mappings))
  # Keep inferred optional keys even when we filled defaults for the form.
  col_maps$main_data <- mappings[setdiff(names(mappings), guessed$missing)]
  gr_maps <- NULL
  if (!is.null(genome_regions) && nzchar(as.character(genome_regions)[1])) {
    gr <- ui_guess_genome_region_mappings(genome_regions)
    gr_maps <- gr$mappings
    col_maps$genome_regions <- gr$mappings
    notices <- c(notices, gr$notices)
    if (!isTRUE(gr$ok)) {
      notices <- c(notices, gr$reason)
    }
  }
  list(
    ok = ok,
    mappings = mappings,
    reason = if (ok) NULL else if (length(guessed$notices)) guessed$notices[[1]] else "could not guess column names",
    missing = guessed$missing,
    notices = notices,
    genome_regions = gr_maps,
    column_mappings = col_maps
  )
}

ui_drop_null_mapping_vals <- function(x) {
  if (!is.list(x)) {
    return(list())
  }
  keep <- vapply(x, function(v) {
    !is.null(v) && length(v) > 0L && !is.na(v[[1]]) && nzchar(as.character(v[[1]])[1])
  }, logical(1))
  x[keep]
}

ui_keep_mappings_in_header <- function(maps, path) {
  maps <- ui_drop_null_mapping_vals(maps)
  hdr <- ui_csv_header(path)
  if (length(hdr) == 0L) {
    return(maps)
  }
  keep <- vapply(maps, function(v) as.character(v)[1] %in% hdr, logical(1))
  maps[keep]
}
