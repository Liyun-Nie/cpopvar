############################################################
#### column_mapping.R - Enhanced Column Mapping System ####
############################################################
#
# Comprehensive column mapping utilities with multi-file support
# Provides detailed field descriptions and intelligent mapping
# Based on DATA_REQUIREMENTS_SPEC.md standards
#
############################################################

# Load required libraries

#' One field entry for [get_field_descriptions()]
#' @param title Short title of the field.
#' @param description Description of the field.
#' @param examples Example values.
#' @param data_type Expected data type of the field.
#' @param required Whether the field is required.
#' @param requirement Text describing when the field is required.
#' @param example_column Name of an example column.
#' @param notes Further notes shown with the field.
cpop_field_desc <- function(title, description, examples, data_type,
                            required, requirement, example_column, notes = "") {
  list(
    title = title,
    description = description,
    examples = examples,
    data_type = data_type,
    required = isTRUE(required),
    requirement = requirement,
    example_column = example_column,
    notes = notes
  )
}

#' Get field descriptions for interactive help
#'
#' Field names and examples follow the packaged six-species tutorial
#' (`cpopvar_example_data()` / table S1). Headers in a user's file may differ;
#' map them on Input & QC.
#'
#' @param file_type One of `main_data`, `annotations`, `genome_regions`,
#'   `group_info`, `species_order`, `gene_function_mapping`, or the legacy
#'   mapping types `cds_lengths` and `region_info`.
#' @return Named list of field descriptions
#' @export
get_field_descriptions <- function(file_type = "main_data") {

  if (file_type == "main_data") {
    descriptions <- list(
      sample_id = cpop_field_desc(
        title = "Sample identifier",
        description = "Sample identifier. One row is one sample at one reference position.",
        examples = "2",
        data_type = "character",
        required = TRUE,
        requirement = "Required",
        example_column = "sample_id"
      ),
      species = cpop_field_desc(
        title = "Species name",
        description = "Species name; must match the companion tables.",
        examples = "Glycine_max",
        data_type = "character",
        required = TRUE,
        requirement = "Required",
        example_column = "V2"
      ),
      position = cpop_field_desc(
        title = "Variant position",
        description = "Variant position (bp) on the single-IR reference.",
        examples = "8408",
        data_type = "integer",
        required = TRUE,
        requirement = "Required",
        example_column = "V3"
      ),
      var_type = cpop_field_desc(
        title = "Variant type",
        description = "Variant type: snp, ins, del, complex, or mnp.",
        examples = "snp",
        data_type = "character",
        required = TRUE,
        requirement = "Required",
        example_column = "V4",
        notes = "When merging Snippy snps.tab, V2\u2013V15 match the 14 snps.tab columns in order."
      ),
      ref_allele = cpop_field_desc(
        title = "Reference allele",
        description = "Reference allele sequence.",
        examples = "A",
        data_type = "character",
        required = FALSE,
        requirement = "Needed for sequence-feature analysis",
        example_column = "V5"
      ),
      alt_allele = cpop_field_desc(
        title = "Alternate allele",
        description = "Alternate allele sequence.",
        examples = "G",
        data_type = "character",
        required = FALSE,
        requirement = "Needed for sequence-feature analysis",
        example_column = "V6"
      ),
      region_type = cpop_field_desc(
        title = "Feature type",
        description = "Feature type at this site (for example CDS).",
        examples = "CDS",
        data_type = "character",
        required = FALSE,
        requirement = "Optional",
        example_column = "V8"
      ),
      functional_annotation = cpop_field_desc(
        title = "SnpEff effect annotation",
        description = "SnpEff effect annotation used in sequence-feature analysis.",
        examples = "synonymous_variant c.888A>G p.Val296Val",
        data_type = "character",
        required = FALSE,
        requirement = "Needed for sequence-feature analysis",
        example_column = "V12"
      ),
      gene = cpop_field_desc(
        title = "Gene",
        description = "Gene at this site.",
        examples = "atpB",
        data_type = "character",
        required = FALSE,
        requirement = "Optional",
        example_column = "V14"
      )
    )
  } else if (file_type == "annotations") {
    descriptions <- list(
      Name = cpop_field_desc(
        title = "Feature name",
        description = "Feature name. Preprocessing builds CDS, intron, RNA, and intergenic coordinates from this table.",
        examples = "accD CDS",
        data_type = "character",
        required = TRUE,
        requirement = "Required",
        example_column = "Name"
      ),
      `Sequence Name` = cpop_field_desc(
        title = "Species name",
        description = "Species name for this feature.",
        examples = "Glycine_max",
        data_type = "character",
        required = TRUE,
        requirement = "Required",
        example_column = "Sequence Name"
      ),
      Type = cpop_field_desc(
        title = "Feature type",
        description = "Feature type: CDS, exon, or intron.",
        examples = "CDS",
        data_type = "character",
        required = TRUE,
        requirement = "Required",
        example_column = "Type"
      ),
      Minimum = cpop_field_desc(
        title = "Start coordinate",
        description = "Start coordinate (bp).",
        examples = "56900",
        data_type = "integer",
        required = TRUE,
        requirement = "Required",
        example_column = "Minimum"
      ),
      Maximum = cpop_field_desc(
        title = "End coordinate",
        description = "End coordinate (bp).",
        examples = "58198",
        data_type = "integer",
        required = TRUE,
        requirement = "Required",
        example_column = "Maximum"
      ),
      Length = cpop_field_desc(
        title = "Length",
        description = "Length (bp).",
        examples = "1299",
        data_type = "integer",
        required = TRUE,
        requirement = "Required",
        example_column = "Length"
      ),
      `# Intervals` = cpop_field_desc(
        title = "Interval count",
        description = "Number of intervals.",
        examples = "1",
        data_type = "integer",
        required = TRUE,
        requirement = "Required",
        example_column = "# Intervals"
      ),
      gene = cpop_field_desc(
        title = "Gene name",
        description = "Gene name.",
        examples = "accD",
        data_type = "character",
        required = TRUE,
        requirement = "Required",
        example_column = "gene"
      ),
      Direction = cpop_field_desc(
        title = "Strand",
        description = "Strand direction.",
        examples = "forward",
        data_type = "character",
        required = FALSE,
        requirement = "Optional",
        example_column = "Direction"
      )
    )
  } else if (file_type == "cds_lengths") {
    descriptions <- list(
      gene_name = list(
        title = "Gene identifier",
        description = "Standard name or ID of gene",
        examples = "matK, rbcL, ndhF",
        data_type = "character",
        required = TRUE,
        notes = "Must match gene names in main data file"
      ),
      gene_length = list(
        title = "Gene length (bp)",
        description = "Base pair length of gene, used for frequency normalization",
        examples = "1530, 1428, 2337",
        data_type = "integer",
        required = TRUE,
        notes = "Used to calculate variants per kilobase frequency = variant_count / gene_length * 1000"
      ),
      species = list(
        title = "Species name",
        description = "Species-specific gene length(optional)",
        examples = "Glycine_max, Glycine_soja",
        data_type = "character",
        required = FALSE,
        notes = "If exists, this is species-specific length data"
      )
    )
  } else if (file_type == "region_info") {
    descriptions <- list(
      region_name = list(
        title = "Region identifier",
        description = "Unique identifier for non-coding regions",
        examples = "IGS_trnK-rps16, intron_atpF",
        data_type = "character",
        required = TRUE,
        notes = "Used to identify specific intergenic regions or introns"
      ),
      start_pos = list(
        title = "Region start position",
        description = "Start coordinate of region in genome",
        examples = "2570, 15234",
        data_type = "integer",
        required = TRUE,
        notes = "Must be less than end position"
      ),
      end_pos = list(
        title = "Region end position",
        description = "End coordinate of region in genome",
        examples = "3120, 16789",
        data_type = "integer",
        required = TRUE,
        notes = "Must be greater than start position"
      ),
      region_length = list(
        title = "Region length(bp)",
        description = "Base pair length of region",
        examples = "550, 1555",
        data_type = "integer",
        required = TRUE,
        notes = "Used for region length normalization analysis"
      ),
      region_type = list(
        title = "Region type",
        description = "Functional classification of region",
        examples = "intergenic, intron",
        data_type = "character",
        required = TRUE,
        notes = "Used for region type grouping analysis"
      )
    )
  } else if (file_type == "genome_regions") {
    descriptions <- list(
      species = cpop_field_desc(
        title = "Species name",
        description = "Species name. One row per species; coordinates match the reference used for variant calling.",
        examples = "Glycine_max",
        data_type = "character",
        required = TRUE,
        requirement = "Required",
        example_column = "species"
      ),
      lsc_start = cpop_field_desc(
        title = "LSC start",
        description = "LSC start coordinate (bp).",
        examples = "1",
        data_type = "integer",
        required = TRUE,
        requirement = "Required",
        example_column = "lsc_start"
      ),
      lsc_end = cpop_field_desc(
        title = "LSC end",
        description = "LSC end coordinate (bp).",
        examples = "83179",
        data_type = "integer",
        required = TRUE,
        requirement = "Required",
        example_column = "lsc_end"
      ),
      ir_start = cpop_field_desc(
        title = "IRa start",
        description = "IRa start coordinate (bp).",
        examples = "83180",
        data_type = "integer",
        required = TRUE,
        requirement = "Required",
        example_column = "ir_start"
      ),
      ir_end = cpop_field_desc(
        title = "IRa end",
        description = "IRa end coordinate (bp).",
        examples = "108753",
        data_type = "integer",
        required = TRUE,
        requirement = "Required",
        example_column = "ir_end"
      ),
      ssc_start = cpop_field_desc(
        title = "SSC start",
        description = "SSC start coordinate (bp).",
        examples = "108754",
        data_type = "integer",
        required = TRUE,
        requirement = "Required",
        example_column = "ssc_start"
      ),
      ssc_end = cpop_field_desc(
        title = "SSC end",
        description = "SSC end coordinate (bp).",
        examples = "126649",
        data_type = "integer",
        required = TRUE,
        requirement = "Required",
        example_column = "ssc_end"
      ),
      total_length = cpop_field_desc(
        title = "Complete plastome length",
        description = "Complete plastome length including both IR copies.",
        examples = "152222",
        data_type = "integer",
        required = TRUE,
        requirement = "Required",
        example_column = "total_length"
      ),
      special_handling = cpop_field_desc(
        title = "Special structure flag",
        description = "Optional flag for unusual structure (for example missing IR). Empty in the six-species example.",
        examples = "",
        data_type = "character",
        required = FALSE,
        requirement = "Optional",
        example_column = "special_handling"
      )
    )
  } else if (file_type == "group_info") {
    descriptions <- list(
      species = cpop_field_desc(
        title = "Species name",
        description = "Species name. One row per species. Remaining columns are optional comparison factors.",
        examples = "Glycine_max",
        data_type = "character",
        required = TRUE,
        requirement = "Required",
        example_column = "species"
      ),
      Phylogeny = cpop_field_desc(
        title = "Phylogeny",
        description = "Optional species attribute used as a comparison factor.",
        examples = "Eudicots",
        data_type = "character",
        required = FALSE,
        requirement = "As needed for comparisons",
        example_column = "Phylogeny"
      ),
      Life_form = cpop_field_desc(
        title = "Life form",
        description = "Optional species attribute used as a comparison factor.",
        examples = "Herbaceous",
        data_type = "character",
        required = FALSE,
        requirement = "As needed for comparisons",
        example_column = "Life_form"
      ),
      Status = cpop_field_desc(
        title = "Status",
        description = "Optional species attribute used as a comparison factor.",
        examples = "Cultivar",
        data_type = "character",
        required = FALSE,
        requirement = "As needed for comparisons",
        example_column = "Status"
      )
    )
  } else if (file_type == "species_order") {
    descriptions <- list(
      species = cpop_field_desc(
        title = "Species name",
        description = "Species name. Row order is the display order in figures.",
        examples = "Oryza_rufipogon",
        data_type = "character",
        required = TRUE,
        requirement = "Required",
        example_column = "species"
      ),
      custom_label = cpop_field_desc(
        title = "Display label",
        description = "Optional plot label.",
        examples = "O.ruf",
        data_type = "character",
        required = FALSE,
        requirement = "Optional",
        example_column = "custom_label"
      )
    )
  } else if (file_type %in% c("gene_function_mapping", "gene_function_map")) {
    descriptions <- list(
      gene_id = cpop_field_desc(
        title = "Gene name",
        description = "Gene name; must match the annotation table. Used by M03 functional-category enrichment.",
        examples = "accD",
        data_type = "character",
        required = TRUE,
        requirement = "Required",
        example_column = "gene_id"
      ),
      functional_group = cpop_field_desc(
        title = "Functional subcategory",
        description = "Optional functional subcategory.",
        examples = "Acetyl-CoA Carboxylase Subunit",
        data_type = "character",
        required = FALSE,
        requirement = "Optional",
        example_column = "functional_group"
      ),
      gene_category = cpop_field_desc(
        title = "Functional category",
        description = "Functional category.",
        examples = "Other Functional Genes",
        data_type = "character",
        required = TRUE,
        requirement = "Required",
        example_column = "gene_category"
      )
    )
  } else {
    descriptions <- list()
  }

  descriptions
}

#' Generate smart column mapping suggestions with file type support
#' 
#' @param column_names Vector of column names from user's data
#' @param file_type Type of file ("main_data", "cds_lengths", "region_info", "genome_regions", "group_info")
#' @return List of mapping suggestions for each expected column
generate_smart_mapping <- function(column_names, file_type = "main_data") {
  
  # Define comprehensive mapping rules for different file types
  if (file_type == "main_data") {
    mapping_rules <- list(
      # Core required fields (original V1-V6)
      sample_id = c("sample_id", "sample", "id", "sample", "sample_id", "sample_name", "accession", "V1", "sampleid"),
      species = c("species", "organism", "species_name", "species", "species_name", "species_id", "spp", "V2", "taxon"),
      position = c("position", "pos", "location", "position", "coordinate", "coordinate", "chr_pos", "genome_pos", "V3"),
      variant_type = c("variant_type", "var_type", "mutation_type", "Variant type", "type", "variant", "variant", "V4", "vartype"),
      ref_allele = c("ref_allele", "ref", "reference", "Reference allele", "reference_allele", "V5", "ref_seq"),
      alt_allele = c("alt_allele", "alt", "alternative", "Variant allele", "alternative_allele", "V6", "alt_seq"),
      
      # Extended fields (original V7-V15)
      var_location = c("var_location", "location_type", "variant position", "genomic_location", "annotation", "V8", "feature"),
      gene_name = c("gene_name", "gene", "gene_name", "gene_id", "locus", "V14", "geneid")
    )
  } else if (file_type == "cds_lengths") {
    mapping_rules <- list(
      gene_name = c("gene_name", "gene", "gene_name", "gene_id", "locus", "name", "geneid"),
      gene_length = c("gene_length", "length", "Gene length", "size", "bp", "basepairs", "len"),
      species = c("species", "organism", "species_name", "species", "species_name", "taxon")
    )
  } else if (file_type == "region_info") {
    mapping_rules <- list(
      region_name = c("region_name", "region", "region_name", "name", "region_id", "feature"),
      start_pos = c("start_pos", "start", "start position", "start_position", "begin", "from"),
      end_pos = c("end_pos", "end", "end position", "end_position", "finish", "to"),
      region_length = c("region_length", "length", "Region length", "size", "len"),
      region_type = c("region_type", "type", "Region type", "category", "feature_type")
    )
  } else if (file_type == "genome_regions") {
    mapping_rules <- list(
      species = c("species", "organism", "species_name", "species", "species_name", "taxon"),
      LSC_start = c("LSC_start", "lsc_start", "LSC start", "large_single_copy_start"),
      LSC_end = c("LSC_end", "lsc_end", "LSC end", "large_single_copy_end"),
      IR_start = c("IR_start", "ir_start", "IR start", "inverted_repeat_start"),
      IR_end = c("IR_end", "ir_end", "IR end", "inverted_repeat_end"),
      SSC_start = c("SSC_start", "ssc_start", "SSC start", "small_single_copy_start"),
      SSC_end = c("SSC_end", "ssc_end", "SSC end", "small_single_copy_end"),
      special_handling = c("special_handling", "special", "special handling", "notes", "comment")
    )
  } else if (file_type == "group_info") {
    mapping_rules <- list(
      sample_id = c("sample_id", "sample", "id", "sample", "sample_id", "sample_name", "accession", "sampleid"),
      group_name = c("group_name", "group", "group", "category", "class", "type"),
      subgroup = c("subgroup", "sub_group", "Subgroup", "subcategory", "subclass")
    )
  } else {
    stop(paste("Unknown file_type:", file_type))
  }
  
  # Initialize suggested mapping
  suggested_mapping <- list()
  
  # For each expected column, find the best match
  for (standard_col in names(mapping_rules)) {
    possible_names <- mapping_rules[[standard_col]]
    
    # Normalize column names for better matching (handle underscores and dots)
    normalized_user_cols <- tolower(gsub("[._-]", "", column_names))
    normalized_possible <- tolower(gsub("[._-]", "", possible_names))
    
    # First try exact match (case-insensitive, normalized)
    exact_match_idx <- which(normalized_user_cols %in% normalized_possible)
    
    if (length(exact_match_idx) > 0) {
      suggested_mapping[[standard_col]] <- column_names[exact_match_idx[1]]
    } else {
      # Try partial match for keywords
      partial_matches <- c()
      for (keyword in possible_names) {
        normalized_keyword <- tolower(gsub("[._-]", "", keyword))
        matches_idx <- which(grepl(normalized_keyword, normalized_user_cols, fixed = TRUE))
        if (length(matches_idx) > 0) {
          partial_matches <- c(partial_matches, column_names[matches_idx[1]])
        }
      }
      
      if (length(partial_matches) > 0) {
        suggested_mapping[[standard_col]] <- partial_matches[1]
      } else {
        suggested_mapping[[standard_col]] <- ""
      }
    }
  }
  
  log_message(paste("Smart mapping suggestions generated for", file_type, "with", length(column_names), "columns"))
  
  return(suggested_mapping)
}

#' Validate column mapping completeness with file type support
#' 
#' @param mapping_list List of user-selected column mappings
#' @param file_type Type of file
#' @return List with validation results
validate_column_mapping <- function(mapping_list, file_type = "main_data") {
  
  # Define required columns by file type
  if (file_type == "main_data") {
    required_columns <- c("species", "variant_type", "position", "sample_id", "ref_allele", "alt_allele")
  } else if (file_type == "cds_lengths") {
    required_columns <- c("gene_name", "gene_length")
  } else if (file_type == "region_info") {
    required_columns <- c("region_name", "start_pos", "end_pos", "region_length", "region_type")
  } else if (file_type == "genome_regions") {
    required_columns <- c("species", "LSC_start", "LSC_end", "IR_start", "IR_end", "SSC_start", "SSC_end")
  } else if (file_type == "group_info") {
    required_columns <- c("sample_id", "group_name")
  } else {
    required_columns <- c()
  }
  
  # Check for missing required mappings
  missing_required <- c()
  for (required_col in required_columns) {
    if (is.null(mapping_list[[required_col]]) || mapping_list[[required_col]] == "") {
      missing_required <- c(missing_required, required_col)
    }
  }
  
  # Check for duplicate mappings
  mapped_columns <- unlist(mapping_list)
  mapped_columns <- mapped_columns[mapped_columns != ""]
  duplicate_mappings <- mapped_columns[duplicated(mapped_columns)]
  
  # Generate validation result
  validation_result <- list(
    is_valid = length(missing_required) == 0,
    missing_required = missing_required,
    duplicate_mappings = unique(duplicate_mappings),
    warnings = c(),
    errors = c()
  )
  
  # Generate error messages
  if (length(missing_required) > 0) {
    descriptions <- get_field_descriptions(file_type)
    missing_titles <- sapply(missing_required, function(col) {
      desc <- descriptions[[col]]
      if (!is.null(desc)) desc$title else col
    })
    validation_result$errors <- c(validation_result$errors, 
                                  paste("Please complete mapping for required fields:", paste(missing_titles, collapse = ", ")))
  }
  
  # Generate warning messages
  if (length(duplicate_mappings) > 0) {
    validation_result$warnings <- c(validation_result$warnings,
                                    paste("Following columns are mapped multiple times:", paste(duplicate_mappings, collapse = ", ")))
  }
  
  return(validation_result)
}

#' Apply column mapping to data frame
#' 
#' @param data Original data frame
#' @param mapping_list List of column mappings (standard_name -> original_name)
#' @param file_type Type of file for validation
#' @return Data frame with renamed columns
apply_column_mapping <- function(data, mapping_list, file_type = "main_data") {
  
  if (is.null(data) || nrow(data) == 0) {
    log_message("No data available for column mapping", level = "warning")
    return(data)
  }
  
  mapped_data <- data
  successful_mappings <- c()
  failed_mappings <- c()
  
  # Apply each mapping
  for (standard_name in names(mapping_list)) {
    original_name <- mapping_list[[standard_name]]
    
    # Skip empty mappings
    if (is.null(original_name) || original_name == "") {
      next
    }
    
    # Check if original column exists
    if (original_name %in% names(mapped_data)) {
      # Rename the column
      names(mapped_data)[names(mapped_data) == original_name] <- standard_name
      successful_mappings <- c(successful_mappings, paste(original_name, "->", standard_name))
    } else {
      failed_mappings <- c(failed_mappings, original_name)
    }
  }
  
  # Log results
  if (length(successful_mappings) > 0) {
    log_message(paste("Column mapping applied for", file_type, ":", paste(successful_mappings, collapse = ", ")))
  }
  
  if (length(failed_mappings) > 0) {
    log_message(paste("Column mapping failed for", file_type, ":", paste(failed_mappings, collapse = ", ")), level = "warning")
  }
  
  return(mapped_data)
}

#' Generate enhanced data quality summary
#' 
#' @param data Data frame to analyze
#' @param file_type Type of file for context-specific analysis
#' @return Character string with data quality summary
generate_data_quality_summary <- function(data, file_type = "main_data") {
  
  if (is.null(data) || nrow(data) == 0) {
    return("No data available for analysis")
  }
  
  # Basic statistics
  n_rows <- nrow(data)
  n_cols <- ncol(data)
  
  # Missing values analysis
  missing_counts <- sapply(data, function(x) sum(is.na(x) | x == ""))
  total_missing <- sum(missing_counts)
  missing_percentage <- round(total_missing / (n_rows * n_cols) * 100, 2)
  
  # Identify columns with high missing rates
  high_missing_cols <- names(missing_counts[missing_counts > n_rows * 0.5])
  
  # File-type specific analysis
  specific_summary <- ""
  if (file_type == "main_data" && "species" %in% names(data)) {
    species_count <- length(unique(data$species[!is.na(data$species) & data$species != ""]))
    specific_summary <- paste("Detected", species_count, "species")
  } else if (file_type == "cds_lengths" && "gene_name" %in% names(data)) {
    gene_count <- length(unique(data$gene_name[!is.na(data$gene_name) & data$gene_name != ""]))
    specific_summary <- paste("Contains", gene_count, "gene length information")
  }
  
  # Generate summary
  summary_lines <- c(
    paste("Data dimensions:", n_rows, "rows x", n_cols, "columns"),
    paste("Missing values:", total_missing, "items (", missing_percentage, "%)"),
    paste("Column names:", paste(names(data), collapse = ", "))
  )
  
  if (specific_summary != "") {
    summary_lines <- c(summary_lines, specific_summary)
  }
  
  if (length(high_missing_cols) > 0) {
    summary_lines <- c(summary_lines, 
                       paste("High missing rate columns (>50%):", paste(high_missing_cols, collapse = ", ")))
  }
  
  return(paste(summary_lines, collapse = "\n"))
}

#' Create sample data for testing different file types
#' 
#' @param n_rows Number of rows to generate
#' @param file_type Type of file to generate
#' @return Data frame with sample data
create_sample_data <- function(n_rows = 100, file_type = "main_data") {
  
  if (file_type == "main_data") {
    sample_data <- data.frame(
      Sample_ID = paste0("S", 1:n_rows),
      Organism = sample(c("Glycine_max", "Glycine_soja", "Pisum_sativum"), n_rows, replace = TRUE),
      Location = sample(1:100000, n_rows, replace = TRUE),
      Mutation_Type = sample(c("snp", "ins", "del", "complex"), n_rows, replace = TRUE),
      Reference = sample(c("A", "T", "C", "G"), n_rows, replace = TRUE),
      Alternative = sample(c("A", "T", "C", "G"), n_rows, replace = TRUE),
      stringsAsFactors = FALSE
    )
  } else if (file_type == "cds_lengths") {
    genes <- c("matK", "rbcL", "atpF", "ndhF", "rpoC1", "rpoC2")
    sample_data <- data.frame(
      Gene = rep(genes, ceiling(n_rows/length(genes)))[1:n_rows],
      Length = sample(500:3000, n_rows, replace = TRUE),
      stringsAsFactors = FALSE
    )
  }
  
  return(sample_data)
}

# log_message("Enhanced column mapping utilities loaded successfully", level = "info")