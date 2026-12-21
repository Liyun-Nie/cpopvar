local_m05_fixture <- function(envir = parent.frame()) {
  root <- withr::local_tempdir(.local_envir = envir)
  withr::local_options(cpopvar.output_dir = root, .local_envir = envir)
  session_id <- "m05_u8a0"
  paths <- get_session_paths(session_id, create_dirs = TRUE, output_dir = root)
  p01 <- get_processing_stage_path(session_id, "P01_preprocessed", create_dir = TRUE, output_dir = root)

  genome_regions <- data.frame(
    species = c("Demo_alpha", "Demo_beta"),
    lsc_start = 1,
    lsc_end = 2000,
    ir_start = 2001,
    ir_end = 2500,
    ssc_start = 2501,
    ssc_end = 3000,
    total_length = 3500,
    genome_structure_type = "standard_quadripartite",
    special_handling = NA_character_,
    notes = "fixture",
    stringsAsFactors = FALSE
  )
  genome_path <- file.path(root, "genome_regions.csv")
  readr::write_csv(genome_regions, genome_path)

  region_info <- data.frame(
    species = c("Demo_alpha", "Demo_beta", "Demo_alpha", "Demo_beta"),
    region_name = c("psbA", "psbA", "IGS_psbA-matK", "IGS_psbA-matK"),
    region_type = c("CDS", "CDS", "IGS", "IGS"),
    gene = c("psbA", "psbA", NA_character_, NA_character_),
    region_start = c(100, 110, 210, 220),
    region_end = c(200, 210, 300, 310),
    region_length = c(101, 101, 91, 91),
    genome_region = "LSC",
    stringsAsFactors = FALSE
  )
  readr::write_csv(region_info, file.path(p01, "region_info_complete.csv"))

  m03 <- data.frame(
    gene = "psbA",
    num_species = 2L,
    mean_frequency = 1.5,
    max_frequency = 2,
    species_list = "Demo_alpha, Demo_beta",
    stringsAsFactors = FALSE
  )
  m04 <- data.frame(
    poiGS_ID = "poiGS_psbA-matK",
    num_species = 2L,
    mean_frequency = 1.2,
    max_frequency = 1.8,
    species_list = "Demo_alpha, Demo_beta",
    stringsAsFactors = FALSE
  )
  m03_path <- file.path(paths$plots, "M03_hotspot", "M03_hotspot", "M03_core_shared_hotspots.csv")
  m04_path <- file.path(
    paths$plots, "M04_poigs_hotspot_engine", "M04_igs_hotspot",
    "M04_core_shared_poigs_hotspots.csv"
  )
  dir.create(dirname(m03_path), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(m04_path), recursive = TRUE, showWarnings = FALSE)
  readr::write_csv(m03, m03_path)
  readr::write_csv(m04, m04_path)

  other_dir <- file.path(root, "other_session")
  dir.create(other_dir, recursive = TRUE, showWarnings = FALSE)
  other_m03 <- file.path(other_dir, "M03_core_shared_hotspots.csv")
  other_m04 <- file.path(other_dir, "M04_core_shared_poigs_hotspots.csv")
  readr::write_csv(m03, other_m03)
  readr::write_csv(m04, other_m04)

  config <- list(
    session_info = list(session_id = session_id),
    input_files = list(genome_regions = genome_path),
    visualization_settings = list(
      color_system = list(
        default_palette = list(selected = "d3"),
        custom_palettes = list(
          by_variable = list(
            var_type = list(
              type = "manual",
              values = c(snp = "#CE4545", INDEL = "#3e9faf")
            )
          )
        )
      )
    )
  )

  list(
    root = root,
    session_id = session_id,
    paths = paths,
    config = config,
    genome_regions = genome_regions,
    m03_path = m03_path,
    m04_path = m04_path,
    other_m03 = other_m03,
    other_m04 = other_m04
  )
}

test_that("M05 CDS-only does not require an M04 file", {
  fx <- local_m05_fixture()
  unlink(fx$m04_path)

  expect_error(
    run_M05_hotspot_ideogram(
      config = fx$config,
      output_dir = fx$paths$plots,
      task_params = list()
    ),
    "M04 hotspots file not found"
  )

  result <- suppressWarnings(run_M05_hotspot_ideogram(
    config = fx$config,
    output_dir = fx$paths$plots,
    task_params = list(hotspot_sources = "CDS", show_ir_boundaries = FALSE)
  ))
  expect_true(result$success)
  markers <- readr::read_csv(result$manifest$markers_data, show_col_types = FALSE)
  expect_true(all(markers$Type == "CDS_Hotspot"))
  expect_false(any(markers$Type == "poiGS_Hotspot"))
})

test_that("M05 IGS-only does not require an M03 file", {
  fx <- local_m05_fixture()
  unlink(fx$m03_path)

  expect_error(
    run_M05_hotspot_ideogram(
      config = fx$config,
      output_dir = fx$paths$plots,
      task_params = list()
    ),
    "M03 hotspots file not found"
  )

  result <- suppressWarnings(run_M05_hotspot_ideogram(
    config = fx$config,
    output_dir = fx$paths$plots,
    task_params = list(hotspot_sources = "IGS", show_ir_boundaries = FALSE)
  ))
  expect_true(result$success)
  markers <- readr::read_csv(result$manifest$markers_data, show_col_types = FALSE)
  expect_true(all(markers$Type == "poiGS_Hotspot"))
  expect_false(any(markers$Type == "CDS_Hotspot"))
})

test_that("M05 can read M03 and M04 hotspot tables from another session", {
  fx <- local_m05_fixture()
  unlink(fx$m03_path)
  unlink(fx$m04_path)

  result <- suppressWarnings(run_M05_hotspot_ideogram(
    config = fx$config,
    output_dir = fx$paths$plots,
    task_params = list(
      m03_hotspots_path = fx$other_m03,
      m04_hotspots_path = fx$other_m04,
      show_ir_boundaries = FALSE
    )
  ))
  expect_true(result$success)
  markers <- readr::read_csv(result$manifest$markers_data, show_col_types = FALSE)
  expect_setequal(unique(markers$Type), c("CDS_Hotspot", "poiGS_Hotspot"))
})

test_that("poigs_canonical_pair() ignores prefix and gene order", {
  key <- cpopvar:::poigs_canonical_pair
  expect_identical(key("IGS_rps11-rpl36"), "rpl36-rps11")
  expect_identical(key("poiGS_rpl36-rps11"), "rpl36-rps11")
  expect_identical(key(c("IGS_atpF-atpA", "IGS_atpA-atpF")), c("atpA-atpF", "atpA-atpF"))
  expect_identical(key("IGS_single"), "single")
  expect_identical(key(NA_character_), NA_character_)
})

test_that("M05 places poiGS hotspots whose annotation order is reversed", {
  fx <- local_m05_fixture()
  p01 <- get_processing_stage_path(fx$session_id, "P01_preprocessed", output_dir = fx$root)
  region_info <- readr::read_csv(file.path(p01, "region_info_complete.csv"), show_col_types = FALSE)
  # Demo_beta annotates the same IGS in the opposite gene order; M04 sorts to matK-psbA
  region_info$region_name[region_info$species == "Demo_alpha" & region_info$region_type == "IGS"] <- "IGS_matK-psbA"
  region_info$region_name[region_info$species == "Demo_beta" & region_info$region_type == "IGS"] <- "IGS_psbA-matK"
  readr::write_csv(region_info, file.path(p01, "region_info_complete.csv"))
  m04 <- readr::read_csv(fx$m04_path, show_col_types = FALSE)
  m04$poiGS_ID <- "poiGS_matK-psbA"
  readr::write_csv(m04, fx$m04_path)

  result <- suppressWarnings(run_M05_hotspot_ideogram(
    config = fx$config,
    output_dir = fx$paths$plots,
    task_params = list(hotspot_sources = "IGS", show_ir_boundaries = FALSE)
  ))
  expect_true(result$success)
  markers <- readr::read_csv(result$manifest$markers_data, show_col_types = FALSE)
  igs <- markers[markers$Type == "poiGS_Hotspot", ]
  expect_equal(nrow(igs), 2L)
  expect_equal(length(unique(as.character(igs$Chr))), 2L)
  expect_setequal(as.numeric(igs$Start), c(210, 220))
})

test_that("M05 IR markers without M01 match create_region_marker_data()", {
  fx <- local_m05_fixture()
  m01_marker_path <- file.path(
    fx$paths$plots,
    "M01_distribution",
    "structural_relational",
    "chromosome_distribution",
    "M01_region_markers.csv"
  )
  expect_false(file.exists(m01_marker_path))

  result <- suppressWarnings(run_M05_hotspot_ideogram(
    config = fx$config,
    output_dir = fx$paths$plots,
    task_params = list(show_ir_boundaries = TRUE)
  ))
  expect_true(result$success)

  markers <- readr::read_csv(result$manifest$markers_data, show_col_types = FALSE)
  ir_from_m05 <- markers %>%
    dplyr::filter(.data$Type == "IR") %>%
    dplyr::transmute(
      Type = as.character(.data$Type),
      Shape = as.character(.data$Shape),
      Chr = as.character(.data$Chr),
      Start = as.numeric(.data$Start),
      End = as.numeric(.data$End),
      color = as.character(.data$color)
    ) %>%
    dplyr::arrange(.data$Chr, .data$Start)

  expected <- cpopvar:::create_region_marker_data(
    regions_data = fx$genome_regions,
    species_id_mapping = data.frame(
      species = c("Demo_alpha", "Demo_beta"),
      species_id = c("1", "2"),
      stringsAsFactors = FALSE
    ),
    display_mode = "IRA_only",
    config = fx$config
  ) %>%
    dplyr::mutate(
      Type = as.character(.data$Type),
      Shape = as.character(.data$Shape),
      Chr = as.character(.data$Chr),
      color = as.character(.data$color)
    ) %>%
    dplyr::arrange(.data$Chr, .data$Start)

  m01_copy <- cpopvar:::create_region_marker_data(
    regions_data = fx$genome_regions,
    species_id_mapping = data.frame(
      species = c("Demo_alpha", "Demo_beta"),
      species_id = c("1", "2"),
      stringsAsFactors = FALSE
    ),
    display_mode = "IRA_only",
    config = fx$config
  )
  expect_equal(as.data.frame(expected), as.data.frame(m01_copy))
  expect_equal(as.data.frame(ir_from_m05), as.data.frame(expected))

  no_ir <- suppressWarnings(run_M05_hotspot_ideogram(
    config = fx$config,
    output_dir = file.path(fx$paths$plots, "no_ir"),
    task_params = list(show_ir_boundaries = FALSE)
  ))
  expect_true(no_ir$success)
  no_ir_markers <- readr::read_csv(no_ir$manifest$markers_data, show_col_types = FALSE)
  expect_false(any(no_ir_markers$Type == "IR"))
})
