existing_data_fixture <- function(root, sid = "sess_exist") {
  sess <- file.path(root, "app_data", "sessions", sid)
  p01 <- file.path(sess, "results", "processed_data", "P01_preprocessed")
  p02 <- file.path(sess, "results", "processed_data", "P02_filtered")
  p03 <- file.path(sess, "results", "processed_data", "P03_normalized")
  dir.create(p01, recursive = TRUE, showWarnings = FALSE)
  dir.create(p02, recursive = TRUE, showWarnings = FALSE)
  dir.create(p03, recursive = TRUE, showWarnings = FALSE)
  ira <- data.frame(
    sample_id = c("s1", "s2"),
    species = c("spA", "spB"),
    position = c(10L, 20L),
    var_type = c("snp", "INDEL"),
    gene = c("psbA", "psbA"),
    region_type = c("CDS", "IGS"),
    genome_region = c("LSC", "LSC"),
    stringsAsFactors = FALSE
  )
  utils::write.csv(ira, file.path(p01, "annotated_variants_ira_only.csv"), row.names = FALSE)
  utils::write.csv(ira, file.path(p01, "annotated_variants_full_genome.csv"), row.names = FALSE)
  utils::write.csv(
    data.frame(species = c("spA", "spB"), region_name = "psbA", region_type = "CDS",
               start_pos = 1, end_pos = 10, stringsAsFactors = FALSE),
    file.path(p01, "region_info_complete.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    data.frame(species = c("spA", "spB"), lsc_start = 1, lsc_end = 10, stringsAsFactors = FALSE),
    file.path(p01, "processed_genome_regions.csv"),
    row.names = FALSE
  )
  utils::write.csv(ira, file.path(p02, "variants_filtered.csv"), row.names = FALSE)
  freq <- data.frame(
    species = c("spA", "spB"),
    var_type = c("snp", "INDEL"),
    region_type = c("CDS", "IGS"),
    gene = c("psbA", "psbA"),
    variant_count = c(2, 3),
    region_length = c(1000, 500),
    frequency_per_kb = c(2, 6),
    stringsAsFactors = FALSE
  )
  utils::write.csv(freq, file.path(p03, "normalized_frequencies.csv"), row.names = FALSE)
  sess
}
