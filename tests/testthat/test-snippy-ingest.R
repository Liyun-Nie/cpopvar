write_snps_tab <- function(path, rows) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  header <- paste(
    c(
      "CHROM", "POS", "TYPE", "REF", "ALT", "EVIDENCE", "FTYPE", "STRAND",
      "NT_POS", "AA_POS", "EFFECT", "LOCUS_TAG", "GENE", "PRODUCT"
    ),
    collapse = "\t"
  )
  lines <- vapply(rows, function(r) paste(r, collapse = "\t"), character(1))
  writeLines(c(header, lines), path)
}

make_snippy_fixture <- function(root) {
  chrom <- "Citrullus_lanatu"
  write_snps_tab(
    file.path(root, "Citrullus_lanatus", "0332", "snps.tab"),
    list(
      c(chrom, "10", "snp", "A", "G", "A:10 G:2", "", "+", "", "", "intergenic_region", "", "", ""),
      c(chrom, "20", "snp", "C", "T", "C:8 T:3", "repeat_region", "+", "", "", "", "", "", ""),
      c(chrom, "30", "snp", "G", "A", "G:7 A:2", "intron", "+", "", "", "intron_variant", "", "trnD-GTC", ""),
      c(chrom, "40", "snp", "T", "C", "T:6 C:2", "tRNA", "+", "", "", "", "", "trnH-GTG", ""),
      c(chrom, "50", "snp", "A", "C", "A:5 C:2", "exon", "+", "", "", "", "", "psbA", ""),
      c(chrom, "55", "snp", "A", "T", "A:5 T:1", "", "+", "", "", "intron_variant", "", "", ""),
      c(chrom, "60", "ins", "A", "AT", "A:4 AT:2", "CDS", "+", "", "", "", "", "clpP1 ", ""),
      c(chrom, "70", "del", "AT", "A", "AT:3 A:1", "CDS", "+", "", "", "", "", "rps16 ", ""),
      c(chrom, "80", "snp", "A", "G", "A:3 G:1", "CDS", "+", "", "", "", "", "arpF", ""),
      c(chrom, "90", "snp", "C", "T", "C:3 T:1", "CDS", "+", "", "", "", "", "atpF", "")
    )
  )
  write_snps_tab(
    file.path(root, "Citrullus_lanatus", "empty01", "snps.tab"),
    list()
  )
  dir.create(file.path(root, "Citrullus_lanatus", "missing01"), recursive = TRUE, showWarnings = FALSE)
  write_snps_tab(
    file.path(root, "Glycine_soja", "s1", "snps.tab"),
    list(
      c("Glycine_soja", "100", "snp", "A", "G", "A:10 G:2", "CDS", "+", "", "", "missense_variant", "", "pafII", ""),
      c("Glycine_soja", "200", "snp", "C", "T", "C:8 T:3", "intron", "+", "", "", "intron_variant", "", "", ""),
      c("Glycine_soja", "100", "snp", "A", "G", "A:10 G:2", "CDS", "+", "", "", "missense_variant", "", "pafII", "")
    )
  )
  write_snps_tab(
    file.path(root, "Wide_cds", "w1", "snps.tab"),
    list(
      c("Wide_cds", "1", "snp", "A", "G", "A:10 G:2", "CDS", "+", "", "", "", "", "psaB", ""),
      c("Wide_cds", "50000", "snp", "C", "T", "C:8 T:3", "CDS", "+", "", "", "", "", "psaB", "")
    )
  )
  root
}

test_that("scan keeps leading zeros and flags empty or missing tabs", {
  root <- make_snippy_fixture(withr::local_tempdir())
  samples <- scan_snippy_samples(root)
  expect_true("0332" %in% samples$sample_id)
  expect_false("332" %in% samples$sample_id)
  expect_equal(samples$status[samples$sample_id == "empty01"], "empty_header_only")
  expect_equal(samples$status[samples$sample_id == "missing01"], "missing")
})

test_that("merge drops CHROM, prepends ids, and keeps ins/del", {
  root <- make_snippy_fixture(withr::local_tempdir())
  merged <- merge_snippy_tabs(root)
  expect_true(all(c("sample_id", "species", "position", "var_type", "gene", "region_type") %in% names(merged$data)))
  expect_true("ins" %in% merged$data$var_type)
  expect_true("del" %in% merged$data$var_type)
  cit <- merged$species_summary[merged$species_summary$species == "Citrullus_lanatus", ]
  expect_equal(cit$n_samples, 3)
  expect_equal(cit$n_zero_variant, 1)
  expect_equal(cit$n_missing, 1)
})

test_that("N2 F1–F3 auto-map empty FTYPE, repeat_region, intron/tRNA/exon", {
  root <- make_snippy_fixture(withr::local_tempdir())
  merged <- merge_snippy_tabs(root)
  cit <- merged$data[merged$data$species == "Citrullus_lanatus", ]
  qc <- qc_snippy_variants(cit, merged$sample_table, apply_suggestions = FALSE)
  expect_true(any(qc$log$rule == "N2"))
  expect_true(any(qc$log$rule == "F2"))
  expect_true(any(qc$log$rule == "F3"))
  expect_true(any(qc$log$rule == "F1"))
  expect_true("intergenic" %in% qc$data$region_type)
  expect_true("tRNA-intron" %in% qc$data$region_type)
  expect_true("tRNA-CDS" %in% qc$data$region_type)
  expect_true("CDS" %in% qc$data$region_type)
  expect_gt(qc$summary$auto_fixed, 0)
})

test_that("W2 skips standard pairs, co-occurrence, and one-click edit-distance", {
  root <- withr::local_tempdir()
  write_snps_tab(
    file.path(root, "SpA", "s1", "snps.tab"),
    list(
      c("SpA", "10", "snp", "A", "G", "A:1 G:1", "CDS", "+", "", "", "", "", "psaA", ""),
      c("SpA", "20", "snp", "C", "T", "C:1 T:1", "CDS", "+", "", "", "", "", "rps16", ""),
      c("SpA", "30", "snp", "A", "C", "A:1 C:1", "CDS", "+", "", "", "", "", "arpF", ""),
      c("SpA", "40", "snp", "G", "T", "G:1 T:1", "CDS", "+", "", "", "", "", "psbA", "")
    )
  )
  write_snps_tab(
    file.path(root, "SpB", "s1", "snps.tab"),
    list(
      c("SpB", "10", "snp", "A", "G", "A:1 G:1", "CDS", "+", "", "", "", "", "psbA", ""),
      c("SpB", "20", "snp", "C", "T", "C:1 T:1", "CDS", "+", "", "", "", "", "rpl16", ""),
      c("SpB", "30", "snp", "A", "C", "A:1 C:1", "CDS", "+", "", "", "", "", "atpF", "")
    )
  )
  write_snps_tab(
    file.path(root, "SpC", "s1", "snps.tab"),
    list(
      c("SpC", "10", "snp", "A", "G", "A:1 G:1", "CDS", "+", "", "", "", "", "zzpA", ""),
      c("SpC", "20", "snp", "C", "T", "C:1 T:1", "CDS", "+", "", "", "", "", "zzpB", "")
    )
  )
  merged <- merge_snippy_tabs(root)
  qc <- qc_snippy_variants(merged$data, merged$sample_table, apply_suggestions = FALSE)
  types <- qc$q7_pairs
  expect_false(any(types$gene_a == "psaA" & types$gene_b == "psbA") ||
                 any(types$gene_a == "psbA" & types$gene_b == "psaA"))
  expect_false(any((types$gene_a == "rps16" & types$gene_b == "rpl16") |
                     (types$gene_a == "rpl16" & types$gene_b == "rps16")))
  ed <- types[types$type == "edit_distance", ]
  expect_true(any((ed$gene_a == "arpF" & ed$gene_b == "atpF") |
                    (ed$gene_a == "atpF" & ed$gene_b == "arpF")))
  expect_false(any((ed$gene_a == "zzpA" & ed$gene_b == "zzpB") |
                     (ed$gene_a == "zzpB" & ed$gene_b == "zzpA")))
  applied <- apply_snippy_suggestions(merged$data, merged$sample_table)
  expect_true(any(applied$data$gene == "arpF"))
  confirmed <- apply_snippy_suggestions(
    merged$data,
    merged$sample_table,
    confirm_edit_distance = "arpF|atpF"
  )
  expect_false(any(confirmed$data$gene == "arpF"))
  expect_true(any(confirmed$data$gene == "atpF"))
})

test_that("F4 W2 F5 are suggestions until accepted", {
  root <- make_snippy_fixture(withr::local_tempdir())
  merged <- merge_snippy_tabs(root)
  qc <- qc_snippy_variants(merged$data, merged$sample_table, apply_suggestions = FALSE)
  expect_true(any(qc$log$rule == "F4"))
  expect_true(any(qc$log$rule == "F5"))
  expect_true(any(qc$data$gene == "trnD-GTC"))
  applied <- apply_snippy_suggestions(merged$data, merged$sample_table)
  expect_true(any(applied$data$gene == "trnD-GUC"))
  expect_false(any(grepl("^intron_variant", na.omit(applied$data$functional_annotation[applied$data$region_type == "intergenic"]))))
})

test_that("W8 W10 W1 warn and do not block use as main_data", {
  root <- make_snippy_fixture(withr::local_tempdir())
  merged <- merge_snippy_tabs(root)
  qc <- qc_snippy_variants(merged$data, merged$sample_table)
  expect_true(any(qc$log$rule == "W8"))
  expect_true(any(qc$log$rule == "W10"))
  expect_true(any(qc$log$rule == "W1"))
  expect_true(isTRUE(qc$summary$can_use_as_main_data))
  expect_equal(qc$summary$must_fix, 0L)
})

test_that("draft export and correction import reread as character", {
  root <- make_snippy_fixture(withr::local_tempdir())
  merged <- merge_snippy_tabs(root)
  qc <- qc_snippy_variants(merged$data, merged$sample_table)
  out <- withr::local_tempdir()
  paths <- export_snippy_draft(
    qc,
    file.path(out, "draft.csv"),
    file.path(out, "qc.csv")
  )
  imported <- import_snippy_corrections(paths$data_path)
  expect_true("0332" %in% imported$sample_id)
  expect_false("chrom" %in% names(imported))
  re <- qc_snippy_variants(imported, merged$sample_table)
  expect_type(re$summary$must_fix, "integer")
})
