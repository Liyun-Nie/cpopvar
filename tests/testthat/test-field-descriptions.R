test_that("get_field_descriptions matches table S1 field names", {
  md <- get_field_descriptions("main_data")
  expect_equal(
    names(md),
    c(
      "sample_id", "species", "position", "var_type", "ref_allele",
      "alt_allele", "region_type", "functional_annotation", "gene"
    )
  )
  expect_false("variant_type" %in% names(md))
  expect_false("var_location" %in% names(md))
  expect_false("gene_name" %in% names(md))
  expect_equal(md$sample_id$examples, "2")
  expect_equal(md$species$examples, "Glycine_max")
  expect_equal(md$var_type$example_column, "V4")
  expect_equal(md$region_type$example_column, "V8")
  expect_equal(md$functional_annotation$example_column, "V12")
  expect_equal(md$gene$example_column, "V14")

  ann <- get_field_descriptions("annotations")
  expect_true(all(c(
    "Name", "Sequence Name", "Type", "Minimum", "Maximum", "Length",
    "# Intervals", "gene", "Direction"
  ) %in% names(ann)))

  gr <- get_field_descriptions("genome_regions")
  expect_true(all(c(
    "species", "lsc_start", "lsc_end", "ir_start", "ir_end",
    "ssc_start", "ssc_end", "total_length", "special_handling"
  ) %in% names(gr)))
  expect_false("LSC_start" %in% names(gr))

  gi <- get_field_descriptions("group_info")
  expect_equal(names(gi), c("species", "Phylogeny", "Life_form", "Status"))
  expect_false("sample_id" %in% names(gi))

  so <- get_field_descriptions("species_order")
  expect_equal(names(so), c("species", "custom_label"))
  expect_equal(so$custom_label$examples, "O.ruf")

  gf <- get_field_descriptions("gene_function_mapping")
  expect_equal(names(gf), c("gene_id", "functional_group", "gene_category"))
  expect_equal(gf$gene_id$examples, "accD")
})
