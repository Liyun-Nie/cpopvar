test_that("display numbers follow argument order and skip missing slots", {
  items <- cpopvar:::ui_catalog_flatten("M01_distribution", "figures")
  copies_all <- lapply(items, function(it) {
    list(name = paste0(it$file, ".png"), display = paste0(it$file, ".png"), kind = "png")
  })
  groups_all <- cpopvar:::ui_catalog_view_groups("M01", cpopvar:::ui_catalog_order_copies("M01", copies_all))
  codes <- vapply(groups_all, function(g) g$display_code, character(1))
  expect_equal(codes[1:2], c("Figure A1", "Figure A2"))
  expect_equal(vapply(groups_all[1:2], function(g) g$core_code, character(1)), c("A4", "A2"))

  copies_no_box <- lapply(c(
    "M01_distribution_enhanced_pie_matrix.png",
    "M01_distribution_region_density.png"
  ), function(nm) list(name = nm, display = nm, kind = "png"))
  groups_nb <- cpopvar:::ui_catalog_view_groups("M01", cpopvar:::ui_catalog_order_copies("M01", copies_no_box))
  expect_equal(groups_nb[[1]]$display_code, "Figure A1")
  expect_equal(groups_nb[[1]]$core_code, "A4")
  expect_match(groups_nb[[2]]$display_code, "^Figure A2 · Density view$")

  copies_pie_only <- list(list(
    name = "M01_distribution_enhanced_pie_matrix.png",
    display = "M01_distribution_enhanced_pie_matrix.png",
    kind = "png"
  ))
  groups_p <- cpopvar:::ui_catalog_view_groups("M01", cpopvar:::ui_catalog_order_copies("M01", copies_pie_only))
  expect_equal(length(groups_p), 1L)
  expect_equal(groups_p[[1]]$display_code, "Figure A1")
})

test_that("catalog columns are character, not logical", {
  cat <- cpopvar:::ui_load_figure_catalog()
  check_chr_map <- function(m, loc) {
    if (is.null(m) || length(m) == 0L) {
      return(invisible(TRUE))
    }
    expect_true(is.list(m), info = loc)
    nms <- names(m)
    expect_true(!is.null(nms) && all(nzchar(nms)), info = loc)
    expect_false(any(nms %in% c("FALSE", "TRUE", "False", "True")), info = loc)
    for (i in seq_along(m)) {
      expect_false(is.logical(m[[i]]), info = paste(loc, nms[[i]]))
      expect_true(is.character(nms[[i]]), info = paste(loc, "key"))
      val <- m[[i]]
      if (is.list(val)) {
        next
      }
      expect_false(is.logical(val), info = paste(loc, nms[[i]], "value"))
    }
    invisible(TRUE)
  }
  walk_fig <- function(it, loc) {
    for (ft in cpopvar:::ui_catalog_result_tables(it)) {
      check_chr_map(ft$columns, paste(loc, ft$file, "columns"))
    }
  }
  for (mod_nm in names(cat)) {
    mod <- cat[[mod_nm]]
    if (!is.list(mod) || is.null(mod$sections)) next
    for (sec in mod$sections) {
      figs <- sec$figures
      if (is.null(figs)) figs <- list()
      for (it in figs) {
        walk_fig(it, paste(mod_nm, sec$id, it$code))
      }
    }
  }
})

test_that("figure table headings use title or file stem", {
  expect_equal(
    cpopvar:::ui_figure_table_heading("Figure C1", 1L, list(title = "CDS SNP site types", file = "M01_cds_snp_species_stats")),
    "Table 1. CDS SNP site types"
  )
  expect_equal(
    cpopvar:::ui_figure_table_heading("Figure A1", 1L, list(file = "M01_region_composition")),
    "Table 1. M01_region_composition"
  )
})

test_that("gene-level CDS SNP stats restore sn_ratio without a 1:1 test", {
  sites <- data.frame(
    species = "sp",
    gene = "g1",
    site_type = c(rep("synonymous", 4), rep("nonsynonymous", 2)),
    stringsAsFactors = FALSE
  )
  got <- cpopvar:::calculate_sn_ratio(sites, pseudocount = 1, min_sites_per_gene = 1)
  expect_true("sn_ratio" %in% names(got$gene_stats))
  expect_equal(got$gene_stats$sn_ratio, 4 / (2 + 1))
  expect_false("p_value" %in% names(got$species_stats))
  expect_false("selection_pressure" %in% names(got$species_stats))
  expect_true("sn_ratio" %in% names(got$species_stats))
})

test_that("M03 detail P_value is raw cor.test p and P_adj is BH", {
  set.seed(7)
  mat <- rbind(
    a = rbinom(12, 1, 0.5),
    b = rbinom(12, 1, 0.5),
    c = rbinom(12, 1, 0.5)
  )
  p_raw <- calculate_correlation_pvalues(mat, method = "pearson")
  p_adj <- cpopvar:::adjust_p_matrix_upper(p_raw, method = "BH")
  expect_equal(p_raw["a", "b"], stats::cor.test(mat["a", ], mat["b", ], method = "pearson")$p.value)
  expect_equal(p_adj[upper.tri(p_raw)], stats::p.adjust(p_raw[upper.tri(p_raw)], method = "BH"))
})
