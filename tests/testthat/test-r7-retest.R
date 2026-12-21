test_that("M05 form writes data_scoping target_species", {
  form <- list(
    species = c("spA", "spB", "spC"),
    hotspot_sources = "both"
  )
  opts <- cpopvar:::ui_form_to_task_options("M05_hotspot_ideogram", form)
  expect_equal(opts$M05_hotspot_ideogram$data_scoping$target_species, c("spA", "spB", "spC"))
})

test_that("species_short_labels prefer custom_label and auto-abbreviate", {
  sp <- c("Glycine biloba", "Gossypium hirsutum", "Oryza sativa")
  got <- cpopvar:::species_short_labels(sp)
  expect_equal(unname(got[["Glycine biloba"]]), "G.bil")
  expect_equal(unname(got[["Oryza sativa"]]), "O.sat")
  custom <- c(`Glycine biloba` = "Soy")
  got2 <- cpopvar:::species_short_labels(sp, custom)
  expect_equal(unname(got2[["Glycine biloba"]]), "Soy")
})

test_that("core catalog figures have a Data table stem", {
  cat <- cpopvar:::ui_load_figure_catalog()
  missing <- character()
  for (mod in names(cat)) {
    for (sec in cat[[mod]]$sections %||% list()) {
      sec_dt <- as.character(unlist(sec$data_tables %||% character()))
      for (fig in sec$figures %||% list()) {
        if (!isTRUE(fig$core)) next
        dt <- c(as.character(unlist(fig$data_tables %||% character())), sec_dt)
        if (length(dt) == 0L) {
          missing <- c(missing, paste(mod, fig$file, sep = "/"))
        }
      }
    }
  }
  expect_equal(missing, character())
})

test_that("M02 simple effects compare P within each S and BH across the figure", {
  set.seed(7)
  df <- data.frame(
    frequency_per_kb = c(rnorm(10, 1), rnorm(10, 3), rnorm(10, 1.1), rnorm(10, 1.2)),
    P = factor(rep(c("A", "B", "A", "B"), each = 10)),
    S = factor(rep(c("s1", "s1", "s2", "s2"), each = 10)),
    stringsAsFactors = FALSE
  )
  se <- cpopvar:::m02_dual_simple_effects(df, "P", "S", "frequency_per_kb", 0.05)
  expect_true(nrow(se$overall) >= 1L)
  expect_true(all(se$overall$fixed_level %in% c("s1", "s2")))
  expect_false("interaction" %in% se$overall$test_method)
  if (nrow(se$pairs) > 1L) {
    expect_equal(se$pairs$p_adj, cpopvar:::adjust_p_family(se$pairs$p_unadj, "BH"))
  }
})

test_that("Open folder and ui_reveal_path are gone", {
  ns <- tryCatch(asNamespace("cpopvar"), error = function(e) NULL)
  if (!is.null(ns)) {
    expect_false(exists("ui_reveal_path", envir = ns, inherits = FALSE))
  }
  p <- file.path("inst", "frontend", "R", "mod_widgets.R")
  if (!file.exists(p)) {
    p <- system.file("frontend", "R", "mod_widgets.R", package = "cpopvar")
  }
  src <- paste(readLines(p, warn = FALSE), collapse = "\n")
  expect_false(grepl("Open folder", src, fixed = TRUE))
})
