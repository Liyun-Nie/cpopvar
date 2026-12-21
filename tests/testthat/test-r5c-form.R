test_that("M03/M04 form maps rank_concordance and rank_permutation_seed", {
  types <- cpopvar:::ui_m03_plot_types()
  expect_true("rank_concordance" %in% types)
  form <- list(
    m03_plots = types,
    rank_permutation_seed = 20260915
  )
  opts <- cpopvar:::ui_form_to_task_options("M03_hotspot", form)
  expect_true("rank_concordance" %in% opts$M03_hotspot$plot_types)
  expect_equal(opts$M03_hotspot$rank_permutation_seed, 20260915L)

  form_off <- list(m03_plots = setdiff(types, "rank_concordance"))
  opts_off <- cpopvar:::ui_form_to_task_options("M03_hotspot", form_off)
  expect_false("rank_concordance" %in% opts_off$M03_hotspot$plot_types)

  cfg <- list(analysis_tasks = list(M03_hotspot = list(parameters = opts$M03_hotspot)))
  back <- ui_form_from_config(cfg, "M03_hotspot")
  expect_equal(back$rank_permutation_seed, 20260915L)

  m04_types <- cpopvar:::ui_m04_optional_plots()
  expect_true("rank_concordance" %in% m04_types)
  form4 <- list(
    m04_plots = m04_types,
    rank_permutation_seed = 20260915
  )
  opts4 <- cpopvar:::ui_form_to_task_options("M04_igs_hotspot", form4)
  expect_true("rank_concordance" %in% opts4$M04_igs_hotspot$plot_types)
  expect_equal(opts4$M04_igs_hotspot$hotspot_parameters$rank_permutation_seed, 20260915L)

  form4_off <- list(m04_plots = setdiff(m04_types, "rank_concordance"))
  opts4_off <- cpopvar:::ui_form_to_task_options("M04_igs_hotspot", form4_off)
  expect_false("rank_concordance" %in% opts4_off$M04_igs_hotspot$plot_types)

  cfg4 <- list(analysis_tasks = list(M04_igs_hotspot = list(parameters = opts4$M04_igs_hotspot)))
  back4 <- ui_form_from_config(cfg4, "M04_igs_hotspot")
  expect_equal(back4$rank_permutation_seed, 20260915L)
})
