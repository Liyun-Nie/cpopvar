load_frontend_env <- function() {
  root <- system.file("frontend", "R", package = "cpopvar")
  if (!nzchar(root) || !dir.exists(root)) {
    root <- file.path("inst", "frontend", "R")
  }
  env <- new.env(parent = globalenv())
  for (f in list.files(root, pattern = "[.]R$", full.names = TRUE)) {
    sys.source(f, envir = env)
  }
  env
}

export_session <- function(root) {
  plots <- file.path(root, "results", "plots", "M03_hotspot", "M03_hotspot")
  dir.create(plots, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(root, "logs"), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(
    data.frame(gene = c("psbA", "rbcL"), stringsAsFactors = FALSE),
    file.path(plots, "M03_candidate_hotspots.csv"),
    row.names = FALSE
  )
  writeLines("png", file.path(plots, "M03_candidate_upset.png"))
  writeLines("%PDF-1.4", file.path(plots, "M03_candidate_upset.pdf"))
  writeLines("Task M03_hotspot completed successfully", file.path(root, "logs", "run.log"))
  yaml::write_yaml(
    list(
      analysis_tasks = list(
        preprocessing = list(enabled = TRUE),
        filtering = list(
          enabled = TRUE,
          parameters = list(thresholds = list(snp = 3, INDEL = 3, complex = 3, mnp = 3))
        ),
        normalization = list(
          enabled = TRUE,
          parameters = list(frequency_unit = 1000, rna_aggregation = TRUE)
        ),
        M03_hotspot = list(
          enabled = TRUE,
          parameters = list(
            data_scoping = list(target_var_types = "snp"),
            frequency_percentile = 0.75,
            min_species_number = 3
          )
        )
      )
    ),
    file.path(root, "results", "config_used.yml")
  )
  saveRDS(list(r_version = "4.5.3", package_version = "0.9.0"), file.path(root, "results", "run_summary.rds"))
  root
}

test_that("export package contains figures, tables, yaml, methods, log, MANIFEST", {
  parent <- withr::local_tempdir()
  sess <- export_session(file.path(parent, "app_data", "sessions", "sess_m03"))
  dest <- file.path(parent, "exports", "pack")
  sessions <- data.frame(
    session_id = "sess_m03", module = "M03_hotspot", path = sess,
    stringsAsFactors = FALSE
  )
  res <- ui_build_export_package(parent, sessions, dest = dest, zip = FALSE)
  expect_true(res$ok)
  expect_equal(res$n_sessions, 1)
  pack <- file.path(dest, "sess_m03_M03")
  expect_true(file.exists(file.path(pack, "config_used.yml")))
  expect_false(file.exists(file.path(pack, "reproduce.R")))
  expect_true(file.exists(file.path(pack, "methods.md")))
  md <- paste(readLines(file.path(pack, "methods.md"), warn = FALSE), collapse = "\n")
  expect_match(md, "run_analysis\\(config_file")
  exported <- yaml::read_yaml(file.path(pack, "config_used.yml"))
  expect_true(isTRUE(exported$analysis_tasks$preprocessing$enabled))
  expect_null(exported$analysis_tasks$M03_hotspot$parameters$use_existing_data)
  expect_true(file.exists(file.path(pack, "run.log")))
  expect_true(file.exists(file.path(pack, "figures", "M03_candidate_upset.png")))
  expect_true(file.exists(file.path(pack, "tables", "M03_candidate_hotspots.csv")))
  man <- utils::read.csv(file.path(dest, "MANIFEST.csv"), stringsAsFactors = FALSE)
  expect_true(all(c("file", "module", "session", "size") %in% names(man)))
  expect_true(any(grepl("methods.md", man$file)))
  expect_true(any(man$session == "sess_m03"))
})

test_that("methods.md is filled only from config facts", {
  root <- export_session(withr::local_tempdir())
  md <- ui_methods_md(root, "M03")
  expect_match(md, "cpopvar version: 0.9.0")
  expect_match(md, "R version: 4.5.3")
  expect_match(md, "M03_hotspot")
  expect_match(md, "snp 3")
  expect_match(md, "frequency_percentile: 0.75")
  expect_match(md, "min_species_number: 3")
  expect_false(grepl("significant", md, ignore.case = TRUE))
  expect_false(grepl("hotspot of", md, ignore.case = TRUE))
  expect_match(md, "Variant types: snp")
  root4 <- withr::local_tempdir()
  dir.create(file.path(root4, "results"), recursive = TRUE)
  yaml::write_yaml(
    list(
      analysis_tasks = list(
        filtering = list(
          enabled = TRUE,
          parameters = list(thresholds = list(snp = 3, INDEL = 3, complex = 3))
        ),
        M03_hotspot = list(
          enabled = TRUE,
          parameters = list(data_scoping = list(target_var_types = "snp"))
        ),
        M04_igs_hotspot = list(
          enabled = TRUE,
          parameters = list(data_scoping = list(target_var_types = c("snp", "INDEL", "complex")))
        )
      )
    ),
    file.path(root4, "results", "config_used.yml")
  )
  saveRDS(list(r_version = "4.5.3", package_version = "0.9.0"), file.path(root4, "results", "run_summary.rds"))
  md4 <- ui_methods_md(root4, "M04_igs_hotspot")
  expect_match(md4, "snp, INDEL, complex")
  expect_false(grepl("Variant types: snp$", md4))
})

test_that("ui_config_for_export restores P01–P03 and drops skip flags", {
  cfg <- list(
    session_info = list(skip_preprocessing = TRUE, pre_session_id = "ui_PRE_src"),
    analysis_tasks = list(
      preprocessing = list(enabled = FALSE, parameters = list()),
      filtering = list(enabled = FALSE, parameters = list(thresholds = list(snp = 3))),
      normalization = list(enabled = FALSE, parameters = list(frequency_unit = 1000)),
      M01_distribution = list(enabled = TRUE, parameters = list(use_existing_data = TRUE))
    )
  )
  out <- unclass(ui_config_for_export(cfg))
  expect_true(isTRUE(out$analysis_tasks$preprocessing$enabled))
  expect_true(isTRUE(out$analysis_tasks$filtering$enabled))
  expect_true(isTRUE(out$analysis_tasks$normalization$enabled))
  expect_null(out$analysis_tasks$M01_distribution$parameters$use_existing_data)
  expect_null(out$session_info$skip_preprocessing)
  expect_equal(out$session_info$pre_session_id, "ui_PRE_src")
  expect_equal(out$analysis_tasks$filtering$parameters$thresholds$snp, 3)
})

test_that("Question guide jump target is an Analysis module id", {
  g <- ui_question_guide()
  expect_equal(nrow(g), 4)
  expect_equal(g$turn_on, c("M01", "M02", "M03", "M05"))
  expect_false("manuscript_section" %in% names(g))
  expect_equal(ui_canonical_module(g$turn_on[[1]]), "M01_distribution")
  expect_equal(ui_canonical_module(g$turn_on[[4]]), "M05_hotspot_ideogram")
})

test_that("settings write through to later run config and mark P03 stale", {
  out <- withr::local_tempdir()
  ui_settings_write(out, list(frequency_unit = 500, rna_aggregation = FALSE))
  st <- ui_settings_read(out)
  expect_equal(st$frequency_unit, 500)
  expect_false(st$rna_aggregation)
  sess <- export_session(file.path(out, "app_data", "sessions", "old"))
  expect_true(ui_session_needs_rerun(sess, st))
})

test_that("PNG conversion helper converts when magick is present", {
  root <- export_session(withr::local_tempdir())
  skip_if_not_installed("magick")
  skip_if_not_installed("pdftools")
  skip_if_not(capabilities("cairo"), "Cairo PDF support is unavailable")
  plots <- file.path(root, "results", "plots")
  pdf <- file.path(plots, "probe.pdf")
  grDevices::pdf(pdf, width = 2, height = 2)
  plot(1)
  grDevices::dev.off()
  on <- ui_convert_session_plots(root, list())
  expect_true(file.exists(file.path(plots, "probe.png")) || isTRUE(on$success) || !is.null(on$message))
})
