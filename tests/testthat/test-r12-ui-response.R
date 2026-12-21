r12ui_env <- function() {
  root <- system.file("frontend", "R", package = "cpopvar")
  if (!nzchar(root) || !dir.exists(root)) root <- file.path("inst", "frontend", "R")
  env <- new.env(parent = globalenv())
  for (f in list.files(root, pattern = "[.]R$", full.names = TRUE)) sys.source(f, envir = env)
  env
}

# A finished M01 session with real (tiny) PNGs, optional thumbnails, and PDFs.
r12ui_session <- function(out, sid = "ui_M01_20261215_100000", complete = TRUE, thumbs = TRUE,
                          completed = "2026-12-15 10:00:00") {
  sess <- file.path(out, "app_data", "sessions", sid)
  plots <- file.path(sess, "results", "plots", "M01_distribution")
  dir.create(plots, recursive = TRUE)
  dir.create(file.path(sess, "logs"), recursive = TRUE)
  dir.create(file.path(sess, "results", "display_copies", "thumbs"), recursive = TRUE)
  png_names <- c("M01_distribution_histogram", "M01_cds_sn_ratio_barplot", "M01_distribution_enhanced_pie_matrix")
  for (nm in png_names) {
    for (dest in c(file.path(plots, paste0(nm, ".png")),
                   if (thumbs) file.path(sess, "results", "display_copies", "thumbs", paste0(nm, ".png")))) {
      grDevices::png(dest, width = 200, height = 150)
      graphics::plot(1)
      grDevices::dev.off()
    }
    writeLines("%PDF-1.4", file.path(plots, paste0(nm, ".pdf")))
  }
  writeLines("Task M01_distribution completed successfully", file.path(sess, "logs", "run.log"))
  yaml::write_yaml(list(analysis_tasks = list(M01_distribution = list(enabled = TRUE))),
                   file.path(sess, "results", "config_used.yml"))
  rec <- list(session_id = sid, module = "M01_distribution", status = if (complete) "complete" else "running",
              started = "2026-12-15 09:59:00")
  if (complete) rec$completed <- completed
  yaml::write_yaml(rec, file.path(sess, "ui_run.yml"))
  sess
}

test_that("status source stops polling once a finished job's figures have settled", {
  env <- r12ui_env()
  out <- withr::local_tempdir()
  r12ui_session(out)
  r12ui_session(out, sid = "ui_M01_20261215_110000", complete = FALSE)
  seen <- NULL
  shiny::testServer(function(input, output, session) {
    job <- shiny::reactiveVal(list(session_id = "ui_M01_20261215_100000", module = "M01_distribution"))
    seen <<- list(job = job, src = env$cpop_job_status_source(shiny::reactive(job()), function() out))
  }, {
    session$flushReact()
    expect_equal(seen$src$status()$status, "complete")
    expect_true(seen$src$settled())
    expect_match(seen$src$plot_sig(), "^3\\|")
    # a running job keeps polling; switching back to a finished one stops again
    seen$job(list(session_id = "ui_M01_20261215_110000", module = "M01_distribution"))
    session$flushReact()
    expect_false(seen$src$settled())
    seen$job(list(session_id = "ui_M01_20261215_100000", module = "M01_distribution"))
    session$flushReact()
    expect_true(seen$src$settled())
  })
})

test_that("switching the figure re-renders the stage but not the thumbnail rail", {
  env <- r12ui_env()
  out <- withr::local_tempdir()
  r12ui_session(out)
  job <- shiny::reactiveVal(list(session_id = "ui_M01_20261215_100000", module = "M01_distribution", form = list()))
  shiny::testServer(
    env$mod_job_server,
    args = list(kind = "result", current_job = job, navigate = function(...) NULL, output_dir = out),
    {
      session$flushReact()
      rail1 <- as.character(output$figures$html)
      head1 <- as.character(output$fig_head$html)
      expect_match(rail1, "cpop-slide-thumb")
      expect_match(rail1, "loading=\"lazy\"")
      expect_false(grepl("cpop-canvas-media", rail1, fixed = TRUE))
      expect_match(head1, "cpop-canvas-media")
      expect_true(grepl("Previous", rail1, fixed = TRUE)) # tool buttons live outside the stage output
      session$setInputs(fig_nav = 2L)
      session$flushReact()
      expect_identical(as.character(output$figures$html), rail1)
      head2 <- as.character(output$fig_head$html)
      expect_false(identical(head2, head1))
    }
  )
})

test_that("without thumbnails the page falls back to the source PNG, lazily", {
  env <- r12ui_env()
  out <- withr::local_tempdir()
  r12ui_session(out, thumbs = FALSE)
  job <- shiny::reactiveVal(list(session_id = "ui_M01_20261215_100000", module = "M01_distribution", form = list()))
  shiny::testServer(
    env$mod_job_server,
    args = list(kind = "result", current_job = job, navigate = function(...) NULL, output_dir = out),
    {
      session$flushReact()
      rail <- as.character(output$figures$html)
      expect_match(rail, "<img src=\"[^\"]+\\.png\" alt=\"[^\"]*\" loading=\"lazy\" decoding=\"async\"")
      expect_false(any(file.exists(list.files(
        file.path(out, "app_data", "sessions", "ui_M01_20261215_100000", "results", "display_copies"),
        recursive = TRUE, full.names = TRUE, pattern = "png$"
      ))))
    }
  )
})

test_that("figures that exist only as PDF are named and linked, with an accurate message", {
  env <- r12ui_env()
  out <- withr::local_tempdir()
  sess <- r12ui_session(out)
  plots <- file.path(sess, "results", "plots", "M01_distribution")
  writeLines("%PDF-1.4", file.path(plots, "M01_cds_snp_species_stats.pdf"))
  expect_equal(basename(cpopvar:::ui_pdf_only_figures(sess, "M01_distribution")), "M01_cds_snp_species_stats.pdf")
  job <- shiny::reactiveVal(list(session_id = "ui_M01_20261215_100000", module = "M01_distribution", form = list()))
  shiny::testServer(
    env$mod_job_server,
    args = list(kind = "result", current_job = job, navigate = function(...) NULL, output_dir = out),
    {
      session$flushReact()
      rail <- as.character(output$figures$html)
      expect_match(rail, "PDF only")
      expect_match(rail, "M01_cds_snp_species_stats.pdf")
      expect_false(grepl("Preferences", rail))
    }
  )
})

test_that("Recent rows of finished runs are not read again until their files change", {
  out <- withr::local_tempdir()
  r12ui_session(out, sid = "ui_M01_20261215_100000")
  r12ui_session(out, sid = "ui_M01_20261215_110000")
  cache <- new.env(parent = emptyenv())
  n <- 0L
  orig <- cpopvar::ui_read_session_status
  testthat::local_mocked_bindings(
    ui_read_session_status = function(...) {
      n <<- n + 1L
      orig(...)
    },
    .package = "cpopvar"
  )
  r1 <- cpopvar::ui_recent_run_rows(out, current_fingerprint = "fp", cache = cache)
  expect_equal(nrow(r1), 2L)
  first_reads <- n
  expect_gte(first_reads, 2L)
  r2 <- cpopvar::ui_recent_run_rows(out, current_fingerprint = "fp", cache = cache)
  expect_equal(n, first_reads)
  expect_equal(r1, r2)
  # a changed project fingerprint or a touched ui_run.yml invalidates the row
  cpopvar::ui_recent_run_rows(out, current_fingerprint = "fp2", cache = cache)
  expect_gt(n, first_reads)
  n2 <- n
  rec <- file.path(out, "app_data", "sessions", "ui_M01_20261215_100000", "ui_run.yml")
  yaml::write_yaml(c(yaml::read_yaml(rec), list(note = "x")), rec)
  cpopvar::ui_recent_run_rows(out, current_fingerprint = "fp2", cache = cache)
  expect_equal(n - n2, 1L)
})

test_that("the run card keeps its Cancel button while progress is pushed separately", {
  read_fe <- function(...) {
    p <- file.path("inst", "frontend", ...)
    if (!file.exists(p)) p <- system.file("frontend", ..., package = "cpopvar")
    paste(readLines(p, warn = FALSE), collapse = "\n")
  }
  card <- read_fe("R", "mod_run_card.R")
  expect_match(card, "cpop-progress")
  expect_match(card, "sendCustomMessage\\(\"cpop-progress\"")
  expect_false(grepl("invalidateLater", card))
  js <- read_fe("www", "app.js")
  expect_match(js, "userCanvasH")
  expect_match(js, "availableCanvasHeight")
  expect_false(grepl("var maxH = 760", js, fixed = TRUE))
  css <- read_fe("www", "app.css")
  expect_match(css, "html.shiny-busy .cpop-busy", fixed = TRUE)
})