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

test_that("ui_state round-trips and falls back when missing or corrupt", {
  out <- withr::local_tempdir()
  expect_false(file.exists(cpopvar:::ui_state_file(out)))
  missing <- ui_state_read(out)
  expect_equal(missing$main_tab, "Data")
  expect_equal(missing$selected_module, "M03_hotspot")
  expect_false(isTRUE(missing$analysis$initialized))

  ui_state_write(out, list(
    main_tab = "Analysis",
    selected_module = "M04_igs_hotspot",
    data = list(main_data = "/tmp/x.csv"),
    analysis = list(initialized = TRUE, var_types = list("snp"), min_samples = 5)
  ))
  got <- ui_state_read(out)
  expect_equal(got$main_tab, "Analysis")
  expect_equal(got$selected_module, "M04_igs_hotspot")
  expect_equal(got$data$main_data, "/tmp/x.csv")
  expect_equal(as.character(unlist(got$analysis$var_types)), "snp")
  expect_equal(got$analysis$min_samples, 5)

  writeLines("this is not: [ valid yaml", cpopvar:::ui_state_file(out))
  bad <- ui_state_read(out)
  expect_equal(bad$main_tab, "Data")
  expect_equal(bad$selected_module, "M03_hotspot")
})

test_that("first persist does not wipe stored data paths unless cleared", {
  out <- withr::local_tempdir()
  ui_state_write(out, list(
    data = list(
      main_data = "/kept/main.csv",
      annotations = "/kept/ann.csv",
      genome_regions = "/kept/gr.csv"
    )
  ))
  ui_state_patch(out, list(
    data = list(main_data = "", annotations = "", genome_regions = "", group_info = "")
  ))
  kept <- ui_state_read(out)
  expect_equal(kept$data$main_data, "/kept/main.csv")
  expect_equal(kept$data$annotations, "/kept/ann.csv")
  expect_equal(kept$data$genome_regions, "/kept/gr.csv")

  ui_state_patch(
    out,
    list(data = list(main_data = "", annotations = "/kept/ann.csv")),
    empty_ok = "main_data"
  )
  cleared <- ui_state_read(out)
  expect_equal(cleared$data$main_data, "")
  expect_equal(cleared$data$annotations, "/kept/ann.csv")
})

test_that("data UI first paint uses stored paths", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  env <- load_frontend_env()
  out <- withr::local_tempdir()
  paths <- list(
    main_data = file.path(out, "all_combined_data.csv"),
    annotations = file.path(out, "Annotations4.csv")
  )
  ui_state_write(out, list(data = paths, main_tab = "Data"))
  options(cpopvar.output_dir = out, cpopvar.prefill_inputs = NULL)
  html <- paste(as.character(env$mod_data_ui("data")), collapse = " ")
  expect_true(grepl("all_combined_data.csv", html, fixed = TRUE))
  expect_true(grepl("Annotations4.csv", html, fixed = TRUE))
})

test_that("startup persist with empty widgets keeps ui_state data paths", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  env <- load_frontend_env()
  out <- withr::local_tempdir()
  paths <- list(
    main_data = file.path(out, "main.csv"),
    annotations = file.path(out, "ann.csv")
  )
  writeLines("sample_id", paths$main_data)
  writeLines("x", paths$annotations)
  ui_state_write(out, list(data = paths, main_tab = "Data"))
  options(cpopvar.output_dir = out, cpopvar.prefill_inputs = paths)
  shiny::testServer(env$mod_data_server, {
    session$flushReact()
    expect_true(isTRUE(hydrated()))
    overlay <- list(data = list(main_data = "", annotations = "", genome_regions = ""))
    cpopvar:::ui_state_patch(out, overlay, empty_ok = explicit_clears())
    got <- cpopvar::ui_state_read(out)
    expect_equal(got$data$main_data, paths$main_data)
    expect_equal(got$data$annotations, paths$annotations)
    session$setInputs(main_data = "")
    session$flushReact()
    expect_true("main_data" %in% explicit_clears())
    cpopvar:::ui_state_patch(
      out,
      list(data = list(main_data = "", annotations = input$annotations)),
      empty_ok = explicit_clears()
    )
    expect_equal(cpopvar::ui_state_read(out)$data$main_data, "")
    expect_equal(cpopvar::ui_state_read(out)$data$annotations, paths$annotations)
  })
})

test_that("ui_safely logs errors and does not throw", {
  out <- withr::local_tempdir()
  expect_null(ui_safely(stop("boom-test"), session = NULL, context = "unit", output_dir = out))
  log_path <- cpopvar:::ui_app_log_file(out)
  expect_true(file.exists(log_path))
  txt <- paste(readLines(log_path, warn = FALSE), collapse = "\n")
  expect_match(txt, "unit")
  expect_match(txt, "boom-test")
  skip_if_not_installed("shiny")
  expect_error(
    ui_safely(shiny::req(NULL), session = NULL, context = "req", output_dir = out),
    class = "shiny.silent.error"
  )
  txt2 <- paste(readLines(log_path, warn = FALSE), collapse = "\n")
  expect_false(grepl("\treq\t", txt2))
})

test_that("failing reactive in testServer does not end the session", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  env <- load_frontend_env()
  out <- withr::local_tempdir()
  shiny::testServer(env$mod_settings_server, args = list(output_dir = out), {
    boom <- shiny::reactive({
      cpopvar:::ui_safely(stop("injected-reactive"), session, "injected", out)
    })
    expect_null(boom())
    session$setInputs(frequency_unit = 500)
    session$flushReact()
    expect_equal(input$frequency_unit, 500)
    expect_true(file.exists(file.path(out, "app_data", "logs", "app.log")))
  })
})

test_that("Question guide rows enable M03+M04 and M03+M04+M05", {
  expect_equal(
    ui_question_guide_enable_modules("M03"),
    c("M03_hotspot", "M04_igs_hotspot")
  )
  expect_equal(
    ui_question_guide_enable_modules("M05"),
    c("M03_hotspot", "M04_igs_hotspot", "M05_hotspot_ideogram")
  )
  expect_equal(ui_question_guide_enable_modules("M01"), "M01_distribution")
  skip_if_not_installed("shiny")
  env <- load_frontend_env()
  html <- as.character(env$mod_help_ui("help"))
  expect_false(grepl("cpop-open-btn", html, fixed = TRUE))
  expect_match(html, "Which tool answers which question", fixed = TRUE)
  expect_match(html, "Input formats", fixed = TRUE)
  expect_match(html, "var_type", fixed = TRUE)
  expect_match(html, "functional_annotation", fixed = TRUE)
  expect_false(grepl(">variant_type<", html, fixed = TRUE))
  expect_false(grepl(">var_location<", html, fixed = TRUE))
})

test_that("top-bar Help and Settings persist main_tab", {
  out <- withr::local_tempdir()
  ui_state_write(out, list(main_tab = "Data"))
  expect_equal(cpopvar:::ui_open_chrome_tab(NULL, "settings", out), "Settings")
  expect_equal(ui_state_read(out)$main_tab, "Settings")
  expect_equal(cpopvar:::ui_open_chrome_tab(NULL, "help", out), "Help")
  expect_equal(ui_state_read(out)$main_tab, "Help")
  src <- paste(readLines(system.file("frontend", "app.R", package = "cpopvar"), warn = FALSE), collapse = "\n")
  if (!nzchar(src)) {
    src <- paste(readLines(file.path("inst", "frontend", "app.R"), warn = FALSE), collapse = "\n")
  }
  expect_match(src, "nav_help")
  expect_match(src, "nav_prefs")
  expect_match(src, "persist_main_tab")
  expect_match(src, "updateQueryString|ui_navigate_page")
})

test_that("app instance file is written and cleared by stop_cpopvar_app", {
  out <- withr::local_tempdir()
  expect_null(cpopvar:::ui_instance_read(out))
  cpopvar:::ui_instance_write(out, pid = Sys.getpid(), port = 8791L, host = "127.0.0.1")
  inst <- cpopvar:::ui_instance_read(out)
  expect_equal(as.integer(inst$port), 8791L)
  expect_equal(as.integer(inst$pid), Sys.getpid())
  expect_true(file.exists(cpopvar:::ui_instance_file(out)))
  stale <- list(pid = 1L, port = 1L, host = "127.0.0.1")
  yaml::write_yaml(stale, cpopvar:::ui_instance_file(out))
  expect_null(cpopvar:::ui_live_instance(out))
  expect_true(stop_cpopvar_app(out))
  expect_false(file.exists(cpopvar:::ui_instance_file(out)))
  log_txt <- paste(readLines(cpopvar:::ui_app_log_file(out), warn = FALSE), collapse = "\n")
  expect_match(log_txt, "stop")
  expect_false(stop_cpopvar_app(out))
})

test_that("busy port helper skips an occupied socket up to +20", {
  start <- 8795L
  srv <- tryCatch(
    suppressWarnings(socketConnection("127.0.0.1", port = start, server = TRUE, blocking = FALSE)),
    error = function(e) NULL
  )
  skip_if(is.null(srv), "could not bind a test port")
  on.exit(try(close(srv), silent = TRUE), add = TRUE)
  Sys.sleep(0.2)
  expect_true(cpopvar:::ui_port_accepts(start, host = "127.0.0.1"))
  nxt <- cpopvar:::ui_find_free_port(start, host = "127.0.0.1", n = 20L)
  expect_gt(nxt, start)
  expect_lte(nxt, start + 20L)
})

test_that("user-facing errors map file-not-found and missing columns", {
  expect_match(cpopvar:::ui_format_user_error("cannot open the connection"), "File not found")
  expect_equal(
    cpopvar:::ui_format_user_error("Missing required columns: species, gene"),
    "Missing required columns: species, gene"
  )
  out <- withr::local_tempdir()
  msg <- cpopvar:::ui_format_user_error("Task M03_hotspot failed: boom", output_dir = out)
  expect_match(msg, "See Log")
  expect_match(msg, "app.log")
})

test_that("table preview reports showing N of M rows", {
  df <- data.frame(x = seq_len(500), stringsAsFactors = FALSE)
  prev <- cpopvar:::ui_table_preview(df, 200L)
  expect_equal(nrow(prev$data), 200L)
  expect_equal(prev$total, 500L)
  expect_equal(prev$caption, "showing 200 of 500 rows")
})

test_that("catalog help fields exist for key, Data scope, and Settings parameters", {
  params <- cpopvar:::ui_flatten_catalog_entries()
  keep <- vapply(params, function(p) {
    isTRUE(p$key) || identical(p$module, "data_scope") || identical(p$module, "settings")
  }, logical(1))
  expect_gt(sum(keep), 0)
  for (p in params[keep]) {
    expect_true(nzchar(cpopvar:::ui_catalog_help(p)), info = p$id)
  }
})

test_that("frontend CSS is referenced with a package version query string", {
  app <- system.file("frontend", "app.R", package = "cpopvar")
  css <- system.file("frontend", "www", "app.css", package = "cpopvar")
  if (!nzchar(app) || !file.exists(app)) {
    app <- file.path("inst", "frontend", "app.R")
    css <- file.path("inst", "frontend", "www", "app.css")
  }
  skip_if_not(file.exists(app))
  txt <- paste(readLines(app, warn = FALSE), collapse = "\n")
  expect_match(txt, "app.css\\?v=")
  expect_true(file.exists(css))
})

test_that("app smoke GET / from a callr background process", {
  skip_on_cran()
  skip_if_not_installed("callr")
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("pkgload")
  skip_if_not(file.exists(file.path(testthat::test_path("..", ".."), "DESCRIPTION")),
              "package source tree is not available (installed package)")
  port <- cpopvar:::ui_find_free_port(8781L, host = "127.0.0.1", n = 18L)
  out <- withr::local_tempdir()
  pkg <- normalizePath(".", winslash = "/", mustWork = TRUE)
  proc <- callr::r_bg(
    function(pkg, out, port) {
      pkgload::load_all(pkg, quiet = TRUE, export_all = FALSE)
      cpopvar::run_cpopvar_app(
        output_dir = out,
        port = port,
        host = "127.0.0.1",
        launch.browser = FALSE
      )
    },
    args = list(pkg = pkg, out = out, port = port),
    supervise = TRUE
  )
  on.exit({
    if (proc$is_alive()) {
      proc$kill()
    }
    try(cpopvar::stop_cpopvar_app(out), silent = TRUE)
  }, add = TRUE)
  url <- sprintf("http://127.0.0.1:%s/", port)
  html <- NULL
  deadline <- Sys.time() + 25
  curl <- Sys.which("curl")
  while (Sys.time() < deadline) {
    html <- tryCatch(
      {
        if (nzchar(curl)) {
          paste(system2(curl, c("-sS", "-m", "2", "--http1.0", url), stdout = TRUE, stderr = FALSE), collapse = "\n")
        } else {
          sock <- socketConnection(
            host = "127.0.0.1", port = port, blocking = TRUE, open = "r+", timeout = 2
          )
          on.exit(close(sock), add = FALSE)
          writeLines(c("GET / HTTP/1.0", "Host: 127.0.0.1", "Connection: close", "", ""), sock)
          paste(readLines(sock, warn = FALSE, n = 400), collapse = "\n")
        }
      },
      error = function(e) NULL,
      warning = function(w) NULL
    )
    if (!is.null(html) && nzchar(html) && grepl("cpopvar", html, ignore.case = TRUE)) {
      break
    }
    if (!proc$is_alive()) {
      break
    }
    Sys.sleep(0.5)
  }
  expect_true(!is.null(html), info = paste(proc$read_error(), collapse = "\n"))
  expect_match(html, "cpopvar", ignore.case = TRUE)
  proc$kill()
  Sys.sleep(0.5)
  cpopvar::stop_cpopvar_app(out)
  expect_false(file.exists(cpopvar:::ui_instance_file(out)))
})
