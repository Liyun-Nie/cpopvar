test_that("M01 will-draw count follows catalog and Part switches", {
  figs <- unlist(cpopvar:::ui_m01_figure_keys(), use.names = FALSE)
  all_on <- list(m01_parts = c("A", "B", "C"), m01_figures = figs)
  no_b <- list(m01_parts = c("A", "C"), m01_figures = figs)
  expect_equal(cpopvar:::ui_count_form_figures("M01_distribution", all_on), 29L)
  expect_equal(cpopvar:::ui_count_form_figures("M01_distribution", no_b), 20L)
  all_views <- cpopvar:::ui_count_form_figure_views("M01_distribution", all_on)
  expect_equal(all_views$core, 8L)
  expect_equal(all_views$alt, 21L)
  no_b_views <- cpopvar:::ui_count_form_figure_views("M01_distribution", no_b)
  expect_equal(no_b_views$core, 5L)
  expect_equal(no_b_views$alt, 15L)
  expect_lt(
    cpopvar:::ui_count_form_figures("M01_distribution", no_b),
    cpopvar:::ui_count_form_figures("M01_distribution", all_on)
  )
})

test_that("M03/M04 figure counts use the catalog", {
  m03 <- list(m03_plots = cpopvar:::ui_m03_plot_types())
  m04 <- list(m04_plots = cpopvar:::ui_m04_optional_plots())
  n03 <- cpopvar:::ui_count_form_figures("M03_hotspot", m03)
  n04 <- cpopvar:::ui_count_form_figures("M04_igs_hotspot", m04)
  expect_gt(n03, 0L)
  expect_gt(n04, 0L)
})

test_that("species target UI does not re-read input$species when rendering", {
  p <- file.path("inst", "frontend", "R", "mod_tools.R")
  if (!file.exists(p)) {
    p <- system.file("frontend", "R", "mod_tools.R", package = "cpopvar")
  }
  src <- paste(readLines(p, warn = FALSE), collapse = "\n")
  block <- sub("^.*output\\$targets <- shiny::renderUI\\(\\{", "", src)
  block <- sub("output\\$sp_count <- shiny::renderText\\(\\{.*$", "", block)
  expect_false(grepl("input\\$species", block))
  expect_match(src, "textOutput\\(ns\\(\"sp_count\"\\)")
  expect_match(src, "ui_form_work_phrase")  # analyses and figures, via ui_count_form_figures()
  expect_match(src, "ui_count_form_figure_views")
  expect_match(src, "key figures \\+ %s alternative views")
})

test_that("GBK tasklist bytes do not warn and do not match a missing PID", {
  gbk_msg <- iconv(
    "信息: 没有运行的任务匹配指定标准。",
    from = "UTF-8",
    to = "GBK"
  )
  skip_if(is.na(gbk_msg) || !nzchar(gbk_msg), "GBK iconv not available")
  pid <- 424242L
  expect_warning(
    hit <- cpopvar:::ui_tasklist_has_pid(gbk_msg, pid),
    NA
  )
  expect_false(hit)
  listed <- sprintf("chrome.exe                    %d Console", pid)
  expect_warning(
    hit2 <- cpopvar:::ui_tasklist_has_pid(listed, pid),
    NA
  )
  expect_true(hit2)
})

test_that("Clear / remove one / Select all keep the species selection (chromote)", {
  skip_on_cran()
  skip_if_not_installed("callr")
  skip_if_not_installed("chromote")
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("pkgload")
  syn <- cpopvar:::ui_synthetic_dir()
  skip_if(is.null(syn) || !dir.exists(syn), "synthetic demo data not available")
  port <- cpopvar:::ui_find_free_port(8760L, host = "127.0.0.1", n = 19L)
  out <- withr::local_tempdir()
  files <- list(
    main_data = file.path(syn, "main_data.csv"),
    annotations = file.path(syn, "annotations.csv"),
    genome_regions = file.path(syn, "genome_regions.csv"),
    group_info = file.path(syn, "group_info.csv")
  )
  cpopvar:::ui_state_write(out, list(
    dataset_name = "synthetic",
    data = files,
    page = "m01"
  ))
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
    if (proc$is_alive()) proc$kill()
    try(cpopvar::stop_cpopvar_app(out), silent = TRUE)
  }, add = TRUE)
  ready <- FALSE
  deadline <- Sys.time() + 30
  while (Sys.time() < deadline) {
    ready <- isTRUE(cpopvar:::ui_port_accepts(port, host = "127.0.0.1"))
    if (isTRUE(ready)) break
    if (!proc$is_alive()) break
    Sys.sleep(0.5)
  }
  skip_if(!isTRUE(ready), "app did not start for chromote species test")
  b <- getExportedValue("chromote", "ChromoteSession")$new()
  on.exit(try(b$close(), silent = TRUE), add = TRUE)
  b$Page$navigate(sprintf("http://127.0.0.1:%s/?page=m01", port))
  js <- function(code) {
    b$Runtime$evaluate(sprintf("(function(){ %s })()", code), returnByValue = TRUE)$result$value
  }
  click <- function(sel) {
    js(sprintf("var el=document.querySelector(%s); if(el){ el.click(); return true;} return false;",
               jsonlite::toJSON(sel, auto_unbox = TRUE)))
  }
  count_txt <- function() {
    js("var t=document.querySelector('.cpop-page.show .cpop-sp-count'); return t ? t.innerText.trim() : '';")
  }
  n_items <- function() {
    js("return document.querySelectorAll('#m01-species + .selectize-control .selectize-input .item').length;")
  }
  wait_items <- function(n, tries = 40) {
    for (i in seq_len(tries)) {
      got <- n_items()
      if (isTRUE(got == n)) return(got)
      Sys.sleep(0.25)
    }
    n_items()
  }
  for (i in seq_len(40)) {
    shown <- js("return !!document.querySelector('.cpop-page.show[data-page=\"m01\"]');")
    if (isTRUE(shown)) break
    click("#home-open_m01")
    Sys.sleep(0.4)
  }
  n_all <- wait_items(2L)
  if (!isTRUE(n_all >= 2)) {
    n_all <- n_items()
  }
  skip_if(!is.numeric(n_all) || n_all < 2, "species selectize did not populate")

  wait_count <- function(txt, tries = 40) {
    for (i in seq_len(tries)) {
      got <- count_txt()
      if (identical(got, txt)) return(got)
      Sys.sleep(0.25)
    }
    count_txt()
  }
  expect_equal(wait_count(sprintf("%s / %s selected", n_all, n_all)), sprintf("%s / %s selected", n_all, n_all))
  expect_true(isTRUE(click("#m01-sp_clear")))
  expect_equal(wait_items(0L), 0)
  expect_equal(wait_count(sprintf("0 / %s selected", n_all)), sprintf("0 / %s selected", n_all))

  expect_true(isTRUE(click("#m01-sp_all")))
  expect_equal(wait_items(n_all), n_all)
  expect_equal(wait_count(sprintf("%s / %s selected", n_all, n_all)), sprintf("%s / %s selected", n_all, n_all))

  expect_true(isTRUE(click("#m01-species + .selectize-control .item .remove")))
  expect_equal(wait_items(n_all - 1L), n_all - 1L)
  expect_equal(
    wait_count(sprintf("%s / %s selected", n_all - 1L, n_all)),
    sprintf("%s / %s selected", n_all - 1L, n_all)
  )
})
