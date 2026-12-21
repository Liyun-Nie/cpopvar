test_that("Browse modal fills a path and cancel still allows QC", {
  skip_on_cran()
  skip_if_not_installed("callr")
  skip_if_not_installed("chromote")
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("pkgload")
  paths <- cpopvar_example_data(quiet = TRUE)
  skip_if(!file.exists(paths$main_data), "example data missing")
  port <- cpopvar:::ui_find_free_port(8762L, host = "127.0.0.1", n = 17L)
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
    if (proc$is_alive()) proc$kill()
    try(cpopvar::stop_cpopvar_app(out), silent = TRUE)
  }, add = TRUE)
  ready <- FALSE
  deadline <- Sys.time() + 40
  while (Sys.time() < deadline) {
    ready <- isTRUE(cpopvar:::ui_port_accepts(port, host = "127.0.0.1"))
    if (isTRUE(ready)) break
    if (!proc$is_alive()) break
    Sys.sleep(0.5)
  }
  skip_if(!isTRUE(ready), "app did not start for browse chromote test")
  b <- getExportedValue("chromote", "ChromoteSession")$new()
  on.exit(try(b$close(), silent = TRUE), add = TRUE)
  js <- function(code) {
    b$Runtime$evaluate(
      sprintf("(function(){ %s })()", code),
      returnByValue = TRUE,
      timeout = 120000
    )$result$value
  }
  set_input <- function(id, value) {
    js(sprintf(
      "var el=document.getElementById(%s); if(!el) return false; el.value=%s; el.dispatchEvent(new Event('input',{bubbles:true})); el.dispatchEvent(new Event('change',{bubbles:true})); return true;",
      jsonlite::toJSON(id, auto_unbox = TRUE),
      jsonlite::toJSON(value, auto_unbox = TRUE)
    ))
  }
  b$Page$navigate(sprintf("http://127.0.0.1:%s/?page=input", port), wait_ = FALSE)
  for (i in seq_len(40)) {
    shown <- js("return !!(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected() && document.querySelector('.cpop-page.show[data-page=\"input\"]'));")
    if (isTRUE(shown)) break
    Sys.sleep(0.5)
  }
  wait_true <- function(code, tries = 20) {
    for (i in seq_len(tries)) {
      if (isTRUE(js(code))) return(TRUE)
      Sys.sleep(0.5)
    }
    isTRUE(js(code))
  }
  set_input("data-main_data", paths$main_data)
  Sys.sleep(1)
  expect_true(isTRUE(js("var b=document.getElementById('data-browse_main'); if(b){ b.click(); return true;} return false;")))
  expect_true(wait_true("return !!document.querySelector('.modal, #shiny-modal, .modal-dialog');", 20))
  js("var c=document.getElementById('data-fb_cancel'); if(c) c.click(); return true;")
  Sys.sleep(0.8)
  js("var b=document.getElementById('data-browse_main'); if(b) b.click(); return true;")
  expect_true(wait_true("return document.querySelectorAll('.cpop-fb-item.file').length > 0;", 20))
  picked <- js("var f=document.querySelector('.cpop-fb-item.file'); if(!f) return ''; f.click(); return f.getAttribute('data-path')||'';")
  expect_true(nzchar(as.character(picked)[1]))
  js("var s=document.getElementById('data-fb_select'); if(s) s.click(); return true;")
  Sys.sleep(2)
  filled <- js("var el=document.getElementById('data-main_data'); return el ? el.value : '';")
  expect_true(grepl("\\.csv$", filled, ignore.case = TRUE))
  pf <- js("var t=document.body.innerText; var i=t.indexOf('Preflight'); return t.slice(i, i+80);")
  expect_match(as.character(pf), "Preflight")
  js("var c=document.getElementById('data-browse_ann'); if(c) c.click(); return true;")
  Sys.sleep(1)
  js("var c=document.getElementById('data-fb_cancel'); if(c) c.click(); return true;")
  Sys.sleep(0.6)
  set_input("data-annotations", paths$annotations)
  set_input("data-genome_regions", paths$genome_regions)
  set_input("data-group_info", paths$group_info)
  maps <- cpopvar:::ui_tutorial_6sp_column_mappings()$main_data
  set_input("data-map_species", maps$species)
  set_input("data-map_position", maps$position)
  set_input("data-map_var_type", maps$var_type)
  set_input("data-map_ref_allele", maps$ref_allele)
  set_input("data-map_alt_allele", maps$alt_allele)
  set_input("data-map_region_type", maps$region_type)
  set_input("data-map_functional_annotation", maps$functional_annotation)
  set_input("data-map_gene", maps$gene)
  Sys.sleep(1)
  js("var b=document.getElementById('data-run_qc'); if(b) b.click(); return true;")
  reached <- FALSE
  for (i in seq_len(40)) {
    url <- js("return location.href;")
    page <- js("return document.querySelector('.cpop-page.show') ? document.querySelector('.cpop-page.show').getAttribute('data-page') : '';")
    if (isTRUE(grepl("qc", paste(url, page), ignore.case = TRUE))) {
      reached <- TRUE
      break
    }
    Sys.sleep(0.5)
  }
  expect_true(reached)
})
