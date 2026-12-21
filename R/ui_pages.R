#' Page ids for the BLAST-style local app (U8a)

ui_page_ids <- function() {
  c(
    "home", "input", "qc", "prep",
    "m01", "m02", "m03", "m04", "m05", "hotspots",
    "report", "result", "recent", "help", "prefs"
  )
}

ui_page_nav_labels <- function() {
  c(
    home = "Home",
    report = "Report",
    recent = "Recent results",
    help = "Help",
    prefs = "Preferences"
  )
}

#' Map query / chrome names onto a canonical page id
#'
#' @keywords internal
ui_normalize_page <- function(page) {
  if (is.null(page) || length(page) == 0L) {
    return("home")
  }
  p <- tolower(as.character(page[[1]]))
  p <- sub("^page=", "", p)
  aliases <- c(
    home = "home", index = "home",
    input = "input", data = "input", qc_input = "input",
    qc = "qc", qc_report = "qc", report = "report", reporting = "report", summary = "report",
    prep = "prep", preprocessing = "prep", pre = "prep",
    m01 = "m01", analysis = "home", tune = "home", workbench = "home",
    "analysis tools" = "home",
    m02 = "m02",
    m03 = "hotspots", m04 = "hotspots", hotspots = "hotspots", hotspot = "hotspots",
    m05 = "m05",
    run = "result", job = "result",
    result = "result", results = "result",
    recent = "recent",
    export = "recent",
    help = "help",
    prefs = "prefs", preferences = "prefs", settings = "prefs",
    data = "input"
  )
  if (p %in% names(aliases)) {
    return(unname(aliases[[p]]))
  }
  if (p %in% ui_page_ids()) {
    return(p)
  }
  "home"
}

ui_page_from_query <- function(query) {
  if (is.null(query)) {
    return(list(page = "home", job = NULL, tab = NULL))
  }
  if (is.character(query) && length(query) == 1L) {
    query <- shiny::parseQueryString(query)
  }
  page <- ui_normalize_page(query$page %||% query$tab)
  job <- query$job %||% NULL
  if (!is.null(job)) {
    job <- as.character(job)[1]
    if (!nzchar(job)) {
      job <- NULL
    }
  }
  if (!is.null(job) && identical(page, "home") && is.null(query$page) && is.null(query$tab)) {
    page <- "result"
  }
  tab <- query$htab %||% query$tab_hot %||% NULL
  if (identical(page, "m03") || identical(as.character(query$page)[1], "m03")) {
    page <- "hotspots"
    tab <- tab %||% "m03"
  }
  if (identical(as.character(query$page)[1], "m04")) {
    page <- "hotspots"
    tab <- tab %||% "m04"
  }
  list(page = page, job = job, tab = tab)
}

ui_query_string <- function(page, job = NULL, htab = NULL) {
  page <- ui_normalize_page(page)
  parts <- sprintf("page=%s", utils::URLencode(page, reserved = TRUE))
  if (!is.null(job) && nzchar(as.character(job)[1])) {
    parts <- c(parts, sprintf("job=%s", utils::URLencode(as.character(job)[1], reserved = TRUE)))
  }
  if (!is.null(htab) && nzchar(as.character(htab)[1])) {
    parts <- c(parts, sprintf("htab=%s", utils::URLencode(as.character(htab)[1], reserved = TRUE)))
  }
  paste0("?", paste(parts, collapse = "&"))
}

#' Navigate the app chrome (query string + persisted page)
#'
#' @keywords internal
ui_navigate_page <- function(session, page, output_dir, job = NULL, htab = NULL) {
  page <- ui_normalize_page(page)
  if (!is.null(session) && requireNamespace("shiny", quietly = TRUE)) {
    try(
      shiny::updateQueryString(
        ui_query_string(page, job = job, htab = htab),
        mode = "push",
        session = session
      ),
      silent = TRUE
    )
  }
  ui_state_patch(output_dir, list(main_tab = ui_option_to_tab(page), page = page))
  invisible(page)
}

ui_should_jump_to_result <- function(kind, current_page, mode, already_sid = NULL, job_sid = NULL) {
  mode %in% c("done", "warn") &&
    nzchar(as.character(job_sid %||% "")[1]) &&
    !identical(as.character(already_sid %||% ""), as.character(job_sid)) &&
    !identical(as.character(current_page %||% "")[1], "result")
}

ui_project_file <- function(output_dir) {
  file.path(output_dir, "app_data", "cpopvar_project.yml")
}

ui_save_current_project <- function(output_dir, data = NULL, column_mappings = NULL, prep = NULL) {
  st <- ui_state_read(output_dir)
  obj <- list(
    version = 1L,
    dataset_name = st$dataset_name %||% basename(normalizePath(output_dir, winslash = "/", mustWork = FALSE)),
    data = ui_user_input_files(data %||% st$data %||% list()),
    column_mappings = column_mappings %||% st$column_mappings %||% list(),
    prep = prep %||% st$prep %||% list(),
    settings = st$settings %||% list()
  )
  path <- ui_project_file(output_dir)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  yaml::write_yaml(obj, path)
  rel <- "app_data/cpopvar_project.yml"
  list(ok = TRUE, path = path, relative = rel)
}

ui_dataset_display_name <- function(output_dir, input_files = NULL) {
  st <- tryCatch(ui_state_read(output_dir), error = function(e) list())
  nm <- st$dataset_name %||% NULL
  if (!is.null(nm) && nzchar(as.character(nm)[1])) {
    return(as.character(nm)[1])
  }
  out <- as.character(output_dir %||% "")[1]
  if (nzchar(out) && dir.exists(out)) {
    return(basename(normalizePath(out, winslash = "/", mustWork = FALSE)))
  }
  if (nzchar(out)) {
    return(basename(gsub("[\\\\/]+$", "", out)))
  }
  files <- input_files %||% st$data %||% list()
  main <- as.character(files$main_data %||% "")[1]
  if (nzchar(main)) {
    return(basename(main))
  }
  "none"
}
