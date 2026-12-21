cpop_file_browser_attach <- function(input, output, session) {
  ns <- session$ns
  st <- shiny::reactiveValues(
    dir = NA_character_,
    directory_mode = FALSE,
    target = NULL,
    on_select = NULL,
    show_all = FALSE,
    selected = NA_character_,
    exts = cpopvar:::ui_browse_default_extensions()
  )

  listing <- shiny::reactive({
    cpopvar:::ui_browse_list_dir(
      st$dir,
      extensions = st$exts,
      show_all = isTRUE(input$fb_show_all) || isTRUE(st$show_all),
      directories_only = isTRUE(st$directory_mode)
    )
  })

  output$fb_listing <- shiny::renderUI({
    cpopvar:::ui_safely({
      info <- listing()
      if (!isTRUE(info$ok)) {
        return(shiny::div(class = "cpop-fb-err", info$error %||% "Cannot read this folder."))
      }
      sel_path <- as.character(st$selected %||% "")[1]
      if (is.na(sel_path)) sel_path <- ""
      # Folders carry a folder icon and a trailing "/" and open on click; files
      # carry a page icon and are selected on click.
      icon_dir <- shiny::HTML(
        "<svg class='cpop-fb-ico' viewBox='0 0 16 16' width='16' height='16' aria-hidden='true'><path d='M1.5 3.5h4.2l1.5 1.8h7.3v7.7a.5.5 0 0 1-.5.5h-12a.5.5 0 0 1-.5-.5z' fill='currentColor'/></svg>"
      )
      icon_file <- shiny::HTML(
        "<svg class='cpop-fb-ico' viewBox='0 0 16 16' width='16' height='16' aria-hidden='true'><path d='M3.5 1.5h6l3 3v10h-9z M9.5 1.5v3h3' fill='none' stroke='currentColor' stroke-width='1.2'/></svg>"
      )
      row <- function(name, path, kind) {
        picked <- identical(kind, "file") && identical(path, sel_path)
        shiny::tags$button(
          type = "button",
          class = paste("cpop-fb-item", kind, if (picked) "sel"),
          `data-path` = path,
          title = if (identical(kind, "dir")) "Folder: click to open it" else "File: click to select it",
          onclick = sprintf(
            "Shiny.setInputValue('%s', {path: %s, nonce: Math.random()}, {priority:'event'})",
            ns("fb_click"),
            jsonlite::toJSON(path, auto_unbox = TRUE)
          ),
          if (identical(kind, "dir")) icon_dir else icon_file,
          shiny::span(class = "cpop-fb-name", if (identical(kind, "dir")) paste0(name, "/") else name)
        )
      }
      shiny::tagList(
        if (length(info$drives) > 0L) {
          shiny::div(
            class = "cpop-fb-drives",
            lapply(info$drives, function(d) {
              shiny::tags$button(
                type = "button",
                class = "btn btn-outline-secondary btn-sm",
                onclick = sprintf(
                  "Shiny.setInputValue('%s', {path: %s, nonce: Math.random()}, {priority:'event'})",
                  ns("fb_drive"),
                  jsonlite::toJSON(d, auto_unbox = TRUE)
                ),
                d
              )
            })
          )
        },
        shiny::div(class = "cpop-fb-list",
          lapply(seq_len(nrow(info$dirs)), function(i) row(info$dirs$name[[i]], info$dirs$path[[i]], "dir")),
          if (!isTRUE(st$directory_mode)) {
            lapply(seq_len(nrow(info$files)), function(i) row(info$files$name[[i]], info$files$path[[i]], "file"))
          },
          if (nrow(info$dirs) == 0L && (isTRUE(st$directory_mode) || nrow(info$files) == 0L)) {
            shiny::div(class = "cpop-fb-empty", if (isTRUE(st$directory_mode)) "No sub-folders here." else "Nothing to show in this folder.")
          }
        )
      )
    }, session, "fb_listing", getOption("cpopvar.output_dir", tempdir()))
  })

  # Where we are: each level is a button that jumps back to that folder.
  output$fb_crumbs <- shiny::renderUI({
    cpopvar:::ui_safely({
      info <- listing()
      crumbs <- cpopvar:::ui_browse_breadcrumbs(info$path %||% st$dir)
      if (!nrow(crumbs)) return(NULL)
      last <- nrow(crumbs)
      items <- lapply(seq_len(last), function(i) {
        if (i == last) {
          return(shiny::span(class = "cpop-fb-crumb here", crumbs$label[[i]]))
        }
        shiny::tagList(
          shiny::tags$button(
            type = "button", class = "cpop-fb-crumb",
            onclick = sprintf(
              "Shiny.setInputValue('%s', {path: %s, nonce: Math.random()}, {priority:'event'})",
              ns("fb_crumb"), jsonlite::toJSON(crumbs$path[[i]], auto_unbox = TRUE)
            ),
            crumbs$label[[i]]
          ),
          shiny::span(class = "cpop-fb-sep", "›")
        )
      })
      shiny::div(class = "cpop-fb-crumbs", `aria-label` = "Current folder", items)
    }, session, "fb_crumbs", getOption("cpopvar.output_dir", tempdir()))
  })

  output$fb_status <- shiny::renderText({
    cpopvar:::ui_safely({
      sel <- as.character(st$selected %||% "")[1]
      if (isTRUE(st$directory_mode)) {
        if (!is.na(sel) && nzchar(sel)) paste("Folder to use:", sel) else "Open a folder, then press Select."
      } else if (!is.na(sel) && nzchar(sel)) {
        paste("Selected file:", basename(sel))
      } else {
        "Open the folders to find the file, then click the file itself and press Select."
      }
    }, session, "fb_status", getOption("cpopvar.output_dir", tempdir()))
  })

  shiny::observeEvent(input$fb_crumb, {
    path <- as.character(input$fb_crumb$path %||% input$fb_crumb)[1]
    if (nzchar(path) && dir.exists(path)) {
      st$dir <- path
      st$selected <- if (isTRUE(st$directory_mode)) path else NA_character_
    }
  })

  shiny::observeEvent(input$fb_click, {
    cpopvar:::ui_safely({
      path <- input$fb_click$path %||% input$fb_click
      path <- as.character(path)[1]
      if (!nzchar(path)) {
        return()
      }
      if (dir.exists(path)) {
        st$dir <- path
        if (isTRUE(st$directory_mode)) {
          st$selected <- path
        } else {
          st$selected <- NA_character_
        }
      } else if (file.exists(path) && !isTRUE(st$directory_mode)) {
        st$selected <- path
      }
    }, session, "fb_click", getOption("cpopvar.output_dir", tempdir()))
  })
  shiny::observeEvent(input$fb_drive, {
    path <- as.character(input$fb_drive$path %||% input$fb_drive)[1]
    if (nzchar(path) && dir.exists(path)) {
      st$dir <- path
    }
  })
  shiny::observeEvent(input$fb_up, {
    parent <- cpopvar:::ui_browse_parent(st$dir)
    if (!is.na(parent)) {
      st$dir <- parent
    }
  })
  shiny::observeEvent(input$fb_cancel, {
    shiny::removeModal()
  })
  shiny::observeEvent(input$fb_select, {
    cpopvar:::ui_safely({
      path <- if (isTRUE(st$directory_mode)) {
        as.character(st$selected %||% st$dir)[1]
      } else {
        as.character(st$selected)[1]
      }
      if (!nzchar(path) || is.na(path)) {
        shiny::showNotification("Select a file or folder first.", type = "message")
        return()
      }
      tgt <- st$target
      cb <- st$on_select
      shiny::removeModal()
      if (is.function(cb)) {
        cb(path)
      } else if (!is.null(tgt) && nzchar(as.character(tgt)[1])) {
        shiny::updateTextInput(session, tgt, value = path)
      }
    }, session, "fb_select", getOption("cpopvar.output_dir", tempdir()))
  })

  function(target = NULL, current_path = "", directory = FALSE, extensions = NULL, on_select = NULL) {
    st$target <- target
    st$on_select <- on_select
    st$directory_mode <- isTRUE(directory)
    st$exts <- extensions %||% cpopvar:::ui_browse_default_extensions()
    st$dir <- cpopvar:::ui_browse_start_dir(current_path, getOption("cpopvar.output_dir", tempdir()))
    st$selected <- if (isTRUE(directory)) st$dir else NA_character_
    shiny::showModal(shiny::modalDialog(
      title = if (isTRUE(directory)) "Select folder" else "Select file",
      shiny::div(
        class = "cpop-fb",
        shiny::div(
          class = "cpop-fb-bar",
          shiny::actionButton(ns("fb_up"), "Up", class = "btn btn-outline-secondary btn-sm"),
          if (!isTRUE(directory)) {
            shiny::checkboxInput(ns("fb_show_all"), "Show all files", value = FALSE, width = "auto")
          }
        ),
        shiny::uiOutput(ns("fb_crumbs")),
        shiny::div(class = "cpop-fb-status", shiny::textOutput(ns("fb_status"), inline = TRUE)),
        shiny::uiOutput(ns("fb_listing"))
      ),
      footer = shiny::tagList(
        shiny::actionButton(ns("fb_cancel"), "Cancel"),
        shiny::actionButton(ns("fb_select"), "Select", class = "btn btn-primary")
      ),
      easyClose = TRUE,
      size = "l"
    ))
    invisible(NULL)
  }
}
