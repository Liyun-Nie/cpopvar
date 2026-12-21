############################################################
#### visualization_utils.R - Unified Plot Output System ####
############################################################
#
# Unified high-quality plot output system for cpopvar.
# Provides a single, configuration-driven save_plot() function
# that handles all plot types (ggplot, pheatmap, etc.) with
# consistent DPI and sizing standards.
#
# Key Features:
# - Configuration-driven: Reads standards from config.yml
# - Type-aware: Auto-detects ggplot vs pheatmap objects
# - High-quality output: Enforces 300 DPI standard
# - Error isolation: Individual plot failures don't crash pipeline
# - Consistent interface: Single function for all plot saving
#
# Plot-dimension helpers:
# - get_plot_dimensions() reads width/height/dpi from config
# - hardcoded dimension values are avoided in favour of the config path
#
############################################################

# Load required libraries

# %||% operator defined in config_yaml_utils.R

#' Get plot dimensions from configuration
#' 
#' Helper to extract plot dimensions from config
#' 
#' @param config List. Global configuration object
#' @param width Numeric. Override width (optional)
#' @param height Numeric. Override height (optional)
#' @param dpi Numeric. Override dpi (optional)
#' @return List with width, height, and dpi
#' @export
get_plot_dimensions <- function(config, width = NULL, height = NULL, dpi = NULL) {
  # Read dimensions from the output configuration path
  viz_config <- config$visualization_settings$output %||% 
                config$visualization_settings$theme_and_sizing %||% 
                list()
  
  list(
    width = width %||% viz_config$default_width %||% 12,
    height = height %||% viz_config$default_height %||% 8,
    dpi = dpi %||% viz_config$default_dpi %||% 300
  )
}

#' Cross-platform PDF graphics device
#'
#' Prefer Cairo when it can actually open. Some hosts (notably GitHub Actions
#' macOS) report `capabilities("cairo") == TRUE` but `cairo_pdf()` only emits
#' a warning such as `failed to load cairo DLL` and does not open a usable
#' device. Catch those warnings (and hard errors), then fall back to the
#' native PDF device. The native Windows PDF device can silently omit text
#' grobs under some R/ggplot2 combinations, so Cairo remains the preferred
#' path when it opens successfully.
#'
#' @param filename Output PDF path.
#' @param width Width in inches.
#' @param height Height in inches.
#' @param ... Additional graphics-device arguments.
#' @return Invisibly returns the active graphics device number.
#' @keywords internal
cpopvar_pdf_device <- function(filename, width, height, ...) {
  cairo_opened <- FALSE
  if (isTRUE(capabilities("cairo"))) {
    # Compare against the device that was current before cairo_pdf(). Using
    # `dev.cur() <= 1` alone mis-detects success when a caller-owned device is
    # already open (GHA macOS UpSet nested-device path).
    dev_before <- grDevices::dev.cur()
    cairo_opened <- isTRUE(tryCatch(
      {
        withCallingHandlers(
          {
            grDevices::cairo_pdf(
              filename = filename,
              width = width,
              height = height,
              ...
            )
          },
          warning = function(w) {
            msg <- conditionMessage(w)
            if (grepl("cairo|DLL", msg, ignore.case = TRUE)) {
              tryInvokeRestart("muffleWarning")
              stop(msg, call. = FALSE)
            }
          }
        )
        # Refuse a silent no-op: the active device must advance past pre-call.
        if (identical(grDevices::dev.cur(), dev_before)) {
          stop("cairo_pdf() returned without opening a graphics device", call. = FALSE)
        }
        TRUE
      },
      error = function(e) {
        warning(
          paste0(
            "Cairo PDF device failed to open (",
            conditionMessage(e),
            "); falling back to the native PDF device."
          ),
          call. = FALSE
        )
        # Close only a device opened by the failed Cairo attempt; never the
        # caller's pre-existing device.
        if (!identical(grDevices::dev.cur(), dev_before)) {
          try(grDevices::dev.off(), silent = TRUE)
        }
        FALSE
      }
    ))
  }

  if (!cairo_opened) {
    if (!isTRUE(capabilities("cairo"))) {
      warning(
        paste0(
          "Cairo PDF support is unavailable; falling back to the native PDF device. ",
          "Text rendering may be incomplete on Windows."
        ),
        call. = FALSE
      )
    }
    grDevices::pdf(
      file = filename,
      width = width,
      height = height,
      ...
    )
  }

  invisible(grDevices::dev.cur())
}

#' Open the cross-platform PDF device for base/grid drawing
#'
#' @param file Output PDF path.
#' @param width Width in inches.
#' @param height Height in inches.
#' @param ... Additional graphics-device arguments.
#' @return Invisibly returns the active graphics device number.
#' @keywords internal
open_cpopvar_pdf <- function(file, width, height, ...) {
  cpopvar_pdf_device(
    filename = file,
    width = width,
    height = height,
    ...
  )
}

#' PNG export settings (width of the thumbnails in pixels)
#' @keywords internal
cpop_thumb_width_px <- function() 320L

#' PNG export settings of a run
#'
#' Returns `list(dpi, bg)` when `export_formats` contains `png`, otherwise
#' `NULL`. A config without an `output` section falls back to the option
#' `cpopvar.png_export`, which the task dispatcher sets for the duration of a
#' run, so that plot helpers called without a config follow the run settings.
#'
#' @param config Run configuration (or `NULL`).
#' @return `NULL` or a list with `dpi` and `bg`.
#' @keywords internal
cpop_png_settings <- function(config = NULL) {
  out <- config$visualization_settings$output
  if (is.null(out)) {
    return(getOption("cpopvar.png_export"))
  }
  fmts <- tolower(as.character(unlist(out$export_formats %||% character(0))))
  if (!"png" %in% fmts) {
    return(NULL)
  }
  dpi <- suppressWarnings(as.numeric(out$png_dpi %||% 300)[1])
  if (!is.finite(dpi) || dpi <= 0) dpi <- 300
  list(dpi = dpi, bg = as.character(out$png_bg %||% "white")[1])
}

#' Raster PNG graphics device at a fixed resolution
#' @keywords internal
cpop_png_device <- function(dpi, bg = "white") {
  force(dpi)
  force(bg)
  function(filename, width, height, ...) {
    args <- list(
      filename = filename, width = width, height = height,
      units = "in", res = dpi, bg = bg
    )
    if (isTRUE(capabilities("cairo"))) args$type <- "cairo"
    do.call(grDevices::png, args)
  }
}

#' Pixel width of a PNG file (from the IHDR chunk)
#' @keywords internal
cpop_png_pixel_width <- function(path) {
  con <- file(path, "rb")
  on.exit(close(con), add = TRUE)
  b <- readBin(con, "raw", 24L)
  if (length(b) < 24L) return(NA_real_)
  sum(as.integer(b[17:20]) * 256^(3:0))
}

#' Location of the thumbnail of a plot inside a session
#'
#' Plots under `<session>/results/plots/` get their thumbnail in
#' `<session>/results/display_copies/thumbs/`; anything else gets none.
#' @keywords internal
cpop_thumb_path <- function(png_path) {
  p <- normalizePath(png_path, winslash = "/", mustWork = FALSE)
  m <- regexpr("/results/plots/", p, fixed = TRUE)
  if (m < 0L) {
    return(NULL)
  }
  file.path(substr(p, 1L, m - 1L), "results", "display_copies", "thumbs", basename(p))
}

#' Save a PNG (and the thumbnail) next to a PDF using a drawing closure
#'
#' @param pdf_path The PDF the PNG accompanies.
#' @param width,height Page size in inches (as for the PDF).
#' @param draw Function that draws onto the currently open device.
#' @param png Output of [cpop_png_settings()].
#' @return The PNG path, or `NULL`.
#' @keywords internal
cpop_save_png_copy <- function(pdf_path, width, height, draw, png = cpop_png_settings()) {
  if (is.null(png) || !is.numeric(width) || !is.numeric(height) ||
      !grepl("\\.pdf$", pdf_path, ignore.case = TRUE)) {
    return(invisible(NULL))
  }
  png_path <- sub("\\.pdf$", ".png", pdf_path, ignore.case = TRUE)
  render <- function(path, dpi) {
    dev <- cpop_png_device(dpi, png$bg)
    dev(path, width, height)
    on.exit(grDevices::dev.off(), add = TRUE)
    draw()
  }
  ok <- tryCatch({
    render(png_path, png$dpi)
    thumb <- cpop_thumb_path(png_path)
    if (!is.null(thumb)) {
      dir.create(dirname(thumb), recursive = TRUE, showWarnings = FALSE)
      render(thumb, cpop_thumb_width_px() / width)
    }
    TRUE
  }, error = function(e) {
    warning(sprintf("PNG copy of %s was not written: %s", basename(pdf_path), conditionMessage(e)),
            call. = FALSE)
    FALSE
  })
  if (isTRUE(ok)) invisible(png_path) else invisible(NULL)
}

# Write the PNG and thumbnail of a ggplot with the same `...` the PDF got.
cpop_ggsave_png <- function(filename, plot, png, ...) {
  if (is.null(png) || !grepl("\\.pdf$", filename, ignore.case = TRUE)) {
    return(invisible(NULL))
  }
  dots <- list(...)
  dots$device <- NULL
  dots$dpi <- NULL
  dots$bg <- NULL
  png_path <- sub("\\.pdf$", ".png", filename, ignore.case = TRUE)
  save_one <- function(path, dpi) {
    do.call(ggplot2::ggsave, c(
      list(filename = path, plot = plot, device = cpop_png_device(dpi, png$bg), dpi = dpi, bg = png$bg),
      dots
    ))
  }
  tryCatch({
    save_one(png_path, png$dpi)
    thumb <- cpop_thumb_path(png_path)
    if (!is.null(thumb)) {
      dir.create(dirname(thumb), recursive = TRUE, showWarnings = FALSE)
      w <- cpop_png_pixel_width(png_path)
      if (is.finite(w) && w > 0) {
        save_one(thumb, png$dpi * cpop_thumb_width_px() / w)
      }
    }
  }, error = function(e) {
    warning(sprintf("PNG copy of %s was not written: %s", basename(filename), conditionMessage(e)),
            call. = FALSE)
  })
  invisible(png_path)
}

#' PNG and thumbnail of an SVG figure that was converted to PDF with rsvg
#'
#' Renders `svg_path` at the run's PNG resolution (SVG user units are points,
#' as in `rsvg::rsvg_pdf()`), on the run's background colour, and writes the
#' thumbnail beside it. Called before the intermediate SVG is removed.
#'
#' @param svg_path Intermediate SVG file.
#' @param pdf_path The PDF the PNG accompanies.
#' @param png Output of [cpop_png_settings()].
#' @return The PNG path, or `NULL`.
#' @keywords internal
cpop_rsvg_png_copy <- function(svg_path, pdf_path, png = cpop_png_settings()) {
  if (is.null(png) || !file.exists(svg_path) ||
      !grepl("\\.pdf$", pdf_path, ignore.case = TRUE)) {
    return(invisible(NULL))
  }
  png_path <- sub("\\.pdf$", ".png", pdf_path, ignore.case = TRUE)
  tryCatch({
    txt <- paste(readLines(svg_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    root <- regmatches(txt, regexpr("<svg\\b[^>]*>", txt))
    if (length(root) == 1L && !tolower(png$bg) %in% c("transparent", "none", "na")) {
      txt <- sub(
        root,
        paste0(root, sprintf('<rect width="100%%" height="100%%" fill="%s"/>', png$bg)),
        txt, fixed = TRUE
      )
    }
    src <- tempfile(fileext = ".svg")
    on.exit(unlink(src), add = TRUE)
    writeLines(txt, src, useBytes = TRUE)
    w <- suppressWarnings(as.numeric(sub(
      ".*\\swidth=\"([0-9.]+)[a-z]*\".*", "\\1", regmatches(root, regexpr("\\swidth=\"[^\"]+\"", root))
    )))
    width_px <- if (length(w) == 1L && is.finite(w)) as.integer(round(w * png$dpi / 72)) else NULL
    rsvg::rsvg_png(src, file = png_path, width = width_px)
    thumb <- cpop_thumb_path(png_path)
    if (!is.null(thumb)) {
      dir.create(dirname(thumb), recursive = TRUE, showWarnings = FALSE)
      rsvg::rsvg_png(src, file = thumb, width = cpop_thumb_width_px())
    }
    invisible(png_path)
  }, error = function(e) {
    warning(sprintf("PNG copy of %s was not written: %s", basename(pdf_path), conditionMessage(e)),
            call. = FALSE)
    invisible(NULL)
  })
}
#' Unified vectorized plot saving function
#'
#' This is the single entry point for all plot saving in the system.
#' It automatically detects plot type and saves as high-quality vector PDF.
#' 
#' @param plot_object Plot object (ggplot, pheatmap, or other)
#' @param base_path Character. File path without extension (e.g., "/path/to/plot")
#' @param config List. Global configuration object containing visualization settings
#' @param width Numeric. Override width in inches (optional)
#' @param height Numeric. Override height in inches (optional)
#' @return Character. Path to saved file, or NULL if failed
#' 
#' @examples
#' if (require("ggplot2")) {
#'   # Create a dummy plot and config for the example
#'   my_ggplot <- ggplot2::ggplot(data.frame(x = 1:10, y = 1:10), ggplot2::aes(x, y)) +
#'                ggplot2::geom_point()
#'   config <- list(visualization_settings = list(theme_and_sizing = list(
#'     default_width = 8, default_height = 6
#'   )))
#'
#'   # Define a temporary path for the example output
#'   temp_plot_path <- tempfile(fileext = ".pdf")
#'
#'   # Run the save_plot function
#'   save_plot(my_ggplot, sub("\\.pdf$", "", temp_plot_path), config)
#'
#'   # Clean up the created file
#'   if (file.exists(temp_plot_path)) {
#'     print(paste("Example plot saved to:", temp_plot_path))
#'     unlink(temp_plot_path)
#'   }
#' }
#' @importFrom ggplot2 ggsave
#' @importFrom grDevices pdf dev.off dev.cur
#' @importFrom grid grid.draw
#' @importFrom tools file_path_sans_ext file_ext
#' @export
save_plot <- function(plot_object, base_path, config, 
                      width = NULL, height = NULL) {
  
  # Extract configuration standards
  viz_config <- config$visualization_settings$output %||% 
                config$visualization_settings$theme_and_sizing %||% 
                list()
  
  # Get standard parameters from config
  default_width <- width %||% viz_config$default_width %||% 12
  default_height <- height %||% viz_config$default_height %||% 8
  default_dpi <- viz_config$default_dpi %||% 300
  
  # Construct vectorized PDF file path
  file_path <- paste0(base_path, ".pdf")
  
  # Ensure output directory exists
  output_dir <- dirname(file_path)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }
  
  png_settings <- cpop_png_settings(config)
  device_before_save <- grDevices::dev.cur()
  tryCatch({
    
    # Detect plot type and handle appropriately
    plot_class <- class(plot_object)
    
    if ("ggplot" %in% plot_class) {
      # Handle ggplot objects - vectorized PDF output
      cpop_ggsave(
        filename = file_path,
        plot = plot_object,
        width = default_width,
        height = default_height,
        device = cpopvar_pdf_device,
        units = "in",
        png = png_settings
      )

    } else {
      # pheatmap, recorded plots, grobs, gtables and any other object that
      # grid can draw: vectorized PDF, then the same drawing as PNG.
      open_cpopvar_pdf(
        file = file_path,
        width = default_width,
        height = default_height
      )
      grid::grid.draw(plot_object)
      grDevices::dev.off()
      cpop_save_png_copy(
        file_path, default_width, default_height,
        draw = function() grid::grid.draw(plot_object),
        png = png_settings
      )
    }
    
    # Verify file was created
    if (file.exists(file_path)) {
      # Log successful save
      file_size <- round(file.size(file_path) / 1024 / 1024, 2)
      cat(sprintf("[SUCCESS] Vectorized plot saved: %s (%.2f MB, %dx%d inches)\n", 
                  basename(file_path), file_size, default_width, default_height))
      return(file_path)
    } else {
      warning("Plot file was not created: ", file_path)
      return(NULL)
    }
    
  }, error = function(e) {
    # Close only a device opened by this save attempt. Do not close the
    # caller's RStudio or other interactive device after ggsave restores it.
    current_device <- grDevices::dev.cur()
    if (current_device > 1 && current_device != device_before_save) {
      grDevices::dev.off(which = current_device)
    }
    
    warning(sprintf("Failed to save plot %s: %s", basename(file_path), e$message))
    return(NULL)
  })
}

#' Legacy wrapper for backward compatibility
#' 
#' This function maintains compatibility with existing safe_save_plot calls
#' while redirecting to the new vectorized save_plot() function.
#' 
#' @param plot ggplot object
#' @param filename Character. Full filename with extension
#' @param output_dir Character. Output directory path
#' @param width Numeric. Width in inches
#' @param height Numeric. Height in inches
#' @param dpi Numeric. DPI resolution (ignored for PDF output)
#' @param config List. Configuration object (added for new system)
#' @return Character. Path to saved file or NULL if failed
safe_save_plot <- function(plot, filename, output_dir, width = 10, height = 8, dpi = 300, config = NULL) {
  
  # Construct base path (remove extension from filename)
  base_filename <- tools::file_path_sans_ext(filename)
  base_path <- file.path(output_dir, base_filename)
  
  # Extract format from filename
  format <- tools::file_ext(filename)
  if (format == "") format <- "png"
  
  # Use new vectorized function if config is available
  if (!is.null(config)) {
    return(save_plot(plot, base_path, config, width = width, height = height))
  } else {
    # Fallback to old logic for backward compatibility
    if (!dir.exists(output_dir)) {
      dir.create(output_dir, recursive = TRUE)
    }
    
    file_path <- file.path(output_dir, filename)
    
    tryCatch({
      if (identical(tolower(tools::file_ext(file_path)), "pdf")) {
        cpop_ggsave(
          filename = file_path,
          plot = plot,
          width = width,
          height = height,
          dpi = dpi,
          device = cpopvar_pdf_device
        )
      } else {
        cpop_ggsave(
          filename = file_path,
          plot = plot,
          width = width,
          height = height,
          dpi = dpi
        )
      }
      
      cat("Plot saved:", file_path, "\n")
      return(file_path)
      
    }, error = function(e) {
      warning("Failed to save plot:", filename, " - Error:", e$message)
      return(NULL)
    })
  }
}

# Export notification
# cat("[SUCCESS] Vectorized visualization output system loaded successfully\n")
# cat("   Main function: save_plot(plot_object, base_path, config)\n") 
# cat("   Features: Auto-detection, config-driven, vector PDF output\n")