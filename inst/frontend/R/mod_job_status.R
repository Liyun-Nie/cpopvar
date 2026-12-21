# One status source per job, shared by the run card and the result page.
#
# The source polls the job's session folder once a second while the job runs,
# reads the full status only when the cheap poll token changes, and stops
# polling as soon as the job is in a final state and its figure files have
# settled (no new PNG/SVG between two polls, or the run finished >= 30 s ago).
# A different job (new session id) starts polling again.
#
# Returns a list of
#   status    reactive: `ui_read_session_status()` of the current job or NULL
#   plot_sig  reactive: signature of the figure files, updated while settling
#   settled   function(): TRUE once polling has stopped for the current job
cpop_job_status_source <- function(job, out_dir, interval_ms = 1000L) {
  status <- shiny::reactiveVal(NULL)
  plot_sig <- shiny::reactiveVal(NULL)
  state <- new.env(parent = emptyenv())
  state$sid <- ""
  state$token <- ""
  state$sig <- NULL
  state$settled <- FALSE

  shiny::observe({
    j <- tryCatch(job(), error = function(e) NULL)
    sid <- as.character(j$session_id %||% "")[1]
    if (!identical(sid, state$sid)) {
      state$sid <- sid
      state$token <- ""
      state$sig <- NULL
      state$settled <- FALSE
      status(NULL)
      plot_sig(NULL)
    }
    if (!nzchar(sid) || isTRUE(state$settled)) {
      return()
    }
    dir <- file.path(cpopvar:::ui_session_root(out_dir()), sid)
    token <- cpopvar:::ui_session_poll_token(dir)
    if (!identical(token, state$token) || is.null(shiny::isolate(status()))) {
      state$token <- token
      status(if (dir.exists(dir)) cpopvar::ui_read_session_status(dir) else NULL)
    }
    st <- shiny::isolate(status())
    if (!is.null(st) && isTRUE(cpopvar:::ui_session_is_finished(st))) {
      sig <- cpopvar:::ui_result_plots_signature(st$path)
      unchanged <- identical(sig, state$sig)
      if (!unchanged) {
        state$sig <- sig
        plot_sig(sig)
      }
      age <- cpopvar:::ui_session_complete_age_secs(st$path)
      if (unchanged || (is.finite(age) && age >= 30) || !is.finite(age)) {
        state$settled <- TRUE
        return()
      }
    }
    shiny::invalidateLater(interval_ms)
  })

  list(status = status, plot_sig = plot_sig, settled = function() isTRUE(state$settled))
}