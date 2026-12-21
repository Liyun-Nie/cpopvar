# The run card must not be rebuilt while its mode is unchanged, and the elapsed
# time must be painted by looking the elements up by id (a rebuilt card is still updated).
r12card_root <- function() {
  root <- system.file("frontend", package = "cpopvar")
  if (!nzchar(root) || !dir.exists(root)) root <- file.path("inst", "frontend")
  root
}

test_that("run card mode is value-deduplicated and single-step jobs get an indeterminate bar", {
  p <- file.path(r12card_root(), "R", "mod_run_card.R")
  if (!file.exists(p)) skip("frontend sources not available")
  src <- paste(readLines(p, warn = FALSE), collapse = "\n")
  expect_match(src, "mode_now <- shiny::reactiveVal(\"none\")", fixed = TRUE)
  expect_match(src, "card_mode <- mode_now", fixed = TRUE)
  expect_false(grepl("card_mode <- shiny::reactive", src, fixed = TRUE))
  expect_match(src, "indeterminate = single_step", fixed = TRUE)
})

test_that("progress script repaints by id on every tick and css animates the indeterminate bar", {
  js <- file.path(r12card_root(), "www", "app.js")
  css <- file.path(r12card_root(), "www", "app.css")
  if (!file.exists(js)) skip("frontend sources not available")
  src <- paste(readLines(js, warn = FALSE), collapse = "\n")
  expect_match(src, "function paintProgress()", fixed = TRUE)
  expect_match(src, "setInterval(paintProgress, 1000)", fixed = TRUE)
  expect_false(grepl("var line = document.getElementById(msg.line);\\s*if \\(!fill \\|\\| !line\\) \\{\\s*if \\(tries", src))
  expect_match(paste(readLines(css, warn = FALSE), collapse = "\n"), "cpop-progress > i.indeterminate", fixed = TRUE)
})