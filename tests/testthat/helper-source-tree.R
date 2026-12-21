# Locate a file of the package source tree for tests that read source text.
#
# `...` is the path below the package root, for example
# src_tree_file("R", "summary_figure.R") or
# src_tree_file("inst", "config", "ui_figure_catalog.yml").
# Returns NA_character_ when the file is not available, which is the case for
# R/ files of an installed package (R CMD check); inst/ files are looked up in
# the installed package as well.
src_tree_file <- function(...) {
  rel <- c(...)
  inst_root <- system.file(package = "cpopvar")
  rel_path <- paste(rel, collapse = "/")
  cands <- c(
    file.path(testthat::test_path("..", ".."), rel_path),
    file.path(inst_root, rel_path)
  )
  if (identical(rel[1], "inst") && length(rel) > 1L) {
    cands <- c(cands, file.path(inst_root, paste(rel[-1], collapse = "/")))
  }
  hit <- cands[file.exists(cands)]
  if (length(hit)) hit[[1]] else NA_character_
}

skip_if_no_src <- function(path) {
  testthat::skip_if(
    is.na(path) || !file.exists(path),
    "package source file is not available (installed package)"
  )
}
