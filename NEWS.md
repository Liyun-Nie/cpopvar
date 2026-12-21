# cpopvar 1.0.0

This version adds the local Shiny app and the summary figure. Version 0.9.0
(below) has the analysis backend only.

## Local app

- Includes the local Shiny app, started with `run_cpopvar_app()`: Input & QC,
  preprocessing, forms and result pages for M01-M05, Recent results, Report and
  Preferences. `cpopvar_example_data()` copies a six-species example.
- Jobs run in a background R process; results stay in the project folder.
- Quality check report: the error, warning, fix, note and passed counts filter
  the table of checks, and every check carries a short "What to do" line
  (also in the exported HTML report). The CSV export is unchanged.
- File dialog: folders (icon, trailing slash, listed first) are shown apart
  from files, the current path is a clickable breadcrumb, and each input box
  says that a file is wanted and gives its path in the example data.
- M01, M03 and M04 forms state the number of analyses and the number of
  figures a run will produce, for example "7 analyses · 8 figures"; cards that
  write tables only are marked.
- The "Next" buttons on result pages jump on the first click. The M03 result
  page's "Run IGS hotspots (M04)" opens the M04 tab.
- The page header shows the installed package version.

## Summary figure

- `build_summary_figures()` and the Report page of the app draw one A4 portrait
  summary figure from the result tables of a complete M01-M05 workflow
  (continued on a second page when it does not fit), with a source-table CSV, a
  legend draft and the settings used. Nothing is recomputed. It is not built
  for single modules or partial workflows.
- `output_settings: generate_report: true` adds the `reporting` task when the
  task list has none; `analysis_tasks.reporting.parameters.summary_figure`
  takes the summary-figure options and is validated with the configuration.

## Figures and speed

- PDF figures also get a PNG, and result pages a small preview, while the
  figure is drawn. The converter only fills in missing PNG files, so `magick`
  and `pdftools` (Suggests) are needed only to convert PDF files that have no
  PNG, for example from older runs. The message about these optional packages
  now says so.
- M02 significance brackets are drawn with ggplot2 primitives (no `ggpubr`).
- The interface process no longer does image processing when a result page is
  opened. Result pages update in parts and poll a job only until it is
  finished; the Recent page caches finished jobs; the figure canvas follows the
  window height.

# cpopvar 0.9.0

## Backend beta pre-release

- Starts the independent public-package version lineage from the internal
  backend-only V4 baseline.
- Excludes the retired Shiny workbench and its runtime dependencies.
- Retains the M03/M04 legacy sharing, hypergeometric, driver, and two-speed
  paths for workflow compatibility; their statistical interpretation remains
  scheduled for a later method review.
- Adds corrected author, ORCID, license, repository, and citation metadata.
- Adds synthetic inputs, initial unit tests, a legacy contract smoke test, and
  a single cross-platform package-check workflow.
- Removes runtime package installation from backend helpers.
- Arranges M02 composite plots with patchwork first so ggplot2 4.x can keep
  ggpubr pairwise comparison panels instead of collapsing to a single plot.
- Draws M02 single-factor overall p-values with annotate() because ggplot2 4.x
  leaves `stat_compare_means()` overall tests blank.
- GitHub Actions checks use `--no-manual`; the PDF manual is validated on the
  WSL XeLaTeX host. Plot-layout PNG size gates accept smaller Windows files.
- Treats DESCRIPTION `Version:` as the single maintained version source and
  checks NEWS, CITATION, NAMESPACE imports, and tarball naming against it.
- Adds the public configuration helpers `cpopvar_config()` and
  `validate_cpopvar_config()`. `run_analysis()` accepts a YAML path or an
  in-memory config and sends both through the same validator, parser, and
  dispatcher.
- Uses the Cairo PDF device when available so Windows R does not silently drop
  plot titles, axes, legends, annotations, or composite panels. If Cairo is
  advertised but fails to open—including hosts that only warn with
  `failed to load cairo DLL` instead of throwing an error (observed on GitHub
  Actions macOS)—promotes that failure and falls back to the native PDF device.
  Open success is judged relative to the pre-call device so a caller-owned
  graphics device does not mask a failed Cairo open.
- Builds grid composites without drawing to an ambient graphics device, then
  renders them through the same cross-platform PDF path.
- Checks `magick` and `pdftools` before requested raster conversion and reports
  a structured PDF-only fallback instead of silently producing zero PNG files.
- Records the actual PDF filenames in M01/M02 logs, summaries, and manifests.
- Adds bilingual English and Simplified Chinese user guides covering scientific
  questions, usage, pre-release installation, inputs, and a synthetic quick
  start.
- Documents clean local installation from a source archive with
  `remotes::install_local(..., dependencies = NA, upgrade = "never")` and a
  base-R fallback when hard dependencies are already installed.
- Opens the intended PDF device before UpSetR construction so M01, M03, and
  M04 plots write the named PDF once and do not create a default `Rplots.pdf`.

This backend beta is a GitHub Pre-release. It is not a CRAN release.
