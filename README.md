# cpopvar

[简体中文](README.zh-CN.md) · [Installation](#installation) · [Six-species tutorial](#tutorial) · [R scripts](#r-scripts)

cpopvar finds variation hotspots in chloroplast genes and intergenic spacers, tests whether they are shared across species, and maps them on reference genomes. Use the local Shiny workbench or run analyses from R.

## Installation

cpopvar is not on CRAN. Install it from a downloaded package archive.

1. **Install R.** Use [R](https://cran.r-project.org/) 4.1.0 or later. RStudio is optional.
2. **Download the package.** Open [GitHub Releases](https://github.com/Liyun-Nie/cpopvar/releases), choose the latest release, and download `cpopvar_<version>.tar.gz` from **Assets**. Do not select the automatically generated **Source code** archive or unpack the package.
3. **Install locally.** In a fresh R session with internet access, run the block below. Select the downloaded archive when prompted. Allow R to create a personal library if asked.

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
pkgs <- c("remotes", "shiny", "bslib", "callr")
needed <- setdiff(pkgs, rownames(installed.packages()))
if (length(needed)) install.packages(needed, dependencies = NA)
remotes::install_local(file.choose(), dependencies = NA, upgrade = "never")
```

4. **Verify the installation.** Restart R and check that the printed version matches the release you downloaded.

```r
library(cpopvar)
packageVersion("cpopvar")
stopifnot(is.function(cpopvar::run_cpopvar_app))
```

If installation fails, check the first error. For download failures, try another [CRAN mirror](https://cran.r-project.org/mirrors.html). On Windows, install matching [Rtools](https://cran.r-project.org/bin/windows/Rtools/) if a dependency needs compilation.

## Tutorial

### Open the six-species example

1. **Choose a folder.** Use `setwd()` to select where `cpopvar-demo` should be created. For your first run, choose a folder without an existing `cpopvar-demo`.
2. **Start the workbench.** Run the block below and keep R open.

```r
project <- file.path(getwd(), "cpopvar-demo")
paths <- cpopvar::cpopvar_example_data(dest = file.path(project, "inputs"))
stopifnot(length(paths) == 6L, all(file.exists(unlist(paths))))
print(paths[setdiff(names(paths), "gene_function_mapping")])
cpopvar::run_cpopvar_app(output_dir = project, open_tab = "input")
```

3. **Add the inputs.** In **Input & QC**, paste the five printed paths into the matching fields. Leave `gene_function_mapping` blank. If the main table columns are not recognised, use this mapping:

| Field | sample_id | species | position | var_type | ref_allele | alt_allele | region_type | functional_annotation | gene |
|---|---|---|---|---|---|---|---|---|---|
| Column | sample_id | V2 | V3 | V4 | V5 | V6 | V8 | V12 | V14 |

4. **Run QC.** Expect **97,234 records from 3,497 samples**, no errors, one warning about an *ndhH* annotation, and two notes.

### Run the analyses

1. **Run preprocessing.** From **Home**, keep all six species and use the defaults. Expect **1,581 sites**.
2. **Run M01–M04 in order.** Use the defaults and reuse the same preprocessing job. Wait for each job to finish. Expect **23 candidate genes (5 core shared)** in M03 and **37 candidate spacers (9 core shared)** in M04.
3. **Run M05, then Report.** Select the finished M03 job for the default CDS hotspot map. In Report, select one finished job per module to generate the summary figure, legend and panel source table.
4. **Find your files.** Use **Recent results** to view or download results. Job folders are under `cpopvar-demo/app_data/sessions/`.

### Is the job still running?

- **Working:** Check for new lines in `app_data/sessions/<session>/logs/` inside the project, or updates on the progress card. The moving coloured line at the top indicates a busy interface, not proof that the job is making progress.
- **Possibly stalled:** If the card and log stay unchanged for a long time, check `app_data/<session>_callr.err` for errors. Use **Cancel** on the progress card if you need to stop the job.

## R scripts

1. **When to use R.** Try a script if the interface is slow or you need batch runs. Variant tables over about 200,000 rows have not been tested; running without the interface does not guarantee better performance.
2. **Get the YAML.** Download it from the job result page, or find `results/config_used.yml` in the job folder. On another computer, update input paths in the YAML first.
3. **Run it.** Use the same working directory as in the tutorial. Replace the job folder in `cfg` with your own. The new `session_id` keeps the original job unchanged.

```r
project <- file.path(getwd(), "cpopvar-demo")
new_id <- paste0("rerun_", format(Sys.time(), "%Y%m%d_%H%M%S"))
cfg <- "./cpopvar-demo/app_data/sessions/ui_M01_20261221_150338/results/config_used.yml"
cpopvar::ui_start_run(cfg, output_dir = project, session_id = new_id)
```

4. **Keep preprocessing.** For M01–M05, keep the preprocessing job used by that YAML in the same project; you do not need to rerun it.
5. **Find the output.** Open `cpopvar-demo/app_data/sessions/<new_id>/results/`.

## License

[MIT](LICENSE.md) © 2026 Liyun Nie.
