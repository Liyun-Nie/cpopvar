# cpopvar

[English](README.md) · [安装](#安装) · [六物种示例](#教程) · [R 脚本](#r-脚本)

cpopvar 识别叶绿体基因和基因间隔区的变异热点，检验热点是否跨物种共享，并将其标在参考基因组上。可使用本地 Shiny 工作台或 R 脚本运行分析。

## 安装

cpopvar 尚未上架 CRAN，请下载包文件后在本地安装。

1. **安装 R。** 使用 [R](https://cran.r-project.org/) 4.1.0 或更新版本。RStudio 可选。
2. **下载包。** 打开 [GitHub Releases](https://github.com/Liyun-Nie/cpopvar/releases)，在最新发布版本的 **Assets** 中下载 `cpopvar_<版本>.tar.gz`。不要选 GitHub 自动生成的 **Source code** 压缩包，也不用解压。
3. **本地安装。** 联网并重新打开 R，运行下方代码。弹窗出现时选中下载的包文件；若提示创建个人包库，请同意。

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
pkgs <- c("remotes", "shiny", "bslib", "callr")
needed <- setdiff(pkgs, rownames(installed.packages()))
if (length(needed)) install.packages(needed, dependencies = NA)
remotes::install_local(file.choose(), dependencies = NA, upgrade = "never")
```

4. **检查安装。** 重启 R，确认打印的版本号与下载的版本一致。

```r
library(cpopvar)
packageVersion("cpopvar")
stopifnot(is.function(cpopvar::run_cpopvar_app))
```

安装失败时，先看第一条报错。下载失败可换一个 [CRAN 镜像](https://cran.r-project.org/mirrors.html)；Windows 上若需要编译依赖包，请安装与 R 版本匹配的 [Rtools](https://cran.r-project.org/bin/windows/Rtools/)。

## 教程

### 打开六物种示例

1. **选目录。** 用 `setwd()` 指定要创建 `cpopvar-demo` 的位置。首次运行时，选择一个还没有 `cpopvar-demo` 的目录。
2. **启动工作台。** 运行下方代码，使用期间保持 R 运行。

```r
project <- file.path(getwd(), "cpopvar-demo")
paths <- cpopvar::cpopvar_example_data(dest = file.path(project, "inputs"))
stopifnot(length(paths) == 6L, all(file.exists(unlist(paths))))
print(paths[setdiff(names(paths), "gene_function_mapping")])
cpopvar::run_cpopvar_app(output_dir = project, open_tab = "input")
```

3. **填入文件。** 在 **Input & QC** 页按名称填入控制台打印的五个路径，`gene_function_mapping` 留空。如果主表列名未自动识别，按下表设置：

| 字段 | sample_id | species | position | var_type | ref_allele | alt_allele | region_type | functional_annotation | gene |
|---|---|---|---|---|---|---|---|---|---|
| 列名 | sample_id | V2 | V3 | V4 | V5 | V6 | V8 | V12 | V14 |

4. **运行质检。** 应有 **3,497 个样本、97,234 条记录**，以及 0 个错误、1 条关于 *ndhH* 注释的警告和 2 条提示。

### 依次运行分析

1. **运行预处理。** 从 **Home** 启动，保留全部六个物种，使用默认设置。应保留 **1,581 个位点**。
2. **依次运行 M01–M04。** 使用默认设置，复用同一次预处理；等当前作业完成再跑下一项。M03 应有 **23 个候选基因（5 个核心共享）**，M04 应有 **37 个候选间隔区（9 个核心共享）**。
3. **运行 M05，再运行 Report。** M05 选择已完成的 M03 作业，默认绘制 CDS 热点。Report 为每个模块选一个已完成作业，生成汇总图、图注和面板来源表。
4. **查看结果。** 在 **Recent results** 查看或下载结果。各作业的文件位于 `cpopvar-demo/app_data/sessions/`。

### 怎么判断是否仍在运行？

- **仍在推进：** 查看项目中 `app_data/sessions/<session>/logs/` 是否有新日志，或进度卡是否更新。顶部彩色线条流动只表示界面忙碌，不能单独证明作业在推进。
- **可能卡住：** 如果很久没有新日志，进度卡也不更新，打开 `app_data/<session>_callr.err` 查看报错。需要停止时可点进度卡上的 **Cancel**。

## R 脚本

1. **何时用脚本。** 界面卡顿或需要批量运行时，可尝试用 R 脚本。超过约 20 万行的变异表尚未测试，改用脚本不保证更快。
2. **获取 YAML。** 从作业结果页下载，或在作业目录中找到 `results/config_used.yml`。换电脑时，先修改 YAML 里的输入文件路径。
3. **运行。** 工作目录与教程一致。把 `cfg` 中的作业目录换成你自己的。新的 `session_id` 可避免覆盖原作业。

```r
project <- file.path(getwd(), "cpopvar-demo")
new_id <- paste0("rerun_", format(Sys.time(), "%Y%m%d_%H%M%S"))
cfg <- "./cpopvar-demo/app_data/sessions/ui_M01_20261221_150338/results/config_used.yml"
cpopvar::ui_start_run(cfg, output_dir = project, session_id = new_id)
```

4. **保留预处理。** M01–M05 需要 YAML 引用的预处理作业留在同一个项目里，无需重跑预处理。
5. **查看输出。** 打开 `cpopvar-demo/app_data/sessions/<new_id>/results/`。

## 许可证

[MIT](LICENSE.md) © 2026 Liyun Nie。
