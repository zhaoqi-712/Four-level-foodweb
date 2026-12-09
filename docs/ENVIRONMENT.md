# Software environment

The results were produced on Windows 11 (x86_64) with R 4.4.1 and Python 3.13. Every run of `99_run_all.R` writes the
R session and package versions to `03_results/diagnostics/sessionInfo.txt`.

## R packages (versions used)

| Package | Version | Used for |
|---|---|---|
| dplyr | 1.1.4 | data handling |
| tidyr | 1.3.1 | data handling |
| readxl | 1.4.5 | reading the spreadsheets |
| glmmTMB | 1.1.14 | binomial and beta-binomial GLMMs |
| emmeans | 2.0.1 | configuration contrasts |
| DHARMa | 0.4.7 | simulation-based residual checks |
| brms | 2.23.0 | Bayesian multilevel models |
| rstan | 2.32.7 | Stan back end of brms |
| posterior | 1.7.0 | posterior summaries |
| coda | 0.19-4.1 | MCMC utilities |
| iNEXT | 3.0.2 | coverage-standardised Hill numbers |
| bipartite | 2.23 | network metrics, null models, modularity, web plots |
| vegan | 2.7-2 | PERMANOVA, betadisper |
| lme4 | 1.1-38 | linear mixed models |
| lmerTest | 3.1-3 | Kenward–Roger degrees of freedom |
| pbkrtest | 0.5.5 | Kenward–Roger |
| car | 3.1-3 | type-II Wald tests (thesis replication) |
| mgcv | 1.9-3 | smooth terms |
| ggplot2 | 4.0.1 | figures |
| patchwork | 1.3.2 | figure panels |
| ragg | 1.5.0 | TIFF output |
| svglite | 2.2.2 | SVG output |
| base64enc | 0.1-3 | manuscript HTML (manuscript layer) |
| commonmark | 2.0.0 | manuscript HTML (manuscript layer) |

Install with `Rscript install_packages.R` (current CRAN versions). To install the exact versions above, use
`remotes::install_version("<package>", "<version>")`.

brms needs a C++ toolchain for Stan: Rtools 4.4 on Windows, Xcode command-line tools on macOS, or `build-essential`
on Linux. Check with `brms::brm(y ~ 1, data = data.frame(y = rnorm(10)))`.

## Python

Python ≥ 3.10 with `pandas`, `numpy` and `openpyxl` (`pip install -r requirements.txt`). Python is used for the
test-data generator, the optional raw-data inventory and the manuscript layer (reference check, rendering).

## Optional tools (manuscript layer only)

- Microsoft Edge (headless PDF printing, `105_manuscript_pdf.R`).
- Microsoft Word on Windows (`106_manuscript_docx.R`).

## Parallel computing

- `60_small_sample.R` and `63_differences.R` refit bootstrap samples on `NCORES` worker processes (default: number
  of cores − 1, at most 20; set the environment variable `NCORES` to change it). The simulated data sets are drawn
  serially with the fixed seed first, so results do not depend on the number of workers.
- `61_bayes.R` fits up to 5 models at a time, each with 4 chains on 4 cores (about 20 cores in total). On a smaller
  machine it still runs, only more slowly.
- Diversity bootstraps and network null models run on a single core.
