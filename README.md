# Four-level food webs in strip-intercropped and monoculture oat and cabbage

Reproducible analysis code for a field study of **aphid – primary parasitoid – hyperparasitoid food webs** (four trophic
levels: crop, aphid, primary parasitoid, hyperparasitoid) in an organic **oat–white cabbage strip intercrop** and in
adjacent oat and cabbage monocultures (Wageningen, the Netherlands, 2024).

The repository contains the complete workflow, from the field and rearing spreadsheets to every result table, figure
and number reported in the accompanying manuscript. It ships with **synthetic test data** of exactly the same
structure as the real data, so that the whole pipeline can be run and checked before the real data are released.

> **Status.** Manuscript in preparation. The real data will be added to `00_raw_data/` (same file names) when the
> paper is published; until then every number produced by this repository is computed from random test data and
> means nothing biologically.

---

## Contents

1. [Study system and design](#1-study-system-and-design)
2. [Questions and analysis principles](#2-questions-and-analysis-principles)
3. [Repository layout](#3-repository-layout)
4. [Quick start](#4-quick-start)
5. [Workflow](#5-workflow)
6. [Reproducibility](#6-reproducibility)
7. [Using the real data](#7-using-the-real-data)
8. [Documentation](#8-documentation)
9. [Licence and citation](#9-licence-and-citation)

---

## 1. Study system and design

| | |
|---|---|
| Site | Organic experimental fields, Wageningen University & Research, the Netherlands; no pesticides |
| Season | 2024; oat sown 13 May (week 1), white cabbage planted 13 June (week 5) |
| Fields | Three adjacent 50 × 50 m fields, west to east: **A** cabbage monoculture, **B** oat–cabbage strip intercrop (alternating 3 m strips), **C** oat monoculture |
| Sampling units | Four strips per crop and field at matching north–south positions (16 strips); oat sampled in weeks 3–14, cabbage in weeks 8–17 |
| Plot data | Each week, six plots per strip (the first plant found carrying aphids; oat: that plant and its three neighbours); live aphids per species and mummies counted |
| Rearing data | Plot mummies plus mummies from timed searches reared individually; outcome = primary parasitoid or hyperparasitoid species |
| Size | 1,056 plots; 1,230 reared mummies (481 oat, 749 cabbage) |

**Design limitation.** Each cropping configuration is represented by a single field, so *configuration is completely
confounded with field* (and with west–east position). Every comparison in this repository is therefore a comparison
between two fields, not an estimate of an intercropping effect. The analysis is built around this fact (Section 2).

Main response variables:

| ID | Response | Data |
|---|---|---|
| R1 | Primary parasitism: mummies / (live aphids + mummies) | plot counts |
| R2 | Hyperparasitism: hyperparasitoids / (hyperparasitoids + emerged primary parasitoids) | reared mummies |
| R3 | Oat hyperparasitism by primary-parasitoid host genus (*Aphidius*, *Ephedrus*) | reared mummies |
| R4 | Nine pre-specified taxon shares (e.g. *Diaeretiella rapae* among cabbage primary parasitoids) | reared mummies |
| R5 | Coverage-standardised Hill numbers (q = 0, 1, 2) of aphids, primary parasitoids, hyperparasitoids | reared mummies |
| R6 | Quantitative network metrics (generality, vulnerability, linkage density, interaction diversity, H2′) | reared mummies |
| R7 | Composition and coupling of the two crops' webs (PERMANOVA, shared species, cross-crop shares, modularity) | reared mummies |

## 2. Questions and analysis principles

1. How far do the oat and cabbage food webs share species, and are they more similar in the intercropped field?
2. How large are the differences in primary parasitism and hyperparasitism between the intercropped and monoculture
   fields, relative to the variation among strips within a field?
3. Do differences in hyperparasitism match differences in primary parasitism, within and between crops?

Principles fixed in the analysis plan before any model was fitted ([docs/ANALYSIS_PLAN.md](docs/ANALYSIS_PLAN.md)):

- **Effect sizes first.** Odds ratios (intercropped / monoculture), ratios or differences with 95% intervals; P values are supplementary.
- **Honest units.** Strip × week counts are the units; random effects for position, strip, week, week × configuration
  (the field-specific deviation in each week) and an observation-level effect for overdispersion.
- **Four inference methods for every contrast.** Wald; parametric bootstrap; exact permutation (sign-flip and
  relabelling of the four strips per field); Bayesian multilevel models with prior sensitivity. A result is stated in
  the text only if the methods agree.
- **Differences are estimated, not inferred from significance.** Five pre-specified differences (F1–F5) are estimated
  directly on the log-odds scale.
- **Sample-size dependence is removed** from diversity (coverage standardisation) and network metrics (rarefaction and null models).
- **Within- vs between-field yardstick.** Every between-field difference is compared with the spread of strips within fields.
- **Multiplicity.** Six families of tests, Holm adjustment within families (Benjamini–Hochberg as a supplement).
- **Nine sensitivity analyses** (S1–S9) for every main contrast, summarised in a robustness table.
- **Every reported number is generated by code** and listed in a number registry with its source table and cell.

## 3. Repository layout

```
Four-level-foodweb/
├── 00_raw_data/            Input spreadsheets (currently SYNTHETIC test data; see 00_raw_data/README.md)
├── 02_scripts/             All analysis code, numbered in run order (see docs/WORKFLOW.md)
├── docs/
│   ├── ANALYSIS_PLAN.md    Pre-registered analysis plan (v1.0) and documented deviations
│   ├── WORKFLOW.md         Every script: purpose, method, inputs, outputs, run time
│   ├── DATA.md             Columns of the raw and cleaned data; conventions
│   └── ENVIRONMENT.md      Software versions and installation
├── install_packages.R      Installs the R packages used by the workflow
├── requirements.txt        Python packages
├── LICENSE
└── README.md
```

Folders created when the workflow runs (not tracked by git):

```
01_clean_data/      cleaned tables (mummies_clean.csv, quadrats_clean.csv, cleaning_log.csv)
03_results/
    tables/         every result table (CSV)
    models/         fitted models (.rds; large)
    diagnostics/    model checks, DHARMa residual plots, run logs, sessionInfo.txt
04_figures/         main and supplementary figures (PDF, SVG, 600 dpi TIFF) with the source data of each figure
```

## 4. Quick start

Requirements: R ≥ 4.4 with a working C++ toolchain for Stan (Rtools on Windows), Python ≥ 3.10.

```bash
git clone https://github.com/zhaoqi-712/Four-level-foodweb.git
cd Four-level-foodweb
Rscript install_packages.R              # once
pip install -r requirements.txt         # once (only needed to regenerate the test data or render the manuscript)

# quick end-to-end check on the synthetic data (reduced iterations; roughly 30-60 min, mostly Stan compilation)
FOODWEB_FAST=1 Rscript 02_scripts/99_run_all.R

# full run with the settings used for the paper (about 4 h on a 24-core PC)
Rscript 02_scripts/99_run_all.R
```

On Windows PowerShell set the variable first: `$env:FOODWEB_FAST = "1"; Rscript 02_scripts/99_run_all.R`.
All scripts must be run from the repository root. Each step writes its log to `03_results/diagnostics/log_<script>.txt`.

To regenerate the synthetic test data: `python 02_scripts/00_make_test_data.py --force`.

## 5. Workflow

```mermaid
flowchart TD
    raw["00_raw_data/<br/>4 spreadsheets"] --> clean["10 clean data<br/>01_clean_data/"]
    clean --> units["20 strip × week units"]
    units --> glmm["30 binomial GLMMs<br/>(R1–R4)"]
    clean --> div["40 diversity<br/>(iNEXT, Hill numbers)"]
    clean --> net["41 networks<br/>(rarefaction, null models)"]
    clean --> coup["50 coupling<br/>(PERMANOVA, shared species)"]
    glmm --> pb["60 parametric bootstrap"]
    units --> perm["62 exact permutation"]
    div --> perm
    net --> perm
    units --> bayes["61 Bayesian models<br/>+ prior sensitivity"]
    glmm --> diff["63 differences F1–F5"]
    units --> time["64 time as covariate,<br/>autocorrelation"]
    pb --> cons["66 four-method consistency"]
    perm --> cons
    bayes --> cons
    glmm --> sens["70 sensitivity S1–S9<br/>robustness summary"]
    div --> sens
    net --> sens
    glmm --> mult["90 multiplicity (Holm, BH)"]
    diff --> mult
    coup --> mult
    clean --> desc["92 descriptive tables"]
    glmm --> wb["93 within- vs between-field"]
    bayes --> post["97 post hoc contrast"]
    clean --> mod["98 modularity (descriptive)"]
    cons --> fig["100 figures"]
    wb --> fig
    mod --> fig
    fig -.-> ms["manuscript layer (optional):<br/>80, 94–96, 101–106"]
```

| Stage | Scripts | What happens |
|---|---|---|
| Test data | `00_make_test_data.py` | Writes synthetic spreadsheets with the real structure |
| Inventory | `01_stage0_inventory.py` | Optional: sample sizes, checksums and data checks of the raw files |
| Cleaning | `10_clean_data.R` | Raw spreadsheets → tidy tables; every change logged |
| Units | `20_build_units.R` | Strip × week counts (y successes out of n) for every binomial response |
| Models | `30`, `40`, `41`, `50` | Rates and shares (GLMM), diversity, networks, coupling of the two crops |
| Inference | `60`, `61`, `62`, `66` | Bootstrap, Bayesian, permutation; four-method comparison |
| Differences and time | `63`, `64`, `97` | F1–F5, week as a continuous covariate, autocorrelation, post hoc contrast |
| Robustness | `70`, `90`, `93` | Sensitivity analyses, multiplicity, within- vs between-field variation |
| Description | `92`, `98`, `100` | Descriptive tables, modularity, figures |
| Manuscript (optional) | `80`, `94`–`96`, `101`–`106` | Thesis reconciliation, references, number registry, manuscript rendering |
| Driver | `99_run_all.R` | Runs everything in order; skips manuscript steps whose inputs are absent |

Details for every script: [docs/WORKFLOW.md](docs/WORKFLOW.md).

## 6. Reproducibility

- **One command** (`99_run_all.R`) regenerates all results from the four spreadsheets; it stops at the first failing step.
- **Fixed random seed** `20261206` in every script (`SEED` in `02_scripts/00_helpers.R`; bootstrap, permutation, null
  models, MCMC).
- **Recorded software**: R 4.4.1 and package versions in [docs/ENVIRONMENT.md](docs/ENVIRONMENT.md); every run writes
  `03_results/diagnostics/sessionInfo.txt`.
- **Logged data cleaning**: every change from raw to clean values is written to `01_clean_data/cleaning_log.csv`.
- **Raw data are read-only**: no script writes to `00_raw_data/` (except the test-data generator, which refuses to overwrite files without `--force`).
- **Model checks**: convergence, DHARMa residual tests (dispersion, uniformity), Bayesian R̂, effective sample size and
  divergent transitions are written to `03_results/diagnostics/`. A pre-registered fallback ladder (binomial + OLRE →
  beta-binomial → simpler random effects → Bayesian only) is applied automatically and recorded per model.
- **Number provenance** (manuscript layer): every number in the text is a placeholder resolved from
  `06_registry/number_registry.csv`, which records its source table, row and column.
- **Fast mode** (`FOODWEB_FAST=1`) only lowers iteration counts (bootstrap, permutations, null models, MCMC) so the
  pipeline can be tested quickly; the iteration counts used for the paper are the defaults.

Bayesian models are fitted with Stan through brms and need a C++ compiler; MCMC results are reproducible for a given
seed, platform and compiler, and may differ in the last digits across platforms.

## 7. Using the real data

1. Put the four real spreadsheets into `00_raw_data/`, replacing the synthetic files. The file names, sheet names and
   column names must be exactly those listed in [docs/DATA.md](docs/DATA.md).
2. Delete any outputs from earlier test runs (`01_clean_data/`, `03_results/`, `04_figures/`).
3. Run `Rscript 02_scripts/99_run_all.R` (without `FOODWEB_FAST`).

The cleaning step applies only general rules (blank counts = 0; plant number taken from the plot code when the two
disagree; a known misspelling of *Alloxysta*), so it works unchanged on the real data and on the test data.

## 8. Documentation

| File | Content |
|---|---|
| [docs/ANALYSIS_PLAN.md](docs/ANALYSIS_PLAN.md) | Analysis plan v1.0 (frozen before model fitting) and every deviation from it |
| [docs/WORKFLOW.md](docs/WORKFLOW.md) | Script-by-script description: purpose, method, inputs, outputs |
| [docs/DATA.md](docs/DATA.md) | Data dictionary of raw and cleaned data; time periods and other conventions |
| [docs/ENVIRONMENT.md](docs/ENVIRONMENT.md) | R and Python versions, packages, installation notes |
| [00_raw_data/README.md](00_raw_data/README.md) | Status of the input data (synthetic) |

## 9. Licence and citation

Code: MIT licence (see [LICENSE](LICENSE)). The licence of the real data will be stated when they are released.

If you use this code, please cite the repository; a citation for the paper will be added on publication.
