# Workflow: every script

Scripts live in `02_scripts/` and are numbered in run order. Run every script from the repository root.
`99_run_all.R` runs the core layer in the order below and then the manuscript layer when its inputs exist.
Shared settings and functions are in `00_helpers.R` (random seed, paths, readers, the GLMM fallback ladder,
model-check writer), which every R analysis script sources.

Approximate run times are for the full settings on a 24-core Windows PC; `FOODWEB_FAST=1` reduces the iteration
counts given in brackets (environment variables `NB`, `BITER`/`BWARM`, `NBOOT_DIV`, `NNULL`, `NRARE`, `NBOOT_NET`, `NPERM`).

## Test data and inventory

| Script | Purpose | Inputs | Outputs |
|---|---|---|---|
| `00_make_test_data.py` | Writes synthetic spreadsheets with exactly the structure of the real ones (file, sheet and column names, codes, schedule); random values | — | `00_raw_data/*.xlsx` (refuses to overwrite without `--force`) |
| `01_stage0_inventory.py` | Optional audit of the raw files: SHA-256 checksums, variable dictionary, round–date–week map, sample sizes per strip × week and strip × period, inclusion-rule table | `00_raw_data/*.xlsx` | `03_results/tables/S0_*.csv` |

## Core analysis

| # | Script | Purpose and method | Main inputs | Main outputs | Time |
|---|---|---|---|---|---|
| 1 | `10_clean_data.R` | Reads the four spreadsheets; blank counts → 0; plot number corrected from the plot code; spelling fix; adds Week (from dates), Period, Config, Position, StripID, Sampling (plot / timed), Fate (primary / hyper emerged) and the web node of each mummy. Every change is logged | `00_raw_data/*.xlsx` | `01_clean_data/mummies_clean.csv`, `quadrats_clean.csv`, `cleaning_log.csv` | s |
| 2 | `20_build_units.R` | Builds the analysis units: strip × week counts y out of n for R1 (mummies / aphids + mummies), R2 (hyperparasitoids / reared), R3 (by host genus) and the nine R4 taxon shares; empty strip × week cells kept as n = 0 | clean data | `03_results/tables/U_strip_week_counts.csv` | s |
| 3 | `30_models_binomial.R` | Frequentist GLMMs for R1–R4: `Config × Period` + full random effects, fitted through the fallback ladder (binomial + OLRE → beta-binomial → simpler random effects); DHARMa checks; emmeans configuration contrasts per period as odds ratios and risk differences | units | `T_binomial_contrasts_wald.csv`, `diagnostics/model_checks_binomial.csv`, `models/*.rds`, DHARMa plots | min |
| 4 | `40_diversity.R` | Hill numbers q = 0, 1, 2 of parasitised aphids, primary parasitoids and hyperparasitoids per strip × period, coverage-standardised with iNEXT; strip-level LMMs of log Hill numbers (Kenward–Roger); field-level hierarchical bootstrap of ratios [2,000] | clean mummies | `T_diversity_strip_level.csv`, `T_diversity_inclusion.csv`, `T_diversity_lmm_KR.csv`, `T_diversity_field_level_bootstrap.csv` | < 1 h |
| 5 | `41_networks.R` | Quantitative networks per strip × period (four web types); weighted generality, vulnerability, linkage density, interaction diversity, H2′; rarefaction to the group minimum (≥ 8 interactions) [1,000]; Patefield and vaznull null models, z scores [1,000]; strip-level LMMs (KR); field-level hierarchical bootstrap [2,000]; metric-versus-n table | clean mummies | `T_network_strip_level.csv`, `T_network_lmm_KR.csv`, `T_network_field_level_bootstrap.csv`, `T_network_metric_vs_n.csv` | ~1.5 h |
| 6 | `50_coupling.R` | Coupling of the two crops' webs in weeks 8–14 (and by crop age): PERMANOVA `Crop × Config` with permutations restricted within positions [9,999] and betadisper; mean oat–cabbage dissimilarity within the intercrop vs between monocultures; shared-species table and classification; cross-crop taxon-share GLMMs | clean mummies | `T_coupling_permanova.csv`, `T_coupling_between_crop_distance.csv`, `T_coupling_shared_species.csv`, `T_coupling_crosscrop_glmm.csv` | min |
| 7 | `60_small_sample.R` | Parametric bootstrap of every R1–R4 model: simulate from the fitted model and refit [1,000]; percentile intervals of the configuration contrasts and a bootstrap likelihood-ratio test of configuration | units, models | `T_param_bootstrap.csv` | < 1 h |
| 8 | `62_permutation.R` | Exact permutation tests of strip-level configuration differences within periods (empirical logits for rates; log metrics for diversity and networks): sign-flip of 4 position pairs (16) and relabelling of 8 strips (70) | units, strip-level diversity and network tables | `T_permutation_tests.csv` | s |
| 9 | `61_bayes.R` | brms versions of every binomial model with the same structure; main priors and four alternative prior sets; joint models for F1, F3, F4, F5; smooth-in-week models; automatic refit with `adapt_delta = 0.999` where divergent transitions occur [4 chains × 4,000 iterations] | units, clean mummies | `T_bayes_contrasts_main.csv`, `T_bayes_contrasts_sensitivity.csv`, `T_bayes_F1.csv`, `T_bayes_smooth_week.csv`, `diagnostics/model_checks_bayes_*.csv` | 2–3 h |
| 10 | `63_differences.R` | Pre-specified differences F1–F5 (frequentist): differences of log odds ratios from joint models or under independence, with bootstrap CI for F5 [1,000] | units, contrasts | `T_differences_F.csv` | min |
| 11 | `64_time.R` | Week as a continuous covariate (`Config × poly(Week, 2)`), window-averaged contrasts per period; residual temporal autocorrelation per strip (DHARMa) and AR(1) comparison by AIC | units | `T_time_polyweek.csv`, `diagnostics/temporal_autocorrelation.csv` | min |
| 12 | `66_method_consistency.R` | For every R1–R4 contrast, the four inference methods side by side (direction, whether the interval excludes the null) and a consistency class; posterior ORs under the five prior sets | Wald, bootstrap, permutation, Bayesian tables | `T_method_consistency.csv`, `T_bayes_prior_sensitivity_*.csv` | s |
| 13 | `70_sensitivity.R` | Sensitivity analyses S1–S6 (refits) plus S9 collected from scripts 61 and 64; robustness summary per observation (direction stable? interval excludes 0 in how many scenarios?) | units, clean data, strip-level tables | `T_sensitivity_binomial.csv`, `T_sensitivity_lmm.csv`, `T_robustness_summary.csv` | < 1 h |
| 14 | `90_multiplicity.R` | Collects every test into families A–F; Holm (main) and Benjamini–Hochberg adjustment within families | result tables | `T_multiplicity.csv` | s |
| 15 | `92_descriptive.R` | Raw totals for the text: pooled proportions per crop × configuration × period and calendar window; record and species counts; aphid composition; counts per taxon; design facts from the plot data | units, clean data | `T_descriptive_*.csv` | s |
| 16 | `93_within_vs_between.R` | Compares each between-field difference with the spread of strips within fields: standardised difference d, overlap of strip ranges, and (for rates) the model-estimated within-field SD | strip-level tables, models | `T_strip_period_values.csv`, `T_within_vs_between_field.csv`, `T_within_vs_between_summary.csv` | s |
| 17 | `97_posthoc.R` | POST HOC: change in the oat primary-parasitism contrast from P1 to P2 (Wald and Bayesian) | models | `T_posthoc_oat_period_change.csv` | s |
| 18 | `98_modularity.R` | DESCRIPTIVE: modularity (DIRTLPAwb+) of the web formed by pooling both crops per configuration, against 100 Patefield null webs; share of link weight crossing between crops | clean mummies | `T_modularity_descriptive.csv` | min |
| 19 | `100_figures.R` | Main Figs. 1–4 and Supplementary Figs. 1–5 from the result tables; each saved as PDF and SVG (vector) and 600 dpi TIFF, with the plotted data as `<figure>_source.csv` | result tables, clean data | `04_figures/main/`, `04_figures/supplement/figures/` | min |

## Manuscript layer (optional)

These steps need files that belong to the manuscript and are not in this repository yet. `99_run_all.R` skips them,
with a message, when their inputs are missing.

| Script | Purpose | Needs |
|---|---|---|
| `80_reconcile_thesis.R` | Refits the original thesis model structure (S8) and lines up thesis values, S8 values and new estimates claim by claim | `03_results/tables/S0_fact_table.csv` (values reported in the thesis) |
| `94_verify_references.py` | Checks every candidate reference against the Crossref API (first author, year, title overlap); run by hand, needs internet | `05_manuscript/references/candidates.tsv` |
| `94b_format_references.py` | Formats verified references in Nature style | `references_verified.csv` |
| `95_registry.R` | Results registry (one row per result table) and number registry (every reportable number, formatted by the rounding rules, with source table and cell) | all result tables |
| `96_stage3_evidence.R`, `101_manuscript_numbers.R` | Tables of every number quoted in the text, with source rows | result tables |
| `102_render_manuscript.py` | Replaces number placeholders and citation keys in the manuscript source; checks word counts and unresolved keys | `05_manuscript/manuscript_source.md` |
| `103_manuscript_html.R`, `105_manuscript_pdf.R`, `106_manuscript_docx.R` (+ `106_docx_word.ps1`) | Self-contained HTML, PDF with figures in the text (headless Edge), Word file with line numbers (Microsoft Word, Windows only) | rendered manuscript |
| `104_supplementary_tables.R` | Supplementary Tables 1 (taxon-share definitions) and 2 (all tests by family) | `T_multiplicity.csv` |

## Result tables (`03_results/tables/`)

| Table | Content |
|---|---|
| `U_strip_week_counts.csv` | Analysis units: strip × week y/n for every binomial response |
| `T_binomial_contrasts_wald.csv` | R1–R4 configuration contrasts per period (OR, RD, Wald CI) |
| `T_param_bootstrap.csv` | Parametric-bootstrap intervals and LRT |
| `T_permutation_tests.csv` | Exact sign-flip and relabelling tests |
| `T_bayes_contrasts_main.csv`, `T_bayes_contrasts_sensitivity.csv` | Bayesian contrasts, main and alternative priors |
| `T_bayes_F1.csv`, `T_bayes_smooth_week.csv` | Bayesian F1 difference; smooth-in-week contrasts |
| `T_method_consistency.csv` | Four methods side by side |
| `T_bayes_prior_sensitivity_R1_R4.csv`, `T_bayes_prior_sensitivity_other.csv` | Posterior OR under five prior sets |
| `T_differences_F.csv` | F1–F5 |
| `T_time_polyweek.csv` | Week as continuous covariate |
| `T_diversity_*.csv` | Strip-level Hill numbers, inclusion, LMM contrasts, field-level bootstrap |
| `T_network_*.csv` | Strip-level metrics, LMM contrasts, field-level bootstrap, metric vs n |
| `T_coupling_*.csv` | PERMANOVA, between-crop distances, shared species, cross-crop shares |
| `T_sensitivity_*.csv`, `T_robustness_summary.csv` | Sensitivity analyses and robustness verdicts |
| `T_multiplicity.csv` | All tests with raw, Holm and BH P |
| `T_descriptive_*.csv` | Raw proportions and counts |
| `T_within_vs_between_*.csv`, `T_strip_period_values.csv` | Within- vs between-field variation |
| `T_posthoc_oat_period_change.csv` | Post hoc contrast |
| `T_modularity_descriptive.csv` | Modularity of pooled webs |

Model checks (`03_results/diagnostics/`): `model_checks_binomial.csv`, `model_checks_coupling.csv`,
`model_checks_differences.csv`, `model_checks_bayes_main.csv`, `model_checks_bayes_sensitivity.csv`,
`temporal_autocorrelation.csv`, DHARMa residual plots (`*_DHARMa.png`), step logs and `sessionInfo.txt`.
