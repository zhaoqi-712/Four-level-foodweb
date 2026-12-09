# 99_run_all.R — one-click rerun of the whole workflow from the raw data.
#
# Usage (from the project root):
#   Rscript 02_scripts/99_run_all.R            # full run (about 4 h on a 24-core PC; Bayesian models take most of it)
#   FOODWEB_FAST=1 Rscript 02_scripts/99_run_all.R
#                                               # quick test run: far fewer bootstrap/permutation/null/MCMC iterations.
#                                               # Use it to check the pipeline end to end (for example on the synthetic
#                                               # test data); never report numbers from a fast run.
#
# The workflow has two layers.
#   1. Core analysis (always run): cleaning -> analysis units -> models -> diversity -> networks -> coupling ->
#      small-sample inference -> Bayesian models -> pre-specified differences -> time handling -> sensitivity ->
#      multiplicity -> descriptive tables -> within- vs between-field variation -> post hoc and descriptive extras ->
#      figures. Inputs: the four spreadsheets in 00_raw_data/. Outputs: 01_clean_data/, 03_results/, 04_figures/.
#   2. Manuscript layer (run only when its inputs exist): thesis reconciliation (needs 03_results/tables/S0_fact_table.csv,
#      the values reported in the original thesis), the evidence and number registries, supplementary tables and the
#      rendered manuscript (needs 05_manuscript/manuscript_source.md and the verified reference list). Missing inputs
#      are reported and the step is skipped, so the core layer runs on any data set with the same structure.
#
# Every script fixes its own random seed (SEED = 20261206 in 00_helpers.R). Each step writes its console output to
# 03_results/diagnostics/log_<script>.txt; the run stops at the first step that fails.
rs <- file.path(R.home("bin"), "Rscript")

core <- c("10_clean_data.R", "20_build_units.R", "30_models_binomial.R", "40_diversity.R", "41_networks.R",
          "50_coupling.R", "60_small_sample.R", "62_permutation.R", "61_bayes.R", "63_differences.R", "64_time.R",
          "66_method_consistency.R", "70_sensitivity.R", "90_multiplicity.R", "92_descriptive.R",
          "93_within_vs_between.R", "97_posthoc.R", "98_modularity.R", "100_figures.R")
# manuscript layer, in order: step and the input files it needs. 95_registry.R runs twice: before rendering (the
# manuscript resolves its {{N####}} numbers from the registry) and after (to record where each number is used).
MS <- "05_manuscript/manuscript_source.md"; FT <- "03_results/tables/S0_fact_table.csv"
RV <- "05_manuscript/references/references_verified.csv"
manuscript <- list(
  list(step = "80_reconcile_thesis.R",       needs = FT),
  list(step = "101_manuscript_numbers.R",    needs = MS),
  list(step = "96_stage3_evidence.R",        needs = MS),
  list(step = "95_registry.R",               needs = c(MS, FT)),
  list(step = "104_supplementary_tables.R",  needs = MS),
  list(step = "py:94b_format_references.py", needs = RV),
  list(step = "py:102_render_manuscript.py", needs = c(MS, RV)),
  list(step = "95_registry.R",               needs = c(MS, FT)),
  list(step = "103_manuscript_html.R",       needs = MS),
  list(step = "105_manuscript_pdf.R",        needs = MS))
# 94_verify_references.py (Crossref lookup, needs network) and 106_manuscript_docx.R (needs Microsoft Word) are run by hand.

if (Sys.getenv("FOODWEB_FAST") == "1") {
  cat("FAST TEST MODE: reduced iterations; results are not for reporting\n")
  Sys.setenv(NB = "20", BITER = "600", BWARM = "300", NBOOT_DIV = "20", NNULL = "20", NRARE = "20",
             NBOOT_NET = "20", NPERM = "99")
}
Sys.setenv(PYTHONIOENCODING = "utf-8"); py <- Sys.which("python")
dir.create("03_results/diagnostics", recursive = TRUE, showWarnings = FALSE)

run_step <- function(s) {
  t0 <- Sys.time(); cat(format(t0), "running", s, "\n")
  args <- if (s == "61_bayes.R") c("main", "sens", "smooth") else character(0)
  is_py <- startsWith(s, "py:"); f <- sub("^py:", "", s)
  log <- file.path("03_results/diagnostics", paste0("log_", sub("\\.(R|py)$", "", f), ".txt"))
  st <- if (is_py) system2(py, c("-I", file.path("02_scripts", f)), stdout = log, stderr = log) else
    system2(rs, c(file.path("02_scripts", f), args), stdout = log, stderr = log)
  cat("  exit", st, "in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
  if (!identical(st, 0L) && !identical(st, 0)) stop("step failed: ", s, " (see ", log, ")")
}

for (s in core) run_step(s)
for (m in manuscript) {
  missing <- m$needs[!file.exists(m$needs)]
  if (length(missing)) { cat("skipping", m$step, "- missing input:", paste(missing, collapse = ", "), "\n"); next }
  run_step(m$step)
}
# record the R version and the versions of every package the workflow uses
pk <- c("dplyr", "tidyr", "readxl", "glmmTMB", "emmeans", "DHARMa", "brms", "rstan", "posterior", "coda", "iNEXT",
        "bipartite", "vegan", "lme4", "lmerTest", "pbkrtest", "car", "mgcv", "ggplot2", "patchwork", "ragg", "svglite",
        "base64enc", "commonmark")
writeLines(c(capture.output(sessionInfo()), "", "Package versions:",
             sprintf("%-12s %s", pk, sapply(pk, function(x) tryCatch(as.character(packageVersion(x)), error = function(e) "not installed")))),
           "03_results/diagnostics/sessionInfo.txt")
cat("all steps finished\n")
