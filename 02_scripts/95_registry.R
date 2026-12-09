# 95_registry.R — fill 06_registry/results_registry.csv (one row per result table / model-check file) and
# 06_registry/number_registry.csv (one row per reportable number, formatted by the pre-registered rounding rules).
# Number IDs are deterministic given the result tables (same order every run).
#
# Inputs : all result tables; 05_manuscript/number_usage.csv if present
# Outputs: 06_registry/results_registry.csv, number_registry.csv
# Run    : Rscript 02_scripts/95_registry.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
fmtP <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmtE <- function(x) ifelse(is.na(x), "NA", formatC(signif(x, 2), digits = 2, format = "fg", flag = "#") |> sub(pattern = "\\.$", replacement = ""))
fmtPct <- function(x) ifelse(is.na(x), "NA", sprintf("%.1f%%", 100 * x))

res <- tribble(~result_id, ~file, ~description, ~script, ~method_note, ~main_or_supp,
  "T001", "T_binomial_contrasts_wald.csv", "R1–R4 Config contrasts (OR, RD) per period, Wald", "30_models_binomial.R", "glmmTMB binomial+OLRE / beta-binomial ladder; emmeans", "main",
  "T002", "T_param_bootstrap.csv", "R1–R4 parametric-bootstrap percentile CI and bootstrap LRT", "60_small_sample.R", "1000 simulate-refit replicates", "supp",
  "T003", "T_permutation_tests.csv", "Exact sign-flip (16) and relabelling (70) tests on strip-level summaries", "62_permutation.R", "empirical logit / log qD / network metrics", "supp",
  "T004", "T_bayes_contrasts_main.csv", "Bayesian Config contrasts (posterior median, 95% CrI, P(<0)), main priors", "61_bayes.R", "brms binomial+OLRE, 4x4000 iter", "main",
  "T005", "T_bayes_contrasts_sensitivity.csv", "Bayesian contrasts under alternative priors", "61_bayes.R", "N(0,0.5), N(0,5), t3, Exp(1) SD", "supp",
  "T006", "T_bayes_smooth_week.csv", "Smooth-in-week Bayesian models, window-averaged Config contrast (S9)", "61_bayes.R", "s(Week, by=Config, k=4)", "supp",
  "T007", "T_bayes_F1.csv", "F1 joint posterior difference (oat P2 primary vs hyper log-OR)", "61_bayes.R", "independent posteriors", "supp",
  "T008", "T_diversity_lmm_KR.csv", "Hill numbers q0–q2 strip-level log ratios (KR)", "40_diversity.R", "iNEXT coverage standardisation", "main",
  "T009", "T_diversity_field_level_bootstrap.csv", "Field-level Hill numbers, hierarchical bootstrap ratio CI", "40_diversity.R", "2000 replicates", "supp",
  "T010", "T_diversity_strip_level.csv", "Strip-level coverage-standardised Hill numbers", "40_diversity.R", "", "supp",
  "T011", "T_diversity_inclusion.csv", "Strip inclusion for diversity (coverage)", "40_diversity.R", "", "supp",
  "T012", "T_network_lmm_KR.csv", "Network metrics: rarefied log ratios and null-model z differences (KR)", "41_networks.R", "r2dtable, vaznull 1000; rarefaction 1000", "main",
  "T013", "T_network_field_level_bootstrap.csv", "Field-level network metrics, hierarchical bootstrap", "41_networks.R", "2000 replicates", "supp",
  "T014", "T_network_strip_level.csv", "Strip-level raw / rarefied / z network metrics", "41_networks.R", "", "supp",
  "T015", "T_network_metric_vs_n.csv", "Raw network metric vs sample size per strip", "41_networks.R", "", "supp",
  "T016", "T_coupling_permanova.csv", "PERMANOVA Crop x Config, betadisper", "50_coupling.R", "9999 perms, strata Position", "main",
  "T017", "T_coupling_between_crop_distance.csv", "Mean oat–cabbage distance within Inter vs between Mono fields", "50_coupling.R", "", "supp",
  "T018", "T_coupling_shared_species.csv", "Shared-species table and classification", "50_coupling.R", "occasional / intermediate / substantive", "main",
  "T019", "T_coupling_crosscrop_glmm.csv", "Cross-crop taxon share GLMM", "50_coupling.R", "main crop >=80% of records", "main",
  "T020", "T_differences_F.csv", "Pre-specified differences F1–F5 (frequentist)", "63_differences.R", "Wald; F5 parametric bootstrap", "main",
  "T021", "T_time_polyweek.csv", "Week as continuous covariate (poly 2), window-averaged contrasts", "64_time.R", "", "supp",
  "T022", "T_sensitivity_binomial.csv", "Sensitivity S1, S3–S6 for binomial models", "70_sensitivity.R", "", "supp",
  "T023", "T_sensitivity_lmm.csv", "Sensitivity S1–S3 for diversity and network LMMs", "70_sensitivity.R", "", "supp",
  "T024", "T_robustness_summary.csv", "Robustness summary across main + S1–S9", "70_sensitivity.R", "", "main",
  "T025", "T_multiplicity.csv", "Holm and BH adjustment within families A–F", "90_multiplicity.R", "", "supp",
  "T026", "T_S8_original_structure.csv", "S8: original model structure replication (chi2)", "80_reconcile_thesis.R", "glmer/lmer (1|Strip), Anova type II", "supp",
  "T027", "T_reconciliation_thesis_vs_reanalysis.csv", "Thesis vs S8 vs new analysis, claim by claim", "80_reconcile_thesis.R", "", "supp",
  "T028", "U_strip_week_counts.csv", "Analysis units: strip x week y/n per response", "20_build_units.R", "", "supp",
  "T029", "T_method_consistency.csv", "Four inference methods side by side for R1–R4 contrasts", "66_method_consistency.R", "Wald / parametric bootstrap / permutation / Bayesian", "main",
  "T030", "T_bayes_prior_sensitivity_R1_R4.csv", "Posterior OR under five prior sets, R1–R4", "66_method_consistency.R", "", "supp",
  "T031", "T_bayes_prior_sensitivity_other.csv", "Posterior OR under five prior sets, F/E models and interactions", "66_method_consistency.R", "", "supp",
  "T032", "T_descriptive_rates.csv", "Pooled raw proportions per crop x configuration x period and calendar windows", "92_descriptive.R", "sum of y and n over strips and weeks", "main",
  "T033", "T_descriptive_records.csv", "Record and species counts per crop x configuration x period", "92_descriptive.R", "", "main",
  "T034", "T_descriptive_aphids.csv", "Aphid species composition of reared mummies per crop", "92_descriptive.R", "", "main",
  "T035", "T_descriptive_taxa.csv", "Primary parasitoid and hyperparasitoid counts per species and genus per crop", "92_descriptive.R", "absences explicit", "main",
  "T036", "T_descriptive_design.csv", "Design facts from the plot data (plots, strips, weeks, plots without aphids)", "92_descriptive.R", "", "supp",
  "T037", "T_within_vs_between_field.csv", "Between-field difference vs variation among strips within fields, per contrast", "93_within_vs_between.R", "strip-level standardised difference, range overlap; model-based SD for R1/R2", "main",
  "T038", "T_within_vs_between_summary.csv", "Counts of contrasts smaller than within-field variation, by family", "93_within_vs_between.R", "", "main",
  "T039", "T_strip_period_values.csv", "Strip-level values per period on the analysis scale (figure source data)", "93_within_vs_between.R", "", "supp",
  "T040", "T_stage3_evidence.csv", "Every number quoted in the stage 3 narrative, with source table and row", "96_stage3_evidence.R", "", "supp",
  "T041", "T_posthoc_oat_period_change.csv", "POST HOC: oat primary parasitism, change in Inter-Mono log-OR from P1 to P2", "97_posthoc.R", "Wald + Bayesian interaction contrast; not in plan v1.0", "supp",
  "T042", "T_modularity_descriptive.csv", "DESCRIPTIVE: modularity Q (DIRTLPAwb+) of pooled two-crop webs per configuration vs 100 Patefield nulls; cross-crop link weight", "98_modularity.R", "one web per configuration; no between-configuration inference", "supp",
  "T043", "T_manuscript_numbers.csv", "Numbers quoted in the manuscript that are not in T040 (time models, prior ranges, diagnostics, multiplicity counts, shared species)", "101_manuscript_numbers.R", "", "main",
  "D001", "../diagnostics/model_checks_binomial.csv", "Model checks R1–R4", "30_models_binomial.R", "DHARMa", "supp",
  "D002", "../diagnostics/model_checks_bayes_main.csv", "Bayesian convergence (Rhat, ESS, divergences)", "61_bayes.R", "", "supp",
  "D003", "../diagnostics/temporal_autocorrelation.csv", "Temporal autocorrelation and ar1 comparison", "64_time.R", "", "supp")
res <- res |> mutate(path = P("03_results/tables", file), exists = file.exists(path),
  n = sapply(path, function(f) if (file.exists(f)) nrow(read.csv(f)) else NA),
  source_data = "01_clean_data/mummies_clean.csv; quadrats_clean.csv", software = paste("R", getRversion()), random_seed = SEED,
  output_file = sub(paste0(ROOT, "/"), "", path), manuscript_location = "", claim_supported = "",
  status = ifelse(exists, "generated", "[CHECK: file missing]"), verified_by_recompute = ifelse(exists, "99_run_all.R", ""))
# claim_supported: the stage 3 claims (06_registry/claims_stage3.csv) that cite each result
cl_file <- P("06_registry/claims_stage3.csv")
if (file.exists(cl_file)) {
  CL <- read.csv(cl_file, stringsAsFactors = FALSE)
  res$claim_supported <- sapply(res$result_id, function(r) paste(CL$claim_id[sapply(strsplit(CL$result_ids, ";"), function(v) r %in% v)], collapse = ";"))
}
write.csv(res |> select(result_id, description, source_data, script, output_file, n, method_note, software, random_seed, main_or_supp,
                        manuscript_location, claim_supported, status, verified_by_recompute), P("06_registry/results_registry.csv"), row.names = FALSE)

## numbers ----------------------------------------------------------------------------------------
N <- list()
addN <- function(rid, file, key, cols) {
  f <- P("03_results/tables", file); if (!file.exists(f)) return()
  d <- read.csv(f, stringsAsFactors = FALSE); k <- do.call(paste, c(d[key], sep = "|"))
  for (cn in names(cols)) if (cn %in% names(d)) N[[length(N) + 1]] <<- data.frame(source_result_id = rid,
    source_cell = paste0(file, "!", k, "!", cn), value_raw = d[[cn]],
    value_display = switch(cols[[cn]], P = fmtP(d[[cn]]), E = fmtE(d[[cn]]), pct = fmtPct(d[[cn]]), int = as.character(d[[cn]])))
}
addN("T001", "T_binomial_contrasts_wald.csv", c("model_id", "response", "Period"), c(OR = "E", OR_lo = "E", OR_hi = "E", P_wald = "P", RD = "E", RD_lo = "E", RD_hi = "E", p_Mono = "pct", p_Inter = "pct"))
addN("T002", "T_param_bootstrap.csv", c("model_id", "Period"), c(OR_pb_lo = "E", OR_pb_hi = "E", P_pbLRT_overall_Config = "P"))
addN("T003", "T_permutation_tests.csv", c("model_id", "Period"), c(P_signflip = "P", P_relabel = "P"))
addN("T004", "T_bayes_contrasts_main.csv", c("model_id", "term"), c(OR = "E", OR_lo = "E", OR_hi = "E", P_lt0 = "E", RD = "E", RD_lo = "E", RD_hi = "E"))
addN("T008", "T_diversity_lmm_KR.csv", c("model_id", "Period"), c(ratio = "E", ratio_lo = "E", ratio_hi = "E", P_KR = "P"))
addN("T009", "T_diversity_field_level_bootstrap.csv", c("gid", "Period", "q"), c(qD_Mono = "E", qD_Inter = "E", ratio = "E", ratio_lo = "E", ratio_hi = "E"))
addN("T012", "T_network_lmm_KR.csv", c("model_id", "Period"), c(estimate = "E", lo = "E", hi = "E", P_KR = "P"))
addN("T013", "T_network_field_level_bootstrap.csv", c("wid", "Period", "metric"), c(rar_Mono = "E", rar_Inter = "E", ratio = "E", ratio_lo = "E", ratio_hi = "E"))
addN("T016", "T_coupling_permanova.csv", c("window", "level", "distance", "term"), c(R2 = "E", F = "E", P_perm = "P"))
addN("T018", "T_coupling_shared_species.csv", c("window", "level", "taxon"), c(n_oat = "int", n_cab = "int", share_nonmain = "pct"))
addN("T019", "T_coupling_crosscrop_glmm.csv", c("model_id", "Crop"), c(OR = "E", OR_lo = "E", OR_hi = "E", P_wald = "P"))
addN("T020", "T_differences_F.csv", c("id"), c(estimate = "E", lo = "E", hi = "E", P = "P", pb_lo = "E", pb_hi = "E"))
addN("T025", "T_multiplicity.csv", c("family", "model_id", "test", "Period"), c(P_holm = "P", P_BH = "P"))
addN("T000", "S0_overview_numbers.csv", names(read.csv(P("03_results/tables/S0_overview_numbers.csv")))[1], setNames("int", names(read.csv(P("03_results/tables/S0_overview_numbers.csv")))[2]))
# stage 3 additions (appended after the stage 2 numbers so that earlier number IDs stay unchanged)
addN("T032", "T_descriptive_rates.csv", c("response", "Crop", "Config", "Period"), c(y = "int", n = "int", prop = "pct"))
addN("T037", "T_within_vs_between_field.csv", c("model_id", "Period"), c(diff = "E", sd_within = "E", d_std = "E", sd_within_model = "E"))
addN("T038", "T_within_vs_between_summary.csv", c("family"), c(n_contrasts = "int", n_abs_d_lt1 = "int", n_ranges_overlap = "int"))
ev_file <- P("03_results/tables/T_stage3_evidence.csv")
if (file.exists(ev_file)) {
  EVd <- read.csv(ev_file, stringsAsFactors = FALSE, encoding = "UTF-8")
  N[[length(N) + 1]] <- data.frame(source_result_id = "T040", source_cell = paste0("T_stage3_evidence.csv!", EVd$evidence_id, "!display"),
                                   value_raw = EVd$estimate, value_display = EVd$display)
}
addN("T042", "T_modularity_descriptive.csv", c("Config", "level", "window"), c(n_records = "int", n_modules = "int", Q = "E", Q_null_mean = "E", z = "E", cross_crop_weight = "pct"))
MN <- read.csv(P("03_results/tables/T_manuscript_numbers.csv"), stringsAsFactors = FALSE, encoding = "UTF-8")
N[[length(N) + 1]] <- data.frame(source_result_id = "T043", source_cell = paste0("T_manuscript_numbers.csv!", MN$number_key, "!display"),
                                 value_raw = MN$estimate, value_display = MN$display)
X <- bind_rows(N) |> mutate(number_id = sprintf("N%04d", row_number()), manuscript_location = "", other_locations = "",
                            status = ifelse(value_display == "NA" | grepl("not estimable", value_display) | (is.na(value_raw) & !source_result_id %in% c("T040", "T043")), "[CHECK: not estimable / missing]", "generated"))
uf <- P("05_manuscript/number_usage.csv")   # written by 102_render_manuscript.py
if (file.exists(uf)) {
  U <- read.csv(uf, stringsAsFactors = FALSE, encoding = "UTF-8") |> group_by(number_id) |>
    summarise(loc = section[1], other = paste(unique(section[-1]), collapse = "; "), .groups = "drop")
  X <- X |> left_join(U, by = "number_id") |> mutate(manuscript_location = ifelse(is.na(loc), "", loc), other_locations = ifelse(is.na(other), "", other)) |> select(-loc, -other)
}
X <- X |> select(number_id, value_raw, value_display, source_result_id, source_cell, manuscript_location, other_locations, status)
write.csv(X, P("06_registry/number_registry.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(X |> select(number_id, value_display), P("03_results/numbers/numbers.csv"), row.names = FALSE, fileEncoding = "UTF-8")
cat("results:", nrow(res), " missing:", sum(!res$exists), " numbers:", nrow(X), "\n")
