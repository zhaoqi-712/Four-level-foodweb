# 101_manuscript_numbers.R — stage 6: numbers quoted in the manuscript that were not already in the stage 3 evidence table
# (time-as-covariate models, prior-sensitivity ranges, diagnostics summaries, multiplicity counts, shared-species counts).
# Same layout and rounding rules as 96_stage3_evidence.R; registered by 95_registry.R as T043.
#
# Inputs : result tables and diagnostics
# Outputs: 03_results/tables/T_manuscript_numbers.csv
# Run    : Rscript 02_scripts/101_manuscript_numbers.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
TB <- function(f) read.csv(P("03_results/tables", f), stringsAsFactors = FALSE, encoding = "UTF-8")
DG <- function(f) read.csv(P("03_results/diagnostics", f), stringsAsFactors = FALSE)
fmtP <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmtE <- function(x) ifelse(is.na(x), "NA", formatC(signif(x, 2), digits = 2, format = "fg", flag = "#") |> sub(pattern = "\\.$", replacement = ""))
fmtCI <- function(e, l, h) { sep <- if (isTRUE(l < 0 | h < 0)) " to " else "–"; sprintf("%s (%s%s%s)", fmtE(e), fmtE(l), sep, fmtE(h)) }
M <- list()
add <- function(id, label, est, lo = NA, hi = NA, kind = "E", src, row) {
  disp <- switch(kind, E = if (is.na(lo)) fmtE(est) else fmtCI(est, lo, hi), P = fmtP(est), int = as.character(est), txt = as.character(est),
                 rng = sprintf("%s–%s", fmtE(lo), fmtE(hi)))
  M[[length(M) + 1]] <<- data.frame(number_key = id, label = label, estimate = if (kind %in% c("txt", "rng")) NA_real_ else as.numeric(est),
                                    lo = as.numeric(lo), hi = as.numeric(hi), kind = kind, display = disp, source_file = src, source_row = row)
}
one <- function(d, ...) { r <- dplyr::filter(d, ...); if (nrow(r) != 1) stop("expected one row, got ", nrow(r)); r }

# time as a continuous covariate, oat late-period primary parasitism
r <- one(TB("T_time_polyweek.csv"), model_id == "M_R1_oat_polyWeek", Period == 2)
add("M01_oatP2_polyweek", "Oat P2 primary parasitism, quadratic-week GLMM, OR", r$OR, r$OR_lo, r$OR_hi, src = "T_time_polyweek.csv", row = "M_R1_oat_polyWeek, Period 2")
r <- one(TB("T_bayes_smooth_week.csv"), model_id == "M_R1_oat_smoothWeek", Period == 2)
add("M02_oatP2_smooth", "Oat P2 primary parasitism, Bayesian smooth-in-week model, OR", r$OR, r$OR_lo, r$OR_hi, src = "T_bayes_smooth_week.csv", row = "M_R1_oat_smoothWeek, Period 2")
# prior sensitivity, oat P2 primary parasitism: range of posterior medians and of upper limits over the five prior sets
BM <- TB("T_bayes_contrasts_main.csv"); BS <- TB("T_bayes_contrasts_sensitivity.csv")
b <- bind_rows(BM, BS) |> filter(model_id == "M_R1_oat", grepl("PeriodF 2$", term))
if (nrow(b) != 5) stop("expected 5 prior sets for M_R1_oat P2, got ", nrow(b))
add("M03_oatP2_prior_median_range", "Oat P2 primary OR, posterior median range over 5 prior sets", NA, min(b$OR), max(b$OR), kind = "rng", src = "T_bayes_contrasts_*.csv", row = "M_R1_oat, PeriodF 2")
add("M04_oatP2_prior_upper_range", "Oat P2 primary OR, upper 95% limit range over 5 prior sets", NA, min(b$OR_hi), max(b$OR_hi), kind = "rng", src = "T_bayes_contrasts_*.csv", row = "M_R1_oat, PeriodF 2")
# Bayesian convergence after refits
CB <- bind_rows(DG("model_checks_bayes_main.csv"), DG("model_checks_bayes_sensitivity.csv"))
add("M05_bayes_n_models", "Bayesian fits (main + prior sensitivity)", nrow(CB), kind = "int", src = "model_checks_bayes_*.csv", row = "all")
add("M06_bayes_max_rhat", "maximum R-hat", sprintf("%.3f", max(CB$max_rhat)), kind = "txt", src = "model_checks_bayes_*.csv", row = "max(max_rhat)")
add("M07_bayes_min_ess_bulk", "minimum bulk ESS", as.integer(floor(min(CB$min_ess_bulk))), kind = "int", src = "model_checks_bayes_*.csv", row = "min(min_ess_bulk)")
add("M08_bayes_min_ess_tail", "minimum tail ESS", as.integer(floor(min(CB$min_ess_tail))), kind = "int", src = "model_checks_bayes_*.csv", row = "min(min_ess_tail)")
add("M09_bayes_divergent", "divergent transitions, total", sum(CB$n_divergent), kind = "int", src = "model_checks_bayes_*.csv", row = "sum(n_divergent)")
# temporal autocorrelation
TA <- DG("temporal_autocorrelation.csv")
add("M10_ac_models", "models checked for temporal autocorrelation", nrow(TA), kind = "int", src = "temporal_autocorrelation.csv", row = "all")
add("M11_ac_models_any", "models with >=1 strip P<0.05", sum(TA$n_strips_P_lt_0.05 > 0), kind = "int", src = "temporal_autocorrelation.csv", row = "n_strips_P_lt_0.05 > 0")
add("M12_ac_ar1_better", "models where ar1 lowered AIC by >2", sum(TA$ar1_converged & (TA$AIC_main - TA$AIC_ar1) > 2, na.rm = TRUE), kind = "int", src = "temporal_autocorrelation.csv", row = "AIC_main - AIC_ar1 > 2")
# robustness summary
RB <- TB("T_robustness_summary.csv")
add("M13_rob_n", "observations in robustness summary with a main estimate", sum(RB$verdict != "no main estimate"), kind = "int", src = "T_robustness_summary.csv", row = "verdict != no main estimate")
add("M14_rob_robust", "observations judged robust", sum(RB$verdict == "robust"), kind = "int", src = "T_robustness_summary.csv", row = "verdict == robust")
add("M15_rob_downgraded", "observations whose main interval excluded the null but were downgraded", sum(RB$main_excludes0 & RB$verdict != "robust", na.rm = TRUE), kind = "int", src = "T_robustness_summary.csv", row = "main_excludes0 & verdict != robust")
# multiplicity
MU <- TB("T_multiplicity.csv")
for (f in c("A", "B", "C", "D", "E", "F")) {
  m <- MU |> filter(family == f)
  add(sprintf("M16_fam%s_n", f), paste("family", f, "tests with a P value"), sum(!is.na(m$P)), kind = "int", src = "T_multiplicity.csv", row = paste("family", f))
  add(sprintf("M16_fam%s_raw", f), paste("family", f, "raw P<0.05"), sum(m$P < 0.05, na.rm = TRUE), kind = "int", src = "T_multiplicity.csv", row = paste("family", f))
  add(sprintf("M16_fam%s_holm", f), paste("family", f, "Holm P<0.05"), sum(m$P_holm < 0.05, na.rm = TRUE), kind = "int", src = "T_multiplicity.csv", row = paste("family", f))
}
add("M17_n_tests_total", "tests with a P value across families A-F", sum(!is.na(MU$P)), kind = "int", src = "T_multiplicity.csv", row = "all")
# shared species used substantively on the other crop (all weeks)
SS <- TB("T_coupling_shared_species.csv") |> filter(window == "all")
for (tx in c("Aphidius avenae", "Praon volucre", "Coruna clavata")) {
  r <- SS |> filter(taxon == tx) |> distinct(taxon, n_oat, n_cab, main_crop, n_nonmain, share_nonmain, class)
  if (nrow(r) != 1) stop("shared species row ", tx)
  add(paste0("M18_", sub(" ", "_", tx)), paste(tx, "records on its minority crop / share of that crop's records"),
      sprintf("%d (%.1f%%)", r$n_nonmain, 100 * r$share_nonmain), kind = "txt", src = "T_coupling_shared_species.csv", row = paste0("window=all, taxon=", tx))
}
add("M19_n_substantive", "shared species classed as substantive use of the minority crop", nrow(SS |> filter(class == "substantive") |> distinct(taxon, level)), kind = "int",
    src = "T_coupling_shared_species.csv", row = "window=all, class=substantive")
# PERMANOVA crop term
PM <- TB("T_coupling_permanova.csv")
for (lv in c("primary", "hyper")) {
  r <- one(PM, window == "calendar", level == lv, distance == "bray", term == "Crop")
  add(paste0("M20_crop_P_", lv), paste("PERMANOVA Crop term P,", lv), r$P_perm, kind = "P", src = "T_coupling_permanova.csv", row = paste0("calendar, ", lv, ", bray, Crop"))
}
# sample sizes behind the parasitism-rate units
U <- TB("U_strip_week_counts.csv")
for (rsp in c("R1_primary_rate", "R2_hyper_rate")) {
  u <- U |> filter(response == rsp)
  add(paste0("M21_units_", rsp), paste("strip x week units with n > 0,", rsp), sum(u$n > 0), kind = "int", src = "U_strip_week_counts.csv", row = paste("response", rsp))
}
# four-method consistency categories (R1-R4 contrasts)
MC <- TB("T_method_consistency.csv")
add("M22_mc_n", "R1-R4 contrasts compared across four methods", nrow(MC), kind = "int", src = "T_method_consistency.csv", row = "all")
add("M22_mc_null", "direction consistent, all intervals include null", sum(MC$consistency == "direction consistent; all intervals include null"), kind = "int", src = "T_method_consistency.csv", row = "consistency")
add("M22_mc_downgrade", "direction consistent, precision method-dependent", sum(grepl("precision method-dependent", MC$consistency)), kind = "int", src = "T_method_consistency.csv", row = "consistency")
add("M22_mc_disagree", "directions disagree", sum(grepl("directions disagree", MC$consistency)), kind = "int", src = "T_method_consistency.csv", row = "consistency")
add("M23_holm_total", "tests with Holm-adjusted P<0.05 across families", sum(MU$P_holm < 0.05, na.rm = TRUE), kind = "int", src = "T_multiplicity.csv", row = "all")
DV <- TB("T_diversity_lmm_KR.csv") |> filter(q == "q1")
add("M24_q1_n", "q1 diversity contrasts", nrow(DV), kind = "int", src = "T_diversity_lmm_KR.csv", row = "q == q1")
OUT <- bind_rows(M)
write.csv(OUT, P("03_results/tables/T_manuscript_numbers.csv"), row.names = FALSE, fileEncoding = "UTF-8")
print(OUT[, c("number_key", "display")], row.names = FALSE)
