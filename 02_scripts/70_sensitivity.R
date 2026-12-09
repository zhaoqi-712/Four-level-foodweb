# 70_sensitivity.R — plan §12 sensitivity analyses S1–S6 (+ S9 collected from 61/64) and the robustness summary table.
# S7 is not applicable: in the oat hyperparasitoid web every host record is at genus level by design (confirmed by the data owner).
# S8 (original model structure) is run in 80_reconcile_thesis.R.
#
# Inputs : 01_clean_data/*; 03_results/tables/U_strip_week_counts.csv, T_diversity_strip_level.csv, T_network_strip_level.csv, T_time_polyweek.csv, T_bayes_smooth_week.csv
# Outputs: 03_results/tables/T_sensitivity_binomial.csv, T_sensitivity_lmm.csv, T_robustness_summary.csv
# Run    : Rscript 02_scripts/70_sensitivity.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
suppressPackageStartupMessages({library(lme4); library(lmerTest)})
BUILD_UNITS_AS_LIBRARY <- TRUE; source("02_scripts/20_build_units.R")
mum <- read_mum(); quad <- read_quad()
U0 <- read.csv(P("03_results/tables/U_strip_week_counts.csv"))
spec <- read.csv(text = "model_id,response,crop,periods
M_R1_oat,R1_primary_rate,Oat,1;2
M_R1_cab,R1_primary_rate,Cabbage,1;2;3
M_R2_oat,R2_hyper_rate,Oat,2
M_R2_cab,R2_hyper_rate,Cabbage,1;2;3
M_R4_oat_specAph,R4_oat_specialistAphidius,Oat,1;2
M_R4_oat_Ephedrus,R4_oat_Ephedrus_emerged,Oat,1;2
M_R4_oat_Alloxysta,R4_oat_Alloxysta,Oat,2
M_R4_oat_Dendrocerus,R4_oat_Dendrocerus,Oat,2
M_R4_cab_Drapae,R4_cab_Drapae,Cabbage,1;2;3
M_R4_cab_true,R4_cab_trueHyper,Cabbage,1;2;3
M_R4_cab_Afusc,R4_cab_Afuscicornis,Cabbage,1;2;3
M_R4_cab_Asaphes,R4_cab_Asaphes,Cabbage,1;2;3
M_R4_cab_Asaphesinae,R4_cab_Asaphesinae_amongPseudo,Cabbage,1;2;3
M_R3_oat_hostgenus,R3,Oat,2", stringsAsFactors = FALSE)
lc <- function(x, k) x[[intersect(c(paste0("asymp.", k), paste0(k, ".CL")), names(x))[1]]]

# fit one binomial model on unit table U (already re-perioded / filtered) and return Config contrasts
fit_bin <- function(U, s, re = RE_FULL) {
  per <- as.integer(strsplit(s$periods, ";")[[1]])
  if (s$response == "R3") {
    d <- U |> filter(response %in% c("R3_hyper_Aphidius", "R3_hyper_Ephedrus"), Period == 2, n > 0) |> fac() |>
      mutate(HostGenus = factor(sub("R3_hyper_", "", response)), Obs = factor(paste(Obs, HostGenus))) |> droplevels()
    fit <- fit_ladder(d, fixed = "Config*HostGenus", re = c(re, "(1|StripID:HostGenus)"))
    if (is.null(fit$model)) return(data.frame(term = "not estimable"))
    cc <- contrast(emmeans(fit$model, ~ Config | HostGenus), list(c(-1, 1))); ci <- as.data.frame(confint(cc))
    return(data.frame(term = paste0("hyper|", ci$HostGenus), Period = "2", logOR = ci$estimate, lo = lc(ci, "LCL"), hi = lc(ci, "UCL"), used = fit$used))
  }
  d <- U |> filter(response == s$response, Crop == s$crop, Period %in% per, n > 0) |> fac() |> droplevels()
  if (nrow(d) < 4 || nlevels(d$Config) < 2) return(data.frame(term = "no data"))
  multi <- nlevels(d$PeriodF) > 1
  fit <- fit_ladder(d, fixed = if (multi) "Config*PeriodF" else "Config", re = re)
  fit$only_period <- if (!multi) unique(d$Period) else NULL
  cc <- contrast_config(fit)
  if (is.null(cc)) return(data.frame(term = "not estimable"))
  data.frame(term = "Config", Period = as.character(cc$Period), logOR = cc$logOR, lo = log(cc$OR_lo), hi = log(cc$OR_hi), used = fit$used)
}
reperiod <- function(U, oat_breaks = c(7), cab_breaks = c(11, 15)) U |> mutate(Period = ifelse(Crop == "Oat",
  1 + findInterval(Week, oat_breaks + 0.5), 1 + findInterval(Week, cab_breaks + 0.5)))

scen <- list()
REUSE_BIN <- Sys.getenv("REUSE_BIN") == "1" && file.exists(P("03_results/tables/T_sensitivity_binomial.csv"))   # dev shortcut only
add <- function(sc, s, r) scen[[length(scen) + 1]] <<- cbind(scenario = sc, model_id = s$model_id, r)
for (i in seq_len(nrow(spec))[!REUSE_BIN]) {
  s <- spec[i, ]; cat(s$model_id, "\n")
  add("main", s, fit_bin(U0, s))
  # S1: drop strip x period cells with total n <= 5
  U1 <- U0 |> group_by(response, StripID, Period) |> mutate(ntot = sum(n)) |> ungroup() |> filter(ntot > 5)
  add("S1_drop_n_le5", s, fit_bin(U1, s))
  # S3: leave one position out
  for (k in 1:4) add(paste0("S3_drop_pos", k), s, fit_bin(U0 |> filter(Position != k), s, re = setdiff(RE_FULL, "(1|Position)")))
  # S4: period boundaries
  if (s$crop == "Oat") {
    add("S4_oat_split_6_7", s, fit_bin(reperiod(U0, oat_breaks = 6), s))
    add("S4_oat_split_8_9", s, fit_bin(reperiod(U0, oat_breaks = 8), s))
  } else {
    add("S4_cab_shift_minus1", s, fit_bin(reperiod(U0, cab_breaks = c(10, 14)), s))
    add("S4_cab_shift_plus1", s, fit_bin(reperiod(U0, cab_breaks = c(12, 16)), s))
    s2 <- s; s2$periods <- "1;2"; add("S4_cab_two_periods", s, fit_bin(reperiod(U0, cab_breaks = c(12, 99)), s2))
    # S5: drop cabbage P3
    add("S5_drop_cab_P3", s, fit_bin(U0, s2))
  }
  # S6: plot-sampled mummies only (R1 comes from quadrats and is unaffected)
  if (s$response != "R1_primary_rate") add("S6_plot_only", s, fit_bin(build_units(mum |> filter(Sampling == "plot"), quad), s))
}
B <- if (REUSE_BIN) read.csv(P("03_results/tables/T_sensitivity_binomial.csv"), stringsAsFactors = FALSE) else bind_rows(scen)
if (!REUSE_BIN) write.csv(B, P("03_results/tables/T_sensitivity_binomial.csv"), row.names = FALSE)

## diversity (q1 primary) and networks: S1/S2 thresholds and S3 leave-one-position-out on strip-level LMMs
lmm_c <- function(d, v, logy) {
  d$y <- if (logy) log(d[[v]]) else d[[v]]; d <- d[is.finite(d$y), ] |> droplevels()
  if (nrow(d) < 4 || nlevels(d$Config) < 2 || sd(d$y) == 0) return(NULL)
  multi <- nlevels(d$PeriodF) > 1
  if (multi && any(table(d$Config, d$PeriodF) == 0)) { d <- d[d$PeriodF %in% names(which(apply(table(d$Config, d$PeriodF) > 0, 2, all))), ] |> droplevels(); multi <- nlevels(d$PeriodF) > 1 }
  if (nrow(d) < 4 || nlevels(d$Config) < 2) return(NULL)
  ranef <- if (nlevels(factor(d$Position)) > 1) "+ (1|Position)" else ""
  f <- as.formula(paste("y ~", if (multi) "Config * PeriodF + (1|StripID)" else "Config", ranef))
  m <- tryCatch(suppressMessages(suppressWarnings(if (grepl("\\|", deparse1(f))) lmer(f, data = d) else lm(f, data = d))), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  ci <- tryCatch({
    e <- if (multi) emmeans(m, ~ Config | PeriodF, lmer.df = "kenward-roger") else emmeans(m, ~ Config, lmer.df = "kenward-roger")
    as.data.frame(confint(contrast(e, list(c(-1, 1))))) }, error = function(err) NULL)
  if (is.null(ci)) return(NULL)
  data.frame(Period = if (multi) as.character(ci$PeriodF) else as.character(unique(d$Period)), logOR = ci$estimate, lo = ci$lower.CL, hi = ci$upper.CL)
}
dv <- read.csv(P("03_results/tables/T_diversity_strip_level.csv")) |> mutate(Config = factor(Config, levels = c("Mono", "Inter")), PeriodF = factor(Period))
nw <- read.csv(P("03_results/tables/T_network_strip_level.csv")) |> filter(included) |> mutate(Config = factor(Config, levels = c("Mono", "Inter")), PeriodF = factor(Period))
L <- list()
addL <- function(sc, id, r) if (!is.null(r)) L[[length(L) + 1]] <<- cbind(scenario = sc, model_id = id, term = "Config", r)
for (g in unique(dv$gid)) for (q in c("q1")) {
  id <- paste0("M_", g, "_", q); d <- dv |> filter(gid == g)
  addL("main", id, lmm_c(d, q, TRUE))
  addL("S1_drop_n_le5", id, lmm_c(d |> filter(n > 5), q, TRUE))
  addL("S2_n_ge3", id, lmm_c(d |> filter(n >= 3), q, TRUE)); addL("S2_n_ge8", id, lmm_c(d |> filter(n >= 8), q, TRUE))
  for (k in 1:4) addL(paste0("S3_drop_pos", k), id, lmm_c(d |> filter(Position != k), q, TRUE))
}
for (w in unique(nw$wid)) for (v in c("rar_G", "rar_V", "rar_LD", "rar_ID", "rar_H2", "zPat_G", "zPat_V", "zPat_LD", "zPat_ID")) {
  id <- paste0("M_", w, "_", v); d <- nw |> filter(wid == w); lg <- v %in% c("rar_G", "rar_V", "rar_LD")
  addL("main", id, lmm_c(d, v, lg))
  addL("S2_n_ge12", id, lmm_c(d |> filter(n >= 12), v, lg))
  for (k in 1:4) addL(paste0("S3_drop_pos", k), id, lmm_c(d |> filter(Position != k), v, lg))
}
Lb <- bind_rows(L)
write.csv(Lb, P("03_results/tables/T_sensitivity_lmm.csv"), row.names = FALSE)

## S9 (time as continuous covariate) from 64_time.R (glmmTMB) and 61_bayes.R (brms smooth)
S9 <- read.csv(P("03_results/tables/T_time_polyweek.csv")) |> filter(!is.na(Period)) |>
  transmute(scenario = "S9_polyWeek", model_id = base_model, term = "Config", Period = as.character(Period), logOR, lo = log(OR_lo), hi = log(OR_hi))
if (file.exists(P("03_results/tables/T_bayes_smooth_week.csv")))
  S9 <- bind_rows(S9, read.csv(P("03_results/tables/T_bayes_smooth_week.csv")) |>
    transmute(scenario = "S9_brms_smooth", model_id = sub("_smoothWeek", "", model_id), term = "Config", Period = as.character(Period), logOR, lo = log(OR_lo), hi = log(OR_hi)))

## robustness summary: one row per observation, one column per scenario; cell = sign and whether CI excludes 0
A <- bind_rows(B |> select(scenario, model_id, term, Period, logOR, lo, hi) |> mutate(Period = as.character(Period)), Lb |> mutate(Period = as.character(Period)), S9) |> filter(is.finite(logOR))
A$cell <- with(A, paste0(ifelse(logOR > 0, "+", "-"), ifelse(lo > 0 | hi < 0, "*", ifelse(abs(hi - lo) > 20, "?", ""))))
A$scen_group <- sub("_pos[0-9]$|_(6_7|8_9|minus1|plus1|two_periods)$|_n_ge(3|8|12)$", "", A$scenario)
R <- A |> group_by(model_id, term, Period) |>
  summarise(main = cell[scenario == "main"][1],
            n_scen = sum(scenario != "main"),
            n_flip = sum(scenario != "main" & substr(cell, 1, 1) != substr(main, 1, 1)),
            n_excl0 = sum(scenario != "main" & grepl("\\*", cell)),
            cells = paste0(scenario[scenario != "main"], ":", cell[scenario != "main"], collapse = "; "), .groups = "drop") |>
  mutate(main_excludes0 = grepl("\\*", main),
         verdict = case_when(is.na(main) ~ "no main estimate",
                             main_excludes0 & n_flip == 0 & n_excl0 >= 0.75 * n_scen ~ "robust",
                             main_excludes0 & n_flip == 0 ~ "direction stable; interval often includes 0 -> downgrade",
                             main_excludes0 ~ "direction flips in >=1 sensitivity analysis -> downgrade",
                             n_flip == 0 ~ "imprecise; direction stable",
                             TRUE ~ "imprecise; direction unstable"))
write.csv(R, P("03_results/tables/T_robustness_summary.csv"), row.names = FALSE)
print(R |> select(model_id, term, Period, main, n_scen, n_flip, n_excl0, verdict), n = 200)
