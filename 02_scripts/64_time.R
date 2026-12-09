# 64_time.R — plan §3: (b) week as a continuous covariate (glmmTMB Config x poly(Week, 2)), window-averaged Config
# contrast for each period; temporal autocorrelation of main-model residuals (DHARMa, per strip); ar1 alternative (AIC)
#
# Inputs : 03_results/tables/U_strip_week_counts.csv; 03_results/models/<model_id>.rds
# Outputs: 03_results/tables/T_time_polyweek.csv; 03_results/diagnostics/temporal_autocorrelation.csv
# Run    : Rscript 02_scripts/64_time.R   (from the project root; or via 02_scripts/99_run_all.R)
#
# Steps (for each of the 13 binomial models):
#   1. Refit with week as a continuous covariate, Config x poly(Week, 2) (linear when fewer than 4 weeks), and
#      random effects Position, StripID and Week (no Week x Config term, which would duplicate the trend).
#   2. For each period, average the Inter vs Mono log-OR over the weeks of that period (window-averaged contrast),
#      to compare with the period-based contrast of 30_models_binomial.R (sensitivity analysis S9).
#   3. Residual temporal autocorrelation of the main model: DHARMa scaled residuals, tested strip by strip.
#   4. Alternative with an AR(1) process over weeks within strip; AIC compared with the main model.
source("02_scripts/00_helpers.R")
U <- read.csv(P("03_results/tables/U_strip_week_counts.csv")) |> fac()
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
M_R4_cab_Asaphesinae,R4_cab_Asaphesinae_amongPseudo,Cabbage,1;2;3", stringsAsFactors = FALSE)
lc <- function(x, k) x[[intersect(c(paste0("asymp.", k), paste0(k, ".CL")), names(x))[1]]]
RE_T <- c("(1|Position)", "(1|StripID)", "(1|WeekF)")      # (1|Week:Config) removed: not separable from by-Config trend
poly_rows <- list(); ac_rows <- list()
for (i in seq_len(nrow(spec))) {
  s <- spec[i, ]; per <- as.integer(strsplit(s$periods, ";")[[1]])
  d <- U |> filter(response == s$response, Crop == s$crop, Period %in% per, n > 0) |> droplevels()
  deg <- if (length(unique(d$Week)) >= 4) 2 else 1
  fit <- fit_ladder(d, fixed = paste0("Config*poly(Week, ", deg, ")"), re = RE_T, label = paste(s$model_id, "poly week"))
  save_fit(fit, paste0(s$model_id, "_polyWeek"))
  if (!is.null(fit$model)) for (p in per) {
    wk <- sort(unique(d$Week[d$Period == p]))
    e <- emmeans(fit$model, ~ Config * Week, at = list(Week = wk))
    w <- list(window_mean = rep(c(-1, 1), length(wk)) / length(wk))
    cc <- contrast(e, w); ci <- as.data.frame(confint(cc)); tt <- as.data.frame(test(cc))
    poly_rows[[length(poly_rows) + 1]] <- data.frame(model_id = paste0(s$model_id, "_polyWeek"), base_model = s$model_id, Period = p,
      weeks = paste(range(wk), collapse = "-"), model_used = fit$used, logOR = ci$estimate, SE = ci$SE,
      OR = exp(ci$estimate), OR_lo = exp(lc(ci, "LCL")), OR_hi = exp(lc(ci, "UCL")), P_wald = tt$p.value,
      estimable = is.finite(ci$SE) && ci$SE < 10)
  } else poly_rows[[length(poly_rows) + 1]] <- data.frame(model_id = paste0(s$model_id, "_polyWeek"), base_model = s$model_id, model_used = fit$used)

  # temporal autocorrelation of the main model's residuals, strip by strip
  m0 <- readRDS(P("03_results/models", paste0(s$model_id, ".rds")))
  if (is.null(m0$model)) next
  sim <- simulateResiduals(m0$model, n = 250, seed = SEED)
  dd <- cbind(d[, c("StripID", "Week")], res = sim$scaledResiduals)
  pv <- sapply(split(dd, dd$StripID), function(x) if (nrow(x) >= 4) testTemporalAutocorrelation(x$res, time = x$Week, plot = FALSE)$p.value else NA)
  # ar1 alternative: replace (1|StripID) by ar1 over weeks within strip
  f_main <- formula(m0$model)
  f_ar1 <- update(f_main, . ~ . - (1 | StripID) + ar1(WeekF + 0 | StripID))
  d$WeekF <- factor(d$Week, levels = seq(min(d$Week), max(d$Week)))
  ma <- tryCatch(suppressWarnings(glmmTMB(f_ar1, data = d, family = family(m0$model))), error = function(e) NULL)
  ok_a <- !is.null(ma) && isTRUE(ma$sdr$pdHess)
  ac_rows[[length(ac_rows) + 1]] <- data.frame(model_id = s$model_id, n_strips_tested = sum(is.finite(pv)),
    n_strips_P_lt_0.05 = sum(pv < 0.05, na.rm = TRUE), min_P = suppressWarnings(min(pv, na.rm = TRUE)),
    AIC_main = AIC(m0$model), AIC_ar1 = if (ok_a) AIC(ma) else NA, ar1_converged = ok_a,
    ar1_rho = if (ok_a) attr(VarCorr(ma)$cond$StripID, "correlation")[1, 2] else NA)
  cat(s$model_id, "\n")
}
write.csv(bind_rows(poly_rows), P("03_results/tables/T_time_polyweek.csv"), row.names = FALSE)
write.csv(bind_rows(ac_rows), P("03_results/diagnostics/temporal_autocorrelation.csv"), row.names = FALSE)
print(bind_rows(ac_rows)); print(bind_rows(poly_rows) |> mutate(across(where(is.numeric), ~ signif(.x, 3))))
