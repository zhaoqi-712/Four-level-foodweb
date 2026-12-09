# 30_models_binomial.R — R1–R4 frequentist GLMMs (plan §2, §11): main models, diagnostics, Config contrasts
#
# Inputs : 03_results/tables/U_strip_week_counts.csv
# Outputs: 03_results/tables/T_binomial_contrasts_wald.csv; 03_results/diagnostics/model_checks_binomial.csv, *_DHARMa.png; 03_results/models/<model_id>.rds
# Run    : Rscript 02_scripts/30_models_binomial.R   (from the project root; or via 02_scripts/99_run_all.R)
#
# Steps:
#   1. A specification table lists the 13 models (response x crop x periods analysed); oat hyperparasitoid responses
#      use period 2 only (too few individuals in period 1).
#   2. For each model: fit Config x Period (or Config alone for a single period) with the full random-effect
#      structure through fit_ladder(); save the model and its DHARMa plot.
#   3. Inter vs Mono contrast per period (odds ratio, Wald CI and P, risk difference) with contrast_config().
#   4. R3: one joint model of hyperparasitism in Aphidius and Ephedrus mummies (Config x HostGenus, extra random
#      effect StripID:HostGenus); configuration contrast per host genus and the difference between genera (F2).
#   5. Contrasts with complete or quasi-complete separation (infinite upper CI or SE > 10) are marked not estimable.
#   6. Write the contrast table and the model-check table.
source("02_scripts/00_helpers.R")
U <- read.csv(P("03_results/tables/U_strip_week_counts.csv")) |> fac()

# model specification table (pre-registered families A and B)
spec <- tribble(
  ~model_id, ~response, ~crop, ~periods, ~family,
  "M_R1_oat", "R1_primary_rate", "Oat", "1,2", "A",
  "M_R1_cab", "R1_primary_rate", "Cabbage", "1,2,3", "A",
  "M_R2_oat", "R2_hyper_rate", "Oat", "2", "A",
  "M_R2_cab", "R2_hyper_rate", "Cabbage", "1,2,3", "A",
  "M_R4_oat_specAph", "R4_oat_specialistAphidius", "Oat", "1,2", "B",
  "M_R4_oat_Ephedrus", "R4_oat_Ephedrus_emerged", "Oat", "1,2", "B",
  "M_R4_oat_Alloxysta", "R4_oat_Alloxysta", "Oat", "2", "B",
  "M_R4_oat_Dendrocerus", "R4_oat_Dendrocerus", "Oat", "2", "B",
  "M_R4_cab_Drapae", "R4_cab_Drapae", "Cabbage", "1,2,3", "B",
  "M_R4_cab_true", "R4_cab_trueHyper", "Cabbage", "1,2,3", "B",
  "M_R4_cab_Afusc", "R4_cab_Afuscicornis", "Cabbage", "1,2,3", "B",
  "M_R4_cab_Asaphes", "R4_cab_Asaphes", "Cabbage", "1,2,3", "B",
  "M_R4_cab_Asaphesinae", "R4_cab_Asaphesinae_amongPseudo", "Cabbage", "1,2,3", "B")

run_one <- function(s, data = U, re = RE_FULL, id_suffix = "") {
  per <- as.integer(strsplit(s$periods, ",")[[1]])
  d <- data |> filter(response == s$response, Crop == s$crop, Period %in% per) |> droplevels()
  fixed <- if (length(per) > 1) "Config*PeriodF" else "Config"
  fit <- fit_ladder(d, fixed = fixed, re = re, label = paste(s$response, s$crop))
  fit$only_period <- if (length(per) == 1) per else NULL
  list(fit = fit, d = d[d$n > 0, ])
}

if (sys.nframe() == 0 || identical(environment(), globalenv())) {
  res <- list(); diag <- list()
  for (i in seq_len(nrow(spec))) {
    s <- spec[i, ]; set.seed(SEED)
    r <- run_one(s); save_fit(r$fit, s$model_id)
    cc <- contrast_config(r$fit)
    if (!is.null(cc)) res[[i]] <- cbind(model_id = s$model_id, response = s$response, crop = s$crop, family = s$family,
                                        method = "Wald (glmmTMB)", model_used = r$fit$used, cc)
    diag[[i]] <- diag_row(r$fit, s$model_id, nrow(r$d))
    cat(s$model_id, "->", r$fit$used, "\n")
  }
  # R3: host-genus interaction (oat P2), family A + F
  d3 <- U |> filter(response %in% c("R3_hyper_Aphidius", "R3_hyper_Ephedrus"), Period == 2) |>
    mutate(HostGenus = factor(sub("R3_hyper_", "", response)), Obs = factor(paste(Obs, HostGenus))) |> droplevels()
  f3 <- fit_ladder(d3, fixed = "Config*HostGenus", re = c(RE_FULL, "(1|StripID:HostGenus)"), label = "R3 oat P2 host genus")
  save_fit(f3, "M_R3_oat_hostgenus"); diag[[length(diag) + 1]] <- diag_row(f3, "M_R3_oat_hostgenus", sum(d3$n > 0))
  if (!is.null(f3$model)) {
    e3 <- emmeans(f3$model, ~ Config | HostGenus)
    c3 <- as.data.frame(confint(contrast(e3, list(Inter_vs_Mono = c(-1, 1))))); p3 <- as.data.frame(test(contrast(e3, list(Inter_vs_Mono = c(-1, 1)))))
    e3b <- emmeans(f3$model, ~ Config * HostGenus)   # cells: Mono.Aph, Inter.Aph, Mono.Eph, Inter.Eph
    w <- list(Eph_minus_Aph = c(1, -1, -1, 1))       # (Inter-Mono | Ephedrus) - (Inter-Mono | Aphidius)
    ix <- as.data.frame(confint(contrast(e3b, w))); ixp <- as.data.frame(test(contrast(e3b, w)))
    lc <- function(x, k) x[[intersect(c(paste0("asymp.", k), paste0(tolower(k), ".CL"), paste0(k, ".CL")), names(x))[1]]]
    r3 <- data.frame(model_id = "M_R3_oat_hostgenus", response = paste0("R3_hyper_", c3$HostGenus), crop = "Oat", family = "A",
                     method = "Wald (glmmTMB)", model_used = f3$used, Period = 2, logOR = c3$estimate, logOR_SE = c3$SE,
                     OR = exp(c3$estimate), OR_lo = exp(lc(c3, "LCL")), OR_hi = exp(lc(c3, "UCL")), P_wald = p3$p.value,
                     RD = NA, RD_lo = NA, RD_hi = NA, p_Mono = NA, p_Inter = NA)
    rix <- data.frame(model_id = "M_R3_oat_hostgenus", response = "F2_diff_logOR_Ephedrus_minus_Aphidius", crop = "Oat", family = "F",
                      method = "Wald (glmmTMB)", model_used = f3$used, Period = 2, logOR = ix$estimate, logOR_SE = ix$SE,
                      OR = exp(ix$estimate), OR_lo = exp(lc(ix, "LCL")), OR_hi = exp(lc(ix, "UCL")), P_wald = ixp$p.value,
                      RD = NA, RD_lo = NA, RD_hi = NA, p_Mono = NA, p_Inter = NA)
    res <- c(res, list(r3, rix))
  }
  out <- bind_rows(lapply(res, function(x) { x$Period <- as.character(x$Period); x }))
  # plan §11 step 3: complete/quasi-complete separation -> frequentist contrast not estimable
  out$estimable <- is.finite(out$OR_hi) & out$logOR_SE < 10
  out$note <- ifelse(out$estimable, "", "separation: frequentist contrast not estimable; use Bayesian")
  write.csv(out, P("03_results/tables/T_binomial_contrasts_wald.csv"), row.names = FALSE)
  write.csv(bind_rows(diag), P("03_results/diagnostics/model_checks_binomial.csv"), row.names = FALSE)
  print(out |> mutate(across(where(is.numeric), ~ signif(.x, 3))) |> select(model_id, Period, OR, OR_lo, OR_hi, P_wald, model_used))
}
