# 00_helpers.R — shared settings and functions (sourced by every stage-2 script)
#
# Inputs : (none; sourced by the analysis scripts)
# Outputs: functions and settings only: SEED, NCORES, P(), read_mum(), read_quad(), fac(), fit_ladder(), finish(), model-check writers
# Run    : not run directly; source("02_scripts/00_helpers.R") at the top of each analysis script
#
# Contents:
#   SEED, NCORES      global random seed and number of worker processes
#   P()               builds a path from the project root (scripts must be run from the root)
#   read_mum(), read_quad(), fac()
#                     read the cleaned tables and add the factors used in every model: Config (Mono = reference),
#                     Position, StripID, PeriodF, WeekF, WeekConfig (week x field) and Obs (strip x week, the OLRE)
#   fit_ladder()      fits cbind(y, n - y) ~ fixed + random effects with the pre-registered fallback ladder (plan §11):
#                       1. binomial + observation-level random effect; kept if DHARMa dispersion and uniformity P > 0.05
#                       2. otherwise beta-binomial (no OLRE)
#                       3. if neither converges: drop (1|WeekConfig), then also (1|Position), trying both families
#                       4. still nothing: "not estimable" (inference then rests on the Bayesian model, 61_bayes.R)
#                     "converged" means a positive-definite Hessian and a finite log-likelihood.
#   contrast_config() Inter vs Mono contrast within each period from emmeans: log-OR, OR with Wald CI and P,
#                     risk difference on the probability scale, and the fitted proportions in each field
#   save_fit(), diag_row()
#                     save the model (.rds) and its DHARMa plot; one row of model diagnostics (ladder steps, family,
#                     dispersion/uniformity P, random-effect terms estimated at zero)
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(glmmTMB); library(emmeans); library(DHARMa)
})
SEED <- 20261206
# worker processes for the parametric-bootstrap refits (60, 63); simulations are drawn serially with SEED before
# being farmed out, so results do not depend on this number. Override with the environment variable NCORES.
NCORES <- as.integer(Sys.getenv("NCORES", min(20L, max(1L, parallel::detectCores() - 1L))))
ROOT <- getwd(); stopifnot(dir.exists(file.path(ROOT, "00_raw_data")))
P <- function(...) file.path(ROOT, ...)
for (d in c("03_results/tables", "03_results/models", "03_results/numbers", "03_results/diagnostics"))
  dir.create(P(d), recursive = TRUE, showWarnings = FALSE)

read_mum  <- function() read.csv(P("01_clean_data/mummies_clean.csv"), stringsAsFactors = FALSE) |> fac()
read_quad <- function() read.csv(P("01_clean_data/quadrats_clean.csv"), stringsAsFactors = FALSE) |> fac()
fac <- function(d) d |> mutate(Config = factor(Config, levels = c("Mono", "Inter")),
                               Position = factor(Position), StripID = factor(StripID),
                               PeriodF = factor(Period), WeekF = factor(Week),
                               WeekConfig = factor(paste(Week, Config)),
                               Obs = factor(paste(StripID, Week)))

# ---------------------------------------------------------------------------
# Binomial / beta-binomial GLMM with the pre-registered fallback ladder (plan §11)
# d must contain y (successes), n (trials), Config, PeriodF, Position, StripID, WeekF, WeekConfig, Obs
# ---------------------------------------------------------------------------
RE_FULL <- c("(1|Position)", "(1|StripID)", "(1|WeekF)", "(1|WeekConfig)")
fit_ladder <- function(d, fixed = "Config*PeriodF", re = RE_FULL, label = "") {
  d <- d[d$n > 0, ]
  steps <- list()
  try_fit <- function(fam, re_terms, olre) {
    f <- as.formula(paste("cbind(y, n - y) ~", fixed, "+", paste(c(re_terms, if (olre) "(1|Obs)"), collapse = " + ")))
    m <- tryCatch(suppressWarnings(glmmTMB(f, data = d, family = fam)), error = function(e) NULL)
    ok <- !is.null(m) && isTRUE(m$sdr$pdHess) && is.finite(logLik(m))
    list(m = m, ok = ok, formula = deparse1(f), family = fam$family)
  }
  diag_ok <- function(m) {
    s <- tryCatch(simulateResiduals(m, n = 250, seed = SEED), error = function(e) NULL)
    if (is.null(s)) return(list(ok = NA, disp = NA, unif = NA))
    disp <- testDispersion(s, plot = FALSE)$p.value; unif <- testUniformity(s, plot = FALSE)$p.value
    list(ok = disp > 0.05 && unif > 0.05, disp = disp, unif = unif, sim = s)
  }
  # step 1: binomial + OLRE
  a <- try_fit(binomial(), re, TRUE); steps[[1]] <- c(step = "binomial+OLRE", a[c("ok", "formula")])
  if (a$ok) { dg <- diag_ok(a$m); if (isTRUE(dg$ok)) return(finish(a, dg, steps, "binomial+OLRE", label)) }
  # step 1b: beta-binomial (no OLRE)
  b <- try_fit(betabinomial(), re, FALSE); steps[[2]] <- c(step = "betabinomial", b[c("ok", "formula")])
  if (b$ok) { dg <- diag_ok(b$m); return(finish(b, dg, steps, "betabinomial", label)) }
  if (a$ok) { dg <- diag_ok(a$m); return(finish(a, dg, steps, "binomial+OLRE (diag fail; bb failed)", label)) }
  # step 2: drop Week:Config, then Position
  for (drop in list("(1|WeekConfig)", c("(1|WeekConfig)", "(1|Position)"))) {
    r2 <- setdiff(re, drop)
    for (fam in list(betabinomial(), binomial())) {
      x <- try_fit(fam, r2, fam$family == "binomial")
      steps[[length(steps) + 1]] <- c(step = paste(fam$family, "drop", paste(drop, collapse = ",")), x[c("ok", "formula")])
      if (x$ok) { dg <- diag_ok(x$m); return(finish(x, dg, steps, steps[[length(steps)]]$step, label)) }
    }
  }
  list(model = NULL, used = "NOT ESTIMABLE (frequentist) -> Bayesian only", steps = steps, label = label)
}
finish <- function(x, dg, steps, used, label) {
  list(model = x$m, used = used, formula = x$formula, family = x$family, steps = steps,
       diag = dg[c("ok", "disp", "unif")], sim = dg$sim, label = label)
}

# Config contrast (Inter vs Mono) within each period, odds-ratio and risk-difference scale
contrast_config <- function(fit, by = "PeriodF") {
  m <- fit$model; if (is.null(m)) return(NULL)
  spec <- if (by %in% all.vars(formula(m))) as.formula(paste("~ Config |", by)) else ~ Config
  e0 <- emmeans(m, spec)
  or <- as.data.frame(confint(contrast(e0, list(Inter_vs_Mono = c(-1, 1))), level = 0.95))
  pv <- as.data.frame(test(contrast(e0, list(Inter_vs_Mono = c(-1, 1)))))
  rd <- as.data.frame(confint(contrast(regrid(e0), list(RD = c(-1, 1)))))
  pr <- as.data.frame(emmeans(m, spec, type = "response"))
  if (is.null(or[[by]])) { or[[by]] <- fit$only_period %||% NA; pr[[by]] <- or[[by]][1] }
  out <- data.frame(Period = or[[by]], logOR = or$estimate, logOR_SE = or$SE,
                    OR = exp(or$estimate), OR_lo = exp(or$asymp.LCL %||% or$lower.CL), OR_hi = exp(or$asymp.UCL %||% or$upper.CL),
                    P_wald = pv$p.value, RD = rd$estimate, RD_lo = rd$asymp.LCL %||% rd$lower.CL, RD_hi = rd$asymp.UCL %||% rd$upper.CL)
  names(pr)[names(pr) %in% c("prob", "response")] <- "prob"
  pm <- pr[, c("Config", by, "prob")] |> pivot_wider(names_from = Config, values_from = prob, names_prefix = "p_")
  merge(out, pm, by.x = "Period", by.y = by)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

save_fit <- function(fit, id) {
  saveRDS(fit[setdiff(names(fit), "sim")], P("03_results/models", paste0(id, ".rds")))
  if (!is.null(fit$sim)) {
    png(P("03_results/diagnostics", paste0(id, "_DHARMa.png")), 1600, 800, res = 150)
    plot(fit$sim, title = paste(id, "-", fit$used)); dev.off()
  }
}
diag_row <- function(fit, id, n_units) data.frame(model_id = id, label = fit$label, used = fit$used,
  formula = fit$formula %||% NA, family = fit$family %||% NA, n_units = n_units,
  converged = !is.null(fit$model), disp_p = fit$diag$disp %||% NA, unif_p = fit$diag$unif %||% NA,
  diag_ok = fit$diag$ok %||% NA,
  singular_terms = if (is.null(fit$model)) NA else paste(names(which(sapply(VarCorr(fit$model)$cond, function(v) attr(v, "stddev")) < 1e-4)), collapse = ";"),
  ladder = paste(sapply(fit$steps, function(s) paste0(s$step, ":", s$ok)), collapse = " | "))
