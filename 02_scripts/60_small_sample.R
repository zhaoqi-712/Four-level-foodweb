# 60_small_sample.R — plan §6 ② parametric bootstrap of GLMM contrasts and parametric-bootstrap LRT
#
# Inputs : 03_results/tables/U_strip_week_counts.csv; 03_results/models/<model_id>.rds (from 30)
# Outputs: 03_results/tables/T_param_bootstrap.csv
# Run    : Rscript 02_scripts/60_small_sample.R   (from the project root; or via 02_scripts/99_run_all.R)
#
# Steps (for each of the 13 models fitted by 30_models_binomial.R):
#   1. Refit the reduced model without Config (and Config x Period) to get the observed likelihood-ratio statistic.
#   2. Simulate NB data sets from the full model and refit the full model to each: the 2.5% and 97.5% quantiles of
#      the Inter vs Mono log-OR give the parametric-bootstrap percentile interval per period.
#   3. Simulate NB data sets from the reduced model and refit both models: the share of simulated LRT >= observed
#      is the bootstrap P value for "no difference between fields" (all periods jointly).
#   Simulations are drawn in the main process with a fixed seed; only the refits run on NCORES workers.
source("02_scripts/00_helpers.R")
suppressPackageStartupMessages({library(parallel)})
NB <- as.integer(Sys.getenv("NB", "1000"))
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
getd <- function(s) { per <- as.integer(strsplit(s$periods, ";")[[1]])
  U |> filter(response == s$response, Crop == s$crop, Period %in% per, n > 0) |> droplevels() }

## ② parametric bootstrap ---------------------------------------------------------------------
cl <- makeCluster(NCORES)
clusterEvalQ(cl, { suppressPackageStartupMessages({library(glmmTMB); library(emmeans)}); NULL })
pb_rows <- list()
for (i in seq_len(nrow(spec))) {
  s <- spec[i, ]; fit <- readRDS(P("03_results/models", paste0(s$model_id, ".rds")))
  if (is.null(fit$model)) { pb_rows[[i]] <- data.frame(model_id = s$model_id, note = "not estimable (frequentist)"); next }
  d <- getd(s); m <- fit$model; f <- formula(m); fam <- family(m)
  multiP <- "PeriodF" %in% all.vars(f)
  f0 <- update(f, if (multiP) . ~ . - Config - Config:PeriodF else . ~ . - Config)
  m0 <- glmmTMB(f0, data = d, family = fam)
  lrt_obs <- as.numeric(2 * (logLik(m) - logLik(m0)))
  set.seed(SEED + i)
  sims1 <- simulate(m, nsim = NB); sims0 <- simulate(m0, nsim = NB)
  clusterExport(cl, c("d", "f", "f0", "fam", "multiP"), envir = environment())
  est <- parSapply(cl, sims1, function(y) {
    dd <- d; dd$y <- y[, 1]; mm <- tryCatch(suppressWarnings(glmmTMB(f, data = dd, family = fam)), error = function(e) NULL)
    if (is.null(mm) || !isTRUE(mm$sdr$pdHess)) return(rep(NA, if (multiP) nlevels(d$PeriodF) else 1))
    e <- if (multiP) emmeans(mm, ~ Config | PeriodF) else emmeans(mm, ~ Config)
    as.data.frame(contrast(e, list(c(-1, 1))))$estimate })
  lrt0 <- parSapply(cl, sims0, function(y) {
    dd <- d; dd$y <- y[, 1]
    a <- tryCatch(suppressWarnings(glmmTMB(f, data = dd, family = fam)), error = function(e) NULL)
    b <- tryCatch(suppressWarnings(glmmTMB(f0, data = dd, family = fam)), error = function(e) NULL)
    if (is.null(a) || is.null(b)) NA else as.numeric(2 * (logLik(a) - logLik(b))) })
  est <- matrix(est, ncol = NB)
  per <- if (multiP) levels(d$PeriodF) else as.character(unique(d$Period))
  pb_rows[[i]] <- data.frame(model_id = s$model_id, Period = per,
    OR_pb_lo = exp(apply(est, 1, quantile, 0.025, na.rm = TRUE)), OR_pb_hi = exp(apply(est, 1, quantile, 0.975, na.rm = TRUE)),
    n_boot_ok = apply(est, 1, function(x) sum(is.finite(x))),
    LRT_obs = lrt_obs, P_pbLRT_overall_Config = if (is.finite(lrt_obs)) (1 + sum(lrt0 >= lrt_obs, na.rm = TRUE)) / (1 + sum(is.finite(lrt0))) else NA,
    n_null_ok = sum(is.finite(lrt0)))
  cat(s$model_id, "done\n")
}
stopCluster(cl)
write.csv(bind_rows(pb_rows), P("03_results/tables/T_param_bootstrap.csv"), row.names = FALSE)
