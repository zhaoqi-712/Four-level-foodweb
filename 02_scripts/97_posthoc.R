# 97_posthoc.R — POST HOC (not in analysis plan v1.0; added in stage 3 and labelled post hoc wherever it is quoted).
# Oat primary parasitism: change in the Inter–Mono log-OR from period 1 (weeks 3–7, before the cabbage strips were
# established) to period 2 (weeks 8–14). This is the only within-data handle on a configuration difference that is constant
# over the season (e.g. a field difference). It cannot separate intercropping from a field difference that changes over time.
# Interaction contrast = (Inter − Mono in P2) − (Inter − Mono in P1), on the logit scale; reported as a ratio of ORs.
#
# Inputs : 03_results/models/M_R1_oat.rds; 03_results/models/bayes/M_R1_oat_bayes.rds
# Outputs: 03_results/tables/T_posthoc_oat_period_change.csv
# Run    : Rscript 02_scripts/97_posthoc.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
suppressPackageStartupMessages({library(glmmTMB); library(emmeans); library(brms)})
ic_spec <- c(Config = "revpairwise", PeriodF = "revpairwise")

fit <- readRDS(P("03_results/models/M_R1_oat.rds"))$model
ic <- contrast(emmeans(fit, ~ Config * PeriodF), interaction = ic_spec)
ci <- as.data.frame(confint(ic)); tt <- as.data.frame(test(ic))
W <- data.frame(model_id = "M_R1_oat", quantity = "change in Inter-Mono log-OR, P2 minus P1", method = "Wald (glmmTMB, binomial+OLRE)",
                estimate = ci$estimate, lo = ci$asymp.LCL %||% ci$lower.CL, hi = ci$asymp.UCL %||% ci$upper.CL, P = tt$p.value)

bf <- readRDS(P("03_results/models/bayes/M_R1_oat_bayes.rds"))
if (!inherits(bf, "brmsfit") && is.list(bf)) bf <- bf$fit %||% bf[[1]]
icb <- contrast(emmeans(bf, ~ Config * PeriodF), interaction = ic_spec)
z <- as.numeric(as.matrix(do.call(rbind, lapply(coda::as.mcmc.list(as.mcmc(icb)), as.matrix))))
B <- data.frame(model_id = "M_R1_oat", quantity = "change in Inter-Mono log-OR, P2 minus P1", method = "Bayesian (brms, main priors)",
                estimate = median(z), lo = unname(quantile(z, 0.025)), hi = unname(quantile(z, 0.975)), P = NA, P_lt0 = mean(z < 0))
OUT <- bind_rows(W, B) |> mutate(ratio_of_ORs = exp(estimate), ratio_lo = exp(lo), ratio_hi = exp(hi), status = "post hoc")
write.csv(OUT, P("03_results/tables/T_posthoc_oat_period_change.csv"), row.names = FALSE)
print(OUT)
