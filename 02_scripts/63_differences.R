# 63_differences.R — plan §8 pre-specified differences (family F), frequentist versions
# F1 oat P2 primary-rate log-OR minus hyper-rate log-OR (independent data sets; SE combined under independence)
# F2 = R3 interaction (already in T_binomial_contrasts_wald.csv)
# F3/F4 joint oat+cabbage models, weeks 8–14: Crop x Config interaction for hyper / primary rate
# F5 cabbage: (true-hyper share log-OR) minus (Asaphes share log-OR), stacked model; Wald + parametric bootstrap CI
#
# Inputs : 03_results/tables/U_strip_week_counts.csv, T_binomial_contrasts_wald.csv
# Outputs: 03_results/tables/T_differences_F.csv; 03_results/diagnostics/model_checks_differences.csv
# Run    : Rscript 02_scripts/63_differences.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
suppressPackageStartupMessages({library(parallel)})
NB <- as.integer(Sys.getenv("NB", "1000"))
U <- read.csv(P("03_results/tables/U_strip_week_counts.csv")) |> fac()
W <- read.csv(P("03_results/tables/T_binomial_contrasts_wald.csv"))
lc <- function(x, k) x[[intersect(c(paste0("asymp.", k), paste0(k, ".CL")), names(x))[1]]]
out <- list(); diag <- list()

## F1
a <- W |> filter(model_id == "M_R1_oat", Period == "2"); b <- W |> filter(model_id == "M_R2_oat")
est <- a$logOR - b$logOR; se <- sqrt(a$logOR_SE^2 + b$logOR_SE^2)
out$F1 <- data.frame(id = "F1", description = "Oat P2: log-OR(primary rate) - log-OR(hyper rate)", method = "Wald, independence",
  estimate = est, SE = se, lo = est - 1.96 * se, hi = est + 1.96 * se, P = 2 * pnorm(-abs(est / se)))
## F2 (copy)
f2 <- W |> filter(grepl("^F2", response))
out$F2 <- data.frame(id = "F2", description = "Oat P2: log-OR(hyper | Ephedrus hosts) - log-OR(hyper | Aphidius hosts)", method = "Wald (glmmTMB)",
  estimate = f2$logOR, SE = f2$logOR_SE, lo = log(f2$OR_lo), hi = log(f2$OR_hi), P = f2$P_wald)

## F3 / F4 joint models
REJ <- c("(1|Position)", "(1|StripID)", "(1|WeekCrop)", "(1|FieldWeek)")
for (k in list(c("F3", "R2_hyper_rate"), c("F4", "R1_primary_rate"))) {
  d <- U |> filter(response == k[2], Week %in% 8:14, n > 0) |>
    mutate(CropF = factor(Crop), FieldWeek = factor(paste(Week, ifelse(Config == "Inter", "Inter", paste0("Mono_", Crop)))),
           WeekCrop = factor(paste(Week, Crop))) |> droplevels()
  fit <- fit_ladder(d, fixed = "Config*CropF", re = REJ, label = paste(k[1], "joint"))
  id <- paste0("M_", k[1], "_joint"); save_fit(fit, id); diag[[id]] <- diag_row(fit, id, nrow(d))
  if (is.null(fit$model)) { out[[k[1]]] <- data.frame(id = k[1], description = k[2], method = fit$used); next }
  e <- emmeans(fit$model, ~ Config * CropF)            # cells Mono.Cab, Inter.Cab, Mono.Oat, Inter.Oat
  cc <- contrast(e, list(Oat_minus_Cabbage = c(1, -1, -1, 1))); ci <- as.data.frame(confint(cc)); tt <- as.data.frame(test(cc))
  byc <- as.data.frame(confint(contrast(emmeans(fit$model, ~ Config | CropF), list(Inter_vs_Mono = c(-1, 1)))))
  out[[k[1]]] <- data.frame(id = k[1], description = paste0("Weeks 8–14: log-OR(oat) - log-OR(cabbage), ", k[2]), method = paste("Wald (glmmTMB),", fit$used),
    estimate = ci$estimate, SE = ci$SE, lo = lc(ci, "LCL"), hi = lc(ci, "UCL"), P = tt$p.value,
    logOR_oat = byc$estimate[byc$CropF == "Oat"], logOR_cab = byc$estimate[byc$CropF == "Cabbage"])
}

## F5 stacked model + parametric bootstrap
d5 <- U |> filter(response %in% c("R4_cab_trueHyper", "R4_cab_Asaphes"), n > 0) |>
  mutate(Type = factor(ifelse(response == "R4_cab_trueHyper", "true", "Asaphes"), levels = c("Asaphes", "true")),
         Obs = factor(paste(Obs, Type))) |> droplevels()
fit5 <- fit_ladder(d5, fixed = "Config*Type*PeriodF", re = c(RE_FULL, "(1|StripID:Type)"), label = "F5 stacked")
save_fit(fit5, "M_F5_stacked"); diag$M_F5 <- diag_row(fit5, "M_F5_stacked", nrow(d5))
if (!is.null(fit5$model)) {
  w5 <- list(true_minus_Asaphes = c(1, -1, -1, 1))
  ix <- function(m) contrast(emmeans(m, ~ Config * Type), w5)    # averaged over periods
  ci <- as.data.frame(confint(ix(fit5$model))); tt <- as.data.frame(test(ix(fit5$model)))
  set.seed(SEED); sims <- simulate(fit5$model, nsim = NB); f <- formula(fit5$model); fam <- family(fit5$model)
  cl <- makeCluster(NCORES); clusterEvalQ(cl, suppressPackageStartupMessages({library(glmmTMB); library(emmeans)}))
  clusterExport(cl, c("d5", "f", "fam", "w5"), envir = environment())
  bt <- parSapply(cl, sims, function(y) { dd <- d5; dd$y <- y[, 1]
    m <- tryCatch(suppressWarnings(glmmTMB(f, data = dd, family = fam)), error = function(e) NULL)
    if (is.null(m) || !isTRUE(m$sdr$pdHess)) return(NA)
    as.data.frame(contrast(emmeans(m, ~ Config * Type), w5))$estimate })
  stopCluster(cl)
  out$F5 <- data.frame(id = "F5", description = "Cabbage (all periods): log-OR(true-hyper share) - log-OR(Asaphes share)",
    method = paste("Wald (glmmTMB),", fit5$used), estimate = ci$estimate, SE = ci$SE, lo = lc(ci, "LCL"), hi = lc(ci, "UCL"), P = tt$p.value,
    pb_lo = quantile(bt, .025, na.rm = TRUE), pb_hi = quantile(bt, .975, na.rm = TRUE), n_boot_ok = sum(is.finite(bt)))
} else out$F5 <- data.frame(id = "F5", description = "stacked model", method = fit5$used)
R <- bind_rows(out); rownames(R) <- NULL
write.csv(R, P("03_results/tables/T_differences_F.csv"), row.names = FALSE)
write.csv(bind_rows(diag), P("03_results/diagnostics/model_checks_differences.csv"), row.names = FALSE)
print(R |> mutate(across(where(is.numeric), ~ signif(.x, 3))))
