# 61_bayes.R — plan §6 ④ Bayesian hierarchical versions of every binomial model, prior sensitivity,
# §8 differences F1/F3/F4/F5 (joint posteriors) and §3 (b) smooth-in-week models (S9, brms part).
# All models: binomial + observation-level random effect (OLRE) with the full random-effect structure of plan §2.1
# (the Bayesian priors regularise terms the frequentist ladder had to drop).
# Usage: Rscript 02_scripts/61_bayes.R [main|sens|smooth]   (default: all three passes, in that order)
#
# Inputs : 03_results/tables/U_strip_week_counts.csv; 01_clean_data/mummies_clean.csv
# Outputs: 03_results/tables/T_bayes_contrasts_main.csv, T_bayes_contrasts_sensitivity.csv, T_bayes_F1.csv, T_bayes_smooth_week.csv; 03_results/diagnostics/model_checks_bayes_*.csv; 03_results/models/bayes/
# Run    : Rscript 02_scripts/61_bayes.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
suppressPackageStartupMessages({library(parallel)})
args <- commandArgs(TRUE); PASSES <- if (length(args)) args else c("main", "sens", "smooth")
ITER <- as.integer(Sys.getenv("BITER", "4000")); WARM <- as.integer(Sys.getenv("BWARM", "1000"))
NWORK <- 5
U <- read.csv(P("03_results/tables/U_strip_week_counts.csv")) |> fac()
dir.create(P("03_results/models/bayes"), showWarnings = FALSE)

## ---- job list --------------------------------------------------------------------------------
RE <- "(1|Position) + (1|StripID) + (1|WeekF) + (1|WeekConfig) + (1|Obs)"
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
jobs <- list()
for (i in seq_len(nrow(spec))) {
  s <- spec[i, ]; per <- as.integer(strsplit(s$periods, ";")[[1]])
  d <- U |> filter(response == s$response, Crop == s$crop, Period %in% per, n > 0) |> droplevels()
  multi <- length(per) > 1
  jobs[[s$model_id]] <- list(id = s$model_id, d = d, by = if (multi) "PeriodF" else NULL,
    f = paste("y | trials(n) ~", if (multi) "Config * PeriodF" else "Config", "+", RE), type = "config")
}
# R3: host genus (oat P2) — Config x HostGenus, interaction = F2
d3 <- U |> filter(response %in% c("R3_hyper_Aphidius", "R3_hyper_Ephedrus"), Period == 2, n > 0) |>
  mutate(HostGenus = factor(sub("R3_hyper_", "", response)), Obs = factor(paste(Obs, HostGenus))) |> droplevels()
jobs$M_R3_oat_hostgenus <- list(id = "M_R3_oat_hostgenus", d = d3, by = "HostGenus", type = "interaction",
  f = paste("y | trials(n) ~ Config * HostGenus +", RE, "+ (1|StripID:HostGenus)"))
# F3 / F4: joint oat + cabbage models in the common calendar weeks 8–14; field-week effect per field
joint <- function(resp, id) {
  d <- U |> filter(response == resp, Week %in% 8:14, n > 0) |>
    mutate(CropF = factor(Crop), FieldWeek = factor(paste(Week, ifelse(Config == "Inter", "Inter", paste0("Mono_", Crop)))),
           WeekCrop = factor(paste(Week, Crop))) |> droplevels()
  list(id = id, d = d, by = "CropF", type = "interaction",
       f = "y | trials(n) ~ Config * CropF + (1|Position) + (1|StripID) + (1|WeekCrop) + (1|FieldWeek) + (1|Obs)")
}
jobs$M_F3_joint_hyper <- joint("R2_hyper_rate", "M_F3_joint_hyper")
jobs$M_F4_joint_primary <- joint("R1_primary_rate", "M_F4_joint_primary")
# F5: cabbage true hyperparasitoids vs Asaphes (same denominator), stacked, Type x Config x Period
d5 <- U |> filter(response %in% c("R4_cab_trueHyper", "R4_cab_Asaphes"), n > 0) |>
  mutate(Type = factor(ifelse(response == "R4_cab_trueHyper", "true", "Asaphes"), levels = c("Asaphes", "true")),
         Obs = factor(paste(Obs, Type))) |> droplevels()
jobs$M_F5_cab_true_vs_Asaphes <- list(id = "M_F5_cab_true_vs_Asaphes", d = d5, by = "Type", type = "interaction",
  f = paste("y | trials(n) ~ Config * Type * PeriodF +", RE, "+ (1|StripID:Type)"))
# cross-crop taxon proportion (family E)
mum <- read_mum()
for (basis in c("all_fields", "mono_only")) for (ln in c("primary", "hyper")) {
  fate <- if (ln == "primary") "primary_emerged" else "hyper_emerged"; col <- if (ln == "primary") "Parasitoid" else "Hyperparasitoid"
  d <- mum |> filter(Fate == fate); d$taxon <- d[[col]]
  ref <- if (basis == "mono_only") d |> filter(Config == "Mono") else d
  mc <- ref |> group_by(taxon) |> summarise(f_oat = mean(Crop == "Oat"), .groups = "drop") |>
    mutate(main = case_when(f_oat >= 0.8 ~ "Oat", f_oat <= 0.2 ~ "Cabbage", TRUE ~ "none"))
  u <- d |> left_join(mc, by = "taxon") |> mutate(other = !is.na(main) & main != "none" & main != Crop) |> filter(Week %in% 8:14) |>
    group_by(Crop, Config, Position, StripID, Week, Period) |> summarise(y = sum(other), n = n(), .groups = "drop") |> fac() |>
    mutate(CropF = factor(Crop), FieldWeek = factor(paste(Week, ifelse(Config == "Inter", "Inter", paste0("Mono_", Crop)))),
           WeekCrop = factor(paste(Week, Crop)))
  id <- paste0("M_E_crosscrop_", ln, "_", basis)
  jobs[[id]] <- list(id = id, d = u, by = "CropF", type = "interaction",
    f = "y | trials(n) ~ Config * CropF + (1|Position) + (1|StripID) + (1|WeekCrop) + (1|FieldWeek) + (1|Obs)")
}

## ---- priors ----------------------------------------------------------------------------------
prior_sets <- list(
  main      = list(cfg = "normal(0, 1.5)",       sd = "normal(0, 1)"),
  skeptical = list(cfg = "normal(0, 0.5)",       sd = "normal(0, 1)"),
  flat      = list(cfg = "normal(0, 5)",         sd = "normal(0, 1)"),
  student_t = list(cfg = "student_t(3, 0, 2.5)", sd = "normal(0, 1)"),
  sd_exp1   = list(cfg = "normal(0, 1.5)",       sd = "exponential(1)"))

## ---- worker ----------------------------------------------------------------------------------
fit_job <- function(job, pname, ps, ITER, WARM, SEED, save_dir) {
  suppressPackageStartupMessages({library(brms); library(emmeans); library(dplyr); library(posterior)})
  f <- bf(as.formula(job$f))
  gp <- get_prior(f, data = job$d, family = binomial())
  bc <- setdiff(unique(gp$coef[gp$class == "b"]), "")
  cfg <- grep("Config", bc, value = TRUE); oth <- setdiff(bc, cfg)
  pr <- c(set_prior("normal(0, 2.5)", class = "Intercept"), set_prior(ps$sd, class = "sd", lb = 0),
          do.call(c, lapply(cfg, function(k) set_prior(ps$cfg, class = "b", coef = k))),
          if (length(oth)) do.call(c, lapply(oth, function(k) set_prior("normal(0, 1.5)", class = "b", coef = k))))
  t0 <- Sys.time()
  m <- brm(f, data = job$d, family = binomial(), prior = pr, chains = 4, cores = 4, iter = ITER, warmup = WARM,
           seed = SEED, control = list(adapt_delta = if (is.null(job$adapt_delta)) 0.95 else job$adapt_delta, max_treedepth = 12), refresh = 0, silent = 2, backend = "rstan")
  # diagnostics
  sm <- summarise_draws(as_draws_df(m), "rhat", "ess_bulk", "ess_tail")
  sm <- sm[!grepl("^lp__|^r_|^z_", sm$variable), ]
  ndiv <- sum(subset(nuts_params(m), Parameter == "divergent__")$Value)
  dg <- data.frame(model_id = job$id, prior = pname, adapt_delta = if (is.null(job$adapt_delta)) 0.95 else job$adapt_delta, max_rhat = max(sm$rhat, na.rm = TRUE), min_ess_bulk = min(sm$ess_bulk, na.rm = TRUE),
                   min_ess_tail = min(sm$ess_tail, na.rm = TRUE), n_divergent = ndiv, n_draws = ndraws(m),
                   minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  # Config contrasts (Inter - Mono) on the logit scale, plus risk difference on probability scale
  draws <- list(); rows <- list()
  summ <- function(x) c(median = median(x), lo = unname(quantile(x, 0.025)), hi = unname(quantile(x, 0.975)), P_lt0 = mean(x < 0))
  em <- if (is.null(job$by)) emmeans(m, ~ Config) else emmeans(m, as.formula(paste("~ Config |", job$by)))
  cc <- contrast(em, list(Inter_vs_Mono = c(-1, 1)))
  X <- as.matrix(do.call(rbind, lapply(coda::as.mcmc.list(as.mcmc(cc)), as.matrix)))
  rd <- contrast(regrid(em), list(Inter_vs_Mono = c(-1, 1)))
  R <- as.matrix(do.call(rbind, lapply(coda::as.mcmc.list(as.mcmc(rd)), as.matrix)))
  for (j in seq_len(ncol(X))) {
    s <- summ(X[, j]); r <- summ(R[, j])
    rows[[length(rows) + 1]] <- data.frame(model_id = job$id, prior = pname, term = colnames(X)[j], quantity = "Config Inter-Mono",
      logOR = s["median"], logOR_lo = s["lo"], logOR_hi = s["hi"], OR = exp(s["median"]), OR_lo = exp(s["lo"]), OR_hi = exp(s["hi"]),
      P_lt0 = s["P_lt0"], RD = r["median"], RD_lo = r["lo"], RD_hi = r["hi"])
    draws[[colnames(X)[j]]] <- X[, j]
  }
  if (job$type == "interaction") {       # difference between the two levels of 'by' (second minus first)
    lv <- levels(job$d[[job$by]])
    if (job$by == "Type") {              # F5: average over periods of (true - Asaphes) difference in log-OR
      em2 <- emmeans(m, ~ Config * Type); w <- list(true_minus_Asaphes = c(1, -1, -1, 1))
    } else { em2 <- emmeans(m, as.formula(paste("~ Config *", job$by))); w <- setNames(list(c(1, -1, -1, 1)), paste0(lv[2], "_minus_", lv[1])) }
    ix <- contrast(em2, w); Z <- as.matrix(do.call(rbind, lapply(coda::as.mcmc.list(as.mcmc(ix)), as.matrix)))
    s <- summ(Z[, 1])
    rows[[length(rows) + 1]] <- data.frame(model_id = job$id, prior = pname, term = names(w), quantity = "difference in log-OR",
      logOR = s["median"], logOR_lo = s["lo"], logOR_hi = s["hi"], OR = exp(s["median"]), OR_lo = exp(s["lo"]), OR_hi = exp(s["hi"]),
      P_lt0 = s["P_lt0"], RD = NA, RD_lo = NA, RD_hi = NA)
    draws[[names(w)]] <- Z[, 1]
  }
  if (pname == "main") saveRDS(m, file.path(save_dir, paste0(job$id, "_bayes.rds")))
  list(contrasts = do.call(rbind, rows), diag = dg, draws = draws)
}

run_pass <- function(pnames, joblist) {
  tasks <- unlist(lapply(pnames, function(p) lapply(joblist, function(j) list(job = j, p = p))), recursive = FALSE)
  cl <- makeCluster(NWORK); on.exit(stopCluster(cl))
  clusterExport(cl, c("fit_job", "prior_sets", "ITER", "WARM", "SEED"), envir = globalenv())
  sd_ <- P("03_results/models/bayes")
  parLapplyLB(cl, tasks, function(t) tryCatch(fit_job(t$job, t$p, prior_sets[[t$p]], ITER, WARM, SEED, sd_),
                                              error = function(e) list(error = conditionMessage(e), id = t$job$id, prior = t$p)))
}
collect <- function(res, tag) {
  err <- Filter(function(x) !is.null(x$error), res); ok <- Filter(function(x) is.null(x$error), res)
  if (length(err)) print(do.call(rbind, lapply(err, as.data.frame)))
  write.csv(bind_rows(lapply(ok, `[[`, "contrasts")), P(paste0("03_results/tables/T_bayes_contrasts_", tag, ".csv")), row.names = FALSE)
  write.csv(bind_rows(lapply(ok, `[[`, "diag")), P(paste0("03_results/diagnostics/model_checks_bayes_", tag, ".csv")), row.names = FALSE)
  ok
}

if ("main" %in% PASSES) {
  ok <- collect(run_pass("main", jobs), "main")
  dr <- setNames(lapply(ok, `[[`, "draws"), sapply(ok, function(x) x$diag$model_id))
  saveRDS(dr, P("03_results/models/bayes/contrast_draws_main.rds"))
}
## refit any model with divergent transitions at adapt_delta = 0.999 (plan §11: no divergences); main and sensitivity
fix_div <- function(tag) {
  fd <- P(paste0("03_results/diagnostics/model_checks_bayes_", tag, ".csv")); if (!file.exists(fd)) return(invisible())
  dg0 <- read.csv(fd); bad <- dg0[dg0$n_divergent > 0, c("model_id", "prior")]
  if (!nrow(bad)) return(invisible())
  tasks <- lapply(seq_len(nrow(bad)), function(i) { j <- jobs[[bad$model_id[i]]]; j$adapt_delta <- 0.999; list(job = j, p = bad$prior[i]) })
  cl <- makeCluster(NWORK); on.exit(stopCluster(cl))
  clusterExport(cl, c("fit_job", "prior_sets", "ITER", "WARM", "SEED"), envir = globalenv())
  sd_ <- P("03_results/models/bayes")
  res <- parLapplyLB(cl, tasks, function(t) tryCatch(fit_job(t$job, t$p, prior_sets[[t$p]], ITER, WARM, SEED, sd_),
                                                     error = function(e) list(error = conditionMessage(e))))
  ok2 <- Filter(function(x) is.null(x$error), res)
  key <- function(d) paste(d$model_id, d$prior)
  C1 <- bind_rows(lapply(ok2, `[[`, "contrasts")); D1 <- bind_rows(lapply(ok2, `[[`, "diag"))
  fc <- P(paste0("03_results/tables/T_bayes_contrasts_", tag, ".csv")); C0 <- read.csv(fc)
  write.csv(bind_rows(C0[!key(C0) %in% key(D1), ], C1), fc, row.names = FALSE)
  write.csv(bind_rows(dg0[!key(dg0) %in% key(D1), ], D1), fd, row.names = FALSE)
  if (tag == "main") { dr <- readRDS(P("03_results/models/bayes/contrast_draws_main.rds"))
    for (x in ok2) dr[[x$diag$model_id]] <- x$draws; saveRDS(dr, P("03_results/models/bayes/contrast_draws_main.rds")) }
  print(D1[, c("model_id", "prior", "adapt_delta", "max_rhat", "min_ess_bulk", "min_ess_tail", "n_divergent")])
}
if ("fixdiv" %in% PASSES || "main" %in% PASSES) fix_div("main")
if ("fixdiv" %in% PASSES || "main" %in% PASSES) {
  dr <- readRDS(P("03_results/models/bayes/contrast_draws_main.rds"))
  # F1: oat P2 primary-rate log-OR minus hyper-rate log-OR (independent data sets -> independent posteriors)
  set.seed(SEED)
  a <- dr$M_R1_oat[[grep("PeriodF = 2|\\b2\\b", names(dr$M_R1_oat))[1]]]; b <- dr$M_R2_oat[[1]]
  k <- min(length(a), length(b)); z <- sample(a, k) - sample(b, k)
  f1 <- data.frame(model_id = "F1_oatP2_primary_minus_hyper", prior = "main", term = "primary_minus_hyper", quantity = "difference in log-OR",
                   logOR = median(z), logOR_lo = quantile(z, .025), logOR_hi = quantile(z, .975), P_lt0 = mean(z < 0))
  write.csv(f1, P("03_results/tables/T_bayes_F1.csv"), row.names = FALSE)
}
if ("sens" %in% PASSES) collect(run_pass(c("skeptical", "flat", "student_t", "sd_exp1"), jobs), "sensitivity")
if ("sens" %in% PASSES || "fixdiv" %in% PASSES) fix_div("sensitivity")

## ---- §3 (b): smooth in week by Config (brms), period-window averaged Config difference ----------
if ("smooth" %in% PASSES) {
  sm_jobs <- lapply(c("M_R1_oat", "M_R1_cab", "M_R2_oat", "M_R2_cab"), function(id) {
    j <- jobs[[id]]; j$f <- "y | trials(n) ~ Config + s(Week, by = Config, k = 4) + (1|Position) + (1|StripID) + (1|WeekF) + (1|Obs)"; j })
  cl <- makeCluster(4); clusterExport(cl, c("ITER", "WARM", "SEED"), envir = globalenv())
  out <- parLapply(cl, sm_jobs, function(j) {
    suppressPackageStartupMessages({library(brms); library(dplyr); library(posterior)})
    pr <- c(set_prior("normal(0, 2.5)", class = "Intercept"), set_prior("normal(0, 1.5)", class = "b"), set_prior("normal(0, 1)", class = "sd", lb = 0),
            set_prior("normal(0, 1)", class = "sds", lb = 0))
    m <- brm(bf(as.formula(j$f)), data = j$d, family = binomial(), prior = pr, chains = 4, cores = 4, iter = ITER, warmup = WARM,
             seed = SEED, control = list(adapt_delta = 0.99, max_treedepth = 12), refresh = 0, silent = 2)
    sm <- summarise_draws(as_draws_df(m), "rhat", "ess_bulk"); sm <- sm[!grepl("^lp__|^r_|^z_|^zs_", sm$variable), ]
    ndiv <- sum(subset(nuts_params(m), Parameter == "divergent__")$Value)
    rows <- list()
    for (p in sort(unique(j$d$Period))) {
      wk <- sort(unique(j$d$Week[j$d$Period == p]))
      nd <- expand.grid(Week = wk, Config = factor(c("Mono", "Inter"), levels = c("Mono", "Inter"))); nd$n <- 1
      lp <- posterior_linpred(m, newdata = nd, re_formula = NA)
      dz <- rowMeans(lp[, nd$Config == "Inter", drop = FALSE]) - rowMeans(lp[, nd$Config == "Mono", drop = FALSE])
      rows[[length(rows) + 1]] <- data.frame(model_id = paste0(j$id, "_smoothWeek"), Period = p, weeks = paste(range(wk), collapse = "-"),
        logOR = median(dz), OR = exp(median(dz)), OR_lo = exp(quantile(dz, .025)), OR_hi = exp(quantile(dz, .975)), P_lt0 = mean(dz < 0),
        max_rhat = max(sm$rhat, na.rm = TRUE), min_ess_bulk = min(sm$ess_bulk, na.rm = TRUE), n_divergent = ndiv)
    }
    do.call(rbind, rows)
  })
  stopCluster(cl)
  write.csv(bind_rows(out), P("03_results/tables/T_bayes_smooth_week.csv"), row.names = FALSE)
}
cat("61_bayes passes done:", PASSES, "\n")
