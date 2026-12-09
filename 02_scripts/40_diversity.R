# 40_diversity.R — R5 Hill numbers (q = 0,1,2; q = 1 primary), coverage-standardised (plan §5)
#
# Inputs : 01_clean_data/mummies_clean.csv
# Outputs: 03_results/tables/T_diversity_strip_level.csv, T_diversity_inclusion.csv, T_diversity_lmm_KR.csv, T_diversity_field_level_bootstrap.csv
# Run    : Rscript 02_scripts/40_diversity.R   (from the project root; or via 02_scripts/99_run_all.R)
#
# Steps (for each group: crop x level (parasitised aphids, primary parasitoids, hyperparasitoids) x period):
#   1. Abundance table of taxa per strip; sample coverage of each strip (iNEXT).
#   2. Target coverage C = the smallest strip coverage, but at least 0.7. Strips that cannot reach C within
#      extrapolation to twice their sample size are excluded (listed in T_diversity_inclusion.csv).
#   3. Hill numbers q = 0, 1, 2 at coverage C for every included strip (iNEXT::estimateD).
#   4. Field level: pool the strips of each field, standardise to the smaller field coverage, and get a 95% interval
#      for the ratio Inter / Mono by a hierarchical bootstrap (resample strips within field, then individuals
#      within strip; NBOOT_DIV replicates).
#   5. Strip level: LMM log(qD) ~ Config x Period + (1|Position) + (1|StripID) (one period: Config + (1|Position));
#      Inter / Mono ratio per period with Kenward-Roger degrees of freedom.
source("02_scripts/00_helpers.R")
suppressPackageStartupMessages({library(iNEXT); library(lme4); library(lmerTest); library(parallel)})
mum <- read_mum()

# diversity groups: crop x level x periods analysed
groups <- tribble(
  ~gid, ~crop, ~level, ~periods,
  "D_oat_aphid", "Oat", "aphid", "1,2", "D_oat_primary", "Oat", "primary", "1,2",
  "D_oat_hyper", "Oat", "hyper", "2",
  "D_cab_aphid", "Cabbage", "aphid", "1,2,3", "D_cab_primary", "Cabbage", "primary", "1,2,3",
  "D_cab_hyper", "Cabbage", "hyper", "1,2,3")
taxa_of <- function(d, level) switch(level,
  aphid = d$Aphid,                                              # all parasitised aphids (every reared mummy)
  primary = d$Parasitoid[d$Fate == "primary_emerged"],          # emerged primary parasitoids, species level
  hyper = d$Hyperparasitoid[d$Fate == "hyper_emerged"])
units_of <- function(d, level) {
  d <- switch(level, aphid = d, primary = d[d$Fate == "primary_emerged", ], hyper = d[d$Fate == "hyper_emerged", ])
  d$taxon <- switch(level, aphid = d$Aphid, primary = d$Parasitoid, hyper = d$Hyperparasitoid)
  d
}
qD_at <- function(x, C) {                    # coverage-standardised Hill numbers for abundance vector x
  x <- x[x > 0]; if (sum(x) < 2) return(rep(NA_real_, 3))
  if (length(x) == 1) return(c(1, 1, 1))
  r <- suppressWarnings(estimateD(list(a = x), q = c(0, 1, 2), datatype = "abundance", base = "coverage", level = C, nboot = 0))
  r$qD[order(r$Order.q)]
}
sc_of <- function(x) { x <- x[x > 0]; if (sum(x) < 2) return(NA); iNEXT:::Chat.Ind(x, sum(x)) }
sc_at2n <- function(x) { x <- x[x > 0]; if (sum(x) < 2) return(NA); iNEXT:::Chat.Ind(x, 2 * sum(x)) }

strip_rows <- list(); field_rows <- list(); excl <- list()
set.seed(SEED)
for (g in seq_len(nrow(groups))) {
  G <- groups[g, ]; per <- as.integer(strsplit(G$periods, ",")[[1]])
  for (p in per) {
    d <- units_of(mum |> filter(Crop == G$crop, Period == p), G$level)
    tab <- table(d$StripID, d$taxon); tabF <- table(d$Config, d$taxon)
    sc <- apply(tab, 1, sc_of); sc2 <- apply(tab, 1, sc_at2n); n <- rowSums(tab)
    C <- max(min(sc, na.rm = TRUE), 0.7)
    keep <- !is.na(sc2) & sc2 >= C & n >= 2          # reachable within 2n extrapolation
    excl[[length(excl) + 1]] <- data.frame(gid = G$gid, Period = p, C_target = C, StripID = names(n), n = n, SC = sc, included = keep)
    for (s in names(n)[keep]) {
      q <- qD_at(as.numeric(tab[s, ]), C)
      strip_rows[[length(strip_rows) + 1]] <- data.frame(gid = G$gid, Crop = G$crop, level = G$level, Period = p, StripID = s,
        n = n[s], SC = sc[s], C = C, q0 = q[1], q1 = q[2], q2 = q[3])
    }
    # field level (pooled strips) with hierarchical bootstrap (strips within field, individuals within strip)
    CF <- max(min(apply(tabF, 1, sc_of), na.rm = TRUE), 0.7)
    obs <- sapply(levels(d$Config), function(cf) qD_at(as.numeric(tabF[cf, ]), CF))
    boot <- mclapply(seq_len(as.integer(Sys.getenv("NBOOT_DIV", "2000"))), function(b) {
      sapply(levels(d$Config), function(cf) {
        ss <- unique(d$StripID[d$Config == cf]); pick <- sample(ss, length(ss), replace = TRUE)
        x <- unlist(lapply(pick, function(s) { v <- d$taxon[d$StripID == s]; sample(v, length(v), replace = TRUE) }))
        qD_at(as.numeric(table(factor(x, levels = colnames(tabF)))), CF)
      })
    }, mc.cores = 1)
    lr <- sapply(boot, function(m) log(m[, "Inter"] / m[, "Mono"]))
    for (qq in 1:3) field_rows[[length(field_rows) + 1]] <- data.frame(gid = G$gid, Crop = G$crop, level = G$level, Period = p,
      q = qq - 1, C = CF, n_Mono = sum(tabF["Mono", ]), n_Inter = sum(tabF["Inter", ]),
      qD_Mono = obs[qq, "Mono"], qD_Inter = obs[qq, "Inter"], ratio = obs[qq, "Inter"] / obs[qq, "Mono"],
      ratio_lo = exp(quantile(lr[qq, ], 0.025, na.rm = TRUE)), ratio_hi = exp(quantile(lr[qq, ], 0.975, na.rm = TRUE)))
    cat(G$gid, "P", p, "C =", round(C, 3), "strips kept", sum(keep), "\n")
  }
}
S <- bind_rows(strip_rows) |> left_join(mum |> distinct(StripID, Config, Position), by = "StripID") |>
  mutate(Config = factor(Config, levels = c("Mono", "Inter")), PeriodF = factor(Period))
write.csv(S, P("03_results/tables/T_diversity_strip_level.csv"), row.names = FALSE)
write.csv(bind_rows(excl), P("03_results/tables/T_diversity_inclusion.csv"), row.names = FALSE)
write.csv(bind_rows(field_rows), P("03_results/tables/T_diversity_field_level_bootstrap.csv"), row.names = FALSE)

# strip-level LMMs on log(qD): Config x Period, (1|Position) + (1|StripID); KR df (plan §5.3, §6②)
lmm_rows <- list()
for (gid in unique(S$gid)) for (qn in c("q0", "q1", "q2")) {
  d <- S |> filter(gid == !!gid) |> mutate(y = log(.data[[qn]])) |> droplevels()
  multiP <- nlevels(d$PeriodF) > 1
  f <- if (multiP) y ~ Config * PeriodF + (1 | Position) + (1 | StripID) else y ~ Config + (1 | Position)
  m <- suppressMessages(suppressWarnings(lmer(f, data = d)))
  saveRDS(m, P("03_results/models", paste0("M_", gid, "_", qn, ".rds")))
  e <- if (multiP) emmeans(m, ~ Config | PeriodF, lmer.df = "kenward-roger") else emmeans(m, ~ Config, lmer.df = "kenward-roger")
  cc <- contrast(e, list(Inter_vs_Mono = c(-1, 1))); ci <- as.data.frame(confint(cc)); tt <- as.data.frame(test(cc))
  lmm_rows[[length(lmm_rows) + 1]] <- data.frame(model_id = paste0("M_", gid, "_", qn), gid = gid, q = qn,
    Period = if (multiP) as.character(ci$PeriodF) else as.character(unique(d$Period)), n_strips = nrow(d),
    logratio = ci$estimate, SE = ci$SE, df_KR = ci$df, ratio = exp(ci$estimate), ratio_lo = exp(ci$lower.CL),
    ratio_hi = exp(ci$upper.CL), P_KR = tt$p.value, singular = isSingular(m))
}
L <- bind_rows(lmm_rows)
write.csv(L, P("03_results/tables/T_diversity_lmm_KR.csv"), row.names = FALSE)
print(L |> filter(q == "q1") |> mutate(across(where(is.numeric), ~ signif(.x, 3))))
