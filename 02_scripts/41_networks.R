# 41_networks.R — R6 quantitative network metrics: raw, rarefied, null-model z; strip-level LMM (KR) and
# field-level hierarchical bootstrap (plan §5)
#
# Inputs : 01_clean_data/mummies_clean.csv
# Outputs: 03_results/tables/T_network_strip_level.csv, T_network_lmm_KR.csv, T_network_field_level_bootstrap.csv, T_network_metric_vs_n.csv
# Run    : Rscript 02_scripts/41_networks.R   (from the project root; or via 02_scripts/99_run_all.R)
#
# Steps (for each web type x period):
#   1. Quantitative web per strip: lower level (aphid species, or primary-parasitoid host genus) x higher level.
#   2. Weighted generality G, vulnerability V, linkage density LD = (G + V) / 2, interaction diversity ID
#      (Shannon of link weights, base 2) and H2'. G and V are checked against bipartite::networklevel at start-up.
#   3. Rarefaction: each strip is subsampled without replacement to the group minimum (at least 8 interactions;
#      strips below that are excluded) NRARE times and the metrics averaged.
#   4. Null models: NNULL Patefield (r2dtable, fixed marginal totals) and vaznull (fixed totals and connectance)
#      webs; z = (observed - null mean) / null SD.
#   5. Field level: pooled web per field rarefied to the smaller field; hierarchical bootstrap (strips, then
#      individuals; NBOOT_NET replicates) for the 95% interval of the ratio Inter / Mono.
#   6. Raw metrics against sample size for every strip (supplementary figure).
#   7. Strip-level LMMs as in 40_diversity.R: log scale for rarefied G, V and LD (ratios), untransformed for
#      rarefied ID, H2' and the z scores (differences); Kenward-Roger.
source("02_scripts/00_helpers.R")
suppressPackageStartupMessages({library(bipartite); library(lme4); library(lmerTest)})
mum <- read_mum()
NNULL <- as.integer(Sys.getenv("NNULL", "1000")); NRARE <- as.integer(Sys.getenv("NRARE", "1000")); NBOOT <- as.integer(Sys.getenv("NBOOT_NET", "2000")); NMIN_FLOOR <- 8

# --- weighted metrics (Bersier et al. 2002 as implemented in bipartite::networklevel) -------------
H2b <- function(p) { p <- p[p > 0]; -sum(p * log2(p)) }
metrics <- function(w) {          # w: lower (rows) x higher (cols) counts
  w <- w[rowSums(w) > 0, colSums(w) > 0, drop = FALSE]; tot <- sum(w)
  if (tot == 0) return(c(G = NA, V = NA, LD = NA, ID = NA, H2 = NA))
  cs <- colSums(w); rs <- rowSums(w)
  nN <- apply(w, 2, function(x) 2^H2b(x / sum(x)))    # effective no. of lower partners per higher sp.
  nP <- apply(w, 1, function(x) 2^H2b(x / sum(x)))
  G <- sum(cs / tot * nN); V <- sum(rs / tot * nP)
  H2 <- if (nrow(w) > 1 && ncol(w) > 1) tryCatch(unname(H2fun(w, H2_integer = TRUE)[1]), error = function(e) NA) else NA
  c(G = G, V = V, LD = (G + V) / 2, ID = H2b(as.vector(w) / tot), H2 = H2)
}
# check against bipartite on one web
w_test <- matrix(c(10, 2, 0, 3, 5, 1, 0, 4, 6), 3)
nl <- networklevel(w_test, index = c("generality", "linkage density"))
stopifnot(abs(metrics(w_test)["G"] - nl["generality.HL"]) < 1e-8, abs(metrics(w_test)["V"] - nl["vulnerability.LL"]) < 1e-8)

webs <- tribble(~wid, ~crop, ~lower, ~higher, ~fate, ~periods,
  "W_oat_aphid_primary", "Oat", "Aphid", "Parasitoid", "primary_emerged", "1,2",
  "W_oat_primary_hyper", "Oat", "HostGenus", "Hyperparasitoid", "hyper_emerged", "2",
  "W_cab_aphid_primary", "Cabbage", "Aphid", "Parasitoid", "primary_emerged", "1,2,3",
  "W_cab_aphid_hyper", "Cabbage", "Aphid", "Hyperparasitoid", "hyper_emerged", "1,2,3")
mk <- function(d, lo, hi, L, H) table(factor(d[[lo]], levels = L), factor(d[[hi]], levels = H))
rare <- function(d, lo, hi, L, H, n) { i <- sample(nrow(d), n); mk(d[i, ], lo, hi, L, H) }

set.seed(SEED)
strip_rows <- list(); field_rows <- list(); nrel <- list()
mnames <- c("G", "V", "LD", "ID", "H2")
for (k in seq_len(nrow(webs))) {
  W <- webs[k, ]
  for (p in as.integer(strsplit(W$periods, ",")[[1]])) {
    d <- mum |> filter(Crop == W$crop, Period == p, Fate == W$fate)
    L <- sort(unique(d[[W$lower]])); H <- sort(unique(d[[W$higher]]))
    ns <- table(factor(d$StripID, levels = sort(unique(mum$StripID[mum$Crop == W$crop]))))
    nmin <- max(min(ns), NMIN_FLOOR)
    for (s in names(ns)) {
      ds <- d[d$StripID == s, ]; n <- nrow(ds)
      raw <- if (n >= 2) metrics(mk(ds, W$lower, W$higher, L, H)) else setNames(rep(NA, 5), mnames)
      nrel[[length(nrel) + 1]] <- data.frame(wid = W$wid, Period = p, StripID = s, n = n, t(raw))
      if (n < nmin) { strip_rows[[length(strip_rows) + 1]] <- data.frame(wid = W$wid, Period = p, StripID = s, n = n, nmin = nmin,
                                                                          included = FALSE); next }
      rr <- replicate(NRARE, metrics(rare(ds, W$lower, W$higher, L, H, nmin)))
      w <- mk(ds, W$lower, W$higher, L, H); w <- w[rowSums(w) > 0, colSums(w) > 0, drop = FALSE]
      zs <- function(nulls) { nm <- sapply(nulls, metrics)[1:4, , drop = FALSE]
        (raw[1:4] - rowMeans(nm, na.rm = TRUE)) / apply(nm, 1, sd, na.rm = TRUE) }
      z_pat <- if (nrow(w) > 1 && ncol(w) > 1) zs(r2dtable(NNULL, rowSums(w), colSums(w))) else rep(NA, 4)
      z_vaz <- if (nrow(w) > 1 && ncol(w) > 1) tryCatch(zs(vaznull(NNULL, w)), error = function(e) rep(NA, 4)) else rep(NA, 4)
      strip_rows[[length(strip_rows) + 1]] <- data.frame(wid = W$wid, Period = p, StripID = s, n = n, nmin = nmin, included = TRUE,
        setNames(as.list(raw), paste0("raw_", mnames)), setNames(as.list(rowMeans(rr, na.rm = TRUE)), paste0("rar_", mnames)),
        setNames(as.list(z_pat), paste0("zPat_", mnames[1:4])), setNames(as.list(z_vaz), paste0("zVaz_", mnames[1:4])))
    }
    # field level: pooled web per field; common n = smaller field; hierarchical bootstrap of log ratios
    nf <- table(d$Config); ncom <- min(nf)
    if (ncom >= NMIN_FLOOR) {
      obs <- sapply(c("Mono", "Inter"), function(cf) metrics(mk(d[d$Config == cf, ], W$lower, W$higher, L, H)))
      obs_r <- sapply(c("Mono", "Inter"), function(cf) rowMeans(replicate(NRARE, metrics(rare(d[d$Config == cf, ], W$lower, W$higher, L, H, ncom))), na.rm = TRUE))
      bt <- replicate(NBOOT, {
        v <- sapply(c("Mono", "Inter"), function(cf) {
          ss <- unique(d$StripID[d$Config == cf]); pick <- sample(ss, length(ss), replace = TRUE)
          db <- do.call(rbind, lapply(pick, function(s) { x <- d[d$StripID == s, ]; x[sample(nrow(x), nrow(x), TRUE), , drop = FALSE] }))
          if (nrow(db) < ncom) return(rep(NA, 5)); metrics(rare(db, W$lower, W$higher, L, H, ncom)) })
        log(v[, "Inter"] / v[, "Mono"]) })
      for (j in seq_along(mnames)) field_rows[[length(field_rows) + 1]] <- data.frame(wid = W$wid, Period = p, metric = mnames[j],
        n_Mono = nf[["Mono"]], n_Inter = nf[["Inter"]], n_common = ncom, raw_Mono = obs[j, "Mono"], raw_Inter = obs[j, "Inter"],
        rar_Mono = obs_r[j, "Mono"], rar_Inter = obs_r[j, "Inter"], ratio = obs_r[j, "Inter"] / obs_r[j, "Mono"],
        ratio_lo = exp(quantile(bt[j, ], 0.025, na.rm = TRUE)), ratio_hi = exp(quantile(bt[j, ], 0.975, na.rm = TRUE)))
    }
    cat(W$wid, "P", p, "nmin", nmin, "strips used", sum(ns >= nmin), "\n")
  }
}
S <- bind_rows(strip_rows) |> left_join(mum |> distinct(StripID, Config, Position), by = "StripID") |>
  mutate(Config = factor(Config, levels = c("Mono", "Inter")), PeriodF = factor(Period))
write.csv(S, P("03_results/tables/T_network_strip_level.csv"), row.names = FALSE)
write.csv(bind_rows(field_rows), P("03_results/tables/T_network_field_level_bootstrap.csv"), row.names = FALSE)
write.csv(bind_rows(nrel) |> left_join(mum |> distinct(StripID, Config), by = "StripID"),
          P("03_results/tables/T_network_metric_vs_n.csv"), row.names = FALSE)

# strip-level LMMs: rarefied (log for G,V,LD; ID and H2 untransformed) and null-model z (difference)
lmm <- list(); Si <- S |> filter(included)
for (wid in unique(Si$wid)) for (v in c(paste0("rar_", mnames), paste0("zPat_", mnames[1:4]), paste0("zVaz_", mnames[1:4]))) {
  d <- Si |> filter(wid == !!wid) |> droplevels()
  logit <- v %in% c("rar_G", "rar_V", "rar_LD")
  d$y <- if (logit) log(d[[v]]) else d[[v]]; d <- d[is.finite(d$y), ]
  if (nrow(d) < 4 || length(unique(d$Config)) < 2 || sd(d$y) == 0) next
  multiP <- nlevels(droplevels(d$PeriodF)) > 1
  if (multiP && any(table(d$Config, d$PeriodF) == 0)) { d <- d[d$PeriodF %in% names(which(apply(table(d$Config, d$PeriodF) > 0, 2, all))), ] |> droplevels(); multiP <- nlevels(d$PeriodF) > 1 }
  f <- if (multiP) y ~ Config * PeriodF + (1 | Position) + (1 | StripID) else y ~ Config + (1 | Position)
  m <- tryCatch(suppressMessages(suppressWarnings(lmer(f, data = d))), error = function(e) NULL); if (is.null(m)) next
  e <- if (multiP) emmeans(m, ~ Config | PeriodF, lmer.df = "kenward-roger") else emmeans(m, ~ Config, lmer.df = "kenward-roger")
  cc <- contrast(e, list(Inter_vs_Mono = c(-1, 1))); ci <- as.data.frame(confint(cc)); tt <- as.data.frame(test(cc))
  lmm[[length(lmm) + 1]] <- data.frame(model_id = paste0("M_", wid, "_", v), wid = wid, variable = v, scale = ifelse(logit, "log ratio", "difference"),
    Period = if (multiP) as.character(ci$PeriodF) else as.character(unique(d$Period)), n_strips = nrow(d),
    estimate = ci$estimate, SE = ci$SE, df_KR = ci$df, lo = ci$lower.CL, hi = ci$upper.CL, P_KR = tt$p.value, singular = isSingular(m))
}
Lm <- bind_rows(lmm)
write.csv(Lm, P("03_results/tables/T_network_lmm_KR.csv"), row.names = FALSE)
print(Lm |> filter(grepl("^rar_|^zPat", variable)) |> mutate(across(where(is.numeric), ~ signif(.x, 3))) |> select(wid, variable, Period, n_strips, estimate, lo, hi, P_KR))
