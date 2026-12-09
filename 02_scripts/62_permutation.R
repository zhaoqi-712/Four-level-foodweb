# 62_permutation.R — plan §6 ③ exact permutation tests on strip x period summaries (run after 40/41)
#
# Inputs : 03_results/tables/U_strip_week_counts.csv, T_diversity_strip_level.csv, T_network_strip_level.csv
# Outputs: 03_results/tables/T_permutation_tests.csv
# Run    : Rscript 02_scripts/62_permutation.R   (from the project root; or via 02_scripts/99_run_all.R)
#
# Steps:
#   1. Summarise every strip in every period on the scale its model uses: empirical logit log((y + 0.5) / (n - y + 0.5))
#      for binomial responses, log qD for Hill numbers, log or untransformed rarefied network metrics and z scores.
#   2. Observed statistic = mean(Inter strips) - mean(Mono strips).
#   3. Sign-flip test: the 4 position-matched differences with all 2^4 = 16 sign combinations (paired).
#   4. Relabelling test: all C(8, 4) = 70 ways of assigning 4 of the 8 strips to "Inter" (unpaired).
#   P = share of permutations with |statistic| >= |observed|. Because each field is one unit, these tests ask
#   whether the difference between fields is larger than the variation among strips, not whether intercropping
#   has an effect; the smallest attainable two-sided P is 0.125 (sign-flip) and 0.029 (relabelling).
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
getd <- function(s) { per <- as.integer(strsplit(s$periods, ";")[[1]])
  U |> filter(response == s$response, Crop == s$crop, Period %in% per, n > 0) |> droplevels() }

## ③ exact permutation tests on strip x period summaries ---------------------------------------
perm_test <- function(v) {          # v: data.frame Position, Config, value (one row per strip)
  v <- v[is.finite(v$value), ]
  mono <- v[v$Config == "Mono", ]; inter <- v[v$Config == "Inter", ]
  obs <- mean(inter$value) - mean(mono$value)
  # (i) paired sign-flip within Position (only complete pairs)
  pr <- merge(mono, inter, by = "Position"); dpos <- pr$value.y - pr$value.x; np <- length(dpos)
  P_pair <- if (np >= 2) { sg <- as.matrix(expand.grid(rep(list(c(-1, 1)), np))); st <- abs(sg %*% dpos / np)
    mean(st >= abs(mean(dpos)) - 1e-12) } else NA
  # (ii) unpaired relabelling, all C(n, n_inter) assignments
  allv <- v$value; ni <- nrow(inter); cmb <- combn(length(allv), ni)
  st2 <- apply(cmb, 2, function(ix) mean(allv[ix]) - mean(allv[-ix]))
  P_unp <- mean(abs(st2) >= abs(obs) - 1e-12)
  data.frame(obs_diff = obs, n_pairs = np, n_signflip = if (np >= 2) 2^np else NA, P_signflip = P_pair,
             n_relabel = ncol(cmb), P_relabel = P_unp, n_Mono = nrow(mono), n_Inter = ni)
}
pt <- list()
# binomial responses: empirical logit of strip x period totals
for (i in seq_len(nrow(spec))) {
  s <- spec[i, ]; d <- getd(s)
  sp <- d |> group_by(Period, Position, Config) |> summarise(y = sum(y), n = sum(n), .groups = "drop") |>
    mutate(value = log((y + 0.5) / (n - y + 0.5)))
  for (p in unique(sp$Period)) pt[[length(pt) + 1]] <- cbind(model_id = s$model_id, scale = "empirical logit", Period = p, perm_test(sp[sp$Period == p, ]))
}
# diversity (log qD) and networks
dv <- read.csv(P("03_results/tables/T_diversity_strip_level.csv"))
for (g in unique(dv$gid)) for (q in c("q0", "q1", "q2")) for (p in unique(dv$Period[dv$gid == g])) {
  x <- dv |> filter(gid == g, Period == p) |> transmute(Position, Config, value = log(.data[[q]]))
  pt[[length(pt) + 1]] <- cbind(model_id = paste0("M_", g, "_", q), scale = "log qD", Period = p, perm_test(x)) }
if (file.exists(P("03_results/tables/T_network_strip_level.csv"))) {
  nw <- read.csv(P("03_results/tables/T_network_strip_level.csv")) |> filter(included)
  for (w in unique(nw$wid)) for (v in grep("^rar_|^zPat_|^zVaz_", names(nw), value = TRUE)) for (p in unique(nw$Period[nw$wid == w])) {
    x <- nw |> filter(wid == w, Period == p) |> transmute(Position, Config, value = if (v %in% c("rar_G", "rar_V", "rar_LD")) log(.data[[v]]) else .data[[v]])
    if (sum(is.finite(x$value)) < 4 || length(unique(x$Config[is.finite(x$value)])) < 2) next
    pt[[length(pt) + 1]] <- cbind(model_id = paste0("M_", w, "_", v), scale = v, Period = p, perm_test(x)) }
}
write.csv(bind_rows(pt), P("03_results/tables/T_permutation_tests.csv"), row.names = FALSE)
cat("permutation rows:", length(pt), "\n")
