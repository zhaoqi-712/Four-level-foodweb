# 66_method_consistency.R — plan §6 consistency summary: for every R1–R4 Config contrast, the four inference methods
# side by side (① Wald, ② parametric bootstrap, ③ exact permutation, ④ Bayesian) plus the Bayesian prior sensitivity.
#
# Inputs : 03_results/tables/T_binomial_contrasts_wald.csv, T_param_bootstrap.csv, T_permutation_tests.csv, T_bayes_contrasts_main.csv, T_bayes_contrasts_sensitivity.csv
# Outputs: 03_results/tables/T_method_consistency.csv, T_bayes_prior_sensitivity_R1_R4.csv, T_bayes_prior_sensitivity_other.csv
# Run    : Rscript 02_scripts/66_method_consistency.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
T <- function(f) read.csv(P("03_results/tables", f), stringsAsFactors = FALSE)
W <- T("T_binomial_contrasts_wald.csv") |> filter(!grepl("^F2", response)) |>
  mutate(key_model = ifelse(model_id == "M_R3_oat_hostgenus", paste0(model_id, "_", sub("R3_hyper_", "", response)), model_id),
         Period = as.character(Period))
PB <- T("T_param_bootstrap.csv") |> mutate(Period = as.character(Period))
PT <- T("T_permutation_tests.csv") |> filter(scale == "empirical logit") |> mutate(Period = as.character(Period))
bayes_key <- function(B) B |> filter(quantity == "Config Inter-Mono") |>
  mutate(Period = ifelse(grepl("PeriodF", term), sub(".*PeriodF ", "", term), NA),
         key_model = ifelse(grepl("HostGenus", term), paste0(model_id, "_", sub(".*HostGenus ", "", term)), model_id)) |>
  filter(grepl("^M_R", model_id))
BM <- bayes_key(T("T_bayes_contrasts_main.csv"))
BS <- bayes_key(T("T_bayes_contrasts_sensitivity.csv"))
single <- W |> group_by(key_model) |> summarise(only = if (n() == 1) Period[1] else NA, .groups = "drop")
fixP <- function(B) B |> left_join(single, by = "key_model") |> mutate(Period = coalesce(Period, only)) |> select(-only)
BM <- fixP(BM); BS <- fixP(BS)
cell <- function(est, lo, hi) ifelse(is.na(est), "NA", sprintf("%.2g (%.2g–%.2g)", est, lo, hi))
X <- W |> select(key_model, model_id, response, Period, OR, OR_lo, OR_hi, P_wald, estimable) |>
  left_join(PB |> select(model_id, Period, OR_pb_lo, OR_pb_hi, P_pbLRT_overall_Config), by = c("model_id", "Period")) |>
  left_join(PT |> select(model_id, Period, P_signflip, P_relabel, obs_diff), by = c("model_id", "Period")) |>
  left_join(BM |> select(key_model, Period, B_OR = OR, B_lo = OR_lo, B_hi = OR_hi, B_Plt0 = P_lt0), by = c("key_model", "Period")) |>
  mutate(dir_wald = ifelse(estimable, sign(log(OR)), NA), dir_perm = sign(obs_diff), dir_bayes = sign(log(B_OR)),
         excl_wald = estimable & (OR_lo > 1 | OR_hi < 1), excl_pb = OR_pb_lo > 1 | OR_pb_hi < 1,
         perm_min = pmin(P_signflip, P_relabel, na.rm = TRUE), excl_bayes = B_lo > 1 | B_hi < 1,
         directions_agree = mapply(function(...) { v <- na.omit(c(...)); length(unique(v)) <= 1 }, dir_wald, dir_perm, dir_bayes),
         n_methods_excluding_null = rowSums(cbind(excl_wald, excl_pb, perm_min <= 0.05, excl_bayes), na.rm = TRUE),
         consistency = case_when(directions_agree & n_methods_excluding_null >= 3 ~ "consistent: clear",
                                 directions_agree & n_methods_excluding_null >= 1 ~ "direction consistent; precision method-dependent -> downgrade",
                                 directions_agree ~ "direction consistent; all intervals include null",
                                 TRUE ~ "directions disagree -> uncertain"),
         Wald = cell(OR, OR_lo, OR_hi), PBoot = cell(OR, OR_pb_lo, OR_pb_hi), Bayes = cell(B_OR, B_lo, B_hi))
write.csv(X, P("03_results/tables/T_method_consistency.csv"), row.names = FALSE)
# prior sensitivity: posterior OR (95% CrI) per prior, wide
PS <- bind_rows(BM |> mutate(prior = "main"), BS) |> mutate(txt = cell(OR, OR_lo, OR_hi)) |>
  select(key_model, Period, prior, txt) |> tidyr::pivot_wider(names_from = prior, values_from = txt)
OTHER <- bind_rows(T("T_bayes_contrasts_main.csv") |> mutate(prior = "main"), T("T_bayes_contrasts_sensitivity.csv")) |>
  filter(!grepl("^M_R", model_id) | quantity != "Config Inter-Mono") |> mutate(txt = cell(OR, OR_lo, OR_hi)) |>
  select(model_id, term, prior, txt) |> tidyr::pivot_wider(names_from = prior, values_from = txt)
write.csv(PS, P("03_results/tables/T_bayes_prior_sensitivity_R1_R4.csv"), row.names = FALSE)
write.csv(OTHER, P("03_results/tables/T_bayes_prior_sensitivity_other.csv"), row.names = FALSE)
print(X |> select(key_model, Period, Wald, PBoot, P_signflip, P_relabel, Bayes, B_Plt0, consistency) |> as.data.frame(), right = FALSE)
print(as.data.frame(PS))
