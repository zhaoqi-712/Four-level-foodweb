# 80_reconcile_thesis.R — plan §13 / S8: replicate the original model structure (individual-level binomial GLMM or
# strip-level LMM with (1|Strip) where Strip = position shared by both fields; type-II Wald chi2), then line up
# thesis value, S8 replication and new main analysis for every testable claim in S0_fact_table.csv.
#
# Inputs : 03_results/tables/S0_fact_table.csv (thesis values; not public), U_strip_week_counts.csv, model tables; 01_clean_data/mummies_clean.csv
# Outputs: 03_results/tables/T_S8_original_structure.csv, T_reconciliation_thesis_vs_reanalysis.csv
# Run    : Rscript 02_scripts/80_reconcile_thesis.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
suppressPackageStartupMessages({library(lme4); library(car)})
mum <- read_mum()
U <- read.csv(P("03_results/tables/U_strip_week_counts.csv")) |> fac()
H <- function(x) { p <- x[x > 0] / sum(x); -sum(p * log(p)) }   # Shannon H (natural log), as in the thesis

chi_config <- function(m) { a <- Anova(m, type = "II", test.statistic = "Chisq"); r <- grep("^Config$", rownames(a))
  c(chi2 = a$Chisq[r], P = a$`Pr(>Chisq)`[r]) }
# binomial: aggregated strip x week counts give the same likelihood as the individual-level Bernoulli GLMM
s8_bin <- function(resp, crop, per, form) {
  d <- U |> filter(response == resp, Crop == crop, Period %in% per, n > 0) |> droplevels()
  m <- tryCatch(glmer(as.formula(paste("cbind(y, n - y) ~", form)), data = d, family = binomial), error = function(e) NULL)
  if (is.null(m)) return(c(chi2 = NA, P = NA)); chi_config(m) }
B <- tribble(~key, ~resp, ~crop, ~per, ~form,
  "oat_R1", "R1_primary_rate", "Oat", c(1, 2), "Config*PeriodF + (1|Position)",
  "oat_specAph", "R4_oat_specialistAphidius", "Oat", c(1, 2), "Config*PeriodF + (1|Position)",
  "oat_Ephedrus", "R4_oat_Ephedrus_emerged", "Oat", c(1, 2), "Config*PeriodF + (1|Position)",
  "oat_R2", "R2_hyper_rate", "Oat", 2, "Config + (1|Position)",
  "oat_R3_Aphidius", "R3_hyper_Aphidius", "Oat", 2, "Config + (1|Position)",
  "oat_R3_Ephedrus", "R3_hyper_Ephedrus", "Oat", 2, "Config + (1|Position)",
  "oat_Alloxysta", "R4_oat_Alloxysta", "Oat", 2, "Config + (1|Position)",
  "oat_Dendrocerus", "R4_oat_Dendrocerus", "Oat", 2, "Config + (1|Position)",
  "cab_R1", "R1_primary_rate", "Cabbage", c(1, 2), "Config + (1|PeriodF) + (1|Position)",
  "cab_Drapae", "R4_cab_Drapae", "Cabbage", c(1, 2), "Config + (1|PeriodF) + (1|Position)",
  "cab_R2", "R2_hyper_rate", "Cabbage", c(2, 3), "Config + (1|PeriodF) + (1|Position)",
  "cab_true", "R4_cab_trueHyper", "Cabbage", c(2, 3), "Config + (1|PeriodF) + (1|Position)",
  "cab_Afusc", "R4_cab_Afuscicornis", "Cabbage", c(2, 3), "Config + (1|PeriodF) + (1|Position)",
  "cab_Asaphes", "R4_cab_Asaphes", "Cabbage", c(2, 3), "Config + (1|PeriodF) + (1|Position)",
  "cab_Asaphesinae", "R4_cab_Asaphesinae_amongPseudo", "Cabbage", c(2, 3), "Config + (1|PeriodF) + (1|Position)")
s8 <- bind_rows(lapply(seq_len(nrow(B)), function(i) data.frame(key = B$key[i], t(s8_bin(B$resp[i], B$crop[i], B$per[[i]], B$form[i])))))

# strip-level descriptors (raw, strips with n > 5 as in the original scripts; aphid H from primary-emerged records, as there)
nr <- read.csv(P("03_results/tables/T_network_metric_vs_n.csv")) |> mutate(ID = ID * log(2))   # bipartite uses ln
desc <- function(crop, fate, col, per) mum |> filter(Crop == crop, Period %in% per, if (is.null(fate)) TRUE else Fate == fate) |>
  group_by(StripID, Config, Position, Period) |> summarise(H = H(table(.data[[col]])), n = n(), .groups = "drop")
s8_lmm <- function(key, d, v, form) {
  d <- d |> filter(n > 5, is.finite(.data[[v]])) |> mutate(Config = factor(Config, levels = c("Mono", "Inter")), PeriodF = factor(Period), yv = .data[[v]])
  m <- tryCatch(suppressMessages(lmer(as.formula(paste("yv ~", form)), data = d)), error = function(e) NULL)
  if (is.null(m)) return(data.frame(key = key, chi2 = NA, P = NA))
  data.frame(key = key, t(chi_config(m)))
}
web <- function(wid, per) nr |> filter(wid == !!wid, Period %in% per) |> left_join(mum |> distinct(StripID, Position), by = "StripID")
s8 <- bind_rows(s8,
  s8_lmm("oat_H_aphid", desc("Oat", "primary_emerged", "Aphid", 1:2), "H", "Config*PeriodF + (1|Position)"),
  s8_lmm("oat_H_primary", desc("Oat", "primary_emerged", "Parasitoid", 1:2), "H", "Config*PeriodF + (1|Position)"),
  s8_lmm("oat_LD_primary", web("W_oat_aphid_primary", 1:2), "LD", "Config*PeriodF + (1|Position)"),
  s8_lmm("oat_G_primary", web("W_oat_aphid_primary", 1:2), "G", "Config*PeriodF + (1|Position)"),
  s8_lmm("oat_V_primary", web("W_oat_aphid_primary", 1:2), "V", "Config*PeriodF + (1|Position)"),
  s8_lmm("oat_ID_primary", web("W_oat_aphid_primary", 1:2), "ID", "Config*PeriodF + (1|Position)"),
  s8_lmm("oat_H_hyper", desc("Oat", "hyper_emerged", "Hyperparasitoid", 2), "H", "Config + (1|Position)"),
  s8_lmm("oat_LD_hyper", web("W_oat_primary_hyper", 2), "LD", "Config + (1|Position)"),
  s8_lmm("oat_G_hyper", web("W_oat_primary_hyper", 2), "G", "Config + (1|Position)"),
  s8_lmm("oat_V_hyper", web("W_oat_primary_hyper", 2), "V", "Config + (1|Position)"),
  s8_lmm("oat_ID_hyper", web("W_oat_primary_hyper", 2), "ID", "Config + (1|Position)"),
  s8_lmm("cab_H_aphid", desc("Cabbage", "primary_emerged", "Aphid", 1:2), "H", "Config + (1|PeriodF) + (1|Position)"),
  s8_lmm("cab_H_primary", desc("Cabbage", "primary_emerged", "Parasitoid", 1:2), "H", "Config + (1|PeriodF) + (1|Position)"),
  s8_lmm("cab_LD_primary", web("W_cab_aphid_primary", 1:2), "LD", "Config + (1|PeriodF) + (1|Position)"),
  s8_lmm("cab_G_primary", web("W_cab_aphid_primary", 1:2), "G", "Config + (1|PeriodF) + (1|Position)"),
  s8_lmm("cab_V_primary", web("W_cab_aphid_primary", 1:2), "V", "Config + (1|PeriodF) + (1|Position)"),
  s8_lmm("cab_ID_primary", web("W_cab_aphid_primary", 1:2), "ID", "Config + (1|PeriodF) + (1|Position)"),
  s8_lmm("cab_H_hyper", desc("Cabbage", "hyper_emerged", "Hyperparasitoid", 2:3), "H", "Config + (1|PeriodF) + (1|Position)"),
  s8_lmm("cab_LD_hyper", web("W_cab_aphid_hyper", 2:3), "LD", "Config + (1|PeriodF) + (1|Position)"),
  s8_lmm("cab_G_hyper", web("W_cab_aphid_hyper", 2:3), "G", "Config + (1|PeriodF) + (1|Position)"),
  s8_lmm("cab_V_hyper", web("W_cab_aphid_hyper", 2:3), "V", "Config + (1|PeriodF) + (1|Position)"),
  s8_lmm("cab_ID_hyper", web("W_cab_aphid_hyper", 2:3), "ID", "Config + (1|PeriodF) + (1|Position)"))
write.csv(s8, P("03_results/tables/T_S8_original_structure.csv"), row.names = FALSE)

## reconciliation table -----------------------------------------------------------------------------
fact <- read.csv(P("03_results/tables/S0_fact_table.csv"), stringsAsFactors = FALSE)
map <- tribble(~fact_id, ~key, ~thesis_chi2, ~new_model, ~new_period,
  "F16", "oat_R1", 6.8295, "M_R1_oat", "1;2", "F17", "oat_specAph", 0.1833, "M_R4_oat_specAph", "1;2",
  "F18", "oat_Ephedrus", 1.0356, "M_R4_oat_Ephedrus", "1;2", "F19", "oat_H_aphid", 31.5725, "M_D_oat_aphid_q1", "1;2",
  "F20", "oat_H_primary", 2.0898, "M_D_oat_primary_q1", "1;2", "F21", "oat_LD_primary", 0.6233, "M_W_oat_aphid_primary_rar_LD", "1;2",
  "F22", "oat_G_primary", 9.4220, "M_W_oat_aphid_primary_rar_G", "1;2", "F23", "oat_V_primary", 0.0116, "M_W_oat_aphid_primary_rar_V", "1;2",
  "F24", "oat_ID_primary", 7.6780, "M_W_oat_aphid_primary_rar_ID", "1;2", "F27", "oat_R2", 5.2932, "M_R2_oat", "2",
  "F28", "oat_R3_Aphidius", 3.9097, "M_R3_oat_hostgenus", "2", "F29", "oat_R3_Ephedrus", 1.3634, "M_R3_oat_hostgenus", "2",
  "F30", "oat_Alloxysta", 6.0363, "M_R4_oat_Alloxysta", "2", "F31", "oat_Dendrocerus", 4.7590, "M_R4_oat_Dendrocerus", "2",
  "F32a", "oat_H_hyper", 0.6226, "M_D_oat_hyper_q1", "2", "F32b", "oat_LD_hyper", 1.4572, "M_W_oat_primary_hyper_rar_LD", "2",
  "F32c", "oat_G_hyper", 0.0351, "M_W_oat_primary_hyper_rar_G", "2", "F32d", "oat_V_hyper", 1.5036, "M_W_oat_primary_hyper_rar_V", "2",
  "F32e", "oat_ID_hyper", 0.1677, "M_W_oat_primary_hyper_rar_ID", "2",
  "F40", "cab_R1", 0.9910, "M_R1_cab", "1;2;3", "F41", "cab_Drapae", 0.0878, "M_R4_cab_Drapae", "1;2;3",
  "F42a", "cab_H_aphid", 1.3597, "M_D_cab_aphid_q1", "1;2;3", "F42b", "cab_H_primary", 0.1001, "M_D_cab_primary_q1", "1;2;3",
  "F42c", "cab_LD_primary", 0.2047, "M_W_cab_aphid_primary_rar_LD", "1;2;3", "F42d", "cab_G_primary", 0.3341, "M_W_cab_aphid_primary_rar_G", "1;2;3",
  "F42e", "cab_V_primary", 0.0125, "M_W_cab_aphid_primary_rar_V", "1;2;3", "F42f", "cab_ID_primary", 0.4727, "M_W_cab_aphid_primary_rar_ID", "1;2;3",
  "F43", "cab_R2", 1.6052, "M_R2_cab", "1;2;3", "F44", "cab_true", 0.8020, "M_R4_cab_true", "1;2;3",
  "F45", "cab_Afusc", 0.5979, "M_R4_cab_Afusc", "1;2;3", "F46", "cab_Asaphes", 11.8320, "M_R4_cab_Asaphes", "1;2;3",
  "F47", "cab_Asaphesinae", 15.8290, "M_R4_cab_Asaphesinae", "1;2;3", "F48", "cab_Asaphesinae", 11.8320, "M_R4_cab_Asaphesinae", "1;2;3",
  "F49", "cab_H_hyper", 8.1915, "M_D_cab_hyper_q1", "1;2;3", "F50", "cab_LD_hyper", 5.7267, "M_W_cab_aphid_hyper_rar_LD", "1;2;3",
  "F51", "cab_G_hyper", 2.5246, "M_W_cab_aphid_hyper_rar_G", "1;2;3", "F52", "cab_V_hyper", 5.0198, "M_W_cab_aphid_hyper_rar_V", "1;2;3",
  "F53", "cab_ID_hyper", 8.3702, "M_W_cab_aphid_hyper_rar_ID", "1;2;3")
# new main estimates (one compact string per claim: ratio or OR with 95% CI, per period)
W <- read.csv(P("03_results/tables/T_binomial_contrasts_wald.csv"))
newb <- W |> filter(!grepl("^F2", response)) |> mutate(model_id = ifelse(model_id == "M_R3_oat_hostgenus", paste0(model_id, "_", sub("R3_hyper_", "", response)), model_id),
  txt = ifelse(estimable, sprintf("P%s OR %.2g (%.2g–%.2g)", Period, OR, OR_lo, OR_hi), sprintf("P%s not estimable (separation)", Period))) |>
  group_by(model_id) |> summarise(new_main = paste(txt, collapse = "; "), .groups = "drop")
Dv <- read.csv(P("03_results/tables/T_diversity_lmm_KR.csv")) |> mutate(txt = sprintf("P%s ratio %.2g (%.2g–%.2g)", Period, ratio, ratio_lo, ratio_hi)) |>
  group_by(model_id) |> summarise(new_main = paste(txt, collapse = "; "), .groups = "drop")
Nw <- read.csv(P("03_results/tables/T_network_lmm_KR.csv")) |>
  mutate(txt = ifelse(scale == "log ratio", sprintf("P%s ratio %.2g (%.2g–%.2g)", Period, exp(estimate), exp(lo), exp(hi)),
                      sprintf("P%s diff %.2g (%.2g–%.2g)", Period, estimate, lo, hi))) |>
  group_by(model_id) |> summarise(new_main = paste(txt, collapse = "; "), .groups = "drop")
newall <- bind_rows(newb, Dv, Nw)
map <- map |> mutate(new_model = ifelse(key == "oat_R3_Aphidius", "M_R3_oat_hostgenus_Aphidius", ifelse(key == "oat_R3_Ephedrus", "M_R3_oat_hostgenus_Ephedrus", new_model)))
R <- map |> left_join(s8, by = "key") |> rename(S8_chi2 = chi2, S8_P = P) |>
  left_join(newall, by = c("new_model" = "model_id")) |>
  left_join(fact |> select(fact_id, claim_or_value, direction_Inter_vs_Mono, thesis_P = P), by = c("fact_id" = "fact_id")) |>
  mutate(fact_base = sub("[a-f]$", "", fact_id)) |>
  left_join(fact |> select(fact_id, claim_or_value, direction_Inter_vs_Mono, P), by = c("fact_base" = "fact_id"), suffix = c("", "_base")) |>
  mutate(claim = coalesce(claim_or_value, claim_or_value_base), thesis_direction = coalesce(direction_Inter_vs_Mono, direction_Inter_vs_Mono_base),
         S8_reproduces_thesis = ifelse(is.na(S8_chi2), NA, abs(S8_chi2 - thesis_chi2) <= pmax(0.1 * thesis_chi2, 0.5))) |>
  select(fact_id, claim, thesis_direction, thesis_chi2, S8_chi2, S8_P, S8_reproduces_thesis, new_model, new_main)
write.csv(R, P("03_results/tables/T_reconciliation_thesis_vs_reanalysis.csv"), row.names = FALSE)
print(R |> select(fact_id, thesis_chi2, S8_chi2, S8_P, S8_reproduces_thesis), n = 60)
