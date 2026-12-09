# 90_multiplicity.R — plan §9: Holm (main) and BH (supplementary) adjustment within families A–F
#
# Inputs : 03_results/tables/T_binomial_contrasts_wald.csv, T_diversity_lmm_KR.csv, T_network_lmm_KR.csv, T_coupling_*.csv, T_differences_F.csv
# Outputs: 03_results/tables/T_multiplicity.csv
# Run    : Rscript 02_scripts/90_multiplicity.R   (from the project root; or via 02_scripts/99_run_all.R)
#
# Steps:
#   1. Collect the P values of all pre-specified tests into families: A rates (R1-R3), B taxon shares (R4),
#      C diversity (q = 1), D rarefied network metrics, E coupling (PERMANOVA Crop x Config, cross-crop shares),
#      F the five differences F1-F5. Non-estimable contrasts enter with P = NA.
#   2. Holm (main) and Benjamini-Hochberg (supplementary) adjustment within each family.
source("02_scripts/00_helpers.R")
T <- function(f) read.csv(P("03_results/tables", f), stringsAsFactors = FALSE)
W <- T("T_binomial_contrasts_wald.csv")
A <- W |> filter(family == "A") |> transmute(family = "A", model_id, test = response, Period = as.character(Period), estimate = logOR, P = ifelse(estimable, P_wald, NA))
Bf <- W |> filter(family == "B") |> transmute(family = "B", model_id, test = response, Period = as.character(Period), estimate = logOR, P = ifelse(estimable, P_wald, NA))
C <- T("T_diversity_lmm_KR.csv") |> filter(q == "q1") |> transmute(family = "C", model_id, test = paste(gid, q), Period = as.character(Period), estimate = logratio, P = P_KR)
D <- T("T_network_lmm_KR.csv") |> filter(variable %in% c("rar_G", "rar_V", "rar_LD", "rar_ID", "rar_H2")) |>
  transmute(family = "D", model_id, test = paste(wid, variable), Period = as.character(Period), estimate, P = P_KR)
pm <- T("T_coupling_permanova.csv") |> filter(window == "calendar", distance == "bray", term == "Crop:Config") |>
  transmute(family = "E", model_id = paste0("PERMANOVA_", level), test = "Crop x Config (calendar weeks 8–14, Bray-Curtis)", Period = "8-14", estimate = R2, P = P_perm)
cx <- T("T_coupling_crosscrop_glmm.csv") |> filter(basis == "all_fields") |>
  transmute(family = "E", model_id, test = paste("cross-crop share", level, Crop), Period = "8-14", estimate = logOR, P = ifelse(estimable, P_wald, NA))
Fd <- T("T_differences_F.csv") |> transmute(family = "F", model_id = id, test = description, Period = "", estimate, P)
X <- bind_rows(A, Bf, C, D, pm, cx, Fd) |> group_by(family) |>
  mutate(n_tests_in_family = sum(is.finite(P)), P_holm = p.adjust(P, "holm"), P_BH = p.adjust(P, "BH")) |> ungroup()
write.csv(X, P("03_results/tables/T_multiplicity.csv"), row.names = FALSE)
print(X |> group_by(family) |> summarise(n = n(), n_tested = sum(is.finite(P)), n_raw_lt05 = sum(P < 0.05, na.rm = TRUE), n_holm_lt05 = sum(P_holm < 0.05, na.rm = TRUE), n_BH_lt05 = sum(P_BH < 0.05, na.rm = TRUE)))
