# 93_within_vs_between.R — difference between fields compared with variation among strips within a field (stage 3).
# Descriptive, strip level: every strip is summarised per period on the scale its model uses
#   binomial responses (R1, R2, R4): empirical logit of y and n pooled over the period's weeks;
#   Hill numbers (q0–q2): log qD (strips kept by coverage, as in 40_diversity.R);
#   network metrics: log for rarefied G, V, LD; untransformed rarefied ID (H2' excluded: descriptive only).
# Per crop x period: difference of field means (Inter - Mono), pooled within-field SD among strips,
# standardised difference d = difference / pooled SD, and whether the two fields' strip ranges overlap.
# Binomial models also get the model-based SDs of the main glmmTMB fits (logit scale) and |log-OR| / within-field SD,
# where within-field SD = sqrt(SD_Position^2 + SD_StripID^2 + SD_Obs^2) (a strip-week's deviation from its field-week).
#
# Inputs : 03_results/tables/U_strip_week_counts.csv, T_diversity_strip_level.csv, T_network_strip_level.csv, T_binomial_contrasts_wald.csv; 03_results/models/<model_id>.rds
# Outputs: 03_results/tables/T_strip_period_values.csv, T_within_vs_between_field.csv, T_within_vs_between_summary.csv
# Run    : Rscript 02_scripts/93_within_vs_between.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
suppressPackageStartupMessages(library(glmmTMB))
TB <- function(f) read.csv(P("03_results/tables", f), stringsAsFactors = FALSE)

W <- TB("T_binomial_contrasts_wald.csv") |> filter(estimable, grepl("^R[124]_", response)) |>
  mutate(Period = as.character(Period), Crop = ifelse(grepl("_oat", model_id), "Oat", "Cabbage"))
U <- TB("U_strip_week_counts.csv") |> mutate(Period = as.character(Period))
SB <- U |> group_by(response, Crop, Config, Period, StripID, Position) |> summarise(y = sum(y), n = sum(n), .groups = "drop") |>
  filter(n > 0) |> semi_join(W, by = c("response", "Crop", "Period")) |>
  left_join(W |> distinct(response, Crop, model_id), by = c("response", "Crop")) |>
  mutate(family = ifelse(grepl("^R4_", response), "B_composition", "A_rates"), metric = response, value = log((y + 0.5) / (n - y + 0.5)),
         raw = y / n, scale = "empirical logit")
SD <- TB("T_diversity_strip_level.csv") |> mutate(Period = as.character(Period)) |>
  tidyr::pivot_longer(c(q0, q1, q2), names_to = "q", values_to = "qD") |>
  transmute(family = "C_diversity", model_id = paste0("M_", gid, "_", q), metric = paste(gid, q), Crop, Config, Period, StripID, Position,
            y = NA, n, value = log(qD), raw = qD, scale = "log qD")
SN <- TB("T_network_strip_level.csv") |> filter(included) |> mutate(Period = as.character(Period),
            Crop = ifelse(grepl("_oat_", wid), "Oat", "Cabbage")) |>
  tidyr::pivot_longer(c(rar_G, rar_V, rar_LD, rar_ID), names_to = "m", values_to = "v") |>
  transmute(family = "D_network", model_id = paste0("M_", wid, "_", m), metric = paste(wid, m), Crop, Config, Period, StripID, Position,
            y = NA, n, value = ifelse(m == "rar_ID", v, log(v)), raw = v, scale = ifelse(m == "rar_ID", "rarefied value", "log rarefied value")) |>
  filter(is.finite(value))
S <- bind_rows(SB |> mutate(Position = as.character(Position)), SD |> mutate(Position = as.character(Position)),
               SN |> mutate(Position = as.character(Position)))
write.csv(S |> select(family, model_id, metric, Crop, Config, Period, StripID, Position, y, n, raw, value, scale),
          P("03_results/tables/T_strip_period_values.csv"), row.names = FALSE)

D <- S |> group_by(family, model_id, metric, Crop, Period, scale, Config) |>
  summarise(k = n(), m = mean(value), s = ifelse(n() > 1, sd(value), 0), lo = min(value), hi = max(value), .groups = "drop") |>
  tidyr::pivot_wider(names_from = Config, values_from = c(k, m, s, lo, hi)) |>
  filter(!is.na(k_Mono), !is.na(k_Inter)) |>
  mutate(diff = m_Inter - m_Mono,
         sd_within = sqrt(((k_Inter - 1) * s_Inter^2 + (k_Mono - 1) * s_Mono^2) / pmax(k_Inter + k_Mono - 2, 1)),
         d_std = ifelse(sd_within > 0, diff / sd_within, NA),
         abs_d_lt1 = abs(d_std) < 1,
         ranges_overlap = pmax(lo_Inter, lo_Mono) <= pmin(hi_Inter, hi_Mono))

# model-based SDs for the binomial main fits
vc <- lapply(unique(W$model_id), function(mid) {
  f <- P("03_results/models", paste0(mid, ".rds")); if (!file.exists(f)) return(NULL)
  m <- readRDS(f)$model; if (!inherits(m, "glmmTMB")) return(NULL)
  s <- sapply(VarCorr(m)$cond, function(v) attr(v, "stddev")); names(s) <- sub("\\.\\(Intercept\\)$", "", names(s))
  g <- function(k) if (k %in% names(s)) unname(s[k]) else 0
  data.frame(model_id = mid, model_family = family(m)$family, sd_Position = g("Position"), sd_StripID = g("StripID"),
             sd_WeekF = g("WeekF"), sd_WeekConfig = g("WeekConfig"), sd_Obs = g("Obs"))
}) |> bind_rows() |> mutate(sd_within_model = sqrt(sd_Position^2 + sd_StripID^2 + sd_Obs^2))
# model-based yardstick only for the rate models (R1, R2): in the composition models (R4) the variance components are
# often estimated at the boundary (SD ~ 0) or absent (beta-binomial), so the yardstick would be degenerate.
D <- D |> left_join(W |> select(model_id, Crop, Period, logOR, OR, OR_lo, OR_hi), by = c("model_id", "Crop", "Period")) |>
  left_join(vc |> filter(model_id %in% c("M_R1_oat", "M_R1_cab", "M_R2_oat", "M_R2_cab")), by = "model_id") |>
  mutate(ratio_abslogOR_to_within_model = abs(logOR) / sd_within_model, abslogOR_lt_within_model = abs(logOR) < sd_within_model)
write.csv(D, P("03_results/tables/T_within_vs_between_field.csv"), row.names = FALSE)

SUM <- bind_rows(
  D |> group_by(family) |> summarise(n_contrasts = n(), n_abs_d_lt1 = sum(abs_d_lt1, na.rm = TRUE), n_ranges_overlap = sum(ranges_overlap),
                                     n_model_based = sum(!is.na(abslogOR_lt_within_model)), n_abslogOR_lt_within_model = sum(abslogOR_lt_within_model, na.rm = TRUE), .groups = "drop"),
  D |> summarise(family = "all", n_contrasts = n(), n_abs_d_lt1 = sum(abs_d_lt1, na.rm = TRUE), n_ranges_overlap = sum(ranges_overlap),
                 n_model_based = sum(!is.na(abslogOR_lt_within_model)), n_abslogOR_lt_within_model = sum(abslogOR_lt_within_model, na.rm = TRUE))) |>
  mutate(prop_abs_d_lt1 = n_abs_d_lt1 / n_contrasts, prop_ranges_overlap = n_ranges_overlap / n_contrasts,
         prop_abslogOR_lt_within_model = ifelse(n_model_based > 0, n_abslogOR_lt_within_model / n_model_based, NA))
write.csv(SUM, P("03_results/tables/T_within_vs_between_summary.csv"), row.names = FALSE)
print(as.data.frame(SUM))
print(D |> filter(family %in% c("A_rates", "B_composition")) |>
        select(model_id, Crop, Period, k_Mono, k_Inter, diff, sd_within, d_std, ranges_overlap, logOR, sd_within_model, abslogOR_lt_within_model) |>
        as.data.frame(), digits = 2)
print(D |> filter(!abs_d_lt1 | !ranges_overlap) |> select(family, metric, Period, diff, sd_within, d_std, ranges_overlap) |> as.data.frame(), digits = 2)
