# 20_build_units.R — analysis units (plan §2): strip x week counts for every binomial response
#
# Inputs : 01_clean_data/mummies_clean.csv, quadrats_clean.csv
# Outputs: 03_results/tables/U_strip_week_counts.csv
# Run    : Rscript 02_scripts/20_build_units.R   (from the project root; or via 02_scripts/99_run_all.R)
#
# Steps:
#   1. Build the complete strip x week grid from the plot data (all weeks in which a strip was sampled).
#   2. R1: per strip x week, y = mummies and n = mummies + live aphids (plot data).
#   3. From the reared mummies, count per strip x week y successes out of n trials for each binomial response:
#      R2 hyperparasitism (y = hyperparasitoids, n = all reared); R3 hyperparasitism among Aphidius and among
#      Ephedrus mummies (oat); R4 the nine taxon shares of plan §2.3 (numerator / denominator as in that table).
#      Strip x week cells with no individuals are kept with n = 0 and dropped at model fitting.
#   4. Stack all responses into one long table (columns Crop, Config, Position, StripID, Week, Period, y, n, response).
#   build_units() is also called by 70_sensitivity.R (S6) with plot-collected mummies only.
source("02_scripts/00_helpers.R")
keys <- c("Crop", "Config", "Position", "StripID", "Week", "Period")

build_units <- function(mum, quad) {
# complete strip x week grid (weeks actually sampled per crop)
grid <- quad |> distinct(Crop, Config, Position, StripID, Week, Period)

# R1 primary parasitism rate (quadrats): y = mummies, n = mummies + live aphids
r1 <- quad |> group_by(across(all_of(keys))) |>
  summarise(y = sum(Mummies), n = sum(Mummies + LiveAphids), .groups = "drop") |> mutate(response = "R1_primary_rate")

# helpers on reared mummies
cnt <- function(d, num_filter, den_filter, resp) {
  d |> mutate(num = num_filter(d), den = den_filter(d)) |> filter(den) |>
    group_by(across(all_of(keys))) |> summarise(y = sum(num), n = n(), .groups = "drop") |>
    right_join(grid, by = keys) |> mutate(y = coalesce(y, 0L), n = coalesce(n, 0L), response = resp)
}
H <- function(d) d$Fate == "hyper_emerged"; E <- function(d) d$Fate == "primary_emerged"; ALL <- function(d) rep(TRUE, nrow(d))
O <- mum |> filter(Crop == "Oat"); C <- mum |> filter(Crop == "Cabbage")
gO <- grid |> filter(Crop == "Oat"); gC <- grid |> filter(Crop == "Cabbage")
cntc <- function(d, g, num, den, resp) { grid <<- g; cnt(d, num, den, resp) }

units <- bind_rows(
  r1,
  cntc(O, gO, H, ALL, "R2_hyper_rate"), cntc(C, gC, H, ALL, "R2_hyper_rate"),
  # R3: oat hyperparasitism by host genus
  cntc(O, gO, H, function(d) d$HostGenus == "Aphidius", "R3_hyper_Aphidius"),
  cntc(O, gO, H, function(d) d$HostGenus == "Ephedrus", "R3_hyper_Ephedrus"),
  # R4 composition (plan §2.3)
  cntc(O, gO, function(d) d$Parasitoid %in% c("Aphidius rhopalosiphi", "Aphidius uzbekistanicus"),
       function(d) E(d) & d$HostGenus == "Aphidius", "R4_oat_specialistAphidius"),
  cntc(O, gO, function(d) d$Parasitoid == "Ephedrus plagiator", E, "R4_oat_Ephedrus_emerged"),
  cntc(O, gO, function(d) d$GenusHyper %in% "Alloxysta", H, "R4_oat_Alloxysta"),
  cntc(O, gO, function(d) d$GenusHyper %in% "Dendrocerus", H, "R4_oat_Dendrocerus"),
  cntc(C, gC, function(d) d$Parasitoid %in% "Diaeretiella rapae", E, "R4_cab_Drapae"),
  cntc(C, gC, function(d) d$GenusHyper %in% "Alloxysta", H, "R4_cab_trueHyper"),
  cntc(C, gC, function(d) d$Hyperparasitoid %in% "Alloxysta fuscicornis", H, "R4_cab_Afuscicornis"),
  cntc(C, gC, function(d) d$GenusHyper %in% "Asaphes", H, "R4_cab_Asaphes"),
  cntc(C, gC, function(d) d$GenusHyper %in% "Asaphes", function(d) H(d) & d$GenusHyper != "Alloxysta", "R4_cab_Asaphesinae_amongPseudo")
)
units
}
if (!exists("BUILD_UNITS_AS_LIBRARY")) {
mum <- read_mum(); quad <- read_quad(); units <- build_units(mum, quad)
write.csv(units, P("03_results/tables/U_strip_week_counts.csv"), row.names = FALSE)
print(units |> group_by(response, Crop, Period) |> summarise(y = sum(y), n = sum(n), units_n_gt0 = sum(n > 0), .groups = "drop"), n = 50)
}
