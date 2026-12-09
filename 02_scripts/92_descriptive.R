# 92_descriptive.R — descriptive totals used in the text (raw proportions and counts; not model estimates):
# (1) every binomial response pooled by crop x configuration x period, and over calendar windows of the oat–cabbage overlap
#     (weeks 8–14, 8–11, 12–14), as sum of y and n over strips and weeks -> T_descriptive_rates.csv;
# (2) record counts and taxon counts per crop x configuration x period -> T_descriptive_records.csv;
# (3) aphid species composition of reared mummies per crop -> T_descriptive_aphids.csv;
# (4) primary parasitoid and hyperparasitoid counts per species and genus, per crop -> T_descriptive_taxa.csv;
# (5) design facts from the plot (quadrat) data -> T_descriptive_design.csv.
#
# Inputs : 01_clean_data/*; 03_results/tables/U_strip_week_counts.csv
# Outputs: 03_results/tables/T_descriptive_rates.csv, T_descriptive_records.csv, T_descriptive_aphids.csv, T_descriptive_taxa.csv, T_descriptive_design.csv
# Run    : Rscript 02_scripts/92_descriptive.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
U <- read.csv(P("03_results/tables/U_strip_week_counts.csv"))
mum <- read_mum(); quad <- read_quad()

pool <- function(d) d |> summarise(y = sum(y), n = sum(n), n_strips_with_data = n_distinct(StripID[n > 0]), .groups = "drop") |>
  mutate(prop = ifelse(n > 0, y / n, NA))
rates <- U |> group_by(response, Crop, Config, Period) |> pool() |> mutate(Period = as.character(Period))
win <- list("wk8-14" = 8:14, "wk8-11" = 8:11, "wk12-14" = 12:14)
rates_w <- bind_rows(lapply(names(win), function(w) U |> filter(Week %in% win[[w]]) |> group_by(response, Crop, Config) |> pool() |> mutate(Period = w)))
R <- bind_rows(rates, rates_w) |> arrange(response, Crop, Config, Period)
write.csv(R, P("03_results/tables/T_descriptive_rates.csv"), row.names = FALSE)

tally <- function(d) d |> summarise(records = n(), primary_emerged = sum(Fate == "primary_emerged"), hyper_emerged = sum(Fate == "hyper_emerged"),
            aphid_species = n_distinct(Aphid), primary_species = n_distinct(Parasitoid[Fate == "primary_emerged"]),
            hyper_species = n_distinct(Hyperparasitoid[Fate == "hyper_emerged"]), .groups = "drop")
taxa <- mum |> group_by(Crop, Config, Period) |> tally() |> mutate(Period = as.character(Period))
taxa_all <- mum |> group_by(Crop) |> tally() |> mutate(Config = "all", Period = "all")
write.csv(bind_rows(taxa, taxa_all), P("03_results/tables/T_descriptive_records.csv"), row.names = FALSE)

aph <- mum |> count(Crop, Aphid, name = "n") |> group_by(Crop) |> mutate(share = n / sum(n)) |> ungroup()
write.csv(aph, P("03_results/tables/T_descriptive_aphids.csv"), row.names = FALSE)

tx <- bind_rows(
  mum |> filter(Fate == "primary_emerged") |> mutate(level = "primary", taxon = Parasitoid, genus = sub(" .*", "", Parasitoid)),
  mum |> filter(Fate == "hyper_emerged") |> mutate(level = "hyper", taxon = Hyperparasitoid, genus = GenusHyper))
tx_sp <- tx |> count(level, Crop, genus, taxon, name = "n") |> group_by(level, Crop) |> mutate(share_within_crop = n / sum(n)) |> ungroup() |>
  mutate(rank = "species")
tx_ge <- tx |> count(level, Crop, genus, name = "n") |> group_by(level, Crop) |> mutate(share_within_crop = n / sum(n)) |> ungroup() |>
  mutate(rank = "genus", taxon = genus)
# make absences explicit: every taxon x crop combination within a level
TX <- bind_rows(tx_sp, tx_ge) |> tidyr::complete(tidyr::nesting(level, rank, genus, taxon), Crop, fill = list(n = 0L, share_within_crop = 0))
# oat period 2 hyperparasitoid genus shares (the window of the hyperparasitism contrasts)
op2 <- mum |> filter(Crop == "Oat", Period == 2, Fate == "hyper_emerged") |> count(taxon = GenusHyper, name = "n") |>
  mutate(share_within_crop = n / sum(n), level = "hyper", rank = "genus_oatP2", genus = taxon, Crop = "Oat")
write.csv(bind_rows(TX, op2) |> arrange(level, rank, taxon, Crop), P("03_results/tables/T_descriptive_taxa.csv"), row.names = FALSE)

design <- bind_rows(
  quad |> group_by(Crop) |> summarise(n_plots = n(), n_plots_zero_live_aphids = sum(LiveAphids == 0, na.rm = TRUE),
                                      n_plots_zero_aphids_and_mummies = sum(LiveAphids + Mummies == 0, na.rm = TRUE),
                                      n_strips = n_distinct(StripID), first_week = min(Week), last_week = max(Week), n_weeks = n_distinct(Week), .groups = "drop"),
  quad |> summarise(Crop = "all", n_plots = n(), n_plots_zero_live_aphids = sum(LiveAphids == 0, na.rm = TRUE),
                    n_plots_zero_aphids_and_mummies = sum(LiveAphids + Mummies == 0, na.rm = TRUE),
                    n_strips = n_distinct(StripID), first_week = min(Week), last_week = max(Week), n_weeks = n_distinct(Week))) |>
  left_join(mum |> group_by(Crop) |> summarise(mummy_first_week = min(Week), mummy_last_week = max(Week), .groups = "drop"), by = "Crop")
write.csv(design, P("03_results/tables/T_descriptive_design.csv"), row.names = FALSE)

print(R |> filter(response %in% c("R1_primary_rate", "R2_hyper_rate")) |> as.data.frame())
print(as.data.frame(aph)); print(as.data.frame(design))
print(TX |> filter(rank == "genus") |> as.data.frame()); print(as.data.frame(op2))
