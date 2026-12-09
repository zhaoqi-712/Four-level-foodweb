# 50_coupling.R — between-crop coupling (plan §7): PERMANOVA, shared-species table, cross-crop taxon proportion
#
# Inputs : 01_clean_data/mummies_clean.csv
# Outputs: 03_results/tables/T_coupling_permanova.csv, T_coupling_between_crop_distance.csv, T_coupling_shared_species.csv, T_coupling_crosscrop_glmm.csv; 03_results/diagnostics/model_checks_coupling.csv
# Run    : Rscript 02_scripts/50_coupling.R   (from the project root; or via 02_scripts/99_run_all.R)
#
# Steps:
#   1. Time windows: the weeks both crops were sampled (calendar weeks 8-14) and, as an alternative, equal crop age.
#   2. PERMANOVA per level (primary parasitoids, hyperparasitoids) and distance (Bray-Curtis on relative abundance,
#      Jaccard on presence): strip composition ~ Crop x Config, permutations restricted within Position (NPERM);
#      homogeneity of dispersion with betadisper. The Crop x Config term asks whether the two crops' communities
#      differ less in the intercropped field than between the two monocultures.
#   3. Mean oat-cabbage dissimilarity: oat strips vs cabbage strips within the intercrop, and between the
#      monoculture fields.
#   4. Shared-species table: species recorded on both crops, their counts per crop x field, and a pre-specified
#      class of minority-crop use (occasional <= 2 records or < 1%; substantive >= 5 records and >= 2%).
#   5. Cross-crop share: each species gets a main crop (>= 80% of its records); per strip x week (weeks 8-14),
#      y = individuals of the other crop's species; binomial GLMM Config x Crop via fit_ladder(); contrast per crop.
#      Repeated with main crops defined from the monoculture fields only (avoids circularity).
source("02_scripts/00_helpers.R")
suppressPackageStartupMessages({library(vegan)})
mum <- read_mum()
set.seed(SEED)

windows <- list(calendar = list(Oat = 8:14, Cabbage = 8:14),               # same calendar weeks
                age      = list(Oat = 4:13, Cabbage = 8:17))               # same weeks since sowing / transplanting
lvl <- list(primary = list(fate = "primary_emerged", col = "Parasitoid"),
            hyper = list(fate = "hyper_emerged", col = "Hyperparasitoid"))

## 1–2 PERMANOVA on strip-level composition within overlap window
perm <- list(); dists <- list()
for (wn in names(windows)) for (ln in names(lvl)) {
  d <- mum |> filter(Fate == lvl[[ln]]$fate, (Crop == "Oat" & Week %in% windows[[wn]]$Oat) | (Crop == "Cabbage" & Week %in% windows[[wn]]$Cabbage))
  X <- as.data.frame.matrix(table(d$StripID, d[[lvl[[ln]]$col]]))
  meta <- d |> distinct(StripID, Crop, Config, Position) |> arrange(match(StripID, rownames(X)))
  keep <- rowSums(X) > 0; X <- X[keep, ]; meta <- meta[keep, ]
  for (dm in c("bray", "jaccard")) {
    D <- if (dm == "bray") vegdist(decostand(X, "total"), "bray") else vegdist(X > 0, "jaccard")
    a <- adonis2(D ~ Crop * Config, data = meta, permutations = how(nperm = as.integer(Sys.getenv("NPERM", "9999")), blocks = meta$Position), by = "terms")
    bd <- permutest(betadisper(D, paste(meta$Crop, meta$Config)), permutations = as.integer(Sys.getenv("NPERM", "9999")))
    perm[[length(perm) + 1]] <- data.frame(window = wn, level = ln, distance = dm, term = rownames(a), Df = a$Df, R2 = a$R2,
                                           F = a$F, P_perm = a$`Pr(>F)`, betadisper_P = bd$tab$`Pr(>F)`[1], n_strips = nrow(X))
    # mean between-crop distance: within the intercropped field vs between the two monoculture fields
    M <- as.matrix(D); o <- meta$StripID[meta$Crop == "Oat"]; cc <- meta$StripID[meta$Crop == "Cabbage"]
    sub <- function(cf) M[o[meta$Config[match(o, meta$StripID)] == cf], cc[meta$Config[match(cc, meta$StripID)] == cf], drop = FALSE]
    dists[[length(dists) + 1]] <- data.frame(window = wn, level = ln, distance = dm,
      mean_oat_cab_Inter = mean(sub("Inter")), mean_oat_cab_Mono = mean(sub("Mono")))
  }
}
write.csv(bind_rows(perm), P("03_results/tables/T_coupling_permanova.csv"), row.names = FALSE)
write.csv(bind_rows(dists), P("03_results/tables/T_coupling_between_crop_distance.csv"), row.names = FALSE)

## 3 shared-species table (all weeks, and calendar-overlap weeks)
shared <- list()
for (wn in c("all", "calendar")) for (ln in names(lvl)) {
  d <- mum |> filter(Fate == lvl[[ln]]$fate); if (wn == "calendar") d <- d |> filter(Week %in% 8:14)
  d$taxon <- d[[lvl[[ln]]$col]]
  tot <- d |> count(Crop, name = "crop_total"); totc <- d |> count(Crop, Config, name = "cc_total")
  tab <- d |> count(taxon, Crop, Config) |> left_join(totc, by = c("Crop", "Config"))
  sp <- d |> group_by(taxon) |> summarise(n_oat = sum(Crop == "Oat"), n_cab = sum(Crop == "Cabbage"), .groups = "drop") |>
    filter(n_oat > 0, n_cab > 0) |>
    mutate(main_crop = ifelse(n_oat >= n_cab, "Oat", "Cabbage"), n_nonmain = pmin(n_oat, n_cab),
           share_nonmain = ifelse(main_crop == "Oat", n_cab / tot$crop_total[tot$Crop == "Cabbage"], n_oat / tot$crop_total[tot$Crop == "Oat"]),
           class = case_when(n_nonmain <= 2 | share_nonmain < 0.01 ~ "occasional",
                             n_nonmain >= 5 & share_nonmain >= 0.02 ~ "substantive", TRUE ~ "intermediate"))
  wide <- tab |> filter(taxon %in% sp$taxon) |> mutate(k = paste(Crop, Config, sep = "_")) |>
    select(taxon, k, n) |> pivot_wider(names_from = k, values_from = n, values_fill = 0)
  shared[[length(shared) + 1]] <- sp |> left_join(wide, by = "taxon") |> mutate(window = wn, level = ln,
    n_species_oat = n_distinct(d$taxon[d$Crop == "Oat"]), n_species_cab = n_distinct(d$taxon[d$Crop == "Cabbage"]),
    shared_abund_share_oat = sum(d$Crop == "Oat" & d$taxon %in% sp$taxon) / sum(d$Crop == "Oat"),
    shared_abund_share_cab = sum(d$Crop == "Cabbage" & d$taxon %in% sp$taxon) / sum(d$Crop == "Cabbage"))
}
write.csv(bind_rows(shared), P("03_results/tables/T_coupling_shared_species.csv"), row.names = FALSE)

## 4 cross-crop taxon proportion: main crop = crop holding >= 80% of a species' records
cross <- list(); diag <- list()
for (basis in c("all_fields", "mono_only")) for (ln in names(lvl)) {
  d <- mum |> filter(Fate == lvl[[ln]]$fate); d$taxon <- d[[lvl[[ln]]$col]]
  ref <- if (basis == "mono_only") d |> filter(Config == "Mono") else d
  mc <- ref |> group_by(taxon) |> summarise(f_oat = mean(Crop == "Oat"), n = n(), .groups = "drop") |>
    mutate(main = case_when(f_oat >= 0.8 ~ "Oat", f_oat <= 0.2 ~ "Cabbage", TRUE ~ "none"))
  d <- d |> left_join(mc |> select(taxon, main), by = "taxon") |>
    mutate(other = !is.na(main) & main != "none" & main != Crop) |> filter(Week %in% 8:14)
  u <- d |> group_by(Crop, Config, Position, StripID, Week, Period) |> summarise(y = sum(other), n = n(), .groups = "drop") |>
    fac() |> mutate(CropF = factor(Crop))
  fit <- fit_ladder(u, fixed = "Config*CropF", re = RE_FULL, label = paste("cross-crop", ln, basis))
  id <- paste0("M_E_crosscrop_", ln, "_", basis); save_fit(fit, id); diag[[length(diag) + 1]] <- diag_row(fit, id, nrow(u))
  desc <- u |> group_by(Crop, Config) |> summarise(other = sum(y), total = sum(n), .groups = "drop")
  if (!is.null(fit$model)) {
    e <- emmeans(fit$model, ~ Config | CropF); cc <- contrast(e, list(Inter_vs_Mono = c(-1, 1)))
    ci <- as.data.frame(confint(cc)); tt <- as.data.frame(test(cc))
    lc <- function(x, k) x[[intersect(c(paste0("asymp.", k), paste0(k, ".CL")), names(x))[1]]]
    cross[[length(cross) + 1]] <- data.frame(model_id = id, level = ln, basis = basis, Crop = ci$CropF, model_used = fit$used,
      logOR = ci$estimate, logOR_SE = ci$SE, OR = exp(ci$estimate), OR_lo = exp(lc(ci, "LCL")), OR_hi = exp(lc(ci, "UCL")), P_wald = tt$p.value) |>
      left_join(desc |> pivot_wider(names_from = Config, values_from = c(other, total)), by = "Crop")
  } else cross[[length(cross) + 1]] <- data.frame(model_id = id, level = ln, basis = basis, model_used = fit$used) |> cbind(desc[1, 0])
}
X <- bind_rows(cross); X$estimable <- is.finite(X$OR_hi) & X$logOR_SE < 10
write.csv(X, P("03_results/tables/T_coupling_crosscrop_glmm.csv"), row.names = FALSE)
write.csv(bind_rows(diag), P("03_results/diagnostics/model_checks_coupling.csv"), row.names = FALSE)
print(bind_rows(perm) |> filter(term == "Crop:Config")); print(bind_rows(dists)); print(X)
