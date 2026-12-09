# 96_stage3_evidence.R — every number quoted in the stage 3 narrative report, pulled from the result tables by code.
# One row per evidence item (E01, E02, ...): value(s), display string under the pre-registered rounding rules, the claim it
# supports (06_registry/claims_stage3.csv) and the source table + row. 95_registry.R registers these numbers (T036).
#
# Inputs : result tables
# Outputs: 03_results/tables/T_stage3_evidence.csv
# Run    : Rscript 02_scripts/96_stage3_evidence.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
TB <- function(f) read.csv(P("03_results/tables", f), stringsAsFactors = FALSE)
fmtP <- function(p) ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
fmtE <- function(x) ifelse(is.na(x), "NA", formatC(signif(x, 2), digits = 2, format = "fg", flag = "#") |> sub(pattern = "\\.$", replacement = ""))
fmtPct <- function(x) ifelse(is.na(x), "NA", sprintf("%.1f%%", 100 * x))
fmtCI <- function(e, l, h) { sep <- if (isTRUE(l < 0 | h < 0)) " to " else "–"; sprintf("%s (%s%s%s)", fmtE(e), fmtE(l), sep, fmtE(h)) }

E <- list()
add <- function(id, claim, label, est, lo = NA, hi = NA, kind = "E", src, row, note = "") {
  disp <- switch(kind, E = if (is.na(lo)) fmtE(est) else fmtCI(est, lo, hi), pct = fmtPct(est), P = fmtP(est),
                 int = as.character(est), txt = as.character(est))
  E[[length(E) + 1]] <<- data.frame(evidence_id = id, claim_id = claim, label = label,
    estimate = if (kind == "txt") NA_real_ else as.numeric(est), lo = as.numeric(lo), hi = as.numeric(hi),
    kind = kind, display = disp, source_file = src, source_row = row, note = note)
}
addFrac <- function(id, claim, label, y, n, src, row, note = "")
  E[[length(E) + 1]] <<- data.frame(evidence_id = id, claim_id = claim, label = label, estimate = y / n, lo = NA_real_, hi = NA_real_,
    kind = "fraction", display = sprintf("%d/%d (%s)", as.integer(y), as.integer(n), fmtPct(y / n)), source_file = src, source_row = row, note = note)
one <- function(d, ...) { r <- dplyr::filter(d, ...); if (nrow(r) != 1) stop("expected one row, got ", nrow(r)); r }

## C1 crop-specific assemblages -------------------------------------------------------------------
REC <- TB("T_descriptive_records.csv"); APH <- TB("T_descriptive_aphids.csv"); TX <- TB("T_descriptive_taxa.csv")
for (cr in c("Oat", "Cabbage")) {
  r <- one(REC, Crop == cr, Config == "all")
  add(sprintf("E01_%s", cr), "C1", paste(cr, "reared mummy records"), r$records, kind = "int", src = "T_descriptive_records.csv", row = paste0("Crop=", cr, ", Config=all"))
  add(sprintf("E02_%s", cr), "C1", paste(cr, "aphid / primary / hyperparasitoid species"),
      sprintf("%d / %d / %d", r$aphid_species, r$primary_species, r$hyper_species), kind = "txt", src = "T_descriptive_records.csv", row = paste0("Crop=", cr, ", Config=all"))
}
for (a in c("Sitobion avenae", "Brevicoryne brassicae", "Myzus persicae")) {
  r <- one(APH, Aphid == a); addFrac(paste0("E03_", sub(" .*", "", a)), "C1", paste(a, "share of", r$Crop, "records"), r$n, sum(APH$n[APH$Crop == r$Crop]),
                                     src = "T_descriptive_aphids.csv", row = paste0("Aphid=", a))
}
gx <- function(lv, gn, cr) one(TX, level == lv, rank == "genus", taxon == gn, Crop == cr)
tot <- function(level, crop) sum(TX$n[TX$level == level & TX$rank == "genus" & TX$Crop == crop])
for (g in list(c("primary", "Diaeretiella", "Cabbage"), c("primary", "Aphidius", "Oat"), c("primary", "Ephedrus", "Oat"),
               c("hyper", "Alloxysta", "Cabbage"), c("hyper", "Asaphes", "Cabbage"), c("hyper", "Dendrocerus", "Oat"),
               c("hyper", "Dendrocerus", "Cabbage"), c("hyper", "Alloxysta", "Oat")))
  addFrac(sprintf("E04_%s_%s", g[2], g[3]), "C1", sprintf("%s share of %s %s records", g[2], g[3], g[1]), gx(g[1], g[2], g[3])$n, tot(g[1], g[3]),
          src = "T_descriptive_taxa.csv", row = sprintf("level=%s, rank=genus, taxon=%s, Crop=%s", g[1], g[2], g[3]))
r <- one(TX, rank == "genus_oatP2", taxon == "Dendrocerus")
addFrac("E04_Dendrocerus_oatP2", "C1", "Dendrocerus share of oat period-2 hyperparasitoid records", r$n, sum(TX$n[TX$rank == "genus_oatP2"]),
        src = "T_descriptive_taxa.csv", row = "rank=genus_oatP2, taxon=Dendrocerus")
r <- one(TX, level == "hyper", rank == "species", taxon == "Alloxysta fuscicornis", Crop == "Oat")
add("E04_Afusc_on_oat", "C1", "Alloxysta fuscicornis records on oat", r$n, kind = "int", src = "T_descriptive_taxa.csv", row = "species=Alloxysta fuscicornis, Crop=Oat")
SS <- TB("T_coupling_shared_species.csv") |> filter(window == "all")
for (lv in c("primary", "hyper")) {
  s <- SS |> filter(level == lv)
  add(paste0("E05_shared_", lv), "C1", paste("species shared between crops,", lv, "(oat species / cabbage species)"),
      sprintf("%d of %d / %d", nrow(s), s$n_species_oat[1], s$n_species_cab[1]), kind = "txt", src = "T_coupling_shared_species.csv", row = paste0("window=all, level=", lv))
  add(paste0("E05_sharedabund_oat_", lv), "C1", paste("share of oat", lv, "records belonging to shared species"), s$shared_abund_share_oat[1], kind = "pct",
      src = "T_coupling_shared_species.csv", row = paste0("window=all, level=", lv, ", shared_abund_share_oat"))
  add(paste0("E05_sharedabund_cab_", lv), "C1", paste("share of cabbage", lv, "records belonging to shared species"), s$shared_abund_share_cab[1], kind = "pct",
      src = "T_coupling_shared_species.csv", row = paste0("window=all, level=", lv, ", shared_abund_share_cab"))
}

## C2 composition and coupling ----------------------------------------------------------------------
PM <- TB("T_coupling_permanova.csv")
for (lv in c("primary", "hyper")) for (ds in c("bray", "jaccard")) for (tm in c("Crop", "Config", "Crop:Config")) {
  r <- one(PM, window == "calendar", level == lv, distance == ds, term == tm)
  add(sprintf("E06_R2_%s_%s_%s", lv, ds, sub(":", "x", tm)), "C2", sprintf("PERMANOVA R2, %s, %s, %s (weeks 8–14)", tm, lv, ds), r$R2,
      src = "T_coupling_permanova.csv", row = sprintf("window=calendar, level=%s, distance=%s, term=%s", lv, ds, tm))
  if (tm == "Crop:Config") add(sprintf("E06_P_%s_%s_CropxConfig", lv, ds), "C2", sprintf("PERMANOVA P, Crop x Config, %s, %s", lv, ds), r$P_perm, kind = "P",
      src = "T_coupling_permanova.csv", row = sprintf("window=calendar, level=%s, distance=%s, term=Crop:Config", lv, ds))
}
r <- PM |> filter(window == "age", term == "Crop:Config") |> slice_max(R2, n = 1)
add("E06_R2_age_max_CropxConfig", "C2", sprintf("largest Crop x Config R2 in the age-aligned window (%s, %s)", r$level, r$distance), r$R2,
    src = "T_coupling_permanova.csv", row = sprintf("window=age, level=%s, distance=%s, term=Crop:Config", r$level, r$distance))
BD <- TB("T_coupling_between_crop_distance.csv")
for (lv in c("primary", "hyper")) for (ds in c("bray", "jaccard")) {
  r <- one(BD, window == "calendar", level == lv, distance == ds)
  add(sprintf("E07_%s_%s", lv, ds), "C2", sprintf("mean oat–cabbage dissimilarity, %s, %s: intercropped field / between monoculture fields", lv, ds),
      sprintf("%s / %s", fmtE(r$mean_oat_cab_Inter), fmtE(r$mean_oat_cab_Mono)), kind = "txt", src = "T_coupling_between_crop_distance.csv",
      row = sprintf("window=calendar, level=%s, distance=%s", lv, ds))
}
CC <- TB("T_coupling_crosscrop_glmm.csv") |> filter(basis == "all_fields")
for (lv in c("primary", "hyper")) for (cr in c("Cabbage", "Oat")) {
  r <- one(CC, level == lv, Crop == cr)
  addFrac(sprintf("E08_%s_%s_Mono", lv, cr), "C2", sprintf("records of the other crop's species, %s, %s, monoculture (weeks 8–14)", lv, cr), r$other_Mono, r$total_Mono,
          src = "T_coupling_crosscrop_glmm.csv", row = sprintf("basis=all_fields, level=%s, Crop=%s", lv, cr))
  addFrac(sprintf("E08_%s_%s_Inter", lv, cr), "C2", sprintf("records of the other crop's species, %s, %s, intercropped", lv, cr), r$other_Inter, r$total_Inter,
          src = "T_coupling_crosscrop_glmm.csv", row = sprintf("basis=all_fields, level=%s, Crop=%s", lv, cr))
  if (r$estimable) add(sprintf("E08_%s_%s_OR", lv, cr), "C2", sprintf("cross-crop share OR (Inter/Mono), %s, %s", lv, cr), r$OR, r$OR_lo, r$OR_hi,
      src = "T_coupling_crosscrop_glmm.csv", row = sprintf("basis=all_fields, level=%s, Crop=%s", lv, cr))
  else add(sprintf("E08_%s_%s_OR", lv, cr), "C2", sprintf("cross-crop share OR, %s, %s", lv, cr), "not estimable (no cross-crop records)", kind = "txt",
      src = "T_coupling_crosscrop_glmm.csv", row = sprintf("basis=all_fields, level=%s, Crop=%s", lv, cr))
}

## C3 most differences small relative to within-field variation -------------------------------------
WS <- TB("T_within_vs_between_summary.csv"); WF <- TB("T_within_vs_between_field.csv")
r <- one(WS, family == "all")
add("E09_n_contrasts", "C3", "strip-level contrasts compared (rates, composition, Hill numbers, rarefied network metrics)", r$n_contrasts, kind = "int",
    src = "T_within_vs_between_summary.csv", row = "family=all")
add("E09_n_overlap", "C3", "contrasts in which the two fields' strip ranges overlapped", r$n_ranges_overlap, kind = "int", src = "T_within_vs_between_summary.csv", row = "family=all")
add("E09_n_dlt1", "C3", "contrasts with |difference| < pooled within-field SD among strips", r$n_abs_d_lt1, kind = "int", src = "T_within_vs_between_summary.csv", row = "family=all")
for (fm in c("A_rates", "B_composition", "C_diversity", "D_network")) {
  r <- one(WS, family == fm)
  add(paste0("E09_", fm), "C3", paste("by family", fm, ": overlap / |d|<1 / n"), sprintf("%d / %d / %d", r$n_ranges_overlap, r$n_abs_d_lt1, r$n_contrasts), kind = "txt",
      src = "T_within_vs_between_summary.csv", row = paste0("family=", fm))
}
r <- one(WS, family == "A_rates")
add("E09_model_rates", "C3", "rate contrasts with |log-OR| < model-based within-field SD (strip-week)", sprintf("%d of %d", r$n_abslogOR_lt_within_model, r$n_model_based), kind = "txt",
    src = "T_within_vs_between_summary.csv", row = "family=A_rates")
ex <- WF |> filter(family == "A_rates", !abslogOR_lt_within_model)
add("E09_model_rates_exceptions", "C3", "rate contrasts exceeding the within-field SD", paste(paste(ex$model_id, "P", ex$Period), collapse = "; "), kind = "txt",
    src = "T_within_vs_between_field.csv", row = "family=A_rates, abslogOR_lt_within_model=FALSE")
add("E09_model_sd_range", "C3", "model-based within-field SD (logit scale), range over R1/R2 models",
    sprintf("%s–%s", fmtE(min(WF$sd_within_model, na.rm = TRUE)), fmtE(max(WF$sd_within_model, na.rm = TRUE))), kind = "txt",
    src = "T_within_vs_between_field.csv", row = "sd_within_model, R1/R2 models")
nov <- WF |> filter(!ranges_overlap)
add("E09_nonoverlap", "C3", "contrasts whose strip ranges did not overlap", paste(sprintf("%s P%s (k=%d/%d)", nov$metric, nov$Period, nov$k_Mono, nov$k_Inter), collapse = "; "),
    kind = "txt", src = "T_within_vs_between_field.csv", row = "ranges_overlap=FALSE")
MC <- TB("T_method_consistency.csv")
tabc <- table(MC$consistency)
add("E10_consistency", "C3", "R1–R4 contrasts by four-method consistency category", paste(sprintf("%s: %d", names(tabc), as.integer(tabc)), collapse = "; "), kind = "txt",
    src = "T_method_consistency.csv", row = "all rows")
add("E10_n_clear", "C3", "R1–R4 contrasts clear under all four methods", sum(MC$consistency == "consistent: clear"), kind = "int", src = "T_method_consistency.csv", row = "consistency == 'consistent: clear'")

## C4 primary parasitism --------------------------------------------------------------------------
WA <- TB("T_binomial_contrasts_wald.csv") |> mutate(Period = as.character(Period)); PB <- TB("T_param_bootstrap.csv") |> mutate(Period = as.character(Period))
PT <- TB("T_permutation_tests.csv") |> filter(scale == "empirical logit") |> mutate(Period = as.character(Period))
BM <- TB("T_bayes_contrasts_main.csv"); RB <- TB("T_robustness_summary.csv") |> mutate(Period = as.character(Period))
MU <- TB("T_multiplicity.csv") |> mutate(Period = as.character(Period)); DR <- TB("T_descriptive_rates.csv")
rateFrac <- function(id, claim, resp, crop, per) for (cf in c("Mono", "Inter")) {
  r <- one(DR, response == resp, Crop == crop, Config == cf, Period == per)
  addFrac(paste0(id, "_", cf), claim, sprintf("%s, %s, %s, period %s (pooled raw)", resp, crop, cf, per), r$y, r$n, src = "T_descriptive_rates.csv",
          row = sprintf("response=%s, Crop=%s, Config=%s, Period=%s", resp, crop, cf, per))
}
contrast4 <- function(id, claim, mid, per, label) {
  w <- one(WA, model_id == mid, Period == per)
  add(paste0(id, "_Wald"), claim, paste(label, "OR (Wald)"), w$OR, w$OR_lo, w$OR_hi, src = "T_binomial_contrasts_wald.csv", row = sprintf("model_id=%s, Period=%s", mid, per))
  add(paste0(id, "_Pwald"), claim, paste(label, "P (Wald)"), w$P_wald, kind = "P", src = "T_binomial_contrasts_wald.csv", row = sprintf("model_id=%s, Period=%s", mid, per))
  p <- PB |> filter(model_id == mid, Period == per)
  if (nrow(p) == 1) add(paste0(id, "_PB"), claim, paste(label, "parametric-bootstrap 95% CI"), sprintf("%s–%s", fmtE(p$OR_pb_lo), fmtE(p$OR_pb_hi)), kind = "txt",
                        src = "T_param_bootstrap.csv", row = sprintf("model_id=%s, Period=%s", mid, per))
  q <- PT |> filter(model_id == mid, Period == per)
  if (nrow(q) == 1) add(paste0(id, "_perm"), claim, paste(label, "exact permutation P (sign-flip / relabelling)"), sprintf("%s / %s", fmtP(q$P_signflip), fmtP(q$P_relabel)),
                        kind = "txt", src = "T_permutation_tests.csv", row = sprintf("model_id=%s, Period=%s, scale=empirical logit", mid, per))
  b <- BM |> filter(model_id == mid, quantity == "Config Inter-Mono", term %in% c("contrast Inter_vs_Mono", paste("contrast Inter_vs_Mono PeriodF", per)))
  if (nrow(b) == 1) {
    add(paste0(id, "_Bayes"), claim, paste(label, "OR (Bayesian, main priors)"), b$OR, b$OR_lo, b$OR_hi, src = "T_bayes_contrasts_main.csv", row = sprintf("model_id=%s, term=%s", mid, b$term))
    add(paste0(id, "_BayesP"), claim, paste(label, "posterior P(OR<1)"), b$P_lt0, src = "T_bayes_contrasts_main.csv", row = sprintf("model_id=%s, term=%s", mid, b$term))
  }
  rb <- RB |> filter(model_id == mid, term == "Config", Period == per)
  if (nrow(rb) == 1) add(paste0(id, "_robust"), claim, paste(label, "robustness verdict (scenarios excluding 0 / scenarios)"),
                         sprintf("%s (%d/%d)", rb$verdict, rb$n_excl0, rb$n_scen), kind = "txt", src = "T_robustness_summary.csv", row = sprintf("model_id=%s, Period=%s", mid, per))
  m <- MU |> filter(model_id == mid, Period == per)
  if (nrow(m) == 1 && !is.na(m$P_holm)) add(paste0(id, "_Holm"), claim, paste(label, "Holm-adjusted P (family", m$family, ")"), m$P_holm, kind = "P",
                                            src = "T_multiplicity.csv", row = sprintf("family=%s, model_id=%s, Period=%s", m$family, mid, per))
}
rateFrac("E11_oatP2_primary", "C4", "R1_primary_rate", "Oat", "2"); contrast4("E11_oatP2_primary", "C4", "M_R1_oat", "2", "oat P2 primary parasitism")
w <- one(WA, model_id == "M_R1_oat", Period == "2")
add("E11_oatP2_primary_RD", "C4", "oat P2 primary parasitism risk difference (conditional on random effects = 0)", w$RD, w$RD_lo, w$RD_hi,
    src = "T_binomial_contrasts_wald.csv", row = "model_id=M_R1_oat, Period=2", note = "conditional (not population-averaged) scale; not for the main text")
rateFrac("E12_oatP1_primary", "C4", "R1_primary_rate", "Oat", "1"); contrast4("E12_oatP1_primary", "C4", "M_R1_oat", "1", "oat P1 primary parasitism")
for (per in c("1", "2", "3")) { rateFrac(paste0("E13_cabP", per, "_primary"), "C4", "R1_primary_rate", "Cabbage", per)
  contrast4(paste0("E13_cabP", per, "_primary"), "C4", "M_R1_cab", per, paste0("cabbage P", per, " primary parasitism")) }
FD <- TB("T_differences_F.csv"); BS <- TB("T_bayes_contrasts_sensitivity.csv")
fdiff <- function(id, claim, fid, label, ratio = TRUE) {
  f <- one(FD, id == fid)
  add(paste0(id, "_Wald"), claim, paste(label, "difference in log-OR (Wald)"), f$estimate, f$lo, f$hi, src = "T_differences_F.csv", row = paste0("id=", fid))
  if (ratio) add(paste0(id, "_ratio"), claim, paste(label, "ratio of ORs (Wald)"), exp(f$estimate), exp(f$lo), exp(f$hi), src = "T_differences_F.csv", row = paste0("id=", fid, ", exp()"))
  add(paste0(id, "_P"), claim, paste(label, "P (Wald)"), f$P, kind = "P", src = "T_differences_F.csv", row = paste0("id=", fid))
  m <- MU |> filter(family == "F", model_id == fid)
  add(paste0(id, "_Holm"), claim, paste(label, "Holm-adjusted P (family F)"), m$P_holm, kind = "P", src = "T_multiplicity.csv", row = paste0("family=F, model_id=", fid))
}
fdiff("E14_F4", "C4", "F4", "weeks 8–14 primary parasitism, oat minus cabbage")
b <- one(BM, model_id == "M_F4_joint_primary", term == "Oat_minus_Cabbage")
add("E14_F4_Bayes", "C4", "weeks 8–14 primary parasitism, oat minus cabbage, ratio of ORs (Bayesian)", b$OR, b$OR_lo, b$OR_hi, src = "T_bayes_contrasts_main.csv", row = "model_id=M_F4_joint_primary, term=Oat_minus_Cabbage")

## C5 hyperparasitism in opposite directions ---------------------------------------------------------
rateFrac("E15_oatP2_hyper", "C5", "R2_hyper_rate", "Oat", "2"); contrast4("E15_oatP2_hyper", "C5", "M_R2_oat", "2", "oat P2 hyperparasitism")
for (per in c("1", "2", "3")) { rateFrac(paste0("E16_cabP", per, "_hyper"), "C5", "R2_hyper_rate", "Cabbage", per)
  contrast4(paste0("E16_cabP", per, "_hyper"), "C5", "M_R2_cab", per, paste0("cabbage P", per, " hyperparasitism")) }
fdiff("E17_F3", "C5", "F3", "weeks 8–14 hyperparasitism, oat minus cabbage")
for (tm in c("contrast Inter_vs_Mono CropF Oat", "contrast Inter_vs_Mono CropF Cabbage", "Oat_minus_Cabbage")) {
  b <- one(BM, model_id == "M_F3_joint_hyper", term == tm); lab <- sub("contrast Inter_vs_Mono CropF ", "OR ", tm)
  add(paste0("E17_F3_Bayes_", gsub(" ", "", lab)), "C5", paste("weeks 8–14 hyperparasitism (joint model, Bayesian main priors):", lab), b$OR, b$OR_lo, b$OR_hi,
      src = "T_bayes_contrasts_main.csv", row = paste0("model_id=M_F3_joint_hyper, term=", tm))
}
b <- one(BM, model_id == "M_F3_joint_hyper", term == "Oat_minus_Cabbage")
add("E17_F3_Bayes_P", "C5", "posterior P(oat log-OR < cabbage log-OR)", b$P_lt0, src = "T_bayes_contrasts_main.csv", row = "model_id=M_F3_joint_hyper, term=Oat_minus_Cabbage")
for (pr in c("skeptical", "flat", "student_t", "sd_exp1")) {
  b <- one(BS, model_id == "M_F3_joint_hyper", term == "Oat_minus_Cabbage", prior == pr)
  add(paste0("E17_F3_prior_", pr), "C5", paste("F3 ratio of ORs under prior", pr), b$OR, b$OR_lo, b$OR_hi, src = "T_bayes_contrasts_sensitivity.csv",
      row = paste0("model_id=M_F3_joint_hyper, term=Oat_minus_Cabbage, prior=", pr))
}
for (cr in c("Oat", "Cabbage")) for (wn in c("wk8-11", "wk12-14", "wk8-14")) rateFrac(sprintf("E18_%s_%s_hyper", cr, sub("-", "_", wn)), "C5", "R2_hyper_rate", cr, wn)

## C3 detail: the two within-field yardsticks for every rate contrast (R1, R2) ---------------------
WFr <- WF |> filter(family == "A_rates") |> arrange(Crop, model_id, Period)
for (i in seq_len(nrow(WFr))) {
  k <- sprintf("%s_P%s", sub("^M_", "", WFr$model_id[i]), WFr$Period[i]); rw <- sprintf("model_id=%s, Period=%s", WFr$model_id[i], WFr$Period[i])
  add(paste0("E09r_", k, "_d"), "C3", paste(k, "standardised difference d (strip level, empirical logit)"), WFr$d_std[i], src = "T_within_vs_between_field.csv", row = rw)
  add(paste0("E09r_", k, "_abslogOR"), "C3", paste(k, "|log-OR| (Wald)"), abs(WFr$logOR[i]), src = "T_within_vs_between_field.csv", row = rw)
  add(paste0("E09r_", k, "_sdmodel"), "C3", paste(k, "model-based within-field SD (strip-week, logit)"), WFr$sd_within_model[i], src = "T_within_vs_between_field.csv", row = rw)
}

## C4 post hoc: oat primary parasitism, change from P1 to P2 ---------------------------------------
PH <- TB("T_posthoc_oat_period_change.csv")
for (mt in c("Wald", "Bayesian")) {
  r <- PH[grepl(mt, PH$method), ]
  add(paste0("E25_posthoc_", mt), "C4", paste0("POST HOC: oat primary parasitism, ratio of ORs P2 vs P1 (", mt, ")"), r$ratio_of_ORs, r$ratio_lo, r$ratio_hi,
      src = "T_posthoc_oat_period_change.csv", row = paste("method contains", mt), note = "post hoc; not in analysis plan v1.0")
}
r <- PH[grepl("Wald", PH$method), ]
add("E25_posthoc_P", "C4", "POST HOC: P (Wald) for the P1-to-P2 change", r$P, kind = "P", src = "T_posthoc_oat_period_change.csv", row = "method contains Wald", note = "post hoc")
r <- PH[grepl("Bayesian", PH$method), ]
add("E25_posthoc_BayesP", "C4", "POST HOC: posterior P(change < 0)", r$P_lt0, src = "T_posthoc_oat_period_change.csv", row = "method contains Bayesian", note = "post hoc")

## C6 trophic rank, composition, diversity, networks ----------------------------------------------
fdiff("E19_F1", "C6", "F1", "oat P2 primary minus hyper log-OR")
b <- TB("T_bayes_F1.csv")
add("E19_F1_Bayes", "C6", "oat P2 primary minus hyper, difference in log-OR (Bayesian)", b$logOR, b$logOR_lo, b$logOR_hi, src = "T_bayes_F1.csv", row = "row 1")
fdiff("E20_F5", "C6", "F5", "cabbage true-hyperparasitoid minus Asaphes share log-OR", ratio = FALSE)
b <- one(BM, model_id == "M_F5_cab_true_vs_Asaphes", term == "true_minus_Asaphes")
add("E20_F5_Bayes", "C6", "cabbage true minus Asaphes, ratio of ORs (Bayesian)", b$OR, b$OR_lo, b$OR_hi, src = "T_bayes_contrasts_main.csv", row = "model_id=M_F5_cab_true_vs_Asaphes, term=true_minus_Asaphes")
fdiff("E20_F2", "C6", "F2", "oat P2 hyperparasitism on Ephedrus minus Aphidius hosts", ratio = FALSE)
contrast4("E21_oat_Alloxysta", "C6", "M_R4_oat_Alloxysta", "2", "oat P2 Alloxysta share of hyperparasitoids")
contrast4("E21_oat_Dendrocerus", "C6", "M_R4_oat_Dendrocerus", "2", "oat P2 Dendrocerus share of hyperparasitoids")
DV <- TB("T_diversity_lmm_KR.csv") |> filter(q == "q1")
add("E22_q1_n", "C6", "Hill q1 contrasts / with 95% CI excluding 1", sprintf("%d / %d", nrow(DV), sum(DV$ratio_lo > 1 | DV$ratio_hi < 1)), kind = "txt",
    src = "T_diversity_lmm_KR.csv", row = "q=q1")
add("E22_q1_range", "C6", "Hill q1 ratio (Inter/Mono) range of point estimates", sprintf("%s–%s", fmtE(min(DV$ratio)), fmtE(max(DV$ratio))), kind = "txt",
    src = "T_diversity_lmm_KR.csv", row = "q=q1")
for (mid in c("M_D_cab_hyper_q1")) for (per in c(1, 3)) {
  r <- one(DV, model_id == mid, Period == per)
  add(sprintf("E22_%s_P%d", mid, per), "C6", sprintf("%s period %d ratio", mid, per), r$ratio, r$ratio_lo, r$ratio_hi, src = "T_diversity_lmm_KR.csv", row = sprintf("model_id=%s, Period=%d", mid, per))
}
NW <- TB("T_network_lmm_KR.csv") |> mutate(excl = lo > 0 | hi < 0)
add("E23_net_n", "C6", "network contrasts (rarefied + null-model z) / with 95% CI excluding 0", sprintf("%d / %d", nrow(NW), sum(NW$excl)), kind = "txt",
    src = "T_network_lmm_KR.csv", row = "all rows")
add("E23_net_excl", "C6", "network contrasts with CI excluding 0", paste(sprintf("%s P%s", sub("^M_", "", NW$model_id[NW$excl]), NW$Period[NW$excl]), collapse = "; "), kind = "txt",
    src = "T_network_lmm_KR.csv", row = "lo > 0 | hi < 0")
r <- one(NW, model_id == "M_W_oat_aphid_primary_rar_G", Period == 1)
add("E23_oatP1_rarG", "C6", "oat P1 aphid–primary rarefied generality ratio (Inter/Mono)", exp(r$estimate), exp(r$lo), exp(r$hi), src = "T_network_lmm_KR.csv",
    row = "model_id=M_W_oat_aphid_primary_rar_G, Period=1, exp()")
r <- one(NW, model_id == "M_W_oat_aphid_primary_zPat_G", Period == 1)
add("E23_oatP1_zG", "C6", "oat P1 aphid–primary generality null-model z difference (Patefield)", r$estimate, r$lo, r$hi, src = "T_network_lmm_KR.csv",
    row = "model_id=M_W_oat_aphid_primary_zPat_G, Period=1")
mD <- MU |> filter(family == "D")
add("E23_minHolm_D", "C6", "smallest Holm-adjusted P among network contrasts (family D)", min(mD$P_holm, na.rm = TRUE), kind = "P", src = "T_multiplicity.csv", row = "family=D, min P_holm")

## C7 design facts ---------------------------------------------------------------------------------
DS <- TB("T_descriptive_design.csv"); r <- one(DS, Crop == "all")
add("E24_plots", "C7", "plots (quadrats) sampled", r$n_plots, kind = "int", src = "T_descriptive_design.csv", row = "Crop=all")
add("E24_plots_zero", "C7", "plots with neither live aphids nor mummies", r$n_plots_zero_aphids_and_mummies, kind = "int", src = "T_descriptive_design.csv", row = "Crop=all")
add("E24_plots_mummyonly", "C7", "plots with mummies but no live aphids", r$n_plots_zero_live_aphids, kind = "int", src = "T_descriptive_design.csv", row = "Crop=all")
add("E24_strips", "C7", "strips sampled", r$n_strips, kind = "int", src = "T_descriptive_design.csv", row = "Crop=all")

EV <- bind_rows(E)
stopifnot(!anyDuplicated(EV$evidence_id))
write.csv(EV, P("03_results/tables/T_stage3_evidence.csv"), row.names = FALSE, fileEncoding = "UTF-8")
cat("evidence items:", nrow(EV), "\n")
print(EV |> select(evidence_id, display) |> as.data.frame(), right = FALSE)
