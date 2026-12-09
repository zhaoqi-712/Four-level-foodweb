# 104_supplementary_tables.R — stage 7: Supplementary Tables 1 and 2 cited in the manuscript.
# Table S1: definitions of the nine pre-specified taxon shares (transcribed from build_units() in 20_build_units.R).
# Table S2: all tests grouped into families A-F with raw, Holm and BH P values (from T_multiplicity.csv).
#
# Inputs : 03_results/tables/T_multiplicity.csv
# Outputs: 04_figures/supplement/tables/TableS1_taxon_share_definitions.csv, TableS2_multiplicity.csv
# Run    : Rscript 02_scripts/104_supplementary_tables.R   (from the project root; or via 02_scripts/99_run_all.R)
source("02_scripts/00_helpers.R")
out <- P("04_figures/supplement/tables"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
S1 <- data.frame(
  response = c("R4_oat_specialistAphidius", "R4_oat_Ephedrus_emerged", "R4_oat_Alloxysta", "R4_oat_Dendrocerus",
               "R4_cab_Drapae", "R4_cab_trueHyper", "R4_cab_Afuscicornis", "R4_cab_Asaphes", "R4_cab_Asaphesinae_amongPseudo"),
  crop = c(rep("Oat", 4), rep("Cabbage", 5)),
  numerator = c("Aphidius rhopalosiphi or A. uzbekistanicus emerged", "Ephedrus plagiator emerged", "hyperparasitoid of genus Alloxysta",
                "hyperparasitoid of genus Dendrocerus", "Diaeretiella rapae emerged", "hyperparasitoid of genus Alloxysta (true hyperparasitoid)",
                "Alloxysta fuscicornis", "hyperparasitoid of genus Asaphes", "hyperparasitoid of genus Asaphes"),
  denominator = c("primary parasitoids emerged from Aphidius mummies", "primary parasitoids emerged", "hyperparasitoids emerged",
                  "hyperparasitoids emerged", "primary parasitoids emerged", "hyperparasitoids emerged", "hyperparasitoids emerged",
                  "hyperparasitoids emerged", "hyperparasitoids emerged other than Alloxysta (mummy hyperparasitoids)"),
  unit = "strip x week count, reared mummies (plot and timed samples)",
  source = "02_scripts/20_build_units.R, build_units()")
write.csv(S1, file.path(out, "TableS1_taxon_share_definitions.csv"), row.names = FALSE, fileEncoding = "UTF-8")
fam <- c(A = "parasitism rates", B = "taxon shares", C = "diversity", D = "networks", E = "coupling", F = "pre-specified differences")
MU <- read.csv(P("03_results/tables/T_multiplicity.csv"), stringsAsFactors = FALSE)
fmtP <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
S2 <- MU |> mutate(family_name = fam[family], estimate = signif(estimate, 2),
                   P = fmtP(P), P_holm = fmtP(P_holm), P_BH = fmtP(P_BH)) |>
  select(family, family_name, model_id, test, Period, estimate, n_tests_in_family, P, P_holm, P_BH)
write.csv(S2, file.path(out, "TableS2_multiplicity.csv"), row.names = FALSE, fileEncoding = "UTF-8")
cat("S1 rows", nrow(S1), "; S2 rows", nrow(S2), "\n")
