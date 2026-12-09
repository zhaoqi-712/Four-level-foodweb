# 10_clean_data.R — build analysis-ready tables from 00_raw_data (read-only).
# Every edit to the raw values is listed in 01_clean_data/cleaning_log.csv.
#
# Inputs : 00_raw_data/Mummies_Oat.xlsx, Mummies_Cabbage.xlsx, Strip data_Oat.xlsx, Strip data_Cabbage.xlsx
# Outputs: 01_clean_data/mummies_clean.csv, quadrats_clean.csv, cleaning_log.csv
# Run    : Rscript 02_scripts/10_clean_data.R   (from the project root; or via 02_scripts/99_run_all.R)
#
# Steps:
#   1. Read the two rearing sheets (one row per mummy) and apply the cleaning rules, logging every change:
#      (1) plot number taken from Code where Plant disagrees; (2) spelling of Alloxysta.
#   2. Derive Week from the date (week 1 = week of 13 May 2024), Period from Round (oat: rounds 1-5 / 6+;
#      cabbage: 1-4 / 5-8 / 9-10), Config, Position, StripID, Sampling (plot vs timed search) and Fate
#      (primary parasitoid vs hyperparasitoid emerged); write mummies_clean.csv.
#   3. Read the two plot sheets, set blank counts to 0, add LiveAphids (sum over aphid species) and the same
#      design columns; write quadrats_clean.csv.
#   4. Write cleaning_log.csv.
suppressPackageStartupMessages({library(readxl); library(dplyr); library(tidyr)})
root <- getwd()   # run from the project root: Rscript 02_scripts/10_clean_data.R
stopifnot(dir.exists(file.path(root, "00_raw_data")))
raw <- file.path(root, "00_raw_data"); out <- file.path(root, "01_clean_data")
dir.create(out, showWarnings = FALSE)
w0 <- as.Date("2024-05-13")                 # week 1 = oat sowing week (thesis convention)
week_of <- function(d) as.integer(floor(as.numeric(as.Date(d) - w0) / 7) + 1)
log <- list()
note <- function(file, row, field, old, new, reason)
  log[[length(log) + 1]] <<- data.frame(file, excel_row = row, field, old = as.character(old),
                                        new = as.character(new), reason)

## ---- mummy (rearing) data ------------------------------------------------
mo <- read_excel(file.path(raw, "Mummies_Oat.xlsx")) |> mutate(Crop = "Oat")
mc <- read_excel(file.path(raw, "Mummies_Cabbage.xlsx")) |> mutate(Crop = "Cabbage")

# (1) Plant number disagrees with the plant number encoded in Code (the digits after the final "."; e.g. "MC2.3" = plant 3).
#     The data owner confirmed that Code is correct, so Plant is overwritten from Code. A Code without ".<n>" means a
#     timed-search mummy (Plant must be empty). In the original data this rule changes exactly three cabbage rows
#     (Excel rows 204, 242 and 247); on other data it changes whatever disagrees and logs it.
fix_plant <- function(d, file) {
  code_plant <- suppressWarnings(as.numeric(sub(".*[.]([0-9]+)$", "\\1", ifelse(grepl("[.][0-9]+$", d$Code), d$Code, NA))))
  bad <- which(!(is.na(code_plant) & is.na(d$Plant)) & (is.na(code_plant) | is.na(d$Plant) | code_plant != d$Plant))
  for (r in bad) {
    note(file, r + 1, "Plant", d$Plant[r], code_plant[r], paste("Plant disagrees with Code", d$Code[r], "; Code taken as correct"))
    d$Plant[r] <- code_plant[r]
  }
  d
}
mo <- fix_plant(mo, "Mummies_Oat.xlsx"); mc <- fix_plant(mc, "Mummies_Cabbage.xlsx")
# (2) spelling
bad <- which(mo$Hyperparasitoid == "Alloxyta victrix")
for (r in bad) note("Mummies_Oat.xlsx", r + 1, "Hyperparasitoid", "Alloxyta victrix", "Alloxysta victrix", "spelling")
mo$Hyperparasitoid[bad] <- "Alloxysta victrix"

mum <- bind_rows(mo |> mutate(TreatmentPeriod = NA_character_), mc) |>
  mutate(Date = as.Date(Date), Week = week_of(Date),
         Period = case_when(Crop == "Oat" & Round <= 5 ~ 1L, Crop == "Oat" ~ 2L,
                            Round <= 4 ~ 1L, Round <= 8 ~ 2L, TRUE ~ 3L),
         Config = factor(Treatment, levels = c("Mono", "Inter")),
         Position = factor(Strip), StripID = paste(Crop, Treatment, Strip, sep = "_"),
         Sampling = ifelse(is.na(Plant), "timed", "plot"),
         Fate = ifelse(is.na(Hyperparasitoid), "primary_emerged", "hyper_emerged"),
         # primary-parasitoid node: species for emerged primaries; host genus (oat) for hyperparasitised mummies
         PrimaryTaxon = ifelse(Fate == "primary_emerged", Parasitoid, GenusParasitod),
         HostGenus = GenusParasitod) |>
  select(Crop, Date, Round, Week, Period, Config, Position, StripID, Plant, Sampling, Code,
         Aphid, Fate, Parasitoid, PrimaryTaxon, HostGenus, Hyperparasitoid, GenusHyper)
write.csv(mum, file.path(out, "mummies_clean.csv"), row.names = FALSE)

## ---- strip (quadrat) data: blank = 0 (confirmed) ---------------------------
so <- read_excel(file.path(raw, "Strip data_Oat.xlsx"))
sc <- read_excel(file.path(raw, "Strip data_Cabbage.xlsx"))
long <- function(d, crop, aphids) d |>
  mutate(across(all_of(c(aphids, "Mummies")), ~ replace_na(as.numeric(.x), 0)),
         Date = as.Date(paste0(Date, "/2024"), "%d/%m/%Y"), Crop = crop,
         LiveAphids = rowSums(across(all_of(aphids))))
quad <- bind_rows(
  long(so, "Oat", c("S. avenae", "R. padi", "M. dirodum", "S. granium")) |>
    rename(S_avenae = `S. avenae`, R_padi = `R. padi`, M_dirhodum = `M. dirodum`, S_graminum = `S. granium`),
  long(sc, "Cabbage", c("B. brassicae", "M. persicae")) |>
    rename(B_brassicae = `B. brassicae`, M_persicae = `M. persicae`)) |>
  mutate(Week = week_of(Date),
         Period = case_when(Crop == "Oat" & Round <= 5 ~ 1L, Crop == "Oat" ~ 2L,
                            Round <= 4 ~ 1L, Round <= 8 ~ 2L, TRUE ~ 3L),
         Config = factor(Treatment, levels = c("Mono", "Inter")), Position = factor(Strip),
         StripID = paste(Crop, Treatment, Strip, sep = "_")) |>
  select(Crop, Date, Round, Week, Period, Config, Position, StripID, Plant, Code,
         any_of(c("S_avenae", "R_padi", "M_dirhodum", "S_graminum", "B_brassicae", "M_persicae")),
         LiveAphids, Mummies)
write.csv(quad, file.path(out, "quadrats_clean.csv"), row.names = FALSE)

write.csv(do.call(rbind, log), file.path(out, "cleaning_log.csv"), row.names = FALSE)
cat("mummies:", nrow(mum), " quadrats:", nrow(quad), " edits:", length(log), "\n")
