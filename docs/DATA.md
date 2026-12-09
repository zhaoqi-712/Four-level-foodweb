# Data

## Input files (`00_raw_data/`)

Four Excel workbooks, one sheet each. The workflow reads them by file name and takes the first sheet; the names below
must be kept when the synthetic files are replaced by the real ones. Blank cells in count columns mean zero.

### `Strip data_Oat.xlsx` (sheet `Raw data`) and `Strip data_Cabbage.xlsx` (sheet `P1`)

One row per plot per sampling round. Used **only** for primary parasitism (R1).

| Column | Type | Meaning |
|---|---|---|
| `Date` | text `dd/mm` | Sampling day (year 2024 is added during cleaning) |
| `Round` | integer | Sampling round (oat 1–12, cabbage 1–10) |
| `Crop` | text | `Oat` or `Cabbage` |
| `Treatment` | text | `Mono` (monoculture field) or `Inter` (strip-intercropped field) |
| `Strip` | integer 1–4 | Strip number; the same number in both fields = the same north–south position |
| `Plant` | integer 1–6 | Plot number within the strip and round |
| `Code` | text | `<Treatment><Strip>.<Plant>`, e.g. `Mono1.3` |
| `S. avenae`, `R. padi`, `M. dirodum`, `S. granium` | number | Oat: live aphids of *Sitobion avenae*, *Rhopalosiphum padi*, *Metopolophium dirhodum*, *Schizaphis graminum* (column spelling as in the field sheets) |
| `B. brassicae`, `M. persicae` | number | Cabbage: live aphids of *Brevicoryne brassicae*, *Myzus persicae* |
| `Mummies` | number | Aphid mummies in the plot (all were collected for rearing) |

A plot is the first plant found carrying aphids when walking along the strip from a point 3 m inside the strip edge
(oat: that plant and its three neighbours; cabbage: that plant). Every plot therefore holds at least one live aphid or
mummy, and aphid density cannot be estimated from these data.

### `Mummies_Oat.xlsx` (sheet `Raw data`) and `Mummies_Cabbage.xlsx` (sheet `Cabbage`)

One row per mummy reared in the laboratory (26 °C, individual tubes). Used for hyperparasitism, composition,
diversity and food webs (R2–R7).

| Column | Type | Meaning |
|---|---|---|
| `Date` | date | Collection date |
| `Round` | integer | Collection round (oat 1–11, cabbage 1–10) |
| `TreatmentPeriod` | text | Cabbage only: `A` (rounds 1–8) or `B` (rounds 9–10); not used in the analysis |
| `Crop`, `Treatment`, `Strip` | | As above |
| `Plant` | number | Plot number for mummies collected in plots; empty for mummies from timed searches |
| `Code` | text | `<M\|I><O\|C><Strip>[.<Plant>]`, e.g. `MO2.4` = monoculture oat strip 2 plot 4; `IC3` = intercropped cabbage strip 3, timed search. (Some cabbage codes are written `Mono3.1` / `Inter2`.) |
| `Aphid` | text | Aphid host species (from the empty mummy) |
| `Parasitoid` | text | Primary parasitoid species if one emerged. If a hyperparasitoid emerged from an oat mummy: the primary host identified from mummy morphology (genus, or *Ephedrus plagiator*). Empty for hyperparasitised cabbage mummies |
| `GenusParasitod` | text | Genus of `Parasitoid` (column spelling as in the original sheets) |
| `Hyperparasitoid` | text | Hyperparasitoid species if one emerged, else empty |
| `GenusHyper` | text | Genus of `Hyperparasitoid` |

## Cleaned data (`01_clean_data/`, written by `10_clean_data.R`)

### `mummies_clean.csv` — one row per reared mummy

| Column | Meaning |
|---|---|
| `Crop`, `Date`, `Round` | As in the raw sheets |
| `Week` | Week number; week 1 = the week starting 13 May 2024 (oat sowing) |
| `Period` | Oat: 1 = weeks 3–7, 2 = weeks 8–14 (rounds ≤ 5 / > 5). Cabbage: 1 = weeks 8–11, 2 = weeks 12–15, 3 = weeks 16–17 (rounds 1–4 / 5–8 / 9–10) |
| `Config` | `Mono` or `Inter` |
| `Position` | Strip number 1–4 (block shared by the two fields) |
| `StripID` | `<Crop>_<Config>_<Position>`, unique strip identifier |
| `Plant`, `Code` | As in the raw sheets, with `Plant` corrected from `Code` where they disagreed |
| `Sampling` | `plot` (Plant given) or `timed` (timed search) |
| `Aphid` | Aphid host species |
| `Fate` | `primary_emerged` or `hyper_emerged` |
| `Parasitoid`, `Hyperparasitoid`, `GenusHyper` | As in the raw sheets |
| `PrimaryTaxon` | Primary-parasitoid node used in the webs: the species for emerged primaries, the host genus for hyperparasitised oat mummies |
| `HostGenus` | Primary-parasitoid genus (`GenusParasitod`) |

### `quadrats_clean.csv` — one row per plot

`Crop`, `Date`, `Round`, `Week`, `Period`, `Config`, `Position`, `StripID`, `Plant`, `Code`, live aphids per species
(`S_avenae`, `R_padi`, `M_dirhodum`, `S_graminum`, `B_brassicae`, `M_persicae`), `LiveAphids` (sum) and `Mummies`.

### `cleaning_log.csv`

Every change made to a raw value: file, Excel row, field, old value, new value and reason.

Cleaning rules (applied to any data set):

1. Blank count cells are zero.
2. If the plot number encoded in `Code` (digits after the last `.`) disagrees with `Plant`, `Code` is taken as correct
   (confirmed by the data owner); a code without a plot number marks a timed-search mummy.
3. The misspelling `Alloxyta victrix` is corrected to `Alloxysta victrix`.

## Conventions used throughout

- **Weeks** are computed from dates, not from rounds (one oat mummy round spans two weeks).
- **Periods** follow the original study (see table above). Comparisons between crops use the shared weeks 8–14.
- **Analysis unit** for rates and shares: strip × week counts (y successes out of n trials), built by `20_build_units.R`.
- **Taxonomic resolution of the webs**: oat aphid – primary parasitoid (species – species), oat primary parasitoid –
  hyperparasitoid (genus – species), cabbage aphid – primary parasitoid (species – species), cabbage aphid –
  hyperparasitoid (species – species).
- **Odds ratios** are always intercropped / monoculture.

## Synthetic test data

The files currently in `00_raw_data/` were written by `02_scripts/00_make_test_data.py`. They have the same file,
sheet and column names, types, codes and sampling schedule as the real data, with random counts and species drawn
from the study's species lists. They contain no information from the real data and no effect of configuration.
