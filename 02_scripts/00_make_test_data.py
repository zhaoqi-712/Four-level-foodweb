"""Generate SYNTHETIC test data with exactly the structure of the four field spreadsheets.

Why this exists
---------------
The real field and rearing data are not yet public. So that the whole workflow can be run and checked by anyone, this
script writes random data with the same file names, sheet names, column names, column types, codes and sampling
schedule as the real spreadsheets. Replacing the four files in 00_raw_data/ with the real ones (same names) is all
that is needed to reproduce the published results.

The synthetic values are random draws, loosely shaped like the real study (species lists, a seasonal rise in
hyperparasitism, many zero counts), but they contain NO information from the real data and NO real effect of
cropping configuration. Results computed from them are meaningless.

Files written (in the output folder, default 00_raw_data/):
  Mummies_Oat.xlsx        sheet "Raw data" : one row per oat aphid mummy reared in the laboratory
  Mummies_Cabbage.xlsx    sheet "Cabbage"  : one row per cabbage aphid mummy reared in the laboratory
  Strip data_Oat.xlsx     sheet "Raw data" : one row per oat plot (plant + 3 neighbours) per strip and round
  Strip data_Cabbage.xlsx sheet "P1"       : one row per cabbage plot (one plant) per strip and round
Column meanings are documented in docs/DATA.md.

Usage (from the repository root):
  python 02_scripts/00_make_test_data.py                # writes to 00_raw_data/, refuses to overwrite existing files
  python 02_scripts/00_make_test_data.py --force        # overwrite (never do this on a folder holding real data)
  python 02_scripts/00_make_test_data.py --out some/dir --seed 1
Requires pandas, numpy and openpyxl.
"""
import argparse
import pathlib
import sys

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------------------------------------------
# Study design (public information, as described in the Methods)
# ---------------------------------------------------------------------------------------------------------------
TREATMENTS = ["Mono", "Inter"]          # Mono = monoculture field, Inter = strip-intercropped field
STRIPS = [1, 2, 3, 4]                   # four sampled strips per crop and field; same number = same north-south position
PLOTS = [1, 2, 3, 4, 5, 6]              # six plots per strip and sampling round

# plot-sampling rounds (day/month strings, as typed in the field sheets)
STRIP_DATES = {
    "Oat": ["28/05", "07/06", "12/06", "19/06", "25/06", "02/07", "08/07", "15/07", "22/07", "29/07", "05/08", "12/08"],
    "Cabbage": ["01/07", "08/07", "15/07", "22/07", "29/07", "05/08", "12/08", "20/08", "29/08", "06/09"],
}
# mummy-collection rounds (dates as stored in the rearing sheets)
MUMMY_DATES = {
    "Oat": ["2024-05-28", "2024-06-07", "2024-06-12", "2024-06-19", "2024-06-26", "2024-07-04", "2024-07-09",
            "2024-07-22", "2024-08-01", "2024-08-07", "2024-08-13"],
    "Cabbage": ["2024-07-01", "2024-07-08", "2024-07-15", "2024-07-23", "2024-07-31", "2024-08-07", "2024-08-17",
                "2024-08-20", "2024-08-29", "2024-09-05"],
}
# aphid count columns in the plot sheets (spelling exactly as in the field sheets)
APHID_COLS = {"Oat": ["S. avenae", "R. padi", "M. dirodum", "S. granium"], "Cabbage": ["B. brassicae", "M. persicae"]}

# species pools with sampling weights (taxa recorded in the study; weights are rough, not data)
APHIDS = {"Oat": {"Sitobion avenae": .90, "Metopolophium dirhodum": .05, "Rhopalosiphum padi": .03, "Schizaphis graminum": .02},
          "Cabbage": {"Brevicoryne brassicae": .66, "Myzus persicae": .34}}
PRIMARY = {"Oat": {"Aphidius avenae": .41, "Ephedrus plagiator": .28, "Aphidius uzbekistanicus": .13, "Aphidius rhopalosiphi": .075,
                   "Praon volucre": .04, "Aphelinus asychis": .03, "Aphidius matricariae": .01, "Aphidius ervi": .01,
                   "Praon gallicum": .007, "Diaeretiella rapae": .005, "Praon necans": .003},
           "Cabbage": {"Diaeretiella rapae": .81, "Aphidius avenae": .07, "Praon gallicum": .033, "Praon volucre": .033,
                       "Aphelinus asychis": .015, "Aphidius matricariae": .01, "Ephedrus plagiator": .01, "Praon necans": .01,
                       "Aphidius ervi": .009}}
# oat: the primary-parasitoid host of a hyperparasitised mummy is recorded from mummy morphology (genus level,
# except Ephedrus plagiator); cabbage: the primary host of a hyperparasitoid is not recorded
OAT_HYPER_HOST = {"Ephedrus plagiator": .60, "Aphidius": .30, "Praon": .10}
HYPER = {"Oat": {"Dendrocerus carpenteri": .80, "Alloxysta arcuata": .06, "Coruna clavata": .03, "Alloxysta castanea": .02,
                 "Dendrocerus aphidum": .02, "Asaphes suspensus": .02, "Alloxysta brevis": .02, "Syrphophagus mamitus": .015,
                 "Alloxysta fuscicornis": .01, "Phaenoglyphis villosa": .005},
         "Cabbage": {"Alloxysta fuscicornis": .59, "Asaphes suspensus": .26, "Coruna clavata": .085, "Pachyneuron aphidis": .02,
                     "Pachyneuron muscarum": .02, "Alloxysta arcuata": .007, "Alloxysta brevis": .007, "Asaphes vulgaris": .007,
                     "Pachyneuron formosum": .004}}


def pick(rng, pool, size=None):
    """Draw from a {name: weight} dictionary (weights are normalised)."""
    names = list(pool); w = np.array(list(pool.values()), dtype=float)
    return rng.choice(names, size=size, p=w / w.sum())


def blank_zero(x):
    """Field sheets leave zero counts blank: return NaN for 0."""
    return np.where(x == 0, np.nan, x).astype(float)


def strip_sheet(rng, crop):
    """Plot counts: live aphids per species and mummies, one row per plot. Every plot holds >= 1 aphid or mummy,
    because a plot was defined as the first plant found carrying aphids."""
    rows = []
    n_rounds = len(STRIP_DATES[crop])
    for r, date in enumerate(STRIP_DATES[crop], start=1):
        season = np.sin(np.pi * r / (n_rounds + 1))                 # aphid numbers peak mid-season
        for trt in TREATMENTS:
            for strip in STRIPS:
                for plant in PLOTS:
                    mu = 2 + 25 * season * (2 if crop == "Cabbage" else 1)
                    counts = rng.negative_binomial(1.0, 1.0 / (1.0 + mu * np.array([.85, .08, .05, .02][:len(APHID_COLS[crop])])))
                    mummies = rng.binomial(int(counts.sum()) + 1, 0.04 + 0.10 * r / n_rounds)
                    if counts.sum() + mummies == 0:
                        counts[0] = 1
                    row = {"Date": date, "Round": r, "Crop": crop, "Treatment": trt, "Strip": strip, "Plant": plant,
                           "Code": f"{trt}{strip}.{plant}"}
                    row.update(dict(zip(APHID_COLS[crop], blank_zero(counts))))
                    row["Mummies"] = float(mummies) if mummies > 0 else np.nan
                    rows.append(row)
    return pd.DataFrame(rows)


def mummy_sheet(rng, crop):
    """Reared mummies: plot mummies (Plant 1-6, Code '<M|I><O|C><strip>.<plant>') and mummies from timed searches
    (Plant empty, Code without plant), with the outcome of rearing."""
    rows = []
    n_rounds = len(MUMMY_DATES[crop]); c = "O" if crop == "Oat" else "C"
    for r, date in enumerate(MUMMY_DATES[crop], start=1):
        # share of mummies yielding a hyperparasitoid rises through the season
        p_hyper = (0.03 if r <= 5 else 0.15 + 0.12 * (r - 5)) if crop == "Oat" else 0.12 + 0.08 * (r - 1)
        lam = (2 + 10 * r / n_rounds) if crop == "Oat" else (6 + 6 * r / n_rounds)
        for trt in TREATMENTS:
            for strip in STRIPS:
                timed = (strip + r) % 2 == 0                             # half of the strips are searched each round
                n_plot, n_timed = rng.poisson(lam / 2), (rng.poisson(lam) if timed else 0)
                for k in range(n_plot + n_timed):
                    plant = float(rng.choice(PLOTS)) if k < n_plot else np.nan
                    code = f"{trt[0]}{c}{strip}" + (f".{int(plant)}" if k < n_plot else "")
                    row = {"Date": pd.Timestamp(date), "Round": r}
                    if crop == "Cabbage":
                        row["TreatmentPeriod"] = "A" if r <= 8 else "B"
                    row.update({"Crop": crop, "Treatment": trt, "Strip": strip, "Plant": plant, "Code": code,
                                "Aphid": pick(rng, APHIDS[crop])})
                    if rng.random() < min(p_hyper, 0.95):
                        hyper = pick(rng, HYPER[crop])
                        if crop == "Oat":
                            host = pick(rng, OAT_HYPER_HOST)
                            row.update({"Parasitoid": host, "GenusParasitod": host.split()[0]})
                        else:
                            row.update({"Parasitoid": np.nan, "GenusParasitod": np.nan})
                        row.update({"Hyperparasitoid": hyper, "GenusHyper": hyper.split()[0]})
                    else:
                        prim = pick(rng, PRIMARY[crop])
                        row.update({"Parasitoid": prim, "GenusParasitod": prim.split()[0],
                                    "Hyperparasitoid": np.nan, "GenusHyper": np.nan})
                    rows.append(row)
    cols = ["Date", "Round"] + (["TreatmentPeriod"] if crop == "Cabbage" else []) + \
           ["Crop", "Treatment", "Strip", "Plant", "Code", "Aphid", "Parasitoid", "GenusParasitod", "Hyperparasitoid", "GenusHyper"]
    return pd.DataFrame(rows)[cols]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", default="00_raw_data", help="output folder (default 00_raw_data)")
    ap.add_argument("--seed", type=int, default=20261206, help="random seed")
    ap.add_argument("--force", action="store_true", help="overwrite existing files")
    a = ap.parse_args()
    out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(a.seed)
    files = {"Mummies_Oat.xlsx": ("Raw data", mummy_sheet(rng, "Oat")),
             "Mummies_Cabbage.xlsx": ("Cabbage", mummy_sheet(rng, "Cabbage")),
             "Strip data_Oat.xlsx": ("Raw data", strip_sheet(rng, "Oat")),
             "Strip data_Cabbage.xlsx": ("P1", strip_sheet(rng, "Cabbage"))}
    existing = [f for f in files if (out / f).exists()]
    if existing and not a.force:
        sys.exit(f"refusing to overwrite {existing} in {out} (use --force only on a folder of test data)")
    for f, (sheet, df) in files.items():
        df.to_excel(out / f, sheet_name=sheet, index=False)
        print(f"{out / f}: {len(df)} rows (SYNTHETIC)")


if __name__ == "__main__":
    main()
