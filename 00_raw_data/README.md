# 00_raw_data — SYNTHETIC TEST DATA

**The four spreadsheets in this folder are random test data, not field observations.** They were written by
`02_scripts/00_make_test_data.py` and have exactly the file names, sheet names, column names, column types, codes and
sampling schedule of the real data, so that the whole workflow can be run and checked. They contain no information
from the real study and no effect of cropping configuration; any result computed from them is meaningless.

| File | Sheet | One row per |
|---|---|---|
| `Mummies_Oat.xlsx` | `Raw data` | reared oat aphid mummy |
| `Mummies_Cabbage.xlsx` | `Cabbage` | reared cabbage aphid mummy |
| `Strip data_Oat.xlsx` | `Raw data` | oat plot per strip and sampling round |
| `Strip data_Cabbage.xlsx` | `P1` | cabbage plot per strip and sampling round |

To reproduce the published analysis, replace these four files with the real ones (same names) and run
`Rscript 02_scripts/99_run_all.R`. Column definitions: [docs/DATA.md](../docs/DATA.md).
