# Stage 0 inventory (no models). Reads 00_raw_data only; writes 03_results/tables/S0_*.csv
# Week numbering follows the thesis: week 1 starts 2024-05-13 (oat sowing date).
import pandas as pd, numpy as np, pathlib, hashlib
R = pathlib.Path(__file__).resolve().parents[1]
RAW, OUT = R/'00_raw_data', R/'03_results/tables'
OUT.mkdir(parents=True, exist_ok=True)
W0 = pd.Timestamp('2024-05-13')
def week(d): return ((d - W0).dt.days // 7 + 1).astype(int)

# ---- checksums
rows = []
for f in sorted(RAW.rglob('*')):
    if f.is_file():
        rows.append({'file': str(f.relative_to(R)).replace('\\', '/'), 'bytes': f.stat().st_size,
                     'sha256': hashlib.sha256(f.read_bytes()).hexdigest()})
pd.DataFrame(rows).to_csv(R/'00_raw_data/SHA256SUMS.csv', index=False)

mo = pd.read_excel(RAW/'Mummies_Oat.xlsx'); mc = pd.read_excel(RAW/'Mummies_Cabbage.xlsx')
so = pd.read_excel(RAW/'Strip data_Oat.xlsx'); sc = pd.read_excel(RAW/'Strip data_Cabbage.xlsx')
for d in (so, sc):
    d['Date'] = pd.to_datetime(d['Date'] + '/2024', format='%d/%m/%Y')
for d in (mo, mc, so, sc):
    d['Week'] = week(pd.to_datetime(d['Date']))
# periods exactly as coded in the original scripts (by Round)
mo['Period'] = np.where(mo.Round <= 5, 1, 2); so['Period'] = np.where(so.Round <= 5, 1, 2)
cp = lambda r: np.select([r <= 4, r <= 8], [1, 2], 3)
mc['Period'] = cp(mc.Round); sc['Period'] = cp(sc.Round)
mo['Crop'] = 'Oat'; mc['Crop'] = 'Cabbage'

# ---- variable dictionary
dic = []
for name, d in [('Mummies_Oat', mo), ('Mummies_Cabbage', mc), ('Strip data_Oat', so), ('Strip data_Cabbage', sc)]:
    for c in d.columns:
        v = d[c]
        dic.append({'file': name, 'variable': c, 'dtype': str(v.dtype), 'n_rows': len(v),
                    'n_missing': int(v.isna().sum()), 'n_unique': int(v.nunique()),
                    'example_values': '; '.join(map(str, v.dropna().unique()[:6]))})
pd.DataFrame(dic).to_csv(OUT/'S0_variable_dictionary.csv', index=False)

# ---- round/date/week map
rmap = []
for name, d in [('Mummies_Oat', mo), ('Strip_Oat', so), ('Mummies_Cabbage', mc), ('Strip_Cabbage', sc)]:
    g = d.groupby(['Round', 'Date', 'Week', 'Period']).size().reset_index(name='n_rows')
    g.insert(0, 'file', name); rmap.append(g)
pd.concat(rmap).to_csv(OUT/'S0_round_date_week_map.csv', index=False)

# ---- strip x week sample sizes
def mummy_counts(d, keys):
    d = d.assign(is_hyper=d.Hyperparasitoid.notna(), is_prim=d.Hyperparasitoid.isna(),
                 plot=d.Plant.notna())
    return d.groupby(keys).agg(n_mummies_reared=('Code', 'size'), n_primary_emerged=('is_prim', 'sum'),
                               n_hyper_emerged=('is_hyper', 'sum'),
                               n_mummies_from_plots=('plot', 'sum')).reset_index()
def quadrat_counts(d, aphid_cols, keys):
    d = d.copy(); d[aphid_cols + ['Mummies']] = d[aphid_cols + ['Mummies']].fillna(0)  # blank = 0 (confirmed)
    d['aphids_live'] = d[aphid_cols].sum(axis=1)
    return d.groupby(keys).agg(n_quadrats=('Code', 'size'), quadrat_live_aphids=('aphids_live', 'sum'),
                               quadrat_mummies=('Mummies', 'sum')).reset_index()

for crop, m, s, ac in [('Oat', mo, so, ['S. avenae', 'R. padi', 'M. dirodum', 'S. granium']),
                       ('Cabbage', mc, sc, ['B. brassicae', 'M. persicae'])]:
    for unit, keys in [('week', ['Treatment', 'Strip', 'Week']), ('period', ['Treatment', 'Strip', 'Period'])]:
        a = mummy_counts(m, keys); b = quadrat_counts(s, ac, keys)
        t = b.merge(a, on=keys, how='outer').fillna(0)
        t['n_unemerged'] = 'not recorded'  # no emergence-status field in data
        t.insert(0, 'Crop', crop)
        t.sort_values(keys).to_csv(OUT/f'S0_samplesize_{crop}_strip_x_{unit}.csv', index=False)

# ---- overview numbers to compare with thesis text
ov = []
def add(k, v, note=''): ov.append({'quantity': k, 'value': v, 'note': note})
for p in (1, 2):
    d = mo[mo.Period == p]
    add(f'Oat P{p} mummy records', len(d))
    add(f'Oat P{p} primary emerged', int(d.Hyperparasitoid.isna().sum()))
    add(f'Oat P{p} hyper emerged', int(d.Hyperparasitoid.notna().sum()))
    add(f'Oat P{p} hyper rate (all records)', d.Hyperparasitoid.notna().mean())
    add(f'Oat P{p} prop S. avenae among records', (d.Aphid == 'Sitobion avenae').mean())
    e = d[d.Hyperparasitoid.isna()]
    add(f'Oat P{p} prop Aphidius among emerged primaries', (e.GenusParasitod == 'Aphidius').mean())
    add(f'Oat P{p} prop Ephedrus among emerged primaries', (e.GenusParasitod == 'Ephedrus').mean())
    add(f'Oat P{p} prop Aphidius among all records (host genus)', (d.GenusParasitod == 'Aphidius').mean())
    add(f'Oat P{p} prop Ephedrus among all records (host genus)', (d.GenusParasitod == 'Ephedrus').mean())
    add(f'Oat P{p} n primary species (emerged, species-level names)', e.Parasitoid[e.Parasitoid.str.contains(' ')].nunique())
    h = d[d.Hyperparasitoid.notna()]
    add(f'Oat P{p} n hyper species', h.Hyperparasitoid.nunique())
    if len(h): add(f'Oat P{p} prop Dendrocerus among hypers', (h.GenusHyper == 'Dendrocerus').mean())
    for t in ('Mono', 'Inter'):
        dt = d[d.Treatment == t]
        add(f'Oat P{p} {t} primary emerged (n1)', int(dt.Hyperparasitoid.isna().sum()))
        add(f'Oat P{p} {t} hyper (n2)', int(dt.Hyperparasitoid.notna().sum()))
d = mc
add('Cabbage mummy records', len(d))
add('Cabbage hyper rate overall', d.Hyperparasitoid.notna().mean())
for p in (1, 2, 3):
    add(f'Cabbage P{p} hyper rate', d[d.Period == p].Hyperparasitoid.notna().mean())
    add(f'Cabbage P{p} records', int((d.Period == p).sum()))
e = d[d.Hyperparasitoid.isna()]; h = d[d.Hyperparasitoid.notna()]
add('Cabbage prop D. rapae among emerged primaries', (e.Parasitoid == 'Diaeretiella rapae').mean())
add('Cabbage prop A. fuscicornis among hypers', (h.Hyperparasitoid == 'Alloxysta fuscicornis').mean())
add('Cabbage prop Asaphes among hypers', (h.GenusHyper == 'Asaphes').mean())
add('Cabbage n primary species', e.Parasitoid.nunique()); add('Cabbage n hyper species', h.Hyperparasitoid.nunique())
for t in ('Mono', 'Inter'):
    add(f'Cabbage {t} primary (n1)', int((e.Treatment == t).sum())); add(f'Cabbage {t} hyper (n2)', int((h.Treatment == t).sum()))
# shared taxa between crops
for lvl, col_o, col_c in [('primary species (emerged)', mo[mo.Hyperparasitoid.isna()].Parasitoid, e.Parasitoid),
                          ('hyper species', mo.Hyperparasitoid.dropna(), h.Hyperparasitoid)]:
    sh = sorted(set(col_o) & set(col_c))
    add(f'Shared {lvl}', len(sh), '; '.join(f'{x} (oat {int((col_o==x).sum())}, cabbage {int((col_c==x).sum())})' for x in sh))
# quadrat vs reared mummies
add('Oat quadrat mummies (sum)', so.Mummies.fillna(0).sum()); add('Oat reared mummies with Plant id', int(mo.Plant.notna().sum()))
add('Cabbage quadrat mummies (sum)', sc.Mummies.fillna(0).sum()); add('Cabbage reared mummies with Plant id', int(mc.Plant.notna().sum()))
pd.DataFrame(ov).to_csv(OUT/'S0_overview_numbers.csv', index=False)

# ---- n>=5 / n>5 inclusion per strip-period (what the original LMMs used)
inc = []
for crop, m in (('Oat', mo), ('Cabbage', mc)):
    g = m.assign(prim=m.Hyperparasitoid.isna(), hyp=m.Hyperparasitoid.notna()).groupby(['Treatment', 'Period', 'Strip'])[['prim', 'hyp']].sum()
    g = g.reindex(pd.MultiIndex.from_product([['Mono', 'Inter'], sorted(m.Period.unique()), [1, 2, 3, 4]],
                                             names=['Treatment', 'Period', 'Strip']), fill_value=0).reset_index()
    g.insert(0, 'Crop', crop)
    g['prim_ge5'] = g.prim >= 5; g['prim_gt5'] = g.prim > 5; g['hyp_ge5'] = g.hyp >= 5; g['hyp_gt5'] = g.hyp > 5
    inc.append(g)
pd.concat(inc).to_csv(OUT/'S0_inclusion_rule_strip_period.csv', index=False)
print('done')
