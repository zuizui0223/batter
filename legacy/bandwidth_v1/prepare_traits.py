"""Species call and wing traits for the bandwidth analysis.

Call parameters: every repo table that carries a search-phase bandwidth column (all derived from the
Castro et al. 2024 Supplementary Table 3 / Collen 2012 compilation; 11 blobs). Values are checked to agree
across tables (log-stored copies back-transformed) and the union is kept, one row per species.
Wing: D3/D5 ratio from v42 coverage (the ratio used in the published association review), else the
digit3/digit5 lengths in the integrated DB; aspect ratio, mass from the integrated DB wide trait view.
Family / genus from the old DB map_species and conenna_traits tables.

Usage: python prepare_traits.py BLOBDIR BLOBLIST INTEGRATED_V9.sqlite OLD_DB_V4.sqlite V42_COVERAGE.csv OUT.csv
"""
import sys, sqlite3
from pathlib import Path
import numpy as np, pandas as pd

blobdir, bloblist, v9, old, cov, out = sys.argv[1:7]
paths = pd.read_csv(bloblist, sep='\t', header=None, names=['oid', 'path'])
rows = []
for oid, path in paths.itertuples(index=False):
    d = pd.read_csv(Path(blobdir) / f'{oid}.csv')
    sp = [c for c in d.columns if c.lower() in ('species', 'taxon_key')]
    if not sp:
        continue
    x = pd.DataFrame({'species': d[sp[0]]})
    for name, plain, logged in [('band', 'Band', 'log_band'), ('pf', 'PF', 'log_PF'), ('dur', 'duration', 'log_duration')]:
        if plain in d:
            x[name] = d[plain]
        elif logged in d:
            x[name] = np.exp(d[logged])
    if 'band' not in x:
        continue
    x = x.dropna(subset=['band'])
    x['blob'] = oid; x['path'] = path
    rows.append(x)
a = pd.concat(rows)
a['species'] = a.species.str.strip().str.lower().str.replace(' ', '_')
chk = a.groupby('species').agg(bmin=('band', 'min'), bmax=('band', 'max'), pmin=('pf', 'min'), pmax=('pf', 'max'))
assert ((chk.bmax - chk.bmin) / chk.bmin < 1e-3).all(), 'bandwidth disagreement between repo tables'
ok = chk.pmin.notna()
assert ((chk.pmax[ok] - chk.pmin[ok]) / chk.pmin[ok] < 1e-3).all(), 'peak frequency disagreement'
call = a.groupby('species').agg(band=('band', 'median'), pf=('pf', 'median'), dur=('dur', 'median'),
                                n_tables=('blob', 'nunique'), first_path=('path', 'first'))

c = sqlite3.connect(v9)
cur = pd.read_sql('select concept_key, current_key from int_species_current', c)
to_cur = dict(zip(cur.concept_key, cur.current_key))
call.index = [to_cur.get(k, k) for k in call.index]
call = call[~call.index.duplicated()]
w = pd.read_sql('select * from int_trait_wide_current', c).set_index('concept_key')
w.index = [to_cur.get(k, k) for k in w.index]
w = w[~w.index.duplicated()]
cv = pd.read_csv(cov, index_col=0)
ratio = cv.v42.dropna(); ratio.index = [to_cur.get(k, k) for k in ratio.index]
ratio = ratio[~ratio.index.duplicated()]
dig = (w.digit3_mm / w.digit5_mm).dropna()

o = sqlite3.connect(old)
fam = pd.concat([pd.read_sql('select species, genus, family from map_species', o),
                 pd.read_sql('select Binomial2019 as species, genus, family from conenna_traits', o)])
fam['species'] = fam.species.str.strip().str.lower().str.replace(' ', '_')
gen2fam = fam.dropna(subset=['family']).assign(genus=lambda d: d.genus.str.lower()).groupby('genus').family.agg(
    lambda s: s.value_counts().index[0])

keys = sorted(set(call.index) | set(w.index))
t = pd.DataFrame(index=pd.Index(keys, name='current_key'))
t = t.join(call)
t['ratio_v42'] = ratio
t['ratio_digits'] = dig
t['ratio'] = t.ratio_v42.fillna(t.ratio_digits)
t['ar'] = w.aspect_ratio
t['mass'] = w.mass_g
t['wl'] = w.wing_loading_N_m2
t['pf_any'] = t.pf.fillna(w.peak_frequency_khz)
t['genus'] = [k.split('_')[0] for k in t.index]
GEN_FAM = {'hsunycteris': 'Phyllostomidae', 'lonchophylla': 'Phyllostomidae', 'neoeptesicus': 'Vespertilionidae',
           'cnephaeus': 'Vespertilionidae', 'alionoctula': 'Vespertilionidae', 'desmalopex': 'Pteropodidae'}
t['family'] = t.genus.map(gen2fam).str.title().fillna(t.genus.map(GEN_FAM))
t.to_csv(out)
print('species with bandwidth', t.band.notna().sum(), 'with family', t[t.band.notna()].family.notna().sum())
print(t[t.band.notna()].family.value_counts().to_string())
