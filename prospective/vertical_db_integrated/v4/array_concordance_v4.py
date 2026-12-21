"""Sensitivity: does the forest-stratum species order from the paired cohort also order flight heights in the
non-forest 3D array (Barre solar parks / controls)? Usage: python array_concordance_v4.py V4.sqlite COHORT_SCORES.csv OUT.json"""
import sqlite3, sys, json
import numpy as np, pandas as pd
from scipy.stats import spearmanr
c = sqlite3.connect(sys.argv[1]); sc = pd.read_csv(sys.argv[2], index_col=0)
fp = pd.read_sql('select * from int_flight_positions where concept_key is not null', c)
rng = np.random.default_rng(7)
res = {}
for label, g in [('all_sites', fp), ('control_sites', fp[fp.site_type == 'C']), ('treatment_sites', fp[fp.site_type == 'T'])]:
    site_med = g.groupby(['site', 'concept_key']).z_m.median().reset_index()
    sp = site_med.groupby('concept_key').z_m.median()
    n = g.groupby('concept_key').size()
    shared = sorted(set(sp.index) & set(sc.index))
    x = sc.loc[shared, 'score'].values; y = sp.loc[shared].values
    rho = spearmanr(x, y).statistic
    perm = np.array([spearmanr(x, rng.permutation(y)).statistic for _ in range(20000)])
    res[label] = dict(species=len(shared), rho=float(rho), p_perm_one_sided=float((np.sum(perm >= rho) + 1) / 20001),
                      rows=[dict(concept_key=k, cohort_score=float(sc.loc[k, 'score']), median_z_m=float(sp[k]), points=int(n[k])) for k in shared])
json.dump(res, open(sys.argv[3], 'w'), indent=1)
for k, v in res.items():
    print(k, v['species'], round(v['rho'], 3), v['p_perm_one_sided'])
print(pd.DataFrame(res['all_sites']['rows']).sort_values('cohort_score').to_string())
