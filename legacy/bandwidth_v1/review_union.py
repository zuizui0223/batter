"""Discovery frame of the 2026-12-20 association review (v13 archive, phylogenetic REML with 20-tree mean
covariance, forest random slope), refit with the bandwidth union (162 species) instead of the 65-key
functional table; also peak frequency and duration from the same compilation.
Usage (from the review branch root): python review_union.py species_traits.csv OUT.csv"""
import sys
from pathlib import Path
sys.argv, args = [sys.argv[0]], sys.argv[1:]
sys.path.insert(0, str(Path.cwd() / 'association_review'))
import pandas as pd, numpy as np
import review as R
T = pd.read_csv(args[0], index_col=0)
d = R.d.copy()
key = d.taxon_key.replace({'perimyotis_subflavus': 'perimyotis_subflavus'})
for c in ['band', 'pf', 'dur']:
    d['u_' + c] = key.map(T[c])
rows = []
for tr in ['band', 'u_band', 'u_pf', 'u_dur']:
    for sub, b in [('all', d), ('capture', d[d.method == 'capture']), ('acoustic', d[d.method == 'acoustic'])]:
        r = R.one(b, tr, sub)
        if r: rows.append(r)
out = pd.DataFrame(rows)
out.to_csv(args[1], index=False)
print(out[['trait', 'subset', 'n_rows', 'n_forest', 'n_species', 'beta', 'lo', 'hi', 'p']].round(3).to_string(index=False))
