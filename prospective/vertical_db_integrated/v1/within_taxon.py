"""Is the cross-tier concordance only a family-level effect? Usage: python within_taxon.py INTEGRATED.sqlite CONCORDANCE_DIR
Within each source, rank both scores, subtract the family (or genus) mean rank, correlate the residuals;
families/genera with one shared species drop out. Pool by Fisher z with weights n - k - 2."""
import sqlite3, sys, json
import numpy as np, pandas as pd
from scipy.stats import pearsonr
c = sqlite3.connect(sys.argv[1]); d = sys.argv[2]
fam = pd.read_sql("select lower(candidate_name) k, candidate_family f from taxonomy_candidate_links where candidate_family is not null", c)
fam = fam.drop_duplicates('k').set_index('k').f
pp = pd.read_csv(f'{d}/concordance_pairs.csv')
pp['genus'] = pp.concept_key.str.split('_').str[0]
pp['family'] = pp.concept_key.map(fam)
pp['family'] = pp.family.fillna(pp.genus.map(pp.dropna(subset=['family']).groupby('genus').family.first()))
out = {}
for col in ['family', 'genus']:
    rows, Z, W = [], [], []
    for sid, g in pp.groupby('source_id'):
        g = g.dropna(subset=[col]).copy()
        g['rx'] = g.cohort_score.rank(); g['ry'] = g.target_score.rank()
        g = g[g.groupby(col)[col].transform('size') >= 2]
        if len(g) < 5:
            continue
        g['dx'] = g.rx - g.groupby(col).rx.transform('mean'); g['dy'] = g.ry - g.groupby(col).ry.transform('mean')
        if g.dx.std() == 0 or g.dy.std() == 0:
            continue
        r = pearsonr(g.dx, g.dy).statistic; k = g[col].nunique(); n = len(g)
        rows.append(dict(source_id=sid, species=n, groups=k, r=r))
        Z.append(np.arctanh(np.clip(r, -.999, .999))); W.append(max(n - k - 2, 1))
    Z, W = np.array(Z), np.array(W); z = (Z * W).sum() / W.sum(); se = 1 / np.sqrt(W.sum())
    out[col] = dict(sources=rows, pooled_r=float(np.tanh(z)), ci95=[float(np.tanh(z - 1.96 * se)), float(np.tanh(z + 1.96 * se))])
print(json.dumps(out, indent=1))
open(f'{d}/within_taxon.json', 'w').write(json.dumps(out, indent=1))
