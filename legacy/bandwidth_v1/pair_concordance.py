"""Effect size readers can picture: in species pairs recorded in the same source, how often is the
narrower-band species the higher one?  Ties in the vertical score count one half.  Pairs whose bandwidths
differ by < 10% are dropped (the published values are rounded species means).  Null: shuffle scores within
source (10,000).  Reported for all pairs and for pairs within one family, by group.
Usage: python pair_concordance.py out1/source_species_scores.csv OUT.csv
"""
import sys
import numpy as np, pandas as pd

S = pd.read_csv(sys.argv[1])
S = S[~S.hdc & S.log_band.notna()]
rng = np.random.default_rng(7)

def pairs(g):
    k = g.key.values; b = g.log_band.values; s = g.score.values; f = g.family.fillna('?').values
    i, j = np.triu_indices(len(g), 1)
    keep = np.abs(b[i] - b[j]) > np.log(1.1)
    i, j = i[keep], j[keep]
    narrow_i = b[i] < b[j]
    hi_i = np.sign(s[i] - s[j])
    conc = np.where(hi_i == 0, .5, ((hi_i > 0) == narrow_i).astype(float))
    return i, j, conc, f[i] == f[j]

rows = []
R_ = 10000
for grp in ['acoustic_discovery', 'acoustic_replication', 'capture', 'isotope', 'array_nonforest']:
    G = S[S.group == grp]
    for scope in ['all_pairs', 'within_family']:
        obs, n, nsrc, null = 0.0, 0, 0, np.zeros(R_)
        for sid, g in G.groupby('source_id'):
            if len(g) < 4:
                continue
            i, j, conc, same = pairs(g)
            m = same if scope == 'within_family' else np.ones(len(conc), bool)
            if m.sum() == 0:
                continue
            i, j = i[m], j[m]
            narrow_i = g.log_band.values[i] < g.log_band.values[j]
            obs += conc[m].sum(); n += m.sum(); nsrc += 1
            sp = np.take_along_axis(np.tile(g.score.values, (R_, 1)), rng.random((R_, len(g))).argsort(1), 1)
            d = np.sign(sp[:, i] - sp[:, j])
            null += np.where(d == 0, .5, ((d > 0) == narrow_i).astype(float)).sum(1)
        if n == 0:
            continue
        frac = obs / n; null = null / n
        rows.append(dict(group=grp, scope=scope, sources=nsrc, pairs=int(n), narrower_is_higher=frac,
                         null_lo=np.quantile(null, .025), null_hi=np.quantile(null, .975),
                         p_one_sided=(np.sum(null >= frac) + 1) / (R_ + 1)))
R = pd.DataFrame(rows)
R.to_csv(sys.argv[2], index=False)
print(R.round(3).to_string(index=False))
