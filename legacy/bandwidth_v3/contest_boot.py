"""Pair contests with a landscape-cluster bootstrap (pairs share species and sources, so binomial p-values
on pairs are anti-conservative).  For each set: share of disagreeing pairs where bandwidth picked the higher
species, with a 95% percentile interval from resampling landscapes (5,000); and the guild difference
(aerial insectivores minus Phyllostomidae) in all forest sources.
Usage: python contest_boot.py scores_with_ratio.csv OUT.csv"""
import sys
import numpy as np, pandas as pd
S = pd.read_csv(sys.argv[1]); rng = np.random.default_rng(5)
ldc = S[~S.hdc]
def pairs(G, rc):
    rows = []
    for sid, g in G.dropna(subset=['log_band', rc]).groupby('source_id'):
        if len(g) < 3: continue
        b, r, s = g.log_band.values, g[rc].values, g.score.values
        i, j = np.triu_indices(len(g), 1)
        k = (np.abs(b[i] - b[j]) > np.log(1.1)) & (np.abs(r[i] - r[j]) > np.log(1.02)) & (s[i] != s[j])
        i, j = i[k], j[k]
        bi = b[i] < b[j]; ri = r[i] > r[j]; hi = s[i] > s[j]
        rows.append(pd.DataFrame({'landscape': g.landscape_id.iloc[0], 'source': sid, 'band_right': (hi == bi).astype(float),
                                  'ratio_right': (hi == ri).astype(float), 'disagree': bi != ri}))
    return pd.concat(rows) if rows else pd.DataFrame()
def boot(D, B=5000):
    D = D[D.disagree]
    L = D.landscape.unique(); grp = {l: D[D.landscape == l].band_right.values for l in L}
    est = D.band_right.mean(); bs = []
    for _ in range(B):
        pick = rng.choice(L, len(L), replace=True); v = np.concatenate([grp[l] for l in pick]); bs.append(v.mean())
    return est, np.quantile(bs, .025), np.quantile(bs, .975), len(D), len(L)
forest = ldc[ldc.group.isin(['acoustic_discovery', 'acoustic_replication', 'capture', 'isotope'])]
sets = {'europe_forest_acoustic': (ldc[ldc.set == 'europe_forest_acoustic'], 'log_ratio_eu'),
        'acoustic_all_mixed': (ldc[ldc.group.str.startswith('acoustic')], 'log_ratio_mix'),
        'capture_non_phyllostomid': (ldc[(ldc.group == 'capture') & (ldc.family != 'Phyllostomidae')], 'log_ratio_mix'),
        'capture_phyllostomid': (ldc[(ldc.group == 'capture') & (ldc.family == 'Phyllostomidae')], 'log_ratio_mix'),
        'forest_aerial_insectivores': (forest[forest.family != 'Phyllostomidae'], 'log_ratio_mix'),
        'forest_phyllostomidae': (forest[forest.family == 'Phyllostomidae'], 'log_ratio_mix'),
        'europe_open_array': (ldc[ldc.set == 'europe_open_array'], 'log_ratio_eu')}
rows = []; cache = {}
for k, (G, rc) in sets.items():
    D = pairs(G, rc); cache[k] = D
    e, lo, hi, n, nl = boot(D)
    rows.append(dict(set=k, band_wins=e, lo=lo, hi=hi, disagree_pairs=n, landscapes=nl))
# guild difference, landscape bootstrap over the union of landscapes
A, Pp = cache['forest_aerial_insectivores'], cache['forest_phyllostomidae']
A, Pp = A[A.disagree], Pp[Pp.disagree]
L = np.union1d(A.landscape.unique(), Pp.landscape.unique())
ga = {l: A[A.landscape == l].band_right.values for l in L}; gp = {l: Pp[Pp.landscape == l].band_right.values for l in L}
d0 = A.band_right.mean() - Pp.band_right.mean(); bs = []
for _ in range(5000):
    pick = rng.choice(L, len(L), replace=True)
    a = np.concatenate([ga[l] for l in pick]); p = np.concatenate([gp[l] for l in pick])
    if len(a) and len(p): bs.append(a.mean() - p.mean())
bs = np.array(bs)
rows.append(dict(set='difference_insectivores_minus_phyllostomidae', band_wins=d0, lo=np.quantile(bs, .025), hi=np.quantile(bs, .975),
                 disagree_pairs=len(A) + len(Pp), landscapes=len(L), share_boot_le0=float((bs <= 0).mean())))
R = pd.DataFrame(rows); R.to_csv(sys.argv[2], index=False); print(R.round(3).to_string(index=False))

# species-cluster bootstrap: resample species with replacement within each guild; a pair counts
# (multiplicity_i x multiplicity_j) times.  More conservative than resampling landscapes because the same
# species pairs recur across forests.
def keyed(G, rc):
    out = []
    for sid, g in G.dropna(subset=['log_band', rc]).groupby('source_id'):
        if len(g) < 3: continue
        k_, b, r, s = g.key.values, g.log_band.values, g[rc].values, g.score.values
        i, j = np.triu_indices(len(g), 1)
        m = (np.abs(b[i] - b[j]) > np.log(1.1)) & (np.abs(r[i] - r[j]) > np.log(1.02)) & (s[i] != s[j]) & ((b[i] < b[j]) != (r[i] > r[j]))
        i, j = i[m], j[m]
        out.append(pd.DataFrame({'a': k_[i], 'b': k_[j], 'band_right': ((s[i] > s[j]) == (b[i] < b[j])).astype(float)}))
    return pd.concat(out)
KA, KP = keyed(forest[forest.family != 'Phyllostomidae'], 'log_ratio_mix'), keyed(forest[forest.family == 'Phyllostomidae'], 'log_ratio_mix')
def sboot(K, B=5000):
    sp = np.union1d(K.a.unique(), K.b.unique()); idx = {s: n for n, s in enumerate(sp)}
    ia, ib = K.a.map(idx).values, K.b.map(idx).values; y = K.band_right.values; res = []
    for _ in range(B):
        c = np.bincount(rng.integers(0, len(sp), len(sp)), minlength=len(sp)); w = c[ia] * c[ib]
        res.append((w * y).sum() / w.sum() if w.sum() else np.nan)
    return np.array(res), len(sp)
ba, na = sboot(KA); bp, np_ = sboot(KP); dd = ba - bp
srow = pd.DataFrame([dict(set='species_bootstrap_insectivores', band_wins=KA.band_right.mean(), lo=np.nanquantile(ba, .025), hi=np.nanquantile(ba, .975), species=na),
                     dict(set='species_bootstrap_phyllostomidae', band_wins=KP.band_right.mean(), lo=np.nanquantile(bp, .025), hi=np.nanquantile(bp, .975), species=np_),
                     dict(set='species_bootstrap_difference', band_wins=KA.band_right.mean() - KP.band_right.mean(), lo=np.nanquantile(dd, .025),
                          hi=np.nanquantile(dd, .975), share_boot_le0=float(np.nanmean(dd <= 0)))])
srow.to_csv(sys.argv[2].replace('.csv', '_species.csv'), index=False); print(srow.round(3).to_string(index=False))

# species bootstrap for every set (used in the figure)
allrows = []
for k, (G, rc) in sets.items():
    K = keyed(G, rc); b, n = sboot(K)
    allrows.append(dict(set=k, band_wins=K.band_right.mean(), lo=np.nanquantile(b, .025), hi=np.nanquantile(b, .975), disagree_pairs=len(K), species=n))
A2 = pd.DataFrame(allrows); A2.to_csv(sys.argv[2].replace('.csv', '_species_all.csv'), index=False); print(A2.round(3).to_string(index=False))
