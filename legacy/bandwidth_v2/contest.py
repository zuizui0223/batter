"""Model-free contest between bandwidth and D3/D5: within each source, every species pair whose
bandwidths differ by >10% and ratios by >2%, and whose vertical scores differ.  'Right' = the trait points
to the higher species (narrower band / larger ratio).  On pairs where the two traits point opposite ways,
count which one is right.  Null for the disagreement share: shuffle scores within source (5,000).
Usage: python contest.py scores_with_ratio.csv OUT.csv"""
import sys
import numpy as np, pandas as pd
S = pd.read_csv(sys.argv[1])
rng = np.random.default_rng(11)
def contest(G, ratio_col, R=5000):
    tot = dict(pairs=0, band=0., ratio=0., dis=0, band_dis=0.); null = np.zeros(R); nul_n = 0
    for sid, g in G.dropna(subset=['log_band', ratio_col]).groupby('source_id'):
        if len(g) < 3: continue
        b, r, s = g.log_band.values, g[ratio_col].values, g.score.values
        i, j = np.triu_indices(len(g), 1)
        keep = (np.abs(b[i] - b[j]) > np.log(1.1)) & (np.abs(r[i] - r[j]) > np.log(1.02))
        i, j = i[keep], j[keep]
        bi = b[i] < b[j]; ri = r[i] > r[j]; ds = np.sign(s[i] - s[j]); ok = ds != 0
        tot['pairs'] += ok.sum(); tot['band'] += ((ds > 0) == bi)[ok].sum(); tot['ratio'] += ((ds > 0) == ri)[ok].sum()
        dis = ok & (bi != ri); tot['dis'] += dis.sum(); tot['band_dis'] += ((ds > 0) == bi)[dis].sum()
        sp = np.take_along_axis(np.tile(s, (R, 1)), rng.random((R, len(s))).argsort(1), 1)
        d = np.sign(sp[:, i] - sp[:, j]); m = (d != 0) & (bi != ri)[None, :]
        null += (((d > 0) == bi[None, :]) & m).sum(1); nul_n += m.sum(1).mean()
    if tot['pairs'] == 0: return None
    f = tot['band_dis'] / max(tot['dis'], 1)
    return dict(pairs=int(tot['pairs']), band_right=tot['band'] / tot['pairs'], ratio_right=tot['ratio'] / tot['pairs'],
                disagree=int(tot['dis']), band_wins_when_disagree=f, ratio_wins_when_disagree=1 - f if tot['dis'] else np.nan)
rows = []
ldc = S[~S.hdc]
for lab, G, rc in [('europe_forest_acoustic', ldc[ldc.set == 'europe_forest_acoustic'], 'log_ratio_eu'),
                   ('acoustic_all_mixed', ldc[ldc.group.str.startswith('acoustic')], 'log_ratio_mix'),
                   ('acoustic_outside_europe_mixed', ldc[ldc.set == 'acoustic_outside_europe'], 'log_ratio_mix'),
                   ('capture_mixed', ldc[ldc.group == 'capture'], 'log_ratio_mix'),
                   ('capture_phyllostomid', ldc[(ldc.group == 'capture') & (ldc.family == 'Phyllostomidae')], 'log_ratio_mix'),
                   ('capture_non_phyllostomid', ldc[(ldc.group == 'capture') & (ldc.family != 'Phyllostomidae')], 'log_ratio_mix'),
                   ('isotope_mixed', ldc[ldc.group == 'isotope'], 'log_ratio_mix'),
                   ('europe_open_array', ldc[ldc.set == 'europe_open_array'], 'log_ratio_eu')]:
    r = contest(G, rc)
    if r: rows.append(dict(set=lab, **r))
out = pd.DataFrame(rows); out.to_csv(sys.argv[2], index=False)
from scipy.stats import binomtest
out['p_binom_disagree'] = [binomtest(int(round(a * n)), n).pvalue if n else np.nan for a, n in zip(out.band_wins_when_disagree, out.disagree)]
print(out.round(3).to_string(index=False))
h = S[S.hdc & S.set.isin(['europe_forest_acoustic', 'europe_open_array'])]
for sid, g in S[S.source_id.isin(h.source_id.unique())].groupby('source_id'):
    g = g.assign(rank=g.score.rank(pct=True)).sort_values('score')
    print(sid); print(g[['key', 'hdc', 'rank', 'log_band', 'log_ratio_eu']].assign(band=np.exp(g.log_band), ratio=np.exp(g.log_ratio_eu)).drop(columns=['log_band', 'log_ratio_eu']).round(2).to_string(index=False))
