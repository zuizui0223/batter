import pandas as pd
import numpy as np
r = pd.read_csv('../../database/tables/layer_records.csv.gz', low_memory=False).query('primary_representation==1')
b = pd.read_csv('../../database/tables/traits.csv.gz').set_index('accepted_key')
a = pd.read_csv('analysis.csv')
h = pd.read_csv('humboldt_nightly_myotis.csv.gz')
tot = pd.read_csv('totals.csv').set_index('appendix_table')
assert (h.groupby(['appendix_table', 'species']).passes.sum().unstack()[tot.columns] == tot).all().all()
print('Humboldt', len(h), h.operational.sum(), h.passes.sum())

def key(x):
    return x.lower().replace(' ', '_')
hist = pd.read_csv('miller.csv')
updates = []
for row in pd.concat([pd.read_csv('calls.csv').assign(study='Cameroon'), pd.read_csv('philippines.csv')]).itertuples():
    k = key(row.source_taxon)
    if k.count('_') != 1:
        continue
    for col, val in [('peak_frequency_khz', row.peak_khz), ('call_duration_ms', row.duration_ms)]:
        if k not in b.index or pd.isna(b.at[k, col]):
            updates.append([k, col, val, row.study])
            b.loc[k, col] = val
for row in hist.itertuples():
    k = key(row.species)
    if k in b.index and pd.isna(b.at[k, 'digit3_over_digit5']):
        val = row.digit3_total_mm / row.digit5_total_mm
        updates.append([k, 'digit3_over_digit5', val, 'historical only'])
        b.loc[k, 'digit3_over_digit5'] = val
pd.DataFrame(updates, columns=['bat', 'field', 'value', 'source']).to_csv('updates.csv', index=False)
b.to_csv('traits_extended.csv.gz')
t = pd.read_csv('../../database/tables/trait_basis.csv.gz').query('trait=="digit3_over_digit5"').set_index('accepted_key').basis

# Pool upper and lower activity separately across gap and interior within plot.
x = r[r.source_id.str.contains('erasmy') & r.layer.isin(['high', 'low'])].dropna(subset=['accepted_key']).copy()
assert (x.effort > 0).all()
x['plot'] = x.source_id.str[-2:]
assert x.groupby(['plot', 'panel', 'accepted_key']).layer.nunique().eq(2).all()
x['activity'] = x['count'] / x.effort
w = x.groupby(['plot', 'accepted_key', 'layer']).agg({'count': 'sum', 'activity': 'mean'}).unstack()
d = pd.DataFrame(dict(forest='Belarus_' + w.index.get_level_values(0), cluster='Belarus', method='acoustic', bat=w.index.get_level_values(1), upper_share=(w.activity.high / w.activity.sum(axis=1)).values, n=w['count'].sum(axis=1).values))
d = d[d.n > 0]
q = r[r.source_id.str.startswith('A:') & ~r.landscape_id.isin(['Greensboro', 'Belarus_E1', 'Madre_Selva'])].dropna(subset=['accepted_key', 'count']).copy()
q['activity'] = q['count'] / q.effort.where(q.landscape_id != 'Tolima', 1)
w = q.groupby(['landscape_id', 'method', 'accepted_key', 'layer']).agg({'count': 'sum', 'activity': 'mean'}).unstack().dropna()
u = pd.DataFrame(dict(forest=w.index.get_level_values(0), cluster=w.index.get_level_values(0), method=w.index.get_level_values(1), bat=w.index.get_level_values(2), upper_share=(w.activity.upper / w.activity.sum(axis=1)).values, n=w['count'].sum(axis=1).values))
u = u[(u.n > 0) & ((u.n < 5) | (u.forest == 'Tolima'))]
p = pd.concat([a[a.forest != 'Belarus_E1'], d, u], ignore_index=True).drop_duplicates(['forest', 'method', 'bat'])
for col, src, sgn in [('ratio', 'digit3_over_digit5', 1), ('lower_call', 'peak_frequency_khz', -1), ('long_call', 'call_duration_ms', 1), ('mass', 'mass_g', 1)]:
    p[col] = p[col].fillna(sgn * np.log(p.bat.map(b[src])))
p['basis'] = p.basis.fillna(p.bat.map(t))
p['historical'] = p.bat.isin([z[0] for z in updates if z[-1] == 'historical only'])
p['wide'] = p.wide.eq(True) | p.basis.fillna('').str.contains('level 4')
p = p.dropna(subset=['ratio', 'lower_call', 'long_call', 'mass', 'upper_share'])
for v in ['ratio', 'lower_call', 'long_call', 'mass']:
    lookup = a.groupby('bat')[v].first()
    p[v] = p.bat.map(lookup).fillna(p[v])
    assert p.groupby('bat')[v].nunique().max() == 1
assert not p.duplicated(['forest', 'method', 'bat']).any()
p.to_csv('paired.csv', index=False)
print(p.groupby('forest').size().tail(13))
print(p[p.cluster == 'Belarus'].groupby('forest').n.agg(['size', lambda x: (x >= 5).sum()]))
strict = p[(p.n.isna() | (p.n >= 5)) & (p.forest != 'Tolima')]
samples = {'old': a, 'current': strict[~strict.historical], 'historic': strict, 'sparse': p[p.forest != 'Tolima'], 'rank_only': p, 'core': strict[~strict.historical & ~strict.wide]}

# Rebuild the count-only sensitivity panel from unambiguous pairs.
raw = r[(r.source_id.str.startswith('A:') | r.source_id.eq('B:yurubi')) & ~r.landscape_id.isin(['Greensboro', 'Belarus_E1', 'Tolima']) & ~r.source_id.eq('A:Madre_Selva_2012')].dropna(subset=['accepted_key'])
ix = ['landscape_id', 'method', 'accepted_key']
raw = raw[~raw.duplicated(ix + ['layer'], False)]
assert not raw.duplicated(ix + ['layer']).any()
z0 = raw.pivot(index=ix, columns='layer', values=['count', 'effort']).dropna()
z0 = z0[(z0.effort.min(axis=1) > 0) & (z0['count'].sum(axis=1) >= 5)]
rates = z0['count'] / z0.effort
rawpanel = z0.reset_index()
rawpanel.columns = ['forest', 'method', 'bat'] + ['_'.join(i) for i in z0.columns]
rawpanel['share'] = (rates.upper / rates.sum(axis=1)).values
rawpanel.to_csv('paired_counts.csv', index=False)
rr = strict[~strict.historical].merge(rawpanel, on=['forest', 'method', 'bat'])
rr['upper_share'] = rr.share
samples['count_check'] = pd.concat([rr, strict[strict.cluster == 'Belarus']], ignore_index=True)
from scipy.stats import rankdata

# Share taxon and cluster weights across surveys while keeping ranks fixed.
V = ['ratio', 'lower_call', 'long_call']
gen = np.random.default_rng(271)
effect = []
summary = []
keys = sorted(set(p.bat) | set(a.bat))
cl = sorted(set(p.cluster) | set(a.cluster))
B = 4999
S = gen.exponential(size=(len(keys), B))
F = gen.exponential(size=(len(cl), B))

def run(z, label, minn=5):
    z = z.dropna(subset=V + ['mass'])
    for filt, g in [('all', z), ('capture', z[z.method == 'capture']), ('acoustic', z[z.method == 'acoustic']), ('redwood', z[z.cluster == 'Redwood_CA'])]:
        out = []
        allk = []
        species = set()
        n = 0
        for (c, f, k), j in g.groupby(['cluster', 'forest', 'method']):
            if len(j) < minn or j.upper_share.nunique() < 2 or j[V].nunique().min() < 2:
                continue
            A = rankdata(j[V + ['upper_share']].values, axis=0)
            W = S[[keys.index(i) for i in j.bat]]
            W = np.c_[np.ones(len(j)), W]
            W /= W.sum(0)
            X = A[:, None, :] - (W.T @ A)[None, :, :]
            X *= np.sqrt(W[:, :, None])
            X /= np.linalg.norm(X, axis=0)
            E = (X[:, :, :3] * X[:, :, 3:]).sum(0)
            # Twice-centered midranks are integers, including ties. An exact
            # zero dot product implies zero unweighted Spearman correlation.
            centered = (2 * A).astype(np.int64) - (len(j) + 1)
            E[0, (centered[:, :3].T @ centered[:, 3]) == 0] = 0.0
            out.append(E)
            allk.append(c)
            n += len(j)
            species.update(j.bat)
            if filt == 'all':
                effect.append([label, c, f, k, len(j), *E[0]])
        if not out:
            continue
        unique = sorted(set(allk))
        M = np.array([np.mean([v for k, v in zip(allk, out) if k == c], 0) for c in unique])
        w = F[[cl.index(i) for i in unique]]
        w = np.c_[np.ones(len(unique)), w]
        w /= w.sum(0)
        val = (M * w[:, :, None]).sum(0)
        for i, name in enumerate(V + ['wing-low', 'wing-long']):
            a0 = val[:, i] if i < 3 else val[:, 0] - val[:, i - 2]
            summary.append([label, filt, len(unique), len(out), len(species), n, name, a0[0], *np.quantile(a0[1:], [0.025, 0.975])])
for label, z in samples.items():
    run(z, label)
e = pd.DataFrame(effect, columns='sample cluster forest method n wing low long'.split())
e.to_csv('effects.csv', index=False)
s = pd.DataFrame(summary, columns='sample method clusters surveys species records trait mean lo hi'.split())
s.to_csv('summary.csv', index=False)
from scipy.stats import rankdata

# Fit jointly standardized rank regressions and delete one cluster at a time.
out = []
for filt, d in samples.items():
    H = []
    hh = []
    for (cl0, f, meth), j in d.dropna(subset=V + ['mass']).groupby(['cluster', 'forest', 'method']):
        if len(j) < 5 or j.upper_share.nunique() < 2:
            continue
        X = rankdata(j[V + ['mass', 'upper_share']].values, axis=0)
        X = (X - X.mean(0)) / X.std(0)
        H.append(X.T @ X / len(X))
        hh.append([cl0, f, meth])
    labels = pd.DataFrame(hh, columns=['cl', 'f', 'method'])
    for meth in ['all', 'acoustic', 'capture']:
        a0 = labels if meth == 'all' else labels[labels.method == meth]
        mats = np.array([np.mean([H[i] for i in g1.index], axis=0) for _, g1 in a0.groupby('cl')])

        def coef(M):
            return np.linalg.solve(M[:-1, :-1], M[:-1, -1])
        total = coef(mats.mean(0))
        loo = np.array([coef(np.delete(mats, i, axis=0).mean(0)) for i in range(len(mats))])
        for v, j1, lo, hi in zip(V + ['mass'], total, loo.min(0), loo.max(0)):
            out.append([filt, meth, len(mats), v, j1, lo, hi])
a0 = pd.DataFrame(out, columns='sample method clusters trait beta min_delete max_delete'.split())
a0.to_csv('joint.csv', index=False)
print(a0.query('sample=="current"').round(3).to_string(index=False))
sel = e[e['sample'] == 'current']
assert set(sel.cluster) - set(e[e['sample'] == 'old'].cluster) == {'Belarus'}
g = sel.groupby('cluster')[['wing', 'low', 'long']].mean()
print(g.gt(0).sum(), g.loc[['Belarus', 'Redwood_CA']])
g.to_csv('cluster_effects.csv')
keys = ['forest', 'method', 'cluster']
frame = strict[~strict.historical].merge(sel[keys])
assert len(frame) == sel.n.sum()
frame.to_csv('current.csv', index=False)
print('n', len(frame), frame.bat.nunique(), frame.forest.nunique())
print('gains', set(e[e['sample'] == 'sparse'].cluster) - set(sel.cluster))

# Audit trait coverage before survey inclusion filters.
d0 = pd.read_csv('../../database/tables/traits.csv.gz').set_index('accepted_key')
z = r[r.source_id.str.match('A:|B:|Bb:|C:|N:')].dropna(subset=['accepted_key'])[['landscape_id', 'source_id', 'accepted_key']].drop_duplicates()
for col, src in [('wing', 'digit3_over_digit5'), ('freq', 'peak_frequency_khz'), ('dur', 'call_duration_ms'), ('mass', 'mass_g')]:
    z[col] = z.accepted_key.map(b[src])
    z[col + '_old'] = z.accepted_key.map(d0[src])
z['need_digit'] = z.wing.isna() & z.freq.notna() & z.dur.notna()
z['complete'] = z[['wing', 'freq', 'dur', 'mass']].notna().all(axis=1)
z['complete_old'] = z[['wing_old', 'freq_old', 'dur_old', 'mass_old']].notna().all(axis=1)
z.to_csv('gaps.csv', index=False)
print(z.groupby('landscape_id')[['complete_old', 'complete', 'need_digit']].sum().reindex(['Makiling', 'Afi_CrossRiver', 'Hulu_Terengganu', 'Redwood_CA', 'Simandou']))
print(pd.read_csv('updates.csv').groupby('source').bat.agg(['size', 'nunique']))

assert (len(g), len(sel), frame.forest.nunique(), frame.bat.nunique(), len(frame)) == (28, 37, 35, 93, 419)
assert g.loc['Rio_Itaya', 'wing'] == 0
assert ((g.wing > 0).sum(), (g.wing == 0).sum(), (g.wing < 0).sum()) == (26, 1, 1)
assert not frame.historical.any()
assert len(h) == 10728 and h.passes.sum() == 30410
np.testing.assert_allclose(g.mean(), [0.49298404, 0.10716496, 0.11803008], atol=1e-7)
print('Verified 28 groups, 35 localities, 37 panels, 93 species, 419 records.')
