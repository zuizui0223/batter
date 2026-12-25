"""Does a narrower search-call bandwidth go with a higher position in the forest, beyond the forests where
the association was first seen?  Post hoc, exploratory; the discovery frame is the 2026-12-20 association
review (8 acoustic forests, beta -0.172).

Within every source the species are ranked by vertical position (rank only, so a constant unknown effort
ratio cancels); scorers as in cross_tier_concordance_v9.py.  Bandwidth is the search-phase value of the
Castro et al. 2024 / Collen 2012 compilation (prepare_traits.py).  High duty-cycle CF bats
(Rhinolophidae, Hipposideridae, Rhinonycteridae, Pteronotus parnellii group) are excluded from the main
test: their narrow band is a clutter adaptation (flutter detection), the opposite habitat meaning.

Outputs
  source_tests.csv      Spearman rho per source and trait (log band, log peak frequency, log duration,
                        D3/D5, AR); permutation p (two-sided)
  pooled.json           Fisher-z pooled rho by group (discovery acoustic, replication acoustic, capture,
                        isotope, 3D array); leave-one-source-out
  species_models.csv    REML rank model on within-source contrasts with family, genus and species random
                        effects; single and joint predictors; within Vespertilionidae; acoustic and capture
Usage: python band_vertical.py V9.sqlite species_traits.csv limousin.csv OUTDIR
"""
import sqlite3, sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata, t as tdist
from scipy.linalg import null_space, block_diag, cho_factor, cho_solve
from scipy.optimize import minimize

db, traits, limousin, out = sys.argv[1:5]
out = Path(out); out.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261223)
PERM = 20000
SYN = {'cnephaeus_serotinus': 'eptesicus_serotinus', 'cnephaeus_nilssonii': 'eptesicus_nilssonii'}
HDC_FAM = {'Rhinolophidae', 'Hipposideridae', 'Rhinonycteridae'}
HDC_SP = {'pteronotus_parnellii', 'pteronotus_alitonus', 'pteronotus_mesoamericanus', 'pteronotus_rubiginosus'}

T = pd.read_csv(traits, index_col=0)
T['hdc'] = T.family.isin(HDC_FAM) | T.index.isin(HDC_SP)
for k in ['band', 'pf', 'dur', 'ratio', 'ar', 'mass']:
    T['log_' + k] = np.log(T[k])

c = sqlite3.connect(db)
o = pd.read_sql('select * from int_default_frame_v9', c)
cur = pd.read_sql('select concept_key, current_key from int_species_current', c).set_index('concept_key').current_key
o['key'] = o.concept_key.map(cur).fillna(o.concept_key).replace(SYN)
src = pd.read_sql('select * from int_source', c).set_index('source_id')
iso = o.tier == 'I'
o.loc[iso, 'panel_id'] = o.loc[iso, 'source_id']
o.loc[iso, 'source_id'] = o.loc[iso, 'source_id'].str.replace(r'_(wet|dry)$', '', regex=True)
ap = o.tier == 'A+'   # Bialowieza new plots: one campaign, plots as panels
o.loc[ap, 'panel_id'] = o.loc[ap, 'source_id'] + '|' + o.loc[ap, 'panel_id'].astype(str)
o.loc[ap, 'source_id'] = 'A+:erasmy_new_plots'
meta = src[['landscape_id', 'method', 'tier', 'region']].copy()
for new, old in [('A+:erasmy_new_plots', 'A+:erasmy_E2'), ('I:rex_La_Selva', 'I:rex_La_Selva_wet'), ('I:rex_Tiputini', 'I:rex_Tiputini_wet')]:
    meta.loc[new] = src.loc[old, ['landscape_id', 'method', 'tier', 'region']]

# ------------------------------------------------------------------ within-source vertical scores
def two_layer(g):
    g = g[g.layer_rank.isin([0, 1])]
    p = g.pivot_table(index=['panel_id', 'key'], columns='layer_rank', values='count', aggfunc='sum')
    e = g.pivot_table(index=['panel_id', 'key'], columns='layer_rank', values='effort', aggfunc='first')
    p = p[p.sum(axis=1) > 0]
    off = np.log(e.reindex(p.index)[1] / e.reindex(p.index)[0]).fillna(0) if e.shape[1] == 2 else 0
    s = np.log((p[1] + .5) / (p[0] + .5)) - off
    return s.groupby(level='key').mean(), p.sum(axis=1).groupby(level='key').sum()
def centroid(g):
    g = g[g['count'] > 0]
    s = g.groupby(['panel_id', 'key']).apply(lambda x: np.average(x.layer_rel, weights=x['count']), include_groups=False)
    return s.groupby(level='key').mean(), g.groupby('key')['count'].sum()
def isotope(g):
    s = g.groupby(['panel_id', 'key']).height_lo_m.mean().groupby(level='key').mean()
    return s, g.groupby('key')['count'].sum()
def presence(g):
    g = g[g.presence == 1]
    return g.groupby('key').layer_rel.mean(), g.groupby('key').size()
def prop(g, eps):
    p = g.pivot_table(index=['panel_id', 'key'], columns='layer_rank', values='proportion', aggfunc='first').fillna(0)
    p = p[(p[0] + p[1]) > 0]
    return np.log((p[1] + eps) / (p[0] + eps)).groupby(level='key').mean(), p.groupby(level='key').size()
def rate(g):
    p = g.pivot_table(index='key', columns='layer_rank', values='rate', aggfunc='first')
    return np.log((p[1] + .01) / (p[0] + .01)), pd.Series(1, index=p.index)

SPECIAL = {'B:iwokrama': lambda g: prop(g, .01), 'B:andreozzi': lambda g: prop(g, .001), 'B:menzel': rate,
           'B:pakitza': centroid, 'B:san_rafael_4': centroid, 'A+:erasmy_new_plots': centroid}
scores = []
for sid, g in o[o.key.notna()].groupby('source_id'):
    tier = g.tier.iloc[0]
    if sid in SPECIAL:
        fn = SPECIAL[sid]
    elif tier == 'I':
        fn = isotope
    elif tier == 'C':
        fn = presence
    elif g.n_layers.max() > 2:
        fn = centroid
    else:
        fn = two_layer
    s, n = fn(g)
    s = s.dropna()
    scores.append(pd.DataFrame({'source_id': sid, 'key': s.index, 'score': s.values, 'records': n.reindex(s.index).values}))
# Limousin, Barataud & Giosa 2020 Table 7 (v22): equal simultaneous ground/canopy listening, 44 sites pooled
L = pd.read_csv(limousin)
L['key'] = L.taxon.str.strip().str.lower().str.replace(' ', '_').replace(SYN)
L = L[L.key.str.count('_') == 1]
scores.append(pd.DataFrame({'source_id': 'B:limousin_v22', 'key': L.key,
                            'score': np.log((L.upper_pct + .5) / (L.lower_pct + .5)), 'records': np.nan}))
meta.loc['B:limousin_v22'] = ['Limousin', 'acoustic', 'B', 'Europe']
# Barre 3D microphone array (France, solar parks and controls; non-forest): mean localized height per species
F = pd.read_sql('select site_type, concept_key, z_m from int_flight_positions where concept_key is not null', c)
F['key'] = F.concept_key.map(cur).fillna(F.concept_key).replace(SYN)
for st, lab in [('C', 'X3:array_controls'), ('T', 'X3:array_solar')]:
    f = F[F.site_type == st].groupby('key').z_m.agg(['mean', 'size'])
    f = f[f['size'] >= 5]
    scores.append(pd.DataFrame({'source_id': lab, 'key': f.index, 'score': f['mean'].values, 'records': f['size'].values}))
    meta.loc[lab] = ['Barre_array_' + st, 'acoustic_3d', 'X3', 'Europe']
S = pd.concat(scores, ignore_index=True)
S = S.join(meta, on='source_id')
S = S.join(T[['family', 'genus', 'hdc', 'log_band', 'log_pf', 'log_dur', 'log_ratio', 'log_ar', 'log_mass']], on='key')
S['genus'] = S.genus.fillna(S.key.str.split('_').str[0])
HDC_GEN = {'rhinolophus', 'hipposideros', 'asellia', 'aselliscus', 'coelops', 'triaenops', 'cloeotis', 'paratriaenops',
           'rhinonycteris', 'doryrhina', 'macronycteris', 'anthops'}
S['hdc'] = S.genus.isin(HDC_GEN) | S.key.isin(HDC_SP) | S.family.isin(HDC_FAM)
DISC = {f'A:acoustic_{x}' for x in ['Aargau', 'Amana', 'Apennines', 'BDFFP', 'Bavarian', 'Belarus_E1', 'Greensboro', 'Nouragues', 'Thayatal']}
def group(r):
    if r.source_id in DISC: return 'acoustic_discovery'
    if r.method == 'acoustic': return 'acoustic_replication'
    if r.method == 'acoustic_3d': return 'array_nonforest'
    if r.method == 'stable_isotope': return 'isotope'
    return 'capture'
S['group'] = S.apply(group, axis=1)
S.to_csv(out / 'source_species_scores.csv', index=False)

# ------------------------------------------------------------------ per-source rank tests
TR = ['log_band', 'log_pf', 'log_dur', 'log_ratio', 'log_ar']
rows = []
for (sid, grp), g in S.groupby(['source_id', 'group']):
    for ldc in [True, False]:
        h = g[~g.hdc] if ldc else g
        for tr in TR:
            x = h.dropna(subset=[tr])
            rec = dict(source_id=sid, group=grp, landscape_id=meta.loc[sid, 'landscape_id'], region=meta.loc[sid, 'region'],
                       ldc_only=ldc, trait=tr, n=len(x), n_source=len(g))
            if len(x) >= 4 and x.score.nunique() > 1 and x[tr].nunique() > 1:
                r = spearmanr(x[tr], x.score).statistic
                rx = rankdata(x[tr]); ry = rankdata(x.score)
                rx = (rx - rx.mean()) / np.sqrt(((rx - rx.mean()) ** 2).sum())
                yp = np.take_along_axis(np.tile(ry, (PERM, 1)), rng.random((PERM, len(ry))).argsort(1), 1)
                yp = yp - yp.mean(1, keepdims=True); yp /= np.sqrt((yp ** 2).sum(1, keepdims=True))
                null = yp @ rx
                rec.update(rho=r, p_two=(np.sum(np.abs(null) >= abs(r) - 1e-12) + 1) / (len(null) + 1))
            rows.append(rec)
R = pd.DataFrame(rows)
R.to_csv(out / 'source_tests.csv', index=False)

def pool(P, label, min_n=5):
    P = P[(P.n >= min_n) & P.rho.notna()].copy()
    if len(P) == 0:
        return None
    P['z'] = np.arctanh(P.rho.clip(-.999, .999)); P['w'] = P.n - 3
    z = (P.z * P.w).sum() / P.w.sum(); se = 1 / np.sqrt(P.w.sum())
    return dict(label=label, sources=int(len(P)), species_source_pairs=int(P.n.sum()), rho=float(np.tanh(z)),
                lo=float(np.tanh(z - 1.96 * se)), hi=float(np.tanh(z + 1.96 * se)), p_z=float(2 * (1 - __import__('scipy').stats.norm.cdf(abs(z / se)))),
                negative_sources=int((P.rho < 0).sum()), sources_list=';'.join(P.source_id))
pooled = []
for tr in TR:
    for ldc in [True, False]:
        Rt = R[(R.trait == tr) & (R.ldc_only == ldc)]
        for grp in ['acoustic_discovery', 'acoustic_replication', 'capture', 'isotope', 'array_nonforest']:
            r = pool(Rt[Rt.group == grp], grp)
            if r: pooled.append(dict(trait=tr, ldc_only=ldc, **r))
        r = pool(Rt[Rt.group.isin(['acoustic_discovery', 'acoustic_replication'])], 'acoustic_all')
        if r: pooled.append(dict(trait=tr, ldc_only=ldc, **r))
        r = pool(Rt[Rt.group.isin(['acoustic_replication', 'array_nonforest'])], 'replication_plus_array')
        if r: pooled.append(dict(trait=tr, ldc_only=ldc, **r))
PO = pd.DataFrame(pooled)
PO.to_csv(out / 'pooled.csv', index=False)
# leave one source out, acoustic, log band, LDC
loo = []
Rb = R[(R.trait == 'log_band') & R.ldc_only & R.group.isin(['acoustic_discovery', 'acoustic_replication'])]
for sid in Rb[(Rb.n >= 5) & Rb.rho.notna()].source_id:
    r = pool(Rb[Rb.source_id != sid], 'acoustic_all'); loo.append(dict(dropped=sid, rho=r['rho'], lo=r['lo'], hi=r['hi']))
pd.DataFrame(loo).to_csv(out / 'loo_acoustic_band.csv', index=False)

# ------------------------------------------------------------------ species-level REML rank model
def reml(X, y, Ds):
    B = null_space(X.T); r = B.T @ y
    H = np.array([B.T @ D @ B for D in Ds]); I = np.eye(len(r))
    def obj(h):
        Lc = cho_factor(I + np.tensordot(h, H, axes=1))
        inv = cho_solve(Lc, I); w = inv @ r; var = r @ w / len(r)
        return 2 * np.log(np.diag(Lc[0])).sum() + len(r) * np.log(var), np.einsum('ij,kij->k', inv - np.outer(w, w) / var, H)
    opt = minimize(obj, np.full(len(Ds), .25), jac=True, bounds=[(0, None)] * len(Ds), method='L-BFGS-B', options={'maxls': 60})
    Lc = cho_factor(np.eye(len(y)) + sum(h * D for h, D in zip(opt.x, Ds)))
    W = cho_solve(Lc, X); G = np.linalg.inv(X.T @ W)
    beta = G @ W.T @ y; e = y - X @ beta; var = e @ cho_solve(Lc, e) / len(r)
    return beta, np.sqrt(np.diag(G) * var), opt.x * var, var

def model(d, xs, label, min_per_source=3):
    d = d.dropna(subset=xs + ['family']).copy()
    gsz = d.groupby('source_id').score
    d = d[(gsz.transform('size') >= min_per_source) & (gsz.transform('nunique') > 1)].sort_values(['source_id', 'key'])
    if d.landscape_id.nunique() < 3 or d.key.nunique() < 8:
        return []
    d['y'] = (d.groupby('source_id').score.rank() - 1) / (d.groupby('source_id').score.transform('size') - 1) - .5
    u = d.drop_duplicates('key')
    X = np.column_stack([(d[x] - u[x].mean()) / u[x].std() for x in xs])
    Q = block_diag(*[null_space(np.ones((1, len(h)))).T for _, h in d.groupby('source_id', sort=False)])
    Ds = []
    for lev in ['family', 'genus', 'key']:
        Z = Q @ pd.get_dummies(d[lev], dtype=float).values
        Ds.append(Z @ Z.T)
    be, se, vs, e = reml(Q @ X, Q @ d.y.values, Ds)
    nf = d.landscape_id.nunique(); crit = tdist.ppf(.975, nf - 1)
    return [dict(model=label, predictors='+'.join(xs), term=x, beta=be[i], lo=be[i] - crit * se[i], hi=be[i] + crit * se[i],
                 p=2 * tdist.sf(abs(be[i] / se[i]), nf - 1), n_rows=len(d), n_sources=d.source_id.nunique(), n_landscapes=nf,
                 n_species=d.key.nunique(), n_families=d.family.nunique(), var_family=vs[0], var_genus=vs[1], var_species=vs[2], resid=e)
            for i, x in enumerate(xs)]

M = []
ldc = S[~S.hdc]
A = ldc[ldc.group.isin(['acoustic_discovery', 'acoustic_replication'])]
sets = {'acoustic_discovery': ldc[ldc.group == 'acoustic_discovery'], 'acoustic_replication': ldc[ldc.group == 'acoustic_replication'],
        'acoustic_all': A, 'acoustic_all_plus_array': ldc[ldc.group.isin(['acoustic_discovery', 'acoustic_replication', 'array_nonforest'])],
        'acoustic_vespertilionidae': A[A.family == 'Vespertilionidae'], 'acoustic_without_emballonuridae_molossidae': A[~A.family.isin(['Emballonuridae', 'Molossidae'])],
        'acoustic_europe': A[A.region == 'Europe'], 'acoustic_outside_europe': A[A.region != 'Europe'],
        'capture_all': ldc[ldc.group == 'capture'], 'capture_non_phyllostomid': ldc[(ldc.group == 'capture') & (ldc.family != 'Phyllostomidae')],
        'capture_phyllostomid': ldc[(ldc.group == 'capture') & (ldc.family == 'Phyllostomidae')],
        'acoustic_all_with_hdc': S[S.group.isin(['acoustic_discovery', 'acoustic_replication'])]}
for lab, d in sets.items():
    for xs in [['log_band'], ['log_pf'], ['log_dur'], ['log_ratio'], ['log_ar'], ['log_mass']]:
        M += model(d, xs, lab)
    # same complete-case species set for the call decomposition
    cc = d.dropna(subset=['log_band', 'log_pf', 'log_dur'])
    for xs in [['log_band'], ['log_band', 'log_pf'], ['log_band', 'log_dur'], ['log_band', 'log_pf', 'log_dur'], ['log_band', 'log_mass']]:
        M += model(cc, xs, lab + '|call_cc')
    cw = d.dropna(subset=['log_band', 'log_ratio'])
    for xs in [['log_band'], ['log_ratio'], ['log_band', 'log_ratio']]:
        M += model(cw, xs, lab + '|wing_cc')
    ca = d.dropna(subset=['log_band', 'log_ar'])
    for xs in [['log_band'], ['log_ar'], ['log_band', 'log_ar']]:
        M += model(ca, xs, lab + '|ar_cc')
MM = pd.DataFrame(M)
MM.to_csv(out / 'species_models.csv', index=False)

pd.set_option('display.width', 250); pd.set_option('display.max_rows', 500)
print(R[(R.trait == 'log_band') & R.ldc_only & R.rho.notna()].sort_values(['group', 'source_id'])[['source_id', 'group', 'region', 'n', 'n_source', 'rho', 'p_two']].round(3).to_string(index=False))
print(PO[PO.ldc_only][['trait', 'label', 'sources', 'species_source_pairs', 'rho', 'lo', 'hi', 'p_z', 'negative_sources']].round(3).to_string(index=False))
print(pd.DataFrame(loo).round(3).to_string(index=False))
print(MM[['model', 'predictors', 'term', 'beta', 'lo', 'hi', 'p', 'n_sources', 'n_landscapes', 'n_species', 'n_families']].round(3).to_string(index=False))
