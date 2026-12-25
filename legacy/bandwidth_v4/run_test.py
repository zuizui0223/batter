"""Frozen implementation of PROTOCOL.md (H1-H3).  Run it on the extracted new sources once they exist.

Input CSV (one row per source x taxon x stratum):
  source_id, landscape_id, taxon (as printed), stratum_rank (0 = lowest), n_strata, count, effort (optional,
  same unit within a source)
Traits are rebuilt exactly as in bandwidth_v2 (log_ratio_mix) and bandwidth_v1 (bandwidth).
Usage: python run_test.py NEW_SOURCES.csv species_traits.csv dietz2004_digits.csv v14_new.csv v14_overlap.csv \
           V9.sqlite OUT.json [--dry-run-label TEXT]
"""
import sys, json, sqlite3
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata, norm, t as tdist
from scipy.linalg import null_space, block_diag, cho_factor, cho_solve
from scipy.optimize import minimize

args = sys.argv[1:]
label = None
if '--dry-run-label' in args:
    i = args.index('--dry-run-label'); label = args[i + 1]; args = args[:i] + args[i + 2:]
new, traits, dietz, ct_new, ct_ovl, v9, out = args
rng = np.random.default_rng(20261223)
SYN = {'cnephaeus_serotinus': 'eptesicus_serotinus', 'cnephaeus_nilssonii': 'eptesicus_nilssonii'}
T = pd.read_csv(traits, index_col=0)
D = pd.read_csv(dietz); D['key'] = D.taxon.str.lower().str.replace(' ', '_'); D = D.set_index('key')
D['r'] = ((D.d3_lo + D.d3_hi) / 2) / ((D.d5_lo + D.d5_hi) / 2)
ct = pd.concat([pd.read_csv(ct_new), pd.read_csv(ct_ovl)]).drop_duplicates('mdd_key').set_index('mdd_key').ct_ratio
ratio_mix = D.r.combine_first(T.ratio_v42.dropna()).combine_first(T.ratio_digits.dropna()).combine_first(ct.dropna())
c = sqlite3.connect(v9)
tax = pd.read_sql('select taxon_original, concept_key from int_taxon', c).dropna().drop_duplicates('taxon_original').set_index('taxon_original').concept_key
cur = pd.read_sql('select concept_key, current_key from int_species_current', c).set_index('concept_key').current_key

N = pd.read_csv(new)
lab = N.taxon.str.strip()
key = lab.map(tax)
key = key.fillna(lab.str.lower().str.replace(r'\s+', '_', regex=True))
N['key'] = key.map(cur).fillna(key).replace(SYN)
N = N[N.key.str.fullmatch(r'[a-z]+_[a-z]+') & ~N.key.str.endswith(('_sp', '_spp'))]
fam = T.family

rows = []
for sid, g in N.groupby('source_id'):
    if 'canopy_pct' in g and g.canopy_pct.notna().any():
        # DEVIATIONS.md, deviation 1-3: printed effort-standardised canopy share and printed n
        g = g[g.n_total >= 3]
        s = np.log(((g.canopy_pct + .5) / 101) / (1 - (g.canopy_pct + .5) / 101))
        s.index = g.key
        rows.append(pd.DataFrame({'source_id': sid, 'landscape_id': g.landscape_id.iloc[0], 'key': s.index, 'score': s.values}))
        continue
    tot = g.groupby('key')['count'].sum(); keep = tot[tot >= 3].index; g = g[g.key.isin(keep)]
    if g.n_strata.max() == 2:
        p = g.pivot_table(index='key', columns='stratum_rank', values='count', aggfunc='sum').fillna(0)
        s = np.log((p[1] + .5) / (p[0] + .5))
        if 'effort' in g and g.effort.notna().all():
            e = g.groupby('stratum_rank').effort.first(); s = s - np.log(e[1] / e[0])
    else:
        rel = g.stratum_rank / (g.n_strata - 1)
        s = g.assign(rel=rel).groupby('key').apply(lambda x: np.average(x.rel, weights=x['count']), include_groups=False)
    rows.append(pd.DataFrame({'source_id': sid, 'landscape_id': g.landscape_id.iloc[0], 'key': s.index, 'score': s.values}))
S = pd.concat(rows)
S['family'] = S.key.map(fam); S['genus'] = S.key.str.split('_').str[0]
S['log_ratio'] = np.log(S.key.map(ratio_mix)); S['log_band'] = np.log(S.key.map(T.band))
HDC_GEN = {'rhinolophus', 'hipposideros', 'pteronotus'}
S = S[~S.genus.isin(HDC_GEN) | S.key.isin(['pteronotus_davyi', 'pteronotus_gymnonotus', 'pteronotus_personatus'])]

def per_source(d, tr, sign):
    res = []
    for sid, g in d.dropna(subset=[tr]).groupby('source_id'):
        if len(g) < 5 or g.score.nunique() < 2: continue
        r = sign * spearmanr(g[tr], g.score).statistic
        rx = rankdata(g[tr]); rx = (rx - rx.mean()) / np.sqrt(((rx - rx.mean()) ** 2).sum())
        yp = np.take_along_axis(np.tile(rankdata(g.score), (20000, 1)), rng.random((20000, len(g))).argsort(1), 1)
        yp = yp - yp.mean(1, keepdims=True); yp /= np.sqrt((yp ** 2).sum(1, keepdims=True))
        null = sign * (yp @ rx)
        res.append(dict(source_id=sid, n=len(g), rho=r, p_two=float((np.sum(np.abs(null) >= abs(r) - 1e-12) + 1) / 20001)))
    if not res: return dict(status='untestable', sources=[])
    R = pd.DataFrame(res); z = np.arctanh(R.rho.clip(-.999, .999)); w = R.n - 3
    m = (z * w).sum() / w.sum(); se = 1 / np.sqrt(w.sum())
    lo, hi = np.tanh(m - 1.96 * se), np.tanh(m + 1.96 * se)
    return dict(status='supported' if lo > 0 else 'not_supported', pooled_rho=float(np.tanh(m)), lo=float(lo), hi=float(hi),
                sources=R.to_dict('records'))

def reml(X, y, Ds):
    B = null_space(X.T); r = B.T @ y
    H = np.array([B.T @ Dm @ B for Dm in Ds]); I = np.eye(len(r))
    def obj(h):
        Lc = cho_factor(I + np.tensordot(h, H, axes=1)); inv = cho_solve(Lc, I); w = inv @ r; var = r @ w / len(r)
        return 2 * np.log(np.diag(Lc[0])).sum() + len(r) * np.log(var), np.einsum('ij,kij->k', inv - np.outer(w, w) / var, H)
    opt = minimize(obj, np.full(len(Ds), .25), jac=True, bounds=[(0, None)] * len(Ds), method='L-BFGS-B')
    Lc = cho_factor(np.eye(len(y)) + sum(h * Dm for h, Dm in zip(opt.x, Ds)))
    W = cho_solve(Lc, X); G = np.linalg.inv(X.T @ W); beta = G @ W.T @ y; e = y - X @ beta
    return beta, np.sqrt(np.diag(G) * (e @ cho_solve(Lc, e) / len(r)))

def reml_slope(d, tr):
    d = d.dropna(subset=[tr]).copy(); g = d.groupby('source_id').score
    d = d[(g.transform('size') >= 3) & (g.transform('nunique') > 1)].sort_values(['source_id', 'key'])
    if d.key.nunique() < 5: return None
    d['y'] = (d.groupby('source_id').score.rank() - 1) / (d.groupby('source_id').score.transform('size') - 1) - .5
    u = d.drop_duplicates('key'); X = ((d[tr] - u[tr].mean()) / u[tr].std()).values[:, None]
    Q = block_diag(*[null_space(np.ones((1, len(h)))).T for _, h in d.groupby('source_id', sort=False)])
    Ds = [(Q @ pd.get_dummies(d[l], dtype=float).values) @ (Q @ pd.get_dummies(d[l], dtype=float).values).T for l in ['genus', 'key']]
    b, se = reml(Q @ X, Q @ d.y.values, Ds); df = max(d.source_id.nunique() - 1, 2); cr = tdist.ppf(.975, df)
    return dict(beta=float(b[0]), lo=float(b[0] - cr * se[0]), hi=float(b[0] + cr * se[0]), species=int(d.key.nunique()), sources=int(d.source_id.nunique()))

def contest(d):
    K = []
    for sid, g in d.dropna(subset=['log_band', 'log_ratio']).groupby('source_id'):
        k_, b, r, s = g.key.values, g.log_band.values, g.log_ratio.values, g.score.values
        i, j = np.triu_indices(len(g), 1)
        m = (np.abs(b[i] - b[j]) > np.log(1.1)) & (np.abs(r[i] - r[j]) > np.log(1.02)) & (s[i] != s[j]) & ((b[i] < b[j]) != (r[i] > r[j]))
        i, j = i[m], j[m]
        K.append(pd.DataFrame({'a': k_[i], 'b': k_[j], 'ratio_right': ((s[i] > s[j]) == (r[i] > r[j])).astype(float)}))
    K = pd.concat(K) if K else pd.DataFrame()
    if len(K) == 0: return dict(status='untestable')
    sp = np.union1d(K.a, K.b); idx = {x: n for n, x in enumerate(sp)}; ia, ib = K.a.map(idx).values, K.b.map(idx).values
    bs = []
    for _ in range(5000):
        cc = np.bincount(rng.integers(0, len(sp), len(sp)), minlength=len(sp)); w = cc[ia] * cc[ib]
        if w.sum(): bs.append((w * K.ratio_right.values).sum() / w.sum())
    lo, hi = np.quantile(bs, [.025, .975])
    return dict(status='supported' if lo > .5 else 'not_supported', share=float(K.ratio_right.mean()), lo=float(lo), hi=float(hi), pairs=len(K), species=len(sp))

P = S[S.family == 'Phyllostomidae']; A = S[(S.family != 'Phyllostomidae') & S.family.notna()]
res = dict(label=label or 'registered test', n_sources=int(S.source_id.nunique()),
           species_per_source=S.groupby('source_id').key.nunique().to_dict(),
           H1=per_source(P, 'log_ratio', 1), H1_reml=reml_slope(P, 'log_ratio'),
           H2=contest(P))
okA = A.dropna(subset=['log_band']).groupby('source_id').size()
res['H3'] = per_source(A, 'log_band', -1) if (okA >= 5).sum() >= 2 else dict(status='untestable', reason='fewer than 2 sources with >=5 insectivore species with bandwidth')
json.dump(res, open(out, 'w'), indent=1, default=float)
print(json.dumps({k: (v if k not in ('H1',) else {kk: vv for kk, vv in v.items() if kk != 'sources'}) for k, v in res.items()}, indent=1, default=float))
