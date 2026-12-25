"""Bandwidth versus the finger ratio (D3/D5) in acoustic forest data, with European digit lengths added.

D3/D5 for European bats: Dietz & von Helversen 2004, Illustrated identification key to the bats of Europe
(species texts, living-bat measurements, ranges; ratio = midpoint D3 / midpoint D5; dietz2004_digits.csv,
two independent extractions agree on every value).  Other species: v42 archive ratio, then the integrated
DB digit lengths, then the Orkney et al. 2024 CT ratio (v14).  Protocols differ by a few percent, so the
main test uses only European sources, where every ratio comes from one protocol.
Vertical scores per source come from band_vertical.py (source_species_scores.csv).

Usage: python band_digit.py source_species_scores.csv species_traits.csv dietz2004_digits.csv \
           v14_new_digit_ratio.csv v14_digit_ratio_overlap.csv OUTDIR
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata, t as tdist, norm
from scipy.linalg import null_space, block_diag, cho_factor, cho_solve
from scipy.optimize import minimize

scores, traits, dietz, ct_new, ct_ovl, out = sys.argv[1:7]
out = Path(out); out.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261223)
S = pd.read_csv(scores)
T = pd.read_csv(traits, index_col=0)
D = pd.read_csv(dietz)
D['key'] = D.taxon.str.lower().str.replace(' ', '_')
D = D.set_index('key')
D['ratio_dietz'] = ((D.d3_lo + D.d3_hi) / 2) / ((D.d5_lo + D.d5_hi) / 2)
ct = pd.concat([pd.read_csv(ct_new), pd.read_csv(ct_ovl)]).drop_duplicates('mdd_key').set_index('mdd_key').ct_ratio
ratio_mix = D.ratio_dietz.combine_first(T.ratio_v42.dropna()).combine_first(T.ratio_digits.dropna()).combine_first(ct.dropna())
S['log_ratio_eu'] = np.log(S.key.map(D.ratio_dietz))
S['log_ratio_mix'] = np.log(S.key.map(ratio_mix))
S['ratio_source'] = np.where(S.key.isin(D.index), 'dietz2004', np.where(S.key.isin(T.ratio_v42.dropna().index), 'v42',
                    np.where(S.key.isin(T.ratio_digits.dropna().index), 'int_digits', np.where(S.key.isin(ct.dropna().index), 'orkney_ct', ''))))
S.loc[S.log_ratio_mix.isna(), 'ratio_source'] = ''
EU = ['A:acoustic_Aargau', 'A:acoustic_Apennines', 'A:acoustic_Bavarian', 'A:acoustic_Belarus_E1', 'A:acoustic_Thayatal',
      'A+:erasmy_new_plots', 'B:limousin_v22']
S['set'] = np.where(S.source_id.isin(EU), 'europe_forest_acoustic', np.where(S.group == 'array_nonforest', 'europe_open_array',
           np.where(S.group.str.startswith('acoustic'), 'acoustic_outside_europe', S.group)))
S.to_csv(out / 'scores_with_ratio.csv', index=False)

def reml(X, y, Ds):
    B = null_space(X.T); r = B.T @ y
    H = np.array([B.T @ Dm @ B for Dm in Ds]); I = np.eye(len(r))
    def obj(h):
        Lc = cho_factor(I + np.tensordot(h, H, axes=1))
        inv = cho_solve(Lc, I); w = inv @ r; var = r @ w / len(r)
        return 2 * np.log(np.diag(Lc[0])).sum() + len(r) * np.log(var), np.einsum('ij,kij->k', inv - np.outer(w, w) / var, H)
    opt = minimize(obj, np.full(len(Ds), .25), jac=True, bounds=[(0, None)] * len(Ds), method='L-BFGS-B', options={'maxls': 60})
    Lc = cho_factor(np.eye(len(y)) + sum(h * Dm for h, Dm in zip(opt.x, Ds)))
    W = cho_solve(Lc, X); G = np.linalg.inv(X.T @ W)
    beta = G @ W.T @ y; e = y - X @ beta; var = e @ cho_solve(Lc, e) / len(r)
    return beta, np.sqrt(np.diag(G) * var), opt.x * var, var

def model(d, xs, label):
    d = d.dropna(subset=xs + ['family']).copy()
    g = d.groupby('source_id').score
    d = d[(g.transform('size') >= 3) & (g.transform('nunique') > 1)].sort_values(['source_id', 'key'])
    if d.source_id.nunique() < 3 or d.key.nunique() < 8:
        return []
    d['y'] = (d.groupby('source_id').score.rank() - 1) / (d.groupby('source_id').score.transform('size') - 1) - .5
    u = d.drop_duplicates('key')
    X = np.column_stack([(d[x] - u[x].mean()) / u[x].std() for x in xs])
    Q = block_diag(*[null_space(np.ones((1, len(h)))).T for _, h in d.groupby('source_id', sort=False)])
    Ds = [(Q @ pd.get_dummies(d[l], dtype=float).values) @ (Q @ pd.get_dummies(d[l], dtype=float).values).T for l in ['family', 'genus', 'key']]
    be, se, vs, e = reml(Q @ X, Q @ d.y.values, Ds)
    nl = d.landscape_id.nunique(); df = max(nl - 1, 2); crit = tdist.ppf(.975, df)
    return [dict(model=label, predictors='+'.join(xs), term=x, beta=be[i], lo=be[i] - crit * se[i], hi=be[i] + crit * se[i],
                 p=2 * tdist.sf(abs(be[i] / se[i]), df), n_rows=len(d), n_sources=d.source_id.nunique(), n_landscapes=nl,
                 n_species=d.key.nunique(), r_traits=(np.corrcoef(u[xs[0]], u[xs[1]])[0, 1] if len(xs) == 2 else np.nan))
            for i, x in enumerate(xs)]

M = []
ldc = S[~S.hdc]
sets = {'europe_forest': (ldc[ldc.set == 'europe_forest_acoustic'], 'log_ratio_eu'),
        'europe_forest_plus_array': (ldc[ldc.set.isin(['europe_forest_acoustic', 'europe_open_array'])], 'log_ratio_eu'),
        'europe_forest_vespertilionidae': (ldc[(ldc.set == 'europe_forest_acoustic') & (ldc.family == 'Vespertilionidae')], 'log_ratio_eu'),
        'europe_forest_with_hdc': (S[S.set == 'europe_forest_acoustic'], 'log_ratio_eu'),
        'acoustic_all_mixed_protocol': (ldc[ldc.group.str.startswith('acoustic')], 'log_ratio_mix'),
        'capture_all_mixed_protocol': (ldc[ldc.group == 'capture'], 'log_ratio_mix')}
for lab, (d, rc) in sets.items():
    M += model(d, [rc], lab)
    M += model(d, ['log_band'], lab)
    cc = d.dropna(subset=['log_band', rc])
    M += model(cc, ['log_band'], lab + '|cc')
    M += model(cc, [rc], lab + '|cc')
    M += model(cc, ['log_band', rc], lab + '|cc')
    c2 = cc.dropna(subset=['log_dur'])
    M += model(c2, ['log_dur', rc], lab + '|cc_dur')
    M += model(c2, ['log_band', 'log_dur', rc], lab + '|cc_dur')
    c3 = cc.dropna(subset=['log_ar'])
    M += model(c3, ['log_ar'], lab + '|cc_ar')
    M += model(c3, ['log_band', rc, 'log_ar'], lab + '|cc_ar')
MM = pd.DataFrame(M)
MM.to_csv(out / 'models_band_digit.csv', index=False)

# per-source Spearman and pooled, Europe, both traits on the same species
rows = []
for sid, g in ldc[ldc.set.isin(['europe_forest_acoustic', 'europe_open_array'])].groupby('source_id'):
    h = g.dropna(subset=['log_band', 'log_ratio_eu'])
    rec = dict(source_id=sid, set=g.set.iloc[0], n=len(h))
    if len(h) >= 4:
        for tr in ['log_band', 'log_ratio_eu']:
            rec['rho_' + tr] = spearmanr(h[tr], h.score).statistic
        rec['rho_band_ratio'] = spearmanr(h.log_band, h.log_ratio_eu).statistic
    rows.append(rec)
R = pd.DataFrame(rows)
def pool(D_, col):
    D_ = D_[(D_.n >= 5) & D_[col].notna()]
    z = np.arctanh(D_[col].clip(-.999, .999)); w = D_.n - 3; m = (z * w).sum() / w.sum(); se = 1 / np.sqrt(w.sum())
    return dict(sources=int(len(D_)), pairs=int(D_.n.sum()), rho=float(np.tanh(m)), lo=float(np.tanh(m - 1.96 * se)), hi=float(np.tanh(m + 1.96 * se)),
                p=float(2 * norm.sf(abs(m / se))))
PO = pd.DataFrame([dict(trait=c, set=s, **pool(R[R.set == s], 'rho_' + c)) for c in ['log_band', 'log_ratio_eu']
                   for s in ['europe_forest_acoustic', 'europe_open_array'] if (R[R.set == s].n >= 5).any()])
R.to_csv(out / 'europe_source_rho.csv', index=False); PO.to_csv(out / 'europe_pooled_rho.csv', index=False)

# pair concordance in European forest acoustic data: which trait orders pairs better, and on pairs where the
# two traits disagree, which one is right?
pr = []
for sid, g in ldc[ldc.set == 'europe_forest_acoustic'].dropna(subset=['log_band', 'log_ratio_eu']).groupby('source_id'):
    g = g.reset_index(drop=True)
    for i in range(len(g)):
        for j in range(i + 1, len(g)):
            db = g.log_band[i] - g.log_band[j]; dr = g.log_ratio_eu[i] - g.log_ratio_eu[j]; ds = np.sign(g.score[i] - g.score[j])
            if abs(db) <= np.log(1.1) or abs(dr) <= np.log(1.02) or ds == 0:
                continue
            pr.append(dict(source_id=sid, a=g.key[i], b=g.key[j], same_genus=g.genus[i] == g.genus[j],
                           band_right=float((db < 0) == (ds > 0)), ratio_right=float((dr > 0) == (ds > 0)), agree=(db < 0) == (dr > 0)))
PR = pd.DataFrame(pr)
PR.to_csv(out / 'europe_pairs.csv', index=False)
pc = dict(pairs=len(PR), band_right=PR.band_right.mean(), ratio_right=PR.ratio_right.mean(),
          disagree_pairs=int((~PR.agree).sum()), band_right_when_disagree=PR[~PR.agree].band_right.mean(),
          ratio_right_when_disagree=PR[~PR.agree].ratio_right.mean(), within_genus_pairs=int(PR.same_genus.sum()),
          band_right_within_genus=PR[PR.same_genus].band_right.mean(), ratio_right_within_genus=PR[PR.same_genus].ratio_right.mean())
pd.Series(pc).to_csv(out / 'europe_pair_summary.csv')

pd.set_option('display.width', 250); pd.set_option('display.max_rows', 300)
print(MM[['model', 'predictors', 'term', 'beta', 'lo', 'hi', 'p', 'n_sources', 'n_landscapes', 'n_species', 'r_traits']].round(3).to_string(index=False))
print(R.round(3).to_string(index=False)); print(PO.round(3).to_string(index=False)); print(pd.Series(pc).round(3))
print(S[S.set.isin(['europe_forest_acoustic', 'europe_open_array'])].groupby('source_id').apply(
    lambda g: f"{len(g)} spp, ratio {g.log_ratio_eu.notna().sum()}, band {g.log_band.notna().sum()}, both {(g.log_ratio_eu.notna() & g.log_band.notna()).sum()}", include_groups=False).to_string())

# ------------------------------------------------------------------ guild-specific axes
# Leaf-nosed bats (Phyllostomidae) versus aerial insectivores: separate slopes for bandwidth and D3/D5 in
# one model (mixed-protocol ratio; Phyllostomidae main effect included).  Columns are guild-specific
# standardized traits, so each coefficient is the slope within that guild.
def guild_model(d, label):
    d = d.dropna(subset=['log_band', 'log_ratio_mix', 'family']).copy()
    d['P'] = (d.family == 'Phyllostomidae').astype(float)
    u = d.drop_duplicates('key')
    for c in ['log_band', 'log_ratio_mix']:
        z = (d[c] - u[c].mean()) / u[c].std()
        d[c + '_phyllo'] = z * d.P; d[c + '_other'] = z * (1 - d.P)
    xs = ['log_band_other', 'log_ratio_mix_other', 'log_band_phyllo', 'log_ratio_mix_phyllo', 'P']
    g = d.groupby('source_id').score
    d = d[(g.transform('size') >= 3) & (g.transform('nunique') > 1)].sort_values(['source_id', 'key'])
    d['y'] = (d.groupby('source_id').score.rank() - 1) / (d.groupby('source_id').score.transform('size') - 1) - .5
    X = d[xs].values
    Q = block_diag(*[null_space(np.ones((1, len(h)))).T for _, h in d.groupby('source_id', sort=False)])
    Ds = [(Q @ pd.get_dummies(d[l], dtype=float).values) @ (Q @ pd.get_dummies(d[l], dtype=float).values).T for l in ['family', 'genus', 'key']]
    keep = np.linalg.matrix_rank(Q @ X) == X.shape[1]
    if not keep:
        return []
    be, se, vs, e = reml(Q @ X, Q @ d.y.values, Ds)
    nl = d.landscape_id.nunique(); df = nl - 1; crit = tdist.ppf(.975, df)
    return [dict(model=label, term=x, beta=be[i], lo=be[i] - crit * se[i], hi=be[i] + crit * se[i], p=2 * tdist.sf(abs(be[i] / se[i]), df),
                 n_rows=len(d), n_sources=d.source_id.nunique(), n_landscapes=nl,
                 n_species_phyllo=d[d.P == 1].key.nunique(), n_species_other=d[d.P == 0].key.nunique()) for i, x in enumerate(xs)]
G = []
G += guild_model(ldc[ldc.group.isin(['acoustic_discovery', 'acoustic_replication', 'capture', 'isotope'])], 'all_forest_sources')
G += guild_model(ldc[ldc.group == 'capture'], 'capture_only')
G += guild_model(ldc[ldc.group.isin(['capture', 'isotope'])], 'capture_and_isotope')
GG = pd.DataFrame(G); GG.to_csv(out / 'guild_axes.csv', index=False)
print(GG.round(3).to_string(index=False))

# leave one landscape out, guild model on all forest sources
J = []
base = ldc[ldc.group.isin(['acoustic_discovery', 'acoustic_replication', 'capture', 'isotope'])]
for lid in sorted(base.landscape_id.dropna().unique()):
    r = guild_model(base[base.landscape_id != lid], 'drop_' + lid)
    J += [dict(dropped=lid, term=x['term'], beta=x['beta'], lo=x['lo'], hi=x['hi']) for x in r]
JJ = pd.DataFrame(J); JJ.to_csv(out / 'guild_axes_loo.csv', index=False)
print(JJ.groupby('term').agg(min_beta=('beta', 'min'), max_beta=('beta', 'max'), hi_max=('hi', 'max'), lo_min=('lo', 'min'),
                             ci_excl0=('hi', lambda s: int(((JJ.loc[s.index, 'hi'] < 0) | (JJ.loc[s.index, 'lo'] > 0)).sum())), fits=('beta', 'size')).round(3))
