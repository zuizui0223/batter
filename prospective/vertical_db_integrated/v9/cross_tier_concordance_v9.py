"""v9: reads int_default_frame_v9 (one representation per campaign); Tanshi 2021 with effort, Simandou as
interval counts (midpoints), Mulanje fruit bats and Duco 2023 as interval counts; --key current uses int_species_current.

v2: adds Barro Colorado (Bonaccorso 1979) and the isotope channel (Rex et al. 2011; seasons merged per forest).

Does the species vertical position estimated from the paired cohort (tier A) reproduce the species order
seen in the other tiers, at landscapes the cohort never contained?

Usage: python cross_tier_concordance.py INTEGRATED.sqlite OUTDIR

Score of the cohort: additive model y = panel + species on y = log((U+.5)/(L+.5)) - log(effort ratio),
weights 1/(binomial var + tau2), ridge prior on species; species keyed by concept_key. Re-fit without the
target's landscape whenever the target landscape is in the cohort (Bialowieza new plots, Makiling 2016-18).
Target score within each source (rank only, so a constant unknown effort ratio cancels):
  two layers, counts      log((U+.5)/(L+.5)) per panel, averaged over panels
  >2 layers, counts       count-weighted mean relative layer (0 lowest .. 1 highest), per panel then averaged
  proportions             logit upper percent (Iwokrama); log(share_treetop / share_ground) by site (Andreozzi)
  rates                   log(rate above / rate below) (Menzel)
  presence / modal        mean relative layer of the layers where the species was recorded
Test: Spearman rho per source (permutation p, 20,000 shuffles); pooled Fisher z (weights n-3) and a pooled
permutation of the summed z over sources. Sources with < 5 shared species reported but not pooled.
"""
import sqlite3, sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata

import argparse
ap = argparse.ArgumentParser(); ap.add_argument('db'); ap.add_argument('out')
ap.add_argument('--tau2', type=float, default=1.0); ap.add_argument('--prior', type=float, default=4.0)
ap.add_argument('--key', default='concept_key', choices=['concept_key', 'taxon_key', 'current'])
ap.add_argument('--merge-plots', action='store_true', help='Bialowieza new plots as one source')
ap.add_argument('--perm', type=int, default=20000)
args = ap.parse_args()
db, out = args.db, Path(args.out); out.mkdir(exist_ok=True, parents=True)
c = sqlite3.connect(db)
o = pd.read_sql('select * from int_default_frame_v9', c)
if args.key == 'current':
    cur = pd.read_sql('select concept_key, current_key from int_species_current', c).set_index('concept_key').current_key
    o['concept_key'] = o.concept_key.map(cur)
if args.key == 'taxon_key':
    o['concept_key'] = np.where(o.concept_key.notna(), o.taxon_key, None)
# isotope channel: one source per forest (seasons are panels of one study)
iso = o.tier == 'I'
o.loc[iso, 'panel_id'] = o.loc[iso, 'source_id']
o.loc[iso, 'source_id'] = o.loc[iso, 'source_id'].str.replace(r'_(wet|dry)$', '', regex=True)
if args.merge_plots:
    o.loc[o.tier == 'A+', 'panel_id'] = o.loc[o.tier == 'A+', 'source_id'] + '|' + o.loc[o.tier == 'A+', 'panel_id']
    o.loc[o.tier == 'A+', 'source_id'] = 'A+:erasmy_new_plots'
src = pd.read_sql('select * from int_source', c)
if args.merge_plots:
    r0 = src[src.tier == 'A+'].iloc[0].copy(); r0['source_id'] = 'A+:erasmy_new_plots'
    src = pd.concat([src[src.tier != 'A+'], r0.to_frame().T])
for f in ['La_Selva', 'Tiputini']:
    r0 = src[src.source_id == f'I:rex_{f}_wet'].iloc[0].copy(); r0['source_id'] = f'I:rex_{f}'
    src = pd.concat([src, r0.to_frame().T])
src = src.set_index('source_id')
rng = np.random.default_rng(20261221)

# ------------------------------------------------------------------ cohort species score
A = o[o.tier == 'A'].copy()
A['pair'] = A.source_id + '|' + A.panel_id.astype(str) + '|' + A.taxon_original.astype(str)
w = A.pivot_table(index=['pair', 'source_id', 'landscape_id', 'panel_id', 'concept_key'], columns='layer_native',
                  values=['count', 'effort'], aggfunc='first').reset_index()
w.columns = ['_'.join([x for x in col if x]) for col in w.columns]
w = w[w.concept_key.notna() & w.count_lower.notna() & w.count_upper.notna()]
w['ratio'] = w.effort_upper.fillna(1.0) / w.effort_lower.fillna(1.0)
w = w[(w.count_lower + w.count_upper) > 0]
w['y'] = np.log((w.count_upper + .5) / (w.count_lower + .5)) - np.log(w.ratio)
w['v'] = 1 / (w.count_upper + .5) + 1 / (w.count_lower + .5)
w['panel'] = w.source_id + '|' + w.panel_id.astype(str)

def cohort_score(df, tau2=1.0, prior=4.0, iters=200):
    wt = 1 / (df.v + tau2)
    sp = {k: 0.0 for k in df.concept_key.unique()}
    pa = {k: 0.0 for k in df.panel.unique()}
    for _ in range(iters):
        r = df.y - df.concept_key.map(sp)
        pa = (r * wt).groupby(df.panel).sum() / wt.groupby(df.panel).sum()
        r = df.y - df.panel.map(pa)
        num = (r * wt).groupby(df.concept_key).sum(); den = wt.groupby(df.concept_key).sum() + 1 / prior
        sp_new = num / den
        sp_new -= sp_new.mean()
        if np.max(np.abs(sp_new - pd.Series(sp))) < 1e-9:
            sp = sp_new; break
        sp = sp_new
    n = df.groupby('concept_key').agg(cohort_panels=('panel', 'nunique'), cohort_landscapes=('landscape_id', 'nunique'),
                                      cohort_records=('count_lower', 'size'))
    return pd.DataFrame({'score': sp}).join(n)

full = cohort_score(w, args.tau2, args.prior)
full.to_csv(out / 'cohort_species_scores.csv')

# ------------------------------------------------------------------ target scores
def two_layer(g):
    p = g.pivot_table(index=['panel_id', 'concept_key'], columns='layer_rank', values='count', aggfunc='sum')
    p = p[(p.sum(axis=1) > 0)]
    s = np.log((p[1] + .5) / (p[0] + .5))
    return s.groupby(level='concept_key').mean(), p.sum(axis=1).groupby(level='concept_key').sum()
def centroid(g):
    g = g[g['count'] > 0]
    s = g.groupby(['panel_id', 'concept_key']).apply(lambda x: np.average(x.layer_rel, weights=x['count']), include_groups=False)
    n = g.groupby('concept_key')['count'].sum()
    return s.groupby(level='concept_key').mean(), n
def isotope(g):
    # food-source height averaged over seasons (panels); rank only
    s_ = g.groupby(['panel_id', 'concept_key']).height_lo_m.mean().groupby(level='concept_key').mean()
    return s_, g.groupby('concept_key')['count'].sum()
def presence(g):
    g = g[g.presence == 1]
    return g.groupby('concept_key').layer_rel.mean(), g.groupby('concept_key').size()

TARGETS = {  # source -> (scorer, landscape to drop from the cohort when re-fitting or None)
 'B:iwokrama': 'iwokrama', 'B:pakitza': centroid, 'B:san_rafael_4': centroid, 'B:yurubi': two_layer,
 'B:francis_Kuala_Lompat': two_layer, 'B:francis_Sepilok': two_layer, 'B:tanshi2021_effort': two_layer,
 'Bb:mulanje_fruit': two_layer, 'Bb:duco2023': two_layer, 'Bb:simandou_bounds': two_layer,
 'B:andreozzi': 'andreozzi', 'B:menzel': 'menzel', 'B:bonaccorso_bci': two_layer,
 'I:rex_La_Selva': isotope, 'I:rex_Tiputini': isotope,
 'C:whybird': presence, 'C:gonzalez_makiling': presence, 'C:kenya_meru': presence,
 'C:hodgkison_bands': presence, 'C:pounsin_Hulu_Terengganu': presence,
}
for sid in src.index[src.tier == 'A+']:
    TARGETS[sid] = centroid
rows, pairs = [], []
cache = {}
for sid, fn in TARGETS.items():
    g = o[(o.source_id == sid) & o.concept_key.notna()].copy()
    lid = src.loc[sid, 'landscape_id']
    if fn == 'iwokrama':
        p = g.pivot_table(index='concept_key', columns='layer_rank', values='proportion', aggfunc='first')
        s = np.log((p[1] + .01) / (p[0] + .01)); n = pd.Series(1, index=s.index)
    elif fn == 'andreozzi':
        p = g.pivot_table(index=['panel_id', 'concept_key'], columns='layer_rank', values='proportion', aggfunc='first').fillna(0)
        p = p[(p[0] + p[1]) > 0]
        s = np.log((p[1] + .001) / (p[0] + .001)).groupby(level='concept_key').mean(); n = p.groupby(level='concept_key').size()
    elif fn == 'menzel':
        p = g.pivot_table(index='concept_key', columns='layer_rank', values='rate', aggfunc='first')
        s = np.log((p[1] + .01) / (p[0] + .01)); n = pd.Series(1, index=s.index)
    else:
        s, n = fn(g)
    in_cohort = lid in set(w.landscape_id)
    if in_cohort:
        if lid not in cache:
            cache[lid] = cohort_score(w[w.landscape_id != lid], args.tau2, args.prior)
        sc = cache[lid]
    else:
        sc = full
    shared = sorted(set(s.index) & set(sc.index))
    x = sc.loc[shared, 'score'].values; yv = s.loc[shared].values
    rec = dict(source_id=sid, tier=src.loc[sid, 'tier'], landscape_id=lid, region=src.loc[sid, 'region'],
               method=src.loc[sid, 'method'], unit=src.loc[sid, 'record_unit'], cohort_refit_without_landscape=in_cohort,
               source_taxa=len(s), shared_with_cohort=len(shared), prior_exposure=src.loc[sid, 'prior_exposure'])
    if len(shared) >= 3 and np.ptp(yv) > 0:
        rho = spearmanr(x, yv).statistic
        perm = np.array([spearmanr(x, rng.permutation(yv)).statistic for _ in range(args.perm)])
        rec.update(rho=rho, p_perm_one_sided=(np.sum(perm >= rho) + 1) / (len(perm) + 1), ties_in_target=int(len(yv) - len(np.unique(yv))))
        for k, a, b in zip(shared, x, yv):
            pairs.append(dict(source_id=sid, concept_key=k, cohort_score=a, target_score=b, target_records=float(n.get(k, np.nan))))
    rows.append(rec)
res = pd.DataFrame(rows)

# pooled over sources with >= 5 shared species
P = res[(res.shared_with_cohort >= 5) & res.rho.notna()].copy()
P['z'] = np.arctanh(P.rho.clip(-.999, .999)); P['wz'] = P.shared_with_cohort - 3
zbar = (P.z * P.wz).sum() / P.wz.sum(); se = 1 / np.sqrt(P.wz.sum())
pp = pd.DataFrame(pairs)
# pooled permutation: shuffle target scores within each source, recompute weighted mean z
obs_stat = zbar; null = []
groups = {sid: (pp[pp.source_id == sid].cohort_score.values, pp[pp.source_id == sid].target_score.values) for sid in P.source_id}
wts = dict(zip(P.source_id, P.wz))
for _ in range(max(1000, args.perm // 4)):
    zs = [np.arctanh(np.clip(spearmanr(a, rng.permutation(b)).statistic, -.999, .999)) * wts[s] for s, (a, b) in groups.items()]
    null.append(np.sum(zs) / P.wz.sum())
null = np.array(null)
pooled = dict(sources=len(P), species_source_pairs=int(P.shared_with_cohort.sum()),
              rho_pooled=float(np.tanh(zbar)), ci95=[float(np.tanh(zbar - 1.96 * se)), float(np.tanh(zbar + 1.96 * se))],
              p_perm_one_sided=float((np.sum(null >= obs_stat) + 1) / (len(null) + 1)),
              positive_sources=int((P.rho > 0).sum()))
def sub(mask, label):
    S = P[mask]
    if len(S) == 0:
        return {label: None}
    z = (S.z * S.wz).sum() / S.wz.sum(); s_ = 1 / np.sqrt(S.wz.sum())
    return {label: dict(sources=len(S), pairs=int(S.shared_with_cohort.sum()), rho=float(np.tanh(z)),
                        ci95=[float(np.tanh(z - 1.96 * s_)), float(np.tanh(z + 1.96 * s_))], positive=int((S.rho > 0).sum()))}
pooled.update(sub(~P.cohort_refit_without_landscape, 'new_landscapes_only'))
pooled.update(sub(P.tier == 'B', 'tier_B'))
pooled.update(sub(P.tier == 'C', 'tier_C'))
pooled.update(sub(P.tier == 'A+', 'tier_A_plus'))
pooled.update(sub(P.tier == 'I', 'tier_I_isotope'))
pooled.update(sub(P.source_id.isin(['B:bonaccorso_bci']), 'bci'))
pooled.update(sub(P.region == 'South America', 'south_america'))
pooled.update(sub(P.region != 'South America', 'outside_south_america'))
res.to_csv(out / 'concordance_by_source.csv', index=False)
pp.to_csv(out / 'concordance_pairs.csv', index=False)
(out / 'concordance_pooled.json').write_text(json.dumps(pooled, indent=1))
pd.set_option('display.width', 250)
print(res[['source_id', 'tier', 'landscape_id', 'source_taxa', 'shared_with_cohort', 'rho', 'p_perm_one_sided', 'ties_in_target']].to_string())
print(json.dumps(pooled, indent=1))
