"""Targeted independent audit. Does not import or rerun the analysis pipeline."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

ROOT = Path('/workspace/scratch/01c8ab6ba3f4')
OUT = Path(__file__).parent
DATA = ROOT / 'dsel2_results'
ORDERS = ['Coleoptera', 'Diptera', 'Lepidoptera', 'Hemiptera', 'Hymenoptera',
          'Trichoptera', 'Plecoptera', 'Neuroptera', 'Orthoptera']
MODELS = ['U', 'A', 'D', 'H', 'C', 'M', 'S']
KEYS = ['cohort', 'species', 'measurement', 'split', 'epsilon']
c = pd.read_csv(DATA / 'context_composition.tsv', sep='\t')
p = pd.read_csv(DATA / 'held_predictions.tsv', sep='\t')
support = pd.read_csv(DATA / 'fold_support.tsv', sep='\t')
result = json.loads((DATA / 'result.json').read_text())

# One primary fold, reconstructed by averaging site means rather than reusing
# the pipeline's flattened weight vector or functions.
f = c[(c.species == 'EPFU') & (c.treatment == 'treatment')].copy()
eligible = f.groupby('site').size().loc[lambda x: x >= 5].index
train = f[f.site.isin(eligible) & (f.site != 'BAL')].copy()
test = f[f.site == 'BAL'].copy()
assert set(train.site) == {'COO', 'HOR', 'SWA'}
assert not set(train.context_id) & set(test.context_id)
eps = .02
dc = ['d_read_' + o for o in ORDERS]
ac = ['a_' + o for o in ORDERS]

def normalize(v):
    v = np.asarray(v, dtype=float)
    return v / v.sum(axis=-1, keepdims=True)

def regularize(v):
    return .98 * normalize(v) + .02 / 9

D = regularize(train.groupby('site')[dc].mean().mean().to_numpy())
rooted = train[dc].copy()
rooted.loc[:, :] = np.sqrt(rooted.to_numpy())
rooted['site'] = train.site
hraw = rooted.groupby('site')[dc].mean().mean().to_numpy() ** 2
H = regularize(hraw)
logs = np.log(regularize(train[dc].to_numpy())) - np.log(regularize(train[ac].to_numpy()))
ratio = pd.DataFrame(logs, index=train.index, columns=ORDERS)
ratio['site'] = train.site
beta = ratio.groupby('site')[ORDERS].mean().mean().to_numpy()
seasonal = {}
fallback = {}
for b in ['20-23', '24-27', '28-31', '32-36']:
    btrain = train[train.season_bin == b]
    fallback[b] = btrain.site.nunique() < 2
    seasonal[b] = D if fallback[b] else regularize(btrain.groupby('site')[dc].mean().mean().to_numpy())

saved = p[(p.cohort == 'treatment_only') & (p.species == 'EPFU') &
          (p.measurement == 'reads') & (p.split == 'leave_site_out') &
          (p.held_site == 'BAL') & (p.epsilon == eps)]
assert len(saved) == len(test) * 7
rows = []
for _, r in test.iterrows():
    y = r[dc].to_numpy(dtype=float)
    A = regularize(r[ac].to_numpy(dtype=float))
    forecasts = {'U': np.ones(9) / 9, 'A': A, 'D': D, 'H': H,
                 'C': seasonal[r.season_bin], 'M': (A + D) / 2,
                 'S': normalize(A * np.exp(beta))}
    for model, forecast in forecasts.items():
        s = saved[(saved.context_id == r.context_id) & (saved.model == model)]
        assert len(s) == 1
        s = s.iloc[0]
        h2 = float(np.sum((np.sqrt(y) - np.sqrt(forecast)) ** 2) / 2)
        tv = float(np.sum(np.abs(y - forecast)) / 2)
        rows.append({'context_id': r.context_id, 'model': model,
                     'prediction_max_abs_error': float(np.max(np.abs(forecast - s[['predicted_' + o for o in ORDERS]].to_numpy(dtype=float)))),
                     'observed_max_abs_error': float(np.max(np.abs(y - s[['observed_' + o for o in ORDERS]].to_numpy(dtype=float)))),
                     'H2_reconstructed': h2, 'H2_saved': float(s.H2), 'H2_abs_error': abs(h2-s.H2),
                     'TV_reconstructed': tv, 'TV_saved': float(s.TV), 'TV_abs_error': abs(tv-s.TV)})
check = pd.DataFrame(rows)
assert check.filter(regex='error$').to_numpy().max() < 1e-12
check.to_csv(OUT / 'one_fold_reconstruction.tsv', sep='\t', index=False)

# All fold memberships are checked without refitting any other fold.
unique = support.drop_duplicates(['cohort', 'species', 'split', 'held_site'])
for _, row in unique.iterrows():
    pool = c[c.species == row.species]
    if row.cohort == 'treatment_only':
        pool = pool[pool.treatment == 'treatment']
    actual_train = set(row.training_context_ids.split(';'))
    actual_test = set(row.test_context_ids.split(';'))
    assert not actual_train & actual_test
    if row.split == 'leave_site_out':
        sites = pool.groupby('site').size().loc[lambda x: x >= 5].index
        etrain = pool[pool.site.isin(sites) & (pool.site != row.held_site)]
        etest = pool[pool.site == row.held_site]
        assert row.held_site not in set(etrain.site)
        assert etrain.site.nunique() >= 3
    else:
        early = pool[pool.year.isin([2015, 2016])]
        sites = early.groupby('site').size().loc[lambda x: x >= 3].index
        etrain = early[early.site.isin(sites)]
        etest = pool[(pool.site == row.held_site) & pool.year.isin([2017, 2018])]
        assert etrain.year.max() < etest.year.min()
        assert etrain.site.nunique() >= 3 and len(etest) >= 3
    assert actual_train == set(etrain.context_id)
    assert actual_test == set(etest.context_id)
    assert row.n_training_contexts == len(etrain) and row.n_test_contexts == len(etest)
    assert set(row.training_sites.split(';')) == set(etrain.site)

# Resource counts must equal the single source trap, even for repeated guano.
rawtrap = pd.read_csv(ROOT / 'paired_insect_data/blacklight_with_meta_final_2024.csv').set_index('BL_sample')
assert rawtrap.index.is_unique
assert not c.duplicated(['species', 'BL_sample']).any()
primitive = {
    'Trichoptera': ['Trichoptera'], 'Plecoptera': ['Plecoptera'],
    'Neuroptera': ['Chrysopidae', 'Hemerobiidae'],
    'Orthoptera': ['Acrididae', 'Gryllidae', 'Other_Orthoptera']}
expected = np.column_stack([
    rawtrap.loc[c.BL_sample, 'total_' + o.lower()].to_numpy() if o in ORDERS[:5]
    else rawtrap.loc[c.BL_sample, primitive[o]].sum(axis=1).to_numpy()
    for o in ORDERS])
assert np.array_equal(expected, c[['trap_count_' + o for o in ORDERS]].to_numpy())
assert np.array_equal(expected.sum(axis=1), c.trap_matched_count.to_numpy())
assert np.max(np.abs(normalize(expected) - c[ac].to_numpy())) < 1e-12

# Verify equal sample normalization on one two-sample held context from source.
repeated = test[test.n_diet_samples > 1].iloc[0]
tax = pd.read_excel(ROOT / 'paired_insect_data/ee_supp_mat.xlsx', sheet_name='table.s2.taxmat')
ids = repeated.sample_ids.split(';')
sample_counts = np.array([[tax.loc[tax.order == o, sample].sum() for o in ORDERS] for sample in ids])
sample_mean = normalize(sample_counts).mean(axis=0)
sample_error = float(np.max(np.abs(sample_mean-repeated[dc].to_numpy(dtype=float))))
assert sample_error < 1e-12

# Reaggregate saved losses; no model fits or source admission are rerun.
re_site = p.groupby(KEYS + ['held_site', 'model'], as_index=False)[['H2', 'TV']].mean()
re_summary = re_site.groupby(KEYS + ['model'], as_index=False)[['H2', 'TV']].mean()
sum_saved = pd.read_csv(DATA / 'summary_scores.tsv', sep='\t')
joined = re_summary.merge(sum_saved, on=KEYS + ['model'], validate='one_to_one', suffixes=('_r', '_s'))
summary_error = max(float((joined[x+'_r']-joined[x+'_s']).abs().max()) for x in ['H2', 'TV'])
assert len(joined) == len(sum_saved) and summary_error < 1e-12

comparisons = pd.read_csv(DATA / 'model_comparisons.tsv', sep='\t')
comparison_error = 0.
for _, row in comparisons.iterrows():
    mask = pd.Series(True, index=re_site.index)
    for k in KEYS:
        mask &= re_site[k] == row[k]
    pivot = re_site[mask].pivot(index='held_site', columns='model', values=row.metric)
    gains = pivot[row.baseline] - pivot.S
    dels = [(gains.sum()-gains.loc[s])/(len(gains)-1) for s in gains.index]
    vals = {'baseline_mean_loss': pivot[row.baseline].mean(), 'S_mean_loss': pivot.S.mean(),
            'gain_baseline_minus_S': gains.mean(), 'delete_one_min_gain': min(dels),
            'delete_one_max_gain': max(dels)}
    comparison_error = max(comparison_error, *(abs(vals[k]-row[k]) for k in vals))
    assert row.n_held_sites == len(gains)
    assert row.S_site_wins == int((gains > 1e-12).sum())
    assert row.all_score_deletions_positive == (min(dels) > 1e-12)
    assert row.descriptive_support_vs_this_baseline == (len(gains) >= 5 and int((gains > 1e-12).sum()) > len(gains)/2 and min(dels) > 1e-12)
assert comparison_error < 1e-12

summary = {
    'status': 'PASS_TARGETED_REVIEW_NO_NUMERICAL_OR_SPLIT_DEFECT_FOUND',
    'result_freeze_sha': result['freeze_sha'],
    'pipeline_was_imported_or_rerun': False,
    'models_refitted_for_review': 'One EPFU BAL primary leave-site-out fold only; independently implemented formulas',
    'fold': {'cohort': 'treatment_only', 'species': 'EPFU', 'held_site': 'BAL',
             'measurement': 'reads', 'epsilon': .02, 'training_sites': sorted(train.site.unique()),
             'training_context_counts': {str(k): int(v) for k,v in train.groupby('site').size().items()},
             'equal_training_site_mass': 1/train.site.nunique(), 'test_contexts': len(test),
             'models': MODELS, 'checked_forecasts': len(check),
             'max_prediction_abs_error': float(check.prediction_max_abs_error.max()),
             'max_H2_abs_error': float(check.H2_abs_error.max()),
             'max_TV_abs_error': float(check.TV_abs_error.max())},
    'unique_fold_memberships_checked': len(unique),
    'saved_fold_settings': len(support),
    'trap_contexts_checked_against_single_raw_trap': len(c),
    'same_species_trap_duplications': int(c.duplicated(['species','BL_sample']).sum()),
    'cross_species_shared_traps': int(c.BL_sample.duplicated().sum()),
    'sample_normalization_check': {'context_id': repeated.context_id, 'sample_ids': ids,
                                   'n_samples': len(ids), 'max_abs_error': sample_error,
                                   'trap_count_once': float(repeated.trap_matched_count)},
    'summary_rows_checked': len(joined), 'summary_max_abs_error': summary_error,
    'comparison_rows_checked': len(comparisons), 'comparison_max_abs_error': comparison_error,
    'code_hash_matches_saved_result': hashlib.sha256((ROOT/'repo_stage/prospective/diet_selection_transfer/wray_dsel2/analyze_wray.py').read_bytes()).hexdigest() == result['code_sha256'],
    'protocol_hash_matches_saved_result': hashlib.sha256((ROOT/'repo_stage/prospective/diet_selection_transfer/wray_dsel2/PROTOCOL.md').read_bytes()).hexdigest() == result['protocol_sha256'],
    'claim_boundary': 'D outperforming A supports within-species historical recorded-diet prediction over traps. It does not establish species specificity versus pooled diet, which was not tested.'}
assert summary['code_hash_matches_saved_result'] and summary['protocol_hash_matches_saved_result']
(OUT/'review_checks.json').write_text(json.dumps(summary, indent=2)+'\n')
print(json.dumps(summary, indent=2))
