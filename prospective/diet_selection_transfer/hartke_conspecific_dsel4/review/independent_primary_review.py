"""Independent source-only reconstruction of the frozen DSEL4 primary design.

Does not import, execute, or inspect the main implementation. This verifies a
retrospective reuse of an already analysed matrix; it is not a new data analysis.
"""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

ROOT = Path('/workspace/scratch/01c8ab6ba3f4')
OUT = ROOT / 'dsel4_review'
SOURCE = ROOT / 'paired_guano/admission'
SPEC = ROOT / 'repo_stage/prospective/diet_selection_transfer/hartke_conspecific_dsel4'
OUT.mkdir(exist_ok=True)

COLONIES = ['BE', 'FL', 'NP', 'WI']
SPECIES = {'BE': 'Plecotus austriacus', 'FL': 'Plecotus austriacus',
           'NP': 'Plecotus auritus', 'WI': 'Plecotus auritus'}
SAME = {'BE': 'FL', 'FL': 'BE', 'NP': 'WI', 'WI': 'NP'}
MODELS = ['SELF', 'SAME', 'OTHER', 'SPECIES_POOL', 'GLOBAL_POOL', 'LAST', 'U']
ROUNDS = [3, 4, 5, 6, 7]
EPSILON = 0.02

paths = {
    'guano_MT_comm_matrix.csv': SOURCE/'extracted/guano_MT_comm_matrix.csv',
    'community_matrix_metadata.csv': SOURCE/'extracted/community_matrix_metadata.csv',
    'taxonomy_crosswalk.tsv': SOURCE/'taxonomy_crosswalk.tsv',
}
config = json.loads((SPEC/'config.json').read_text())
hashes = {name: hashlib.sha256(path.read_bytes()).hexdigest() for name, path in paths.items()}
assert hashes == config['input_sha256']
assert config['colonies'] == COLONIES and config['conspecific_donor'] == SAME
assert config['common_rounds'] == ROUNDS and config['test_rounds'] == [6, 7]
assert config['primary']['epsilon'] == EPSILON

matrix = pd.read_csv(paths['guano_MT_comm_matrix.csv'], index_col=0)
meta = pd.read_csv(paths['community_matrix_metadata.csv']).set_index('Sample_ID')
tax = pd.read_csv(paths['taxonomy_crosswalk.tsv'], sep='\t').set_index('Species_Name')
assert matrix.index.is_unique and meta.index.is_unique and tax.index.is_unique
assert set(matrix.index) == set(meta.index)
assert set(matrix.columns) == set(tax.index)
assert set(np.unique(matrix.values)).issubset({0, 1})
tax = tax.reindex(matrix.columns)
tax['category'] = tax[['Class', 'Order', 'Family']].fillna('UNASSIGNED').agg('|'.join, axis=1)
categories = sorted(tax.category.unique())
assert len(categories) == 335
assert tax.loc['Asaphes suspensus', 'category'] == 'Insecta|Hymenoptera|UNASSIGNED'
assert tax.loc['Asaphes vulgaris', 'category'] == 'Insecta|Hymenoptera|UNASSIGNED'

# Aggregate binary detected taxon labels, keeping all source categories.
category_counts = matrix.T.groupby(tax.category, sort=True).sum().T.reindex(columns=categories)
ep = meta.loc[meta.Type.eq('Guano') & meta.Guano_Type.eq('EP')].copy()
ep['positive_taxon_detections'] = matrix.loc[ep.index].sum(axis=1)
ep['eligible_positive'] = ep.positive_taxon_detections.gt(0)
assert len(ep) == 213
common_ep = ep.loc[ep.Colony.isin(COLONIES) & ep.Sampling_round.isin(ROUNDS)].copy()
assert len(common_ep) == 185

profiles = {}
context_rows = []
memberships = []
for colony in COLONIES:
    for round_id in ROUNDS:
        members = common_ep.loc[common_ep.Colony.eq(colony) & common_ep.Sampling_round.eq(round_id)]
        accepted = members.index[members.eligible_positive]
        assert len(accepted) >= 5
        mean_counts = category_counts.loc[accepted].mean(axis=0).to_numpy(dtype=float)
        composition = mean_counts / mean_counts.sum()
        assert np.isclose(composition.sum(), 1.0)
        profiles[(colony, round_id)] = composition
        context_rows.append({'colony': colony, 'round': round_id, 'species': SPECIES[colony],
                             'source_EP': len(members), 'positive_EP': len(accepted),
                             'detected_taxon_sum': int(category_counts.loc[accepted].to_numpy().sum()),
                             'positive_categories': int((composition > 0).sum())})
        for sample in members.index:
            memberships.append({'colony': colony, 'round': round_id, 'sample_id': sample,
                                'included': bool(members.loc[sample, 'eligible_positive']),
                                'detected_taxon_count': int(members.loc[sample, 'positive_taxon_detections'])})

pd.DataFrame(context_rows).to_csv(OUT/'independent_context_support.csv', index=False)
pd.DataFrame(memberships).to_csv(OUT/'independent_EP_memberships.csv', index=False)

windows = []
predictions = []
losses = []

def closure(x):
    return x / x.sum()

def smooth(x):
    return (1.0 - EPSILON) * x + EPSILON / len(categories)

for target in COLONIES:
    for test_round in [6, 7]:
        training_rounds = [r for r in ROUNDS if r < test_round]
        assert training_rounds == ([3, 4, 5] if test_round == 6 else [3, 4, 5, 6])
        v = {c: np.mean([np.sqrt(profiles[(c, r)]) for r in training_rounds], axis=0)
             for c in COLONIES}
        donors = {
            'SELF': [target],
            'SAME': [SAME[target]],
            'OTHER': [c for c in COLONIES if SPECIES[c] != SPECIES[target]],
            'SPECIES_POOL': [c for c in COLONIES if SPECIES[c] == SPECIES[target]],
            'GLOBAL_POOL': COLONIES,
            'LAST': [target],
            'U': [],
        }
        y = profiles[(target, test_round)]
        for model in MODELS:
            history = [training_rounds[-1]] if model == 'LAST' else ([] if model == 'U' else training_rounds)
            window = {'target_colony': target, 'target_species': SPECIES[target], 'test_round': test_round,
                      'model': model, 'donor_colonies': ';'.join(donors[model]),
                      'training_rounds': ';'.join(map(str, history)),
                      'colony_weight': 1.0 / len(donors[model]) if donors[model] else None,
                      'within_colony_round_weight': 1.0 / len(history) if history else None,
                      'current_future_sample_used': False}
            windows.append(window)
            if model == 'U':
                p = np.full(len(categories), 1.0 / len(categories))
            elif model == 'LAST':
                p = smooth(profiles[(target, training_rounds[-1])])
            else:
                mean_square_root = np.mean([v[c] for c in donors[model]], axis=0)
                p = smooth(closure(mean_square_root**2))
            assert np.isclose(p.sum(), 1.0) and np.all(p > 0)
            h2 = float(1.0 - np.sum(np.sqrt(y * p)))
            tv = float(np.sum(np.abs(y - p)) / 2.0)
            losses.append({'colony': target, 'species': SPECIES[target], 'test_round': test_round,
                           'model': model, 'H2': h2, 'TV': tv})
            # The prespecified full independent vector check is WI round 6.
            if target == 'WI' and test_round == 6:
                for key, observed, predicted in zip(categories, y, p):
                    predictions.append({'category': key, 'model': model,
                                        'observed': float(observed), 'predicted': float(predicted)})

pd.DataFrame(windows).to_csv(OUT/'independent_primary_donor_windows.csv', index=False)
pd.DataFrame(predictions).to_csv(OUT/'independent_WI6_predictions.csv', index=False)
context_losses = pd.DataFrame(losses)
context_losses.to_csv(OUT/'independent_primary_losses.csv', index=False)
colony_losses = context_losses.groupby(['model', 'colony', 'species'])[['H2', 'TV']].mean().reset_index()
colony_losses.to_csv(OUT/'independent_primary_colony_means.csv', index=False)
overall = colony_losses.groupby('model')[['H2', 'TV']].mean().reset_index()
overall.to_csv(OUT/'independent_primary_overall_means.csv', index=False)
species_losses = colony_losses.groupby(['model', 'species'])[['H2', 'TV']].mean().reset_index()
species_losses.to_csv(OUT/'independent_primary_species_means.csv', index=False)

receipt = {
    'review_type': 'independent_source_reconstruction_of_frozen_primary_protocol',
    'protocol_commit': '0e9e45c0e23088cf298ab9b3046ce1706d1953fa',
    'retrospective_reused_matrix': True,
    'new_independent_confirmation': False,
    'main_implementation_imported_or_read': False,
    'input_sha256': hashes,
    'protocol_sha256': hashlib.sha256((SPEC/'PROTOCOL.md').read_bytes()).hexdigest(),
    'config_sha256': hashlib.sha256((SPEC/'config.json').read_bytes()).hexdigest(),
    'full_category_universe': len(categories),
    'all_EP': len(ep),
    'common_window_EP': len(common_ep),
    'common_positive_EP': int(common_ep.eligible_positive.sum()),
    'eligible_contexts': len(context_rows),
    'target_contexts': 8,
    'model_context_scores': len(losses),
    'WI_round6_positive_EP': len([x for x in memberships if x['colony']=='WI' and x['round']==6 and x['included']]),
    'no_current_future_training': True,
    'all_donors_shared_earlier_rounds': True,
    'smoothing_after_centroid': True,
    'species_and_colony_inference_limit': 'four colonies, two species-pairs; colony, geography and species not causally separated',
    'pending': 'Compare independently reconstructed values to main implementation outputs once available.'
}
(OUT/'independent_review_receipt.json').write_text(json.dumps(receipt, indent=2)+'\n')
print(json.dumps({k:receipt[k] for k in ['full_category_universe','all_EP','common_window_EP','common_positive_EP','eligible_contexts','target_contexts','model_context_scores','WI_round6_positive_EP']}))
print('WI6 losses', context_losses.loc[context_losses.colony.eq('WI') & context_losses.test_round.eq(6), ['model','H2','TV']].to_dict('records'))
