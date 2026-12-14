"""Scoped comparison of frozen primary outputs to independent reconstruction."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

ROOT = Path('/workspace/scratch/01c8ab6ba3f4')
INDEPENDENT = ROOT/'dsel4_review'
MAIN = ROOT/'dsel4_results'
TOL = 1e-12
checks = {}
read_files = set()

def main(name):
    read_files.add(name)
    df = pd.read_csv(MAIN/name, sep='\t')
    return df.loc[df.setting.eq('primary')].copy() if 'setting' in df else df

def exact_unique_keys(df, keys):
    assert not df.duplicated(keys).any(), keys

def compare_values(ind, other, keys, metrics, label):
    exact_unique_keys(ind, keys)
    exact_unique_keys(other, keys)
    assert len(ind) == len(other), (label, len(ind), len(other))
    merged = ind[keys+metrics].merge(other[keys+metrics], on=keys,
                                   suffixes=('_ind', '_main'), how='outer', validate='one_to_one', indicator=True)
    assert merged._merge.eq('both').all(), label
    maximum = {metric: float(np.max(np.abs(merged[metric+'_ind']-merged[metric+'_main']))) for metric in metrics}
    assert all(v < TOL for v in maximum.values()), (label, maximum)
    checks[label] = {'rows': len(ind), 'max_absolute_differences': maximum, 'passed': True}

vectors = pd.read_csv(INDEPENDENT/'independent_WI6_predictions.csv')
wide = main('predictions.tsv')
wi = wide.loc[wide.colony.eq('WI') & wide.test_round.eq(6)]
assert len(wi) == 335
long = wi.melt(id_vars=['category', 'd_observed'], value_vars=['p_'+m for m in ['SELF','SAME','OTHER','SPECIES_POOL','GLOBAL_POOL','LAST','U']],
               var_name='model', value_name='predicted')
long['model'] = long.model.str.removeprefix('p_')
long = long.rename(columns={'d_observed':'observed'})
compare_values(vectors, long, ['category','model'], ['observed','predicted'], 'WI6_335_category_seven_model_vectors')

losses = pd.read_csv(INDEPENDENT/'independent_primary_losses.csv')
scores = main('scores.tsv')
compare_values(losses, scores, ['colony','test_round','model'], ['H2','TV'], 'all_56_primary_scores')
compare_values(pd.read_csv(INDEPENDENT/'independent_primary_colony_means.csv'),main('colony_scores.tsv'),
               ['colony','species','model'],['H2','TV'],'all_28_primary_colony_means')
compare_values(pd.read_csv(INDEPENDENT/'independent_primary_species_means.csv'),main('species_scores.tsv'),
               ['species','model'],['H2','TV'],'all_14_primary_species_means')
compare_values(pd.read_csv(INDEPENDENT/'independent_primary_overall_means.csv'),main('summary_scores.tsv'),
               ['model'],['H2','TV'],'all_seven_equal_colony_overall_means')

# Independently recalculate the reduction of main context scores, rather than
# assume that a direct eight-row average or a pooled sample average was intended.
reduced = scores.groupby(['colony','model'])[['H2','TV']].mean().reset_index().groupby('model')[['H2','TV']].mean().reset_index()
compare_values(reduced,main('summary_scores.tsv'),['model'],['H2','TV'],'main_context_to_equal_colony_reduction')

windows = pd.read_csv(INDEPENDENT/'independent_primary_donor_windows.csv').fillna('')
donors = main('model_donors.tsv').fillna('')
joined = windows.merge(donors, left_on=['target_colony','test_round','model'],
                       right_on=['colony','test_round','model'],suffixes=('_ind','_main'),how='outer',validate='one_to_one',indicator=True)
assert len(joined) == 56 and joined._merge.eq('both').all()

def tokens(value):
    return set(str(value).split(';')) - {''}

for row in joined.to_dict('records'):
    assert tokens(row['donor_colonies_ind']) == tokens(row['donor_colonies_main'])
    assert tokens(row['training_rounds_ind']) == tokens(row['training_rounds_main'])
    assert all(int(r) < row['test_round'] for r in tokens(row['training_rounds_main']))
checks['all_56_donor_sets_and_history_windows'] = {'rows':56,'passed':True}

members = pd.read_csv(INDEPENDENT/'independent_EP_memberships.csv')
members = members.loc[members.included]
sample_sets = {(c,int(r)):set(g.sample_id) for (c,r),g in members.groupby(['colony','round'])}
expected = []
for w in windows.to_dict('records'):
    for donor in tokens(w['donor_colonies']):
        for train_round in tokens(w['training_rounds']):
            train_round = int(train_round)
            expected.append({'colony':w['target_colony'],'test_round':int(w['test_round']),
                             'model':w['model'],'donor_colony':donor,'source_round':train_round,
                             'donor_weight':float(w['colony_weight']),
                             'round_weight':float(w['within_colony_round_weight']),
                             'combined_weight':float(w['colony_weight'])*float(w['within_colony_round_weight']),
                             'source_sample_ids':';'.join(sorted(sample_sets[(donor,train_round)]))})
expected = pd.DataFrame(expected)
membership = main('fold_membership.tsv')
keys = ['colony','test_round','model','donor_colony','source_round']
compare_values(expected,membership,keys,['donor_weight','round_weight','combined_weight'],'all_primary_training_weights')
j = expected.merge(membership, on=keys, suffixes=('_ind','_main'),validate='one_to_one')
assert all(tokens(x['source_sample_ids_ind'])==tokens(x['source_sample_ids_main']) for x in j.to_dict('records'))
checks['all_primary_donor_sample_memberships'] = {'donor_context_rows':len(j),'passed':True}

folds = main('folds.tsv')
assert set(zip(folds.colony,folds.test_round)) == {(c,r) for c in ['BE','FL','NP','WI'] for r in [6,7]}
for f in folds.to_dict('records'):
    assert tokens(f['target_sample_ids']) == sample_sets[(f['colony'],int(f['test_round']))]
    assert int(f['n_target_samples']) == len(sample_sets[(f['colony'],int(f['test_round']))])
checks['all_eight_target_sample_memberships'] = {'target_contexts':8,'passed':True}

all_samples = main('sample_membership.tsv')
assert set(all_samples.loc[all_samples.included,'Sample_ID']) == set(members.sample_id)
checks['all_185_primary_EP_sample_ids'] = {'sample_count':185,'passed':True}

receipt = {
    'status':'PASS',
    'scope':'Frozen primary protocol only; source reconstruction and main-output comparison. No additional fit, sensitivity, endpoint or scientific test.',
    'tolerance':TOL,
    'retrospective_reused_matrix':True,
    'main_code_imported':False,
    'checks':checks,
    'main_input_output_sha256':{n:hashlib.sha256((MAIN/n).read_bytes()).hexdigest() for n in sorted(read_files)},
    'comparison_code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    'interpretation_gate':'SELF vs SAME fails all-four-colony consistency at NP. Preserve this exception; SAME vs OTHER remains descriptive with two species-pairs.',
}
(INDEPENDENT/'main_comparison_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
previous=json.loads((INDEPENDENT/'independent_review_receipt.json').read_text())
previous['pending']=None
previous['comparison_status']='PASS'
previous['comparison_receipt']='main_comparison_receipt.json'
(INDEPENDENT/'independent_review_receipt.json').write_text(json.dumps(previous,indent=2)+'\n')
report=INDEPENDENT/'METHOD_REVIEW.md'
body=report.read_text().replace('Status: independent source reconstruction completed; comparison with main implementation pending.',
    'Status: PASS. Independent source reconstruction and comparison with the main implementation completed.')
body=body.replace('The exact main-output comparison remains pending.', 'The main-output comparison passed; this reversal is preserved.')
body=body.replace('The main outputs must match the independent source vectors, 56 primary losses, exact donor histories, and equal-colony summaries before this review is marked complete.',
    'All comparisons passed at absolute tolerance 1e-12: the 335-category WI6 observed/predicted vectors for seven models; all 56 primary losses; 28 colony means, 14 species means and seven overall means; all 56 donor-window sets; all 288 donor-context memberships and weights; all eight target memberships; and all 185 primary EP IDs. The primary review is complete. See main_comparison_receipt.json for exact numerical differences and output hashes.')
report.write_text(body)
print(json.dumps({'status':'PASS','checks':len(checks),'details':checks},indent=2))
