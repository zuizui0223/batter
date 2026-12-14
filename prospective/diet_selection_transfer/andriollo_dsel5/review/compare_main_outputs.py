"""Compare the independently reconstructed frozen DSEL5 primary setting only."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd

ROOT=Path('/workspace/scratch/01c8ab6ba3f4')
REVIEW=ROOT/'dsel5_review'
MAIN=ROOT/'dsel5_results'
TOL=1e-12
checks={}
read_files=set()
cache={}

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main(name):
    if name not in cache:
        read_files.add(name)
        frame=pd.read_csv(MAIN/name,sep='\t')
        cache[name]=frame.loc[frame.setting.eq('primary')].copy() if 'setting' in frame else frame
    return cache[name].copy()

def ind(name):
    return pd.read_csv(REVIEW/name)

def compare(a,b,keys,metrics,label):
    assert not a.duplicated(keys).any() and not b.duplicated(keys).any(),label
    joined=a[keys+metrics].merge(b[keys+metrics],on=keys,how='outer',suffixes=('_ind','_main'),validate='one_to_one',indicator=True)
    assert len(a)==len(b) and joined._merge.eq('both').all(),label
    difference={m:float(np.max(np.abs(joined[m+'_ind'].to_numpy()-joined[m+'_main'].to_numpy()))) for m in metrics}
    assert all(x<TOL for x in difference.values()),(label,difference)
    checks[label]={'rows':len(a),'max_absolute_differences':difference,'passed':True}

def tokens(x):
    if pd.isna(x):
        return set()
    return set(str(x).split(';'))-{''}

original=json.loads((REVIEW/'independent_primary_receipt.json').read_text())
assert original['main_implementation_read_or_imported'] is False
assert original['main_outputs_read_before_reconstruction'] is False
assert sha(REVIEW/'independent_primary_review.py')==original['independent_code_sha256']
assert sha(MAIN/'PROTOCOL_executed.md')==original['protocol_sha256']
assert json.loads((MAIN/'config_executed.json').read_text())==json.loads((ROOT/'repo_stage/prospective/diet_selection_transfer/andriollo_dsel5/config.json').read_text())
read_files.update(['PROTOCOL_executed.md','config_executed.json','result.json','source_receipt.json'])
main_result=json.loads((MAIN/'result.json').read_text())
source_receipt=json.loads((MAIN/'source_receipt.json').read_text())
assert main_result['protocol_commit']==source_receipt['protocol_commit']==original['protocol_commit']
assert source_receipt['protocol_sha256']==original['protocol_sha256']
assert source_receipt['config_sha256']==original['config_sha256']
checks['frozen_protocol_config_and_review_code_identity']={'passed':True}

a=ind('independent_category_dictionary.csv').set_index('category').sort_index()
b=main('category_dictionary.tsv').set_index('category').sort_index()
assert list(a.index)==list(b.index) and len(a)==352
assert np.array_equal(a.in_Hartke_dictionary.to_numpy(),b.n_hartke_dictionary_labels.gt(0).to_numpy())
assert np.array_equal(a.in_Andriollo_dictionary.to_numpy(),b.n_andriollo_dictionary_labels.gt(0).to_numpy())
assert np.array_equal(a.detected_in_source_training.to_numpy(),b.source_training_label_detections.gt(0).to_numpy())
assert np.array_equal(a.detected_in_primary_target.to_numpy(),b.target_label_detections.gt(0).to_numpy())
checks['352_category_keys_dictionary_and_observed_support']={'categories':352,'passed':True}

compare(ind('independent_source_profiles.csv.gz').rename(columns={'mean_category_count':'preclosure_value'}),
        main('source_profiles.tsv.gz'),['colony','species','round','category'],['d','preclosure_value'],
        'all_20_source_context_profiles')
compare(ind('independent_source_colony_centroids.csv').rename(columns={'mean_sqrt':'mean_sqrt_diet'}),
        main('source_colony_centroids.tsv'),['colony','species','category'],['mean_sqrt_diet'],
        'all_four_source_colony_sqrt_centroids')
compare(ind('independent_primary_predictions.csv.gz').rename(columns={'p':'predicted'}),
        main('predictions.tsv'),['target_species','model','category'],['predicted'],
        'all_eight_species_model_prediction_vectors')
compare(ind('independent_target_profiles.csv.gz').rename(columns={'distinct_label_count':'preclosure_value'}),
        main('target_profiles.tsv.gz'),['colony','species','date','category'],['d','preclosure_value'],
        'all_75_target_compositions_and_label_counts')

# The metadata-selected full single-specimen check is explicit in addition to
# the exhaustive profile comparisons, to preserve the frozen review obligation.
observed=main('target_profiles.tsv.gz')
observed=observed.loc[observed.colony.eq('Collex') & observed.date.eq('A'),['category','d']].rename(columns={'d':'observed'})
pred=main('predictions.tsv')
pred=pred.loc[pred.target_species.eq('Plecotus austriacus'),['model','category','predicted']]
specimen=pred.merge(observed,on='category',validate='many_to_one')
compare(ind('independent_TA31_03_vectors.csv'),specimen,['model','category'],['observed','predicted'],
        'TA31_03_all_four_full_vectors')

expected_source=ind('independent_source_membership.csv')
actual_source=main('source_sample_membership.tsv')
assert set(expected_source.loc[expected_source.included,'sample_id'])==set(actual_source.loc[actual_source.included,'sample_id'])
joined=expected_source.merge(actual_source,on=['sample_id','colony','species','round'],suffixes=('_ind','_main'),how='left',validate='one_to_one',indicator=True)
assert len(joined)==len(expected_source) and joined._merge.eq('both').all()
assert np.array_equal(joined.included_ind.to_numpy(),joined.included_main.to_numpy())
assert np.array_equal(joined.taxon_detections.to_numpy(),joined.retained_label_detections.to_numpy())
checks['all_185_source_EP_IDs_and_source_EP_eligibility']={'included_EP':185,'EP_records_checked':len(joined),'passed':True}

expected_target=ind('independent_target_membership.csv')
actual_target=main('target_sample_membership.tsv').rename(columns={'source_bat_species':'source_species'})
keys=['sample_id','dataset','colony','source_species','date','season']
joined=expected_target.merge(actual_target,on=keys,suffixes=('_ind','_main'),how='outer',validate='one_to_one',indicator=True)
assert len(joined)==284 and joined._merge.eq('both').all()
assert np.array_equal(joined.included_ind.to_numpy(),joined.included_main.to_numpy())
assert int(joined.included_ind.sum())==75
checks['all_284_target_sample_metadata_and_75_primary_memberships']={'source_samples':284,'included_primary_pools':75,'passed':True}

expected_context=ind('independent_source_context_support.csv')
actual_context=main('source_context_support.tsv')
actual_context=actual_context.loc[actual_context.eligible].copy()
joined=expected_context.merge(actual_context,on=['colony','species','round'],suffixes=('_ind','_main'),how='outer',validate='one_to_one',indicator=True)
assert len(joined)==20 and joined._merge.eq('both').all()
for row in joined.to_dict('records'):
    assert tokens(row['sample_ids_ind'])==tokens(row['sample_ids_main'])
    assert row['n_EP']==row['n_positive_EP']
checks['all_20_source_context_sample_lists']={'contexts':20,'passed':True}

expected_donors=ind('independent_primary_donors.csv')
actual_donors=main('model_donors.tsv')
joined=expected_donors.merge(actual_donors,on=['target_species','model'],suffixes=('_ind','_main'),how='outer',validate='one_to_one',indicator=True)
assert len(joined)==8 and joined._merge.eq('both').all()
for row in joined.to_dict('records'):
    assert tokens(row['donor_colonies_ind'])==tokens(row['donor_colonies_main'])
    assert tokens(row['source_rounds_ind'])==tokens(row['source_rounds_main'])
checks['all_eight_model_donor_sets_and_source_rounds']={'species_model_combinations':8,'passed':True}
source_samples={(row.colony,int(row['round'])):tokens(row.sample_ids) for _,row in expected_context.iterrows()}
expected_training=[]
for row in expected_donors.to_dict('records'):
    for donor in tokens(row['donor_colonies']):
        for round_code in tokens(row['source_rounds']):
            round_id=int(round_code)
            expected_training.append({'target_species':row['target_species'],'model':row['model'],
                                      'source_colony':donor,'source_round':round_id,
                                      'colony_weight':row['colony_weight'],'round_weight':row['round_weight'],
                                      'combined_context_weight':row['colony_weight']*row['round_weight'],
                                      'source_sample_ids':';'.join(sorted(source_samples[(donor,round_id)]))})
expected_training=pd.DataFrame(expected_training)
actual_training=main('training_membership.tsv')
keys=['target_species','model','source_colony','source_round']
compare(expected_training,actual_training,keys,['colony_weight','round_weight','combined_context_weight'],
        'all_80_source_donor_context_weights')
joined=expected_training.merge(actual_training,on=keys,suffixes=('_ind','_main'),validate='one_to_one')
assert all(tokens(x['source_sample_ids_ind'])==tokens(x['source_sample_ids_main']) for x in joined.to_dict('records'))
checks['all_80_source_donor_context_sample_memberships']={'rows':80,'passed':True}

weights=ind('independent_primary_target_weights.csv')
actual_weights=main('target_context_support.tsv')
compare(weights.rename(columns={'primary_target_weight':'target_weight','distinct_taxon_labels':'retained_label_detections'}),
        actual_weights,['colony','species','date'],['target_weight','retained_label_detections'],
        'all_75_primary_target_weights_and_label_counts')
joined=weights.merge(actual_weights,on=['colony','species','date'],validate='one_to_one')
assert all(tokens(row['sample_ids'])=={row['sample_id']} and row['n_samples']==1 for row in joined.to_dict('records'))
assert abs(actual_weights.target_weight.sum()-1.0)<TOL
assert np.allclose(actual_weights.groupby('species').target_weight.sum().to_numpy(),[0.5,0.5],rtol=0,atol=TOL)
checks['target_context_sample_IDs_and_equal_species_weight_sums']={'contexts':75,'weight_each_species':0.5,'passed':True}

scores=main('scores.tsv')
compare(ind('independent_primary_scores.csv').rename(columns={'primary_target_weight':'target_weight'}),scores,
        ['colony','species','date','model'],['H2','TV','target_weight'],'all_300_primary_losses_and_weights')
compare(ind('independent_primary_colony_scores.csv'),main('colony_scores.tsv'),['species','colony','model'],
        ['H2','TV'],'all_28_primary_colony_means')
compare(ind('independent_primary_species_scores.csv'),main('species_scores.tsv'),['species','model'],
        ['H2','TV'],'all_eight_primary_species_means')
compare(ind('independent_primary_overall_scores.csv'),main('summary_scores.tsv'),['model'],
        ['H2','TV'],'all_four_species_balanced_overall_means')
compare(ind('independent_primary_equal_colony_scores.csv'),main('summary_equal_colony_descriptive.tsv'),['model'],
        ['H2','TV'],'all_four_descriptive_equal_colony_means')
reduction=scores.groupby(['model','species','colony'])[['H2','TV']].mean().reset_index().groupby(['model','species'])[['H2','TV']].mean().reset_index().groupby('model')[['H2','TV']].mean().reset_index()
compare(reduction,main('summary_scores.tsv'),['model'],['H2','TV'],'main_score_dates_colonies_species_reduction')

# Verify the two frozen primary contrasts and their fixed consistency gates.
o=ind('independent_primary_overall_scores.csv').set_index('model')
s=ind('independent_primary_species_scores.csv').pivot(index='species',columns='model',values='H2')
c=ind('independent_primary_colony_scores.csv').pivot(index='colony',columns='model',values='H2')
gate_rows=[]
for comparator in ['POOL','SWAPPED']:
    gain=float(o.loc[comparator,'H2']-o.loc['MATCHED','H2'])
    species_wins=int((s[comparator]>s.MATCHED).sum())
    colony_wins=int((c[comparator]>c.MATCHED).sum())
    gate_rows.append({'model':'MATCHED','comparator':comparator,'H2_gain':gain,
                      'H2_error_reduction_percent':100*gain/float(o.loc[comparator,'H2']),
                      'H2_species_wins':species_wins,'H2_colony_wins':colony_wins,
                      'broad_descriptive_gate_passed':gain>0 and species_wins==2 and colony_wins==7})
gates=pd.DataFrame(gate_rows)
compare(gates,main('comparisons.tsv').loc[lambda x:x.model.eq('MATCHED') & x.comparator.isin(['POOL','SWAPPED'])],
        ['model','comparator'],['H2_gain','H2_error_reduction_percent','H2_species_wins','H2_colony_wins'],
        'two_frozen_primary_H2_contrasts')
actual_gates=pd.DataFrame(main_result['primary_descriptive_gates'])
joined=gates.merge(actual_gates,on=['model','comparator'],suffixes=('_ind','_main'),validate='one_to_one')
assert np.array_equal(joined.broad_descriptive_gate_passed_ind.to_numpy(),joined.broad_descriptive_gate_passed_main.to_numpy())
checks['two_frozen_descriptive_consistency_gates']={'gates':gate_rows,'passed':True}

numeric_max=max([v for item in checks.values() for v in item.get('max_absolute_differences',{}).values()] or [0.0])
receipt={
    'status':'PASS','scope':'DSEL5 primary setting only; independent source reconstruction and comparison of dictionary, profiles, predictions, memberships, weights, losses, summaries and two frozen claim gates.',
    'protocol_commit':original['protocol_commit'],'absolute_tolerance':TOL,
    'maximum_absolute_numeric_difference':numeric_max,
    'main_implementation_read_or_imported':False,
    'independent_reconstruction_completed_before_main_outputs_read':True,
    'sensitivities_independently_reimplemented':False,
    'aligned_smaller_extract_benchmark_independently_reimplemented':False,
    'no_additional_setting_or_scientific_endpoint':True,
    'checks':checks,'primary_claim_gates':gate_rows,
    'independent_code_sha256':original['independent_code_sha256'],
    'comparison_code_sha256':sha(Path(__file__)),
    'main_reported_executed_code_sha256':main_result['executed_code_sha256'],
    'main_output_sha256':{n:sha(MAIN/n) for n in sorted(read_files)},
}
(REVIEW/'main_comparison_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
original['status']='PASS_PRIMARY_RECONSTRUCTION_AND_MAIN_COMPARISON'
original['main_comparison_receipt']='main_comparison_receipt.json'
original['independent_scope_excludes_sensitivities_and_aligned_replica_benchmark']=True
(REVIEW/'independent_primary_receipt.json').write_text(json.dumps(original,indent=2)+'\n')
print(json.dumps({'status':'PASS','check_count':len(checks),'maximum_absolute_numeric_difference':numeric_max,
                  'primary_claim_gates':gate_rows,'scope':'primary only; sensitivities not independently reimplemented'},indent=2))
