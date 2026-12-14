"""Independent source-only reconstruction of the frozen DSEL5 PRIMARY setting.

No main implementation is imported or read. No sensitivity is reimplemented.
This executes only after the root supplied the immutable pre-score commit.
"""
from pathlib import Path
import hashlib
import json
import platform
import unicodedata
import numpy as np
import pandas as pd

ROOT = Path('/workspace/scratch/01c8ab6ba3f4')
OUT = ROOT/'dsel5_review'
SPEC = ROOT/'repo_stage/prospective/diet_selection_transfer/andriollo_dsel5'
COMMIT = '4a6de53f85f5d2f16568b05a0e74e71de1185491'
PROTOCOL_SHA = '6dba29a9f71f643efb7a6865bbb00c70a876082274dbec22732b37ce4f34cf4e'
CONFIG_SHA = '60e8b4ec812b5e15a25562f496816667cdef1f90ab136c2e759e91463d3b659a'
OUT.mkdir(exist_ok=True)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

assert sha(SPEC/'PROTOCOL.md') == PROTOCOL_SHA
assert sha(SPEC/'config.json') == CONFIG_SHA
config = json.loads((SPEC/'config.json').read_text())
assert config['independent_review']['specimen']['Sample_name'] == 'TA31-03'
assert config['models'] == ['MATCHED','SWAPPED','POOL','U']
assert config['primary']['epsilon'] == 0.02
assert config['primary']['exclude_taxon_labels'] == []
assert not config['target_diet_used_for_training_or_tuning']

paths = {
    'guano_MT_comm_matrix.csv': ROOT/'paired_guano/admission/extracted/guano_MT_comm_matrix.csv',
    'community_matrix_metadata.csv': ROOT/'paired_guano/admission/extracted/community_matrix_metadata.csv',
    'taxonomy_crosswalk.tsv': ROOT/'paired_guano/admission/taxonomy_crosswalk.tsv',
    'Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv': ROOT/'dsel5_source_search/andriollo2021/Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv',
}
input_hashes = {name:sha(path) for name,path in paths.items()}
assert input_hashes == config['input_sha256']
assert hashlib.md5(paths['Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv'].read_bytes()).hexdigest() == config['target']['input_provider_md5']

def text(value):
    if pd.isna(value):
        return ''
    return unicodedata.normalize('NFC', str(value).strip())

UNKNOWN = {x.casefold() for x in config['taxonomy']['unknown_rank_values_case_insensitive']}

def rank(value):
    value = text(value)
    return 'UNASSIGNED' if value.casefold() in UNKNOWN else value

def family_key(row):
    fam = rank(row['Family'])
    return fam if fam != 'UNASSIGNED' else 'UNASSIGNED|'+rank(row['Class'])+'|'+rank(row['Order'])

matrix = pd.read_csv(paths['guano_MT_comm_matrix.csv'], index_col=0)
matrix.index = matrix.index.map(text)
matrix.columns = matrix.columns.map(text)
assert matrix.index.is_unique and matrix.columns.is_unique
assert set(np.unique(matrix.to_numpy())).issubset({0,1})
metadata = pd.read_csv(paths['community_matrix_metadata.csv'])
for column in ['Sample_ID','Type','Colony','Guano_Type']:
    metadata[column] = metadata[column].map(text)
assert metadata.Sample_ID.is_unique
metadata = metadata.set_index('Sample_ID')
assert set(matrix.index) == set(metadata.index)
taxonomy = pd.read_csv(paths['taxonomy_crosswalk.tsv'], sep='\t')
for column in ['Species_Name','Class','Order','Family']:
    taxonomy[column] = taxonomy[column].map(text)
assert taxonomy.Species_Name.is_unique and len(taxonomy) == 3623
assert set(taxonomy.Species_Name) == set(matrix.columns)
taxonomy['category'] = taxonomy.apply(family_key, axis=1)
source_map = taxonomy.set_index('Species_Name').category.to_dict()

swiss = pd.read_csv(paths['Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv'], sep=';')
for column in ['Sample_name','Dataset','Colony','Bat_species','Date','Season','ID_MOTU','Class','Order','Family','Diet']:
    swiss[column] = swiss[column].map(text)
swiss['Size'] = pd.to_numeric(swiss['Size'], errors='raise')
sample_fields = ['Dataset','Colony','Bat_species','Date','Season']
assert swiss.groupby('Sample_name')[sample_fields].nunique(dropna=False).le(1).all().all()
sample_meta = swiss[['Sample_name']+sample_fields].drop_duplicates().set_index('Sample_name').sort_index()
assert len(sample_meta) == 284
allowed_dictionary_rows = swiss.loc[swiss.Dataset.ne('Blank') & swiss.Diet.eq('Yes') & swiss.Size.gt(0)].copy()
assert allowed_dictionary_rows.groupby('ID_MOTU')[['Class','Order','Family']].nunique(dropna=False).le(1).all().all()
swiss_taxonomy = allowed_dictionary_rows[['ID_MOTU','Class','Order','Family']].drop_duplicates().copy()
swiss_taxonomy['category'] = swiss_taxonomy.apply(family_key, axis=1)
target_map = swiss_taxonomy.set_index('ID_MOTU').category.to_dict()
categories = sorted(set(source_map.values()) | set(target_map.values()))
category_index = {name:i for i,name in enumerate(categories)}
K = len(categories)
assert K >= len(set(source_map.values()))

COLONIES = ['BE','FL','NP','WI']
ROUNDS = [3,4,5,6,7]
SPECIES = {'BE':'Plecotus austriacus','FL':'Plecotus austriacus',
           'NP':'Plecotus auritus','WI':'Plecotus auritus'}
MODELS = ['MATCHED','SWAPPED','POOL','U']
EPSILON = 0.02
assert config['source']['colonies'] == COLONIES and config['source']['rounds'] == ROUNDS
assert config['source']['species'] == SPECIES

all_ep = metadata.loc[metadata.Type.eq('Guano') & metadata.Guano_Type.eq('EP') & metadata.Colony.isin(COLONIES)].copy()
all_ep['taxon_detections'] = matrix.loc[all_ep.index].sum(axis=1)
all_ep['in_declared_window'] = all_ep.Sampling_round.isin(ROUNDS)
all_ep['positive'] = all_ep.taxon_detections.gt(0)
all_ep['included'] = all_ep.in_declared_window & all_ep.positive
all_ep['exclusion_reason'] = np.where(~all_ep.in_declared_window,'outside_rounds_3_7',np.where(~all_ep.positive,'empty_profile',''))
source_ids = sorted(all_ep.index[all_ep.included])
assert len(source_ids) == 185
source_matrix = matrix.loc[source_ids].to_numpy(dtype=float)
source_counts = np.zeros((len(source_ids),K), dtype=float)
for j,label in enumerate(matrix.columns):
    source_counts[:,category_index[source_map[label]]] += source_matrix[:,j]
source_count_table = pd.DataFrame(source_counts,index=source_ids,columns=categories)
source_profiles = {}
source_memberships = []
source_context_support = []
source_profile_rows = []
for colony in COLONIES:
    for round_id in ROUNDS:
        ids = sorted(all_ep.index[all_ep.included & all_ep.Colony.eq(colony) & all_ep.Sampling_round.eq(round_id)])
        assert len(ids) >= 5
        mean_raw = source_count_table.loc[ids].to_numpy().mean(axis=0)
        profile = mean_raw / mean_raw.sum()
        source_profiles[(colony,round_id)] = profile
        source_context_support.append({'colony':colony,'species':SPECIES[colony],'round':round_id,
                                       'n_EP':len(ids),'sample_ids':';'.join(ids)})
        for label,mean,prob in zip(categories,mean_raw,profile):
            source_profile_rows.append({'colony':colony,'species':SPECIES[colony],'round':round_id,
                                        'category':label,'mean_category_count':float(mean),'d':float(prob)})
for sample,row in all_ep.sort_index().iterrows():
    source_memberships.append({'sample_id':sample,'colony':row.Colony,'species':SPECIES[row.Colony],
                               'round':int(row.Sampling_round),'included':bool(row.included),
                               'taxon_detections':int(row.taxon_detections),'exclusion_reason':row.exclusion_reason})
pd.DataFrame(source_memberships).to_csv(OUT/'independent_source_membership.csv',index=False)
pd.DataFrame(source_context_support).to_csv(OUT/'independent_source_context_support.csv',index=False)
pd.DataFrame(source_profile_rows).to_csv(OUT/'independent_source_profiles.csv.gz',index=False)

# Construct source-only centroids BEFORE target dietary compositions.
v = {c:np.mean([np.sqrt(source_profiles[(c,r)]) for r in ROUNDS],axis=0) for c in COLONIES}
centroid_rows = []
for c in COLONIES:
    for key,val in zip(categories,v[c]):
        centroid_rows.append({'colony':c,'species':SPECIES[c],'category':key,'mean_sqrt':float(val)})
pd.DataFrame(centroid_rows).to_csv(OUT/'independent_source_colony_centroids.csv',index=False)
predictions = {}
prediction_rows = []
donor_rows = []
for species in sorted(set(SPECIES.values())):
    donors = {'MATCHED':[c for c in COLONIES if SPECIES[c]==species],
              'SWAPPED':[c for c in COLONIES if SPECIES[c]!=species],
              'POOL':COLONIES,'U':[]}
    for model in MODELS:
        if model == 'U':
            p = np.repeat(1.0/K,K)
        else:
            mean_sqrt = np.mean([v[c] for c in donors[model]],axis=0)
            unclosed = mean_sqrt**2
            unsmoothed = unclosed/unclosed.sum()
            p = (1.0-EPSILON)*unsmoothed+EPSILON/K
        assert np.isclose(p.sum(),1.0) and np.all(p>0)
        predictions[(species,model)] = p
        donor_rows.append({'target_species':species,'model':model,'donor_colonies':';'.join(donors[model]),
                           'source_rounds':';'.join(map(str,ROUNDS)) if donors[model] else '',
                           'colony_weight':1.0/len(donors[model]) if donors[model] else None,
                           'round_weight':1.0/len(ROUNDS) if donors[model] else None,
                           'target_diet_used':False})
        for key,prob in zip(categories,p):
            prediction_rows.append({'target_species':species,'model':model,'category':key,'p':float(prob)})
pd.DataFrame(donor_rows).to_csv(OUT/'independent_primary_donors.csv',index=False)
pd.DataFrame(prediction_rows).to_csv(OUT/'independent_primary_predictions.csv.gz',index=False)

species_map = {'auritus':'Plecotus auritus','austriacus':'Plecotus austriacus'}
candidate = sample_meta.loc[sample_meta.Dataset.eq('PooledStool') & sample_meta.Bat_species.isin(species_map)].copy()
assert len(candidate)==75
candidate['species'] = candidate.Bat_species.map(species_map)
assert not candidate.reset_index().duplicated(['Colony','Date']).any()
for row in candidate.to_dict('records'):
    assert config['target']['season_by_date'][row['Date']] == row['Season']
eligible_rows = swiss.loc[swiss.Sample_name.isin(candidate.index) & swiss.Dataset.eq('PooledStool')
                          & swiss.Diet.eq('Yes') & swiss.Size.gt(0)]
unique_sample_labels = eligible_rows[['Sample_name','ID_MOTU']].drop_duplicates()
target_sample_ids = sorted(candidate.index)
target_index = {sample:i for i,sample in enumerate(target_sample_ids)}
target_counts = np.zeros((len(target_sample_ids),K),dtype=float)
for sample,label in unique_sample_labels.itertuples(index=False,name=None):
    target_counts[target_index[sample],category_index[target_map[label]]] += 1.0
assert np.all(target_counts.sum(axis=1)>0)
target_profiles = target_counts/target_counts.sum(axis=1,keepdims=True)
candidate = candidate.loc[target_sample_ids]
target_context_support=[]
target_profile_rows=[]
target_membership=[]
colony_count_by_species = candidate.groupby('species').Colony.nunique().to_dict()
date_count_by_colony = candidate.groupby('Colony').Date.nunique().to_dict()
assert colony_count_by_species == {'Plecotus auritus':5,'Plecotus austriacus':2}
assert date_count_by_colony['Sappey']==9 and set(date_count_by_colony.values())=={9,11}
target_weights={}
for sample,row in candidate.iterrows():
    i=target_index[sample]
    weight=1.0/(2*colony_count_by_species[row.species]*date_count_by_colony[row.Colony])
    target_weights[sample]=weight
    target_context_support.append({'sample_id':sample,'colony':row.Colony,'species':row.species,
                                   'date':row.Date,'season':row.Season,
                                   'distinct_taxon_labels':int(target_counts[i].sum()),
                                   'n_colonies_in_species':colony_count_by_species[row.species],
                                   'n_dates_in_colony':date_count_by_colony[row.Colony],
                                   'primary_target_weight':weight})
    for key,n,prob in zip(categories,target_counts[i],target_profiles[i]):
        target_profile_rows.append({'sample_id':sample,'colony':row.Colony,'species':row.species,
                                    'date':row.Date,'category':key,'distinct_label_count':int(n),'d':float(prob)})
for sample,row in sample_meta.iterrows():
    inc=sample in target_index
    reason='' if inc else ('excluded_dataset' if row.Dataset!='PooledStool' else 'species_not_shared')
    target_membership.append({'sample_id':sample,'dataset':row.Dataset,'colony':row.Colony,
                              'source_species':row.Bat_species,'species':species_map.get(row.Bat_species,''),
                              'date':row.Date,'season':row.Season,'included':inc,'exclusion_reason':reason})
pd.DataFrame(target_membership).to_csv(OUT/'independent_target_membership.csv',index=False)
weights=pd.DataFrame(target_context_support)
weights.to_csv(OUT/'independent_primary_target_weights.csv',index=False)
pd.DataFrame(target_profile_rows).to_csv(OUT/'independent_target_profiles.csv.gz',index=False)
assert np.isclose(weights.primary_target_weight.sum(),1.0)
assert np.allclose(weights.groupby('species').primary_target_weight.sum().to_numpy(),[0.5,0.5])
assert weights.groupby('species').size().to_dict() == config['target']['expected_primary_species_counts']

dictionary_rows=[]
source_positive_categories=set(categories[i] for i in np.flatnonzero(source_counts.sum(axis=0)>0))
target_positive_categories=set(categories[i] for i in np.flatnonzero(target_counts.sum(axis=0)>0))
for key in categories:
    dictionary_rows.append({'category':key,'in_Hartke_dictionary':key in set(source_map.values()),
                            'in_Andriollo_dictionary':key in set(target_map.values()),
                            'detected_in_source_training':key in source_positive_categories,
                            'detected_in_primary_target':key in target_positive_categories})
pd.DataFrame(dictionary_rows).to_csv(OUT/'independent_category_dictionary.csv',index=False)

loss_rows=[]
first_sample_vectors=[]
for sample,row in candidate.iterrows():
    y=target_profiles[target_index[sample]]
    for model in MODELS:
        p=predictions[(row.species,model)]
        loss_rows.append({'sample_id':sample,'colony':row.Colony,'species':row.species,'date':row.Date,
                          'model':model,'H2':float(1.0-np.sqrt(y*p).sum()),
                          'TV':float(np.abs(y-p).sum()/2.0),'primary_target_weight':target_weights[sample]})
        if sample=='TA31-03':
            for key,observed,predicted in zip(categories,y,p):
                first_sample_vectors.append({'sample_id':sample,'category':key,'model':model,
                                             'observed':float(observed),'predicted':float(predicted)})
losses=pd.DataFrame(loss_rows)
assert len(losses)==300
losses.to_csv(OUT/'independent_primary_scores.csv',index=False)
pd.DataFrame(first_sample_vectors).to_csv(OUT/'independent_TA31_03_vectors.csv',index=False)
colony_scores=losses.groupby(['species','colony','model'])[['H2','TV']].mean().reset_index()
species_scores=colony_scores.groupby(['species','model'])[['H2','TV']].mean().reset_index()
overall=species_scores.groupby('model')[['H2','TV']].mean().reset_index()
equal_colony=colony_scores.groupby('model')[['H2','TV']].mean().reset_index()
colony_scores.to_csv(OUT/'independent_primary_colony_scores.csv',index=False)
species_scores.to_csv(OUT/'independent_primary_species_scores.csv',index=False)
overall.to_csv(OUT/'independent_primary_overall_scores.csv',index=False)
equal_colony.to_csv(OUT/'independent_primary_equal_colony_scores.csv',index=False)
for model in MODELS:
    a=losses.loc[losses.model.eq(model)]
    for metric in ['H2','TV']:
        weighted=float((a[metric]*a.primary_target_weight).sum())
        assert abs(weighted-float(overall.set_index('model').loc[model,metric]))<1e-12

receipt={
    'status':'INDEPENDENT_PRIMARY_RECONSTRUCTION_COMPLETE_AWAITING_MAIN_COMPARISON',
    'protocol_commit':COMMIT,'protocol_sha256':PROTOCOL_SHA,'config_sha256':CONFIG_SHA,
    'input_sha256':input_hashes,'independent_code_sha256':sha(Path(__file__)),
    'main_implementation_read_or_imported':False,'main_outputs_read_before_reconstruction':False,
    'scope':'Primary setting only. No sensitivity reimplementation and no additional model or scientific endpoint.',
    'retrospective_external_study_transfer':True,'chronological_forecast':False,
    'target_diet_used_for_training':False,'taxonomy_output_space_known':True,
    'family_categories':K,'Hartke_dictionary_categories':len(set(source_map.values())),
    'Andriollo_dictionary_categories':len(set(target_map.values())),
    'source_EP_retained':len(source_ids),'source_contexts':len(source_context_support),
    'target_retained_pools':len(target_sample_ids),'target_colonies':7,'target_species':2,
    'primary_model_losses':len(losses),'vector_check_sample':'TA31-03',
    'vector_check_values':len(first_sample_vectors),'target_weight_total':float(weights.primary_target_weight.sum()),
    'target_weight_by_species':weights.groupby('species').primary_target_weight.sum().to_dict(),
    'source_round_weight':0.2,'MATCHED_SWAPPED_source_colony_weight':0.5,'POOL_source_colony_weight':0.25,
    'source_centroid_vectors_normalized_before_colony_average':False,
    'smoothing_applications':1,'target_smoothed':False,
    'sensitivities_independently_reimplemented':False,
    'runtime':{'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__},
    'output_sha256':{p.name:sha(p) for p in sorted(OUT.glob('independent_*.csv*'))},
}
(OUT/'independent_primary_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps({k:receipt[k] for k in ['status','family_categories','Hartke_dictionary_categories','Andriollo_dictionary_categories','source_EP_retained','source_contexts','target_retained_pools','primary_model_losses','target_weight_by_species']},indent=2))
