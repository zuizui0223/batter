#!/usr/bin/env python3
"""Source metadata, taxonomy and sample-support audit only. No predictions/scores."""
from pathlib import Path
from itertools import product
import hashlib
import json
import pandas as pd

BASE = Path(__file__).resolve().parent
OUT = BASE / 'andriollo2021'
SOURCE_NAME = 'Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv'
source = OUT / SOURCE_NAME
record = json.loads((BASE/'zenodo_5076026_record.json').read_text())
filemeta = next(f for f in record['files'] if f['key']==SOURCE_NAME)
raw = source.read_bytes()
assert len(raw)==filemeta['size']==1395778
assert hashlib.md5(raw).hexdigest()==filemeta['checksum'].split(':')[1]=='c0c99c954b3e441a6942a9c067b5edd6'
d = pd.read_csv(source,sep=';',keep_default_na=False)
assert len(d)==5224 and (d.Size>0).all()
assert not d.duplicated().any() and not d.duplicated(['Sample_name','Sequence']).any()
meta_cols=['Sample_name','Dataset','Colony','Bat_species','Date','Season']
assert d.groupby('Sample_name')[meta_cols[1:]].nunique().max().eq(1).all()
meta=d[meta_cols].drop_duplicates().sort_values(['Dataset','Bat_species','Colony','Date','Sample_name'])
assert len(meta)==284 and meta.Sample_name.is_unique
meta['species_canonical']=meta.Bat_species.map({x:'Plecotus '+x for x in ['auritus','austriacus','macrobullaris']}).fillna('CONTROL')
meta['date_ordinal']=meta.Date.map({chr(65+i):i+1 for i in range(11)}).astype('Int64')
meta['source_sample_unit']=meta.Dataset.map({'PooledStool':'community pool, 15-20 pellets; one extract per colony/date',
 'Replica_Colonies_1_4_7':'smaller extract, 1-3 pellets; six extracts from same colony/date bulk',
 'Blank':'negative PCR control'})
meta['is_control']=meta.Dataset.eq('Blank')
meta['has_source_Diet_Yes']=meta.Sample_name.isin(d[d.Diet.eq('Yes')].Sample_name)
meta['same_species_as_hartke']=meta.Bat_species.isin(['auritus','austriacus'])
meta['calendar_year_from_paper']=2015
meta.loc[meta.is_control,'calendar_year_from_paper']=pd.NA
meta.to_csv(OUT/'sample_metadata.tsv',sep='\t',index=False)

taxcols=['ID_MOTU','Family','Order','Class','Diet']
tax=d[taxcols].drop_duplicates().sort_values(['Diet','Class','Order','Family','ID_MOTU'])
tax.to_csv(OUT/'source_taxonomy.tsv',sep='\t',index=False)
diet=d[d.Diet.eq('Yes')].copy()
assert diet.groupby('ID_MOTU')[['Family','Order','Class']].nunique().max().eq(1).all()
diet[taxcols].drop_duplicates().sort_values(['Class','Order','Family','ID_MOTU']).to_csv(OUT/'source_Diet_Yes_taxonomy.tsv',sep='\t',index=False)

# Lossless aggregation of alternative sequences sharing source taxonomy labels.
# Controls and source Diet=No are retained; this is not an analysis filter.
groupcols=['Sample_name','Class','Order','Family','ID_MOTU','Diet']
st=d.groupby(groupcols,dropna=False,sort=True).agg(source_sequence_rows=('Sequence','size'),
 unique_sequences=('Sequence','nunique'),source_read_count=('Size','sum')).reset_index()
st=st.merge(meta, on='Sample_name',validate='many_to_one')
st.to_csv(OUT/'sample_taxon_source_counts.tsv',sep='\t',index=False)

supports=[]
for (dataset,species,colony,date,season),m in meta[~meta.is_control].groupby(['Dataset','Bat_species','Colony','Date','Season']):
    g=d[d.Sample_name.isin(m.Sample_name)]
    y=g[g.Diet.eq('Yes')]
    supports.append(dict(Dataset=dataset,Bat_species=species,Colony=colony,Date=date,Season=season,
        n_source_samples=len(m),n_samples_with_source_Diet_Yes=y.Sample_name.nunique(),
        sample_ids=';'.join(sorted(m.Sample_name)),n_source_sequence_rows=len(g),
        n_source_Diet_Yes_labels=y.ID_MOTU.nunique(),
        minimum_source_Diet_Yes_labels_per_sample=int(y.groupby('Sample_name').ID_MOTU.nunique().min())))
support=pd.DataFrame(supports).sort_values(['Dataset','Bat_species','Colony','Date'])
support.to_csv(OUT/'observed_context_support.tsv',sep='\t',index=False)

expected=[]
for (dataset,species,colony),m in meta[~meta.is_control].groupby(['Dataset','Bat_species','Colony']):
    for date in 'ABCDEFGHIJK':
        ids=m.loc[m.Date.eq(date),'Sample_name']
        expected.append(dict(Dataset=dataset,Bat_species=species,Colony=colony,Date=date,
            n_observed_processed_samples=len(ids),is_missing_processed_context=len(ids)==0,
            observation_status='absent from processed table; not zero diet' if len(ids)==0 else 'observed',
            sample_ids=';'.join(sorted(ids))))
pd.DataFrame(expected).to_csv(OUT/'expected_context_presence.tsv',sep='\t',index=False)

colony_support=meta[~meta.is_control].groupby(['Dataset','Bat_species','Colony']).agg(
 n_samples=('Sample_name','size'),n_dates=('Date','nunique'),date_codes=('Date',lambda x:';'.join(sorted(set(x))))).reset_index()
colony_support.to_csv(OUT/'colony_species_support.tsv',sep='\t',index=False)
matched=meta[meta.Dataset.eq('PooledStool')&meta.same_species_as_hartke]
assert len(matched)==75 and matched.Colony.nunique()==7
matched.to_csv(OUT/'matched_two_species_pool_metadata.tsv',sep='\t',index=False)

dates=meta[~meta.is_control][['Date','date_ordinal','Season']].drop_duplicates().sort_values('Date')
assert dates.Date.is_unique
dates['calendar_year_from_paper']=2015
dates['calendar_day_in_source']='not supplied'
dates['month_in_CSV']='not supplied'
dates.to_csv(OUT/'date_code_metadata.tsv',sep='\t',index=False)

controls=d[d.Dataset.eq('Blank')].copy()
controls.to_csv(OUT/'control_sequence_rows.tsv',sep='\t',index=False)
blank_labels=controls[controls.Diet.eq('Yes')].ID_MOTU.unique()
blank_audit=[]
for label in blank_labels:
    g=diet[diet.ID_MOTU.eq(label)]
    blank_audit.append(dict(ID_MOTU=label,Family=g.Family.iloc[0],Order=g.Order.iloc[0],Class=g.Class.iloc[0],
        blank_samples=';'.join(sorted(g[g.Dataset.eq('Blank')].Sample_name.unique())),
        blank_read_count=int(g.loc[g.Dataset.eq('Blank'),'Size'].sum()),
        pooled_samples_with_label=g[g.Dataset.eq('PooledStool')].Sample_name.nunique(),
        replica_samples_with_label=g[g.Dataset.eq('Replica_Colonies_1_4_7')].Sample_name.nunique(),
        action='source control diagnostic only; no subtraction/removal rule invented'))
pd.DataFrame(blank_audit).to_csv(OUT/'control_label_overlap.tsv',sep='\t',index=False)

seqconf=d.groupby('Sequence').ID_MOTU.nunique().loc[lambda x:x.gt(1)].index
cf=d[d.Sequence.isin(seqconf)][['Sample_name','Dataset','Colony','Date','Sequence']+taxcols]
cf.to_csv(OUT/'sequence_label_conflicts.tsv',sep='\t',index=False)

hartke=pd.read_csv(BASE.parent/'paired_guano/admission/taxonomy_crosswalk.tsv',sep='\t',keep_default_na=False)
hk=set(zip(hartke.Class,hartke.Order,hartke.Family))
mapping=[]
for (cl,order,fam),g in diet[diet.Dataset.eq('PooledStool')&diet.Bat_species.isin(['auritus','austriacus'])].groupby(['Class','Order','Family']):
    mapping.append(dict(Class=cl,Order=order,Family=fam,
        exact_source_key_in_Hartke_dictionary=(cl,order,fam) in hk,
        source_ID_MOTU_labels=';'.join(sorted(g.ID_MOTU.unique())),
        note='literal taxonomy-label overlap only; no harmonization or response projection performed'))
pd.DataFrame(mapping).to_csv(OUT/'matched_pool_family_label_overlap_with_hartke.tsv',sep='\t',index=False)

# Compare taxonomy metadata only for exact source scientific-label matches.
# This exports possible fixed crosswalk entries; it applies no remapping.
target_diet=diet[diet.Dataset.eq('PooledStool')&diet.Bat_species.isin(['auritus','austriacus'])]
at=target_diet[['ID_MOTU','Class','Order','Family']].drop_duplicates().rename(columns={'ID_MOTU':'Species_Name'})
shared=at.merge(hartke[['Species_Name','Class','Order','Family']],on='Species_Name',
    how='inner',validate='one_to_one',suffixes=('_Andriollo','_Hartke')).sort_values('Species_Name')
for field in ['Class','Order','Family']:
    shared[field+'_equal']=shared[field+'_Andriollo'].eq(shared[field+'_Hartke'])
shared.to_csv(OUT/'cross_source_shared_label_taxonomy.tsv',sep='\t',index=False)
taxconf=shared[~shared[['Class_equal','Order_equal','Family_equal']].all(axis=1)].copy()
taxconf['action']='unapplied metadata-only crosswalk candidate; primary source labels unchanged'
taxconf.to_csv(OUT/'cross_source_taxonomy_conflicts.tsv',sep='\t',index=False)
fh=at[['Class','Order','Family']].drop_duplicates().merge(hartke[['Class','Order','Family']].drop_duplicates(),
    on='Family',suffixes=('_Andriollo','_Hartke'))
fh=fh[fh.Class_Andriollo.ne(fh.Class_Hartke)|fh.Order_Andriollo.ne(fh.Order_Hartke)]
fh.to_csv(OUT/'cross_source_family_hierarchy_conflicts.tsv',sep='\t',index=False)
cross_receipt=dict(scope='75 PooledStool samples of auritus/austriacus; source Diet=Yes; metadata only',
    target_samples=target_diet.Sample_name.nunique(),minimum_distinct_source_Diet_Yes_labels_per_target=int(target_diet.groupby('Sample_name').ID_MOTU.nunique().min()),
    target_source_ID_MOTU_labels=len(at),exact_shared_scientific_labels=len(shared),
    incompatible_Class_labels=int((~shared.Class_equal).sum()),incompatible_Order_labels=int((~shared.Order_equal).sum()),
    incompatible_Family_labels=int((~shared.Family_equal).sum()),family_higher_hierarchy_conflicts=len(fh),
    Family_changes=[dict(Andriollo_family=a,Hartke_family=b,n_shared_scientific_labels=int(n)) for (a,b),n in taxconf.groupby(['Family_Andriollo','Family_Hartke']).size().items()],
    target_family_keys_preserved=len(mapping),target_only_literal_family_keys_preserved=sum(not x['exact_source_key_in_Hartke_dictionary'] for x in mapping),
    no_target_intersection_filter=True,no_crosswalk_applied=True,no_predictive_score_computed=True,
    warning='Never rename the entire Pyralidae family to Crambidae: only named shared labels support the explicit partial crosswalk.')
(OUT/'cross_source_taxonomy_receipt.json').write_text(json.dumps(cross_receipt,indent=2,ensure_ascii=False)+'\n')

datasetcounts={}
for name,g in d.groupby('Dataset'):
    y=g[g.Diet.eq('Yes')]
    datasetcounts[name]=dict(source_rows=len(g),samples=g.Sample_name.nunique(),source_Diet_Yes_labels=y.ID_MOTU.nunique(),
       source_Diet_Yes_samples=y.Sample_name.nunique(),source_Diet_Yes_family_keys=len(y[['Class','Order','Family']].drop_duplicates()))
receipt=dict(status='SOURCE_ADMITTED_FOR_PROTOCOL_DESIGN_ONLY_NO_SCORES',audit_date_jst='2026-12-14',
  article_doi='10.1111/mec.16073',dataset_doi='10.5281/zenodo.5076026',
  record_api='https://zenodo.org/api/records/5076026',download_url=filemeta['links']['self'],
  http_status_observed=200,license=record['metadata']['license'],
  bytes=len(raw),provider_md5_verified=True,md5=hashlib.md5(raw).hexdigest(),sha256=hashlib.sha256(raw).hexdigest(),
  shape=list(d.shape),sample_metadata_unique=True,any_missing_source_fields=bool(d.eq('').any().any()),
  any_exact_duplicate_rows=bool(d.duplicated().any()),dataset_counts=datasetcounts,
  source_ID_MOTU_labels=d.ID_MOTU.nunique(),source_unique_sequences=d.Sequence.nunique(),
  Diet_Yes_labels=diet.ID_MOTU.nunique(),Diet_Yes_labels_have_unique_taxonomy=True,
  sequence_with_multiple_source_ID_MOTU_labels=len(seqconf),
  matched_two_species_pooled_samples=len(matched),matched_two_species_colonies=matched.Colony.nunique(),
  matched_species_pool_sample_counts=matched.groupby('Bat_species').size().to_dict(),
  matched_pool_family_keys=len(mapping),matched_pool_family_keys_exactly_in_Hartke=sum(x['exact_source_key_in_Hartke_dictionary'] for x in mapping),
  dates='literal A-K codes; source Season is explicit; no day/month values in CSV',
  no_prediction_or_outcome_score_computed=True,
  no_thresholds_or_blank_subtraction_added=True,
  source_whole_csv_verified=True)
(OUT/'source_admission_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(receipt,ensure_ascii=False,indent=2))
