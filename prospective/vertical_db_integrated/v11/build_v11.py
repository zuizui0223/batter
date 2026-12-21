"""Add BioTIME, BatMapPH, MDD v2 taxonomy and PHYLACINE; preserve all v10 views and source units."""
import argparse,base64,gzip,hashlib,io,json,pathlib,re,shutil,sqlite3,time,urllib.request
import pandas as pd
P=pathlib.Path(__file__).resolve().parent
arg=argparse.ArgumentParser();arg.add_argument('base');arg.add_argument('output');arg.add_argument('raw');arg.add_argument('--local-fixture',action='store_true');a=arg.parse_args()
base,out,raw=map(pathlib.Path,(a.base,a.output,a.raw));assert base.resolve()!=out.resolve();raw.mkdir(parents=True,exist_ok=True);shutil.copy2(base,out)
b=sqlite3.connect(base);c=sqlite3.connect(out)
def q(sql):return pd.read_sql_query(sql,c)
def put(t,d):
 assert len(d.columns)==len(set(k.lower() for k in d.columns)),t
 d.to_sql(t,c,index=False,if_exists='fail')
def sha(x):return hashlib.sha256(x).hexdigest()
if not a.local_fixture:
 old=q('select * from int_default_frame_v9')
 assert len(old)==3491 and old.landscape_id.nunique()==50 and old[old.tier.eq('A')].landscape_id.nunique()==31
assert len(q('select * from int_bulk_africa_occurrence_v10'))==17285
assert len(q('select * from int_bulk_seasia_occurrence_v10'))==19341
assert len(q('select * from int_bulk_atlantic_capture_v10'))==21320
dl=json.loads((P/'downloads.json').read_text());ss=json.loads((P/'snapshots.json').read_text())
def get(k):
 f=raw/k;d=dl[k]
 if not f.exists():
  for i in range(3):
   try:
    with urllib.request.urlopen(d['url'],timeout=120) as r: f.write_bytes(r.read())
    break
   except Exception:
    if i==2:raise
    time.sleep(i+1)
 z=f.read_bytes();assert sha(z)==d['sha256'],k;return pd.read_csv(io.BytesIO(z),low_memory=False)
def dec(k):
 m=ss[k];z=base64.b64decode(''.join((P/'snapshots'/f).read_text() for f in m['parts']),validate=True);assert sha(z)==m['sha256']
 return pd.read_csv(io.BytesIO(gzip.decompress(z)),low_memory=False)
def key(x):
 if pd.isna(x):return None
 s=re.sub(r'[._]',' ',str(x)).strip().lower();t=s.split()
 return '_'.join(t) if len(t)==2 and all(re.fullmatch('[a-z]+',v) for v in t) and t[1] not in ('sp','spp','cf','aff','indet','unknown') else None
# Full bat taxonomy and synonym registry, including extinct species marked by source.
m=get('mdd_species.csv');m=m[m['order'].eq('Chiroptera')].copy();m['mdd_key']=m.sciName.map(key)
assert len(m)==1485 and m.id.is_unique and m.mdd_key.is_unique and m.mdd_key.notna().all()
sy=get('mdd_synonyms.csv');sy=sy[sy.MDD_order.eq('Chiroptera')].copy();assert len(sy)==6688
sy['original_key']=sy.MDD_original_combination.map(key);sy['accepted_key']=sy.MDD_species.map(key)
# Map only explicitly named, valid synonym candidates; ambiguous and questionable names kept in source table.
valid=sy[sy.MDD_validity.isin(['species','synonym']) & sy.MDD_nomenclature_status.isin(['available','name_combination','nomen_novum']) & sy.original_key.notna() & sy.accepted_key.isin(m.mdd_key)]
aliases=valid[['original_key','accepted_key']].drop_duplicates()
ag=aliases.groupby('original_key').accepted_key.agg(lambda z:';'.join(sorted(set(z)))).to_dict()
put('int_mdd_chiroptera_species_v11',m);put('int_mdd_chiroptera_synonyms_v11',sy)
pool=m.loc[m.extinct.eq(0),['id','mdd_key','countryDistribution']].dropna(subset=['countryDistribution']).copy()
pool['country']=pool.countryDistribution.str.split('|');pool=pool.explode('country').drop(columns='countryDistribution')
pool['country']=pool.country.str.strip();pool=pool[pool.country.ne('')].drop_duplicates()
pool['scope']='expert country-level range list; not local occupancy or absence'
put('int_mdd_country_species_pool_v11',pool)
p=get('phylacine_traits.csv');p=p[p['Order.1.2'].eq('Chiroptera')].copy();assert len(p)==1162
p['name_key']=p['Binomial.1.2'].map(key);p['scope']='source estimates and imputation labelled by method; not capture or vertical use'
put('int_bulk_phylacine_traits_v11',p)
# Raw BioTIME rows; source abundance units, sampling event identifiers and study separation preserved.
t=dec('biotime');meta=pd.read_csv(P/'biotime_metadata.csv');receipt=pd.read_csv(P/'biotime_receipts.csv')
assert len(t)==16266 and len(meta)==7 and t.groupby('study_id').size().to_dict()==receipt.set_index('study_id').rows.to_dict()
t['name_key']=t.valid_name.map(key)
t['source_key']='biotime:'+t.study_id.astype(str)+':'+t.source_row.astype(str)
t['record_class']='source survey abundance or biomass; not equivalent to individual captures'
meta=meta.merge(receipt,left_on='STUDY_ID',right_on='study_id',validate='1:1').drop(columns='study_id')
meta['row_count_difference']=meta.rows-meta.TOTAL
meta['campaign_group']=meta.STUDY_ID.map(lambda x:'Honduras_Operation_Wallacea' if x in (675,834) else f'BioTIME_{x}')
meta['admission']='horizontal_candidate_only'
meta.loc[meta.STUDY_ID.eq(675),'admission']='hold_overlap_834'
meta.loc[meta.STUDY_ID.eq(834),'admission']='horizontal_candidate_preferred_representation'
meta.loc[meta.row_count_difference.ne(0),'admission']='hold_metadata_row_count_mismatch'
# Do not count the two Honduras studies as independent: exact species/date/location overlap audited.
cols=['valid_name','LATITUDE','LONGITUDE','DAY','MONTH','YEAR']
aa=t[t.study_id.eq(675)];bb=t[t.study_id.eq(834)]
pairs=aa[cols].drop_duplicates().merge(bb[cols].drop_duplicates(),on=cols)
over=pd.DataFrame([dict(study_a=675,study_b=834,matching_unique_taxon_date_location_cells=len(pairs),decision='do not combine; 834 is candidate preferred; no proof all shared rows identical')])
put('int_bulk_biotime_observations_v11',t);put('int_bulk_biotime_studies_v11',meta);put('int_bulk_biotime_overlap_v11',over)
c.execute("""create view int_bulk_biotime_candidate_frame_v11 as select o.*,m.ABUNDANCE_TYPE,m.BIOMASS_TYPE,m.campaign_group,m.admission from int_bulk_biotime_observations_v11 o join int_bulk_biotime_studies_v11 m on o.study_id=m.STUDY_ID where m.admission like 'horizontal_candidate%'""")
ph=dec('batmapph');assert len(ph)==1739 and ph.key.is_unique
ph['name_key']=ph.species.map(key);ph['record_class']='published occurrence not abundance'
prev=q('select key from int_bulk_seasia_occurrence_v10')
ph['duplicate_gbif_key_v10']=ph.key.isin(prev.key).astype(int)
put('int_bulk_batmapph_occurrence_v11',ph)
source=json.loads((P/'batmapph_metadata.json').read_text());source['citation']=json.dumps(source['citation'],ensure_ascii=False);put('int_bulk_batmapph_source_v11',pd.DataFrame([source]))
# Resolve each source name to a current MDD registry ID. Exact names only promoted; unique historic aliases are proposed, not automatic.
reg=q('select * from int_species_current');alerts=set(reg.loc[reg.alert.notna(),'concept_key'])|set(reg.loc[reg.alert.notna(),'current_key'])
cur=m.set_index('mdd_key').id.to_dict()
datasets=[q('select dataset,name_key,source_rows from int_bulk_species_bridge_v10')]
for label,d in [('biotime',t),('batmapph',ph),('phylacine',p)]:
 u=d.dropna(subset=['name_key']).groupby('name_key').size().rename('source_rows').reset_index();u['dataset']=label;datasets.append(u)
r=pd.concat(datasets,ignore_index=True)
def resolve(k):
 if k in alerts:return 'blocked_existing_taxon_alert',None,None
 if k in cur:return 'exact_mdd_v2_name',k,k
 cand=ag.get(k)
 if cand and ';' not in cand:return 'unique_historical_name_candidate',None,cand
 if cand:return 'ambiguous_historical_name',None,cand
 return 'unresolved',None,None
z=r.name_key.map(resolve);r[['status','accepted_mdd_key','candidate_mdd_key']]=pd.DataFrame(z.tolist(),index=r.index)
r['mdd_id']=r.accepted_mdd_key.map(cur)
put('int_bulk_taxon_resolution_v11',r)
# Independent coverage ledger; no inferred guild or vertical profile.
reg['mdd_key']=reg.current_key.map(lambda k:key(k));reg['mdd_id']=reg.mdd_key.map(cur)
reg.loc[reg.alert.notna(),'mdd_id']=None
cov=r[r.status.eq('exact_mdd_v2_name')].groupby('accepted_mdd_key').dataset.agg(lambda v:';'.join(sorted(set(v))))
reg['bulk_sources']=reg.mdd_key.map(cov);put('int_bulk_v9_mdd_coverage_v11',reg)
new_manifest=pd.DataFrame([
 ('MDD v2.0','https://github.com/mammaldiversity/MDDv2_ms','taxonomy and synonyms','1485 accepted species including extinct; 6688 source name records'),
 ('PHYLACINE 1.2','https://doi.org/10.1002/ecy.2443','trait values','1162 source bat labels; reported vs modeled method kept'),
 ('BioTIME 2.0','https://doi.org/10.1111/geb.70003','community time series','7 source studies; overlapping and incomplete frames held out; raw abundance units'),
 ('BatMapPH','https://doi.org/10.15468/x8vxpr','occurrence','1739 GBIF records; CC0; not stratified captures')],columns=['dataset','source','record_unit','scope'])
put('int_bulk_source_manifest_v11',new_manifest)
c.commit()
old_tables=[x[0] for x in b.execute("select name from sqlite_master where type='table'")]
old_views=[x[0] for x in b.execute("select name from sqlite_master where type='view'")]
for tname in old_tables:
 assert b.execute(f'SELECT * FROM "{tname}" ORDER BY rowid').fetchall()==c.execute(f'SELECT * FROM "{tname}" ORDER BY rowid').fetchall(),tname
for tname in old_views:
 assert b.execute(f'SELECT * FROM "{tname}"').fetchall()==c.execute(f'SELECT * FROM "{tname}"').fetchall(),tname
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
new_tables=[x[0] for x in c.execute("select name from sqlite_master where type='table'") if x[0] not in old_tables]
res=dict(local_fixture=a.local_fixture,biotime_records=len(t),biotime_studies=len(meta),biotime_candidate_records=int(q('select count(*) n from int_bulk_biotime_candidate_frame_v11').n.iloc[0]),biotime_candidate_studies=int(meta.admission.str.startswith('horizontal_candidate').sum()),biotime_study_515_rows=int(meta.loc[meta.STUDY_ID.eq(515),'rows'].iloc[0]),biotime_study_515_metadata_count=int(meta.loc[meta.STUDY_ID.eq(515),'TOTAL'].iloc[0]),honduras_shared_unique_cells=len(pairs),batmapph_records=len(ph),batmapph_species_labels=int(ph.name_key.nunique()),batmapph_duplicate_gbif_keys_v10=int(ph.duplicate_gbif_key_v10.sum()),mdd_species=len(m),mdd_extant=int(m.extinct.eq(0).sum()),mdd_synonym_records=len(sy),mdd_country_species_pairs=len(pool),mdd_country_labels=int(pool.country.nunique()),phylacine_bat_rows=len(p),bulk_literal_keys=int(r.name_key.nunique()),bulk_exact_mdd_species=int(r.accepted_mdd_key.nunique()),bulk_unique_historical_name_candidates=int(r.loc[r.status.eq('unique_historical_name_candidate'),'name_key'].nunique()),bulk_ambiguous_name_keys=int(r.loc[r.status.eq('ambiguous_historical_name'),'name_key'].nunique()),v9_registry_mdd_exact=int(reg.mdd_id.notna().sum()),v9_registry_bulk_covered=int((reg.mdd_id.notna()&reg.bulk_sources.notna()).sum()),existing_tables_unchanged=len(old_tables),existing_views_unchanged=len(old_views),added_tierA=0,new_tables={k:c.execute(f'SELECT COUNT(*) FROM "{k}"').fetchone()[0] for k in new_tables})
(out.parent/'result_v11.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
