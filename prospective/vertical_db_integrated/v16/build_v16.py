"""Append recovered African original trait and site/community data; maintain no vertical promotion."""
import argparse,hashlib,json,pathlib,shutil,sqlite3,re
import pandas as pd
import numpy as np
P=pathlib.Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('base');p.add_argument('output');p.add_argument('--fixture',action='store_true');a=p.parse_args()
out=pathlib.Path(a.output);out.parent.mkdir(parents=True,exist_ok=True);assert out.resolve()!=pathlib.Path(a.base).resolve()
for f,h in json.loads((P/'normalized_sha256.json').read_text()).items():assert hashlib.sha256((P/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==h,f
shutil.copy2(a.base,out);c=sqlite3.connect(out);b=sqlite3.connect(a.base)
def q(x):return pd.read_sql_query(x,c)
def put(n,d):d.to_sql(n,c,index=False,if_exists='fail')
def key(x):return re.sub(r'[^a-z]+','_',str(x).lower()).strip('_')
j=q('select * from int_global_digit_registry_v15');assert len(j)==1476 and j.candidate_ratio.notna().sum()==154 and j.audit_safe_ratio.notna().sum()==149
ids=j.set_index('mdd_key').mdd_id.to_dict();alerts=set(q('select concept_key from int_taxonomy_alerts_v8').concept_key)
syn=q("select distinct original_key,accepted_key from int_mdd_chiroptera_synonyms_v11 where MDD_original_rank='species'")
assert set(syn.loc[syn.original_key.eq('neoromicia_nana'),'accepted_key'])=={'afronycteris_nanus'}
t=pd.read_csv(P/'01_bat_trait_data.csv',sep=';');assert len(t)==20 and t.Sonotype.is_unique
t['source_key']=t.Taxonomic_unit.str.strip().map(key)
t['mdd_key']=t.source_key.map(lambda x:x if x in ids else 'afronycteris_nanus' if x=='neoromicia_nana' else None)
t['mdd_id']=t.mdd_key.map(ids);t['ratio']=t['3rd']/t['5th']
t['status']='hold_ambiguous_or_unresolved'
t.loc[t.mdd_id.notna(),'status']='eligible'
t.loc[t.mdd_key.isin(alerts),'status']='hold_existing_taxonomy_alert'
t['mapping']=np.where(t.source_key.eq(t.mdd_key),'exact',np.where(t.mdd_key.notna(),'reviewed MDD synonym','unresolved'))
t['source_doi']='10.6084/m9.figshare.14958312';t['article_doi']='10.1111/ddi.13403'
t['scope']='species-mean museum trait for species-level sonotypes; genus/family/mixed sonotype means never applied to species'
put('int_kilimanjaro_bat_traits_v16',t)
e=t[t.status.eq('eligible')][['mdd_id','ratio']].rename(columns={'ratio':'kilimanjaro_ratio'});assert len(e)==7 and e.mdd_id.is_unique
j=j.rename(columns={'candidate_ratio':'v15_ratio','candidate_source':'v15_source','audit_safe_ratio':'v15_audit_safe_ratio'}).merge(e,on='mdd_id',how='left',validate='one_to_one')
j['candidate_ratio']=j.v15_ratio.combine_first(j.kilimanjaro_ratio)
j['candidate_source']=np.where(j.v15_ratio.notna(),j.v15_source,np.where(j.kilimanjaro_ratio.notna(),'byamungu_2021','missing'))
j['audit_safe_ratio']=j.v15_audit_safe_ratio.combine_first(j.kilimanjaro_ratio)
put('int_global_digit_registry_v16',j)
r=q('select * from int_global_functional_registry_v15').drop(columns=['candidate_ratio','candidate_source','audit_safe_ratio','legacy_anomaly_flag']).merge(j[['mdd_id','candidate_ratio','candidate_source','audit_safe_ratio','legacy_anomaly_flag','kilimanjaro_ratio']],on='mdd_id',validate='one_to_one')
put('int_global_functional_registry_v16',r)
pl=pd.read_csv(P/'00_plot_data.csv');co=pd.read_csv(P/'02_bat_community_data.csv',sep=';')
assert len(pl)==64 and pl['plot'].is_unique and co.shape==(20,66)
assert set(co.columns[2:])==set(pl['plot']) and set(co.Sonotype)==set(t.Sonotype)
co=co.melt(id_vars=['Sonotype','Taxonomic_unit'],var_name='plot',value_name='source_activity_count')
assert len(co)==1280 and co.source_activity_count.ge(0).all()
co['scope']='acoustic sonotype x horizontal site; original source activity value, not capture or height layer'
co['source_doi']='10.6084/m9.figshare.14958312'
pl['scope']='horizontal plot; canopy height is vegetation attribute, not bat observation height'
pl['source_doi']='10.6084/m9.figshare.14958312'
put('int_kilimanjaro_community_v16',co);put('int_kilimanjaro_plot_v16',pl)
names=set(q('select name from sqlite_master').name);frame='int_default_frame_v9' if 'int_default_frame_v9' in names else 'int_default_frame_v3'
f=q(f"select distinct landscape_id,concept_key from {frame} where tier='A'")
tax=q('select concept_key,current_key,alert from int_species_current').drop_duplicates('concept_key');f=f.merge(tax,on='concept_key',how='left');f['key']=f.current_key.combine_first(f.concept_key);f.loc[f.alert.notna(),'key']=None
f=f.merge(j[['mdd_key','v15_ratio','candidate_ratio','audit_safe_ratio']],left_on='key',right_on='mdd_key',how='left')
cov=f.groupby('landscape_id').agg(species=('concept_key','nunique'),v15_ratio=('v15_ratio','count'),v16_ratio=('candidate_ratio','count'),audit_safe_ratio=('audit_safe_ratio','count')).reset_index();put('int_forest_digit_coverage_v16',cov)
new=j[j.v15_ratio.isna() & j.candidate_ratio.notna()]
result=dict(fixture=a.fixture,source_sonotypes=len(t),source_eligible_species=len(e),source_hold_status=t.status.value_counts().to_dict(),new_ratio_species=len(new),new_africa_range=int(new.africa_range.sum()),v16_ratio_count=int(j.candidate_ratio.notna().sum()),audit_safe_ratio_count=int(j.audit_safe_ratio.notna().sum()),horizontal_plots=len(pl),community_cells=len(co),community_nonzero=int(co.source_activity_count.gt(0).sum()),source_activity_sum=int(co.source_activity_count.sum()),tier_a_forests=len(cov),tier_a_species_forest_new_coverage=int((cov.v16_ratio-cov.v15_ratio).sum()),new_tier_a_forests=0)
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
for obj,sql in b.execute("select name,sql from sqlite_master where sql is not null"):assert c.execute('select sql from sqlite_master where name=?',(obj,)).fetchone()[0]==sql,obj
if not a.fixture:
 assert frame=='int_default_frame_v9' and len(cov)==31
 assert c.execute('select count(*),count(distinct landscape_id) from int_default_frame_v9').fetchone()==(3491,50)
b.close();c.close()
for name,d in [('kilimanjaro_traits',t),('new_digit_ratios',new),('forest_digit_coverage',cov)]:d.to_csv(out.parent/(name+'_v16.csv'),index=False)
(out.parent/'result_v16.json').write_text(json.dumps(result,indent=2,default=int)+'\n');print(json.dumps(result,indent=2,default=int))
