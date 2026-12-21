"""Append original published numeric tables; never overwrite v14 or promote interaction counts."""
import argparse, hashlib,json, pathlib,re,sqlite3,shutil
import pandas as pd
import numpy as np
P=pathlib.Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('base');p.add_argument('output');p.add_argument('--fixture',action='store_true');a=p.parse_args()
for fn,sha in json.loads((P/'frozen_input_sha256.json').read_text()).items():
 assert hashlib.sha256((P/fn).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==sha,fn
out=pathlib.Path(a.output);out.parent.mkdir(parents=True,exist_ok=True)
assert pathlib.Path(a.base).resolve()!=out.resolve()
shutil.copy2(a.base,out);c=sqlite3.connect(out);b=sqlite3.connect(a.base)
def q(s):return pd.read_sql_query(s,c)
def put(n,d):d.to_sql(n,c,index=False,if_exists='fail')
def norm(v):return re.sub(r'[^a-z]+','_',str(v).lower()).strip('_')
r=q('select * from int_global_digit_registry_v14');assert len(r)==1476 and r.candidate_ratio.notna().sum()==130
ids=r.set_index('mdd_key').mdd_id.to_dict();ranges=r.set_index('mdd_key').continentDistribution.to_dict()
alerts=set(q('select concept_key from int_taxonomy_alerts_v8').concept_key)
syn=q("select distinct original_key,accepted_key from int_mdd_chiroptera_synonyms_v11 where MDD_original_rank='species'").dropna()
# Explicit nomenclatural transfers, checked against MDD exact synonym records; exclude ambiguous old concepts.
approved={
 'gardnerycteris_crenulatum':'gardnerycteris_crenulata','lophostoma_silvicolum':'lophostoma_silvicola',
 'artibeus_anderseni':'dermanura_anderseni','artibeus_bogotensis':'dermanura_bogotensis',
 'artibeus_cinereus':'dermanura_cinerea','artibeus_glaucus':'dermanura_glauca',
 'artibeus_gnomus':'dermanura_gnomus','artibeus_phaeotis':'dermanura_phaeotis',
 'vampyriscus_nymphaea':'vampyriscus_nymphaeus','eptesicus_andinus':'neoeptesicus_andinus',
 'eptesicus_furinalis':'neoeptesicus_furinalis','eptesicus_brasiliensis':'neoeptesicus_brasiliensis'}
for k,v in approved.items():assert set(syn.loc[syn.original_key.eq(k),'accepted_key'])=={v} and v in ids,(k,v)
d=pd.read_csv(P/'castillo_table1.csv');assert len(d)==97 and d.n.sum()==1512
d['source_key']=d.taxon.map(norm);d['mdd_key']=d.source_key.map(lambda x:x if x in ids else approved.get(x))
d['mdd_id']=d.mdd_key.map(ids);d['mapping']=np.where(d.source_key.eq(d.mdd_key),'exact',np.where(d.mdd_key.notna(),'reviewed nomenclatural synonym','unresolved'))
d['ratio']=d.LD3/d.LD5;d['status']='eligible'
d.loc[d.mdd_id.isna(),'status']='hold_unresolved'
d.loc[d.mdd_key.isin(alerts),'status']='hold_taxonomy_alert'
d.loc[d.mdd_key.notna() & ~d.mdd_key.map(ranges).fillna('').str.contains('South America'),'status']='hold_range_mismatch'
d.loc[d.duplicated(['LD3','LD4','LD5'],keep=False),'status']='hold_duplicate_measurement_tuple'
d.loc[d.LD3<=d.LD5,'status']='hold_digit_order_anomaly'
# A duplicate accepted name would double count a species; retain provenance but do not promote.
e=d.status.eq('eligible')
d.loc[d[e].loc[d[e].mdd_id.duplicated(False)].index,'status']='hold_duplicate_accepted_name'
d['doi']='10.6620/ZS.2020.59-60';d['scope']='species means of adult museum specimens; ratio of means; same source may exist in legacy DB'
put('int_castillo_table1_v15',d)
# Individually measured adult from Korea; China voucher age not explicitly stated, keep provisional.
regional=pd.DataFrame([
 dict(taxon='Murina ussuriensis',mdd_key='murina_ussuriensis',site='Sobaeksan National Park, South Korea',n=1,D3=58.55,D5=47.86,source='https://koreascience.or.kr/article/JAKO201411560019153.pdf',detail='Table 1, methods all adults',status='eligible'),
 dict(taxon='Mirostrellus joffrei',mdd_key='mirostrellus_joffrei',site='Guanyinshan Provincial Nature Reserve, Yunnan, China',n=1,D3=64.10,D5=41.21,source='https://pmc.ncbi.nlm.nih.gov/articles/PMC11077266/',detail='Table 2 KIZ20230423, male, age not explicit',status='hold_age_unconfirmed'),
 dict(taxon='Mirostrellus joffrei',mdd_key='mirostrellus_joffrei',site='Shillong, India',n=1,D3=66,D5=46,source='https://pmc.ncbi.nlm.nih.gov/articles/PMC11077266/',detail='Table 2 ZSI V/M/ERS/292, Saikia 2017 cited; age not confirmed',status='hold_secondary_age_unconfirmed'),
 dict(taxon='Chaerephon ansorgei',mdd_key='mops_ansorgei',site='Cameroon, Kenya, Rhodesia, Zaire',n=60,D3=46.9+19.4+17.6,D5=28.1+13.1+4.3,source='https://www.science.smith.edu/departments/biology/VHAYSSEN/msi/pdf/660_Chaerephon_ansorgei.pdf',detail='Male means, Eger & Peterson 1979 cited, sum of reported components; original not retrieved',status='hold_secondary_original_unretrieved'),
 dict(taxon='Chaerephon ansorgei',mdd_key='mops_ansorgei',site='Cameroon, Kenya, Rhodesia, Zaire',n=79,D3=46.7+19.1+17.6,D5=27.9+13.2+4.2,source='https://www.science.smith.edu/departments/biology/VHAYSSEN/msi/pdf/660_Chaerephon_ansorgei.pdf',detail='Female means, Eger & Peterson 1979 cited, sum of reported components; original not retrieved',status='hold_secondary_original_unretrieved')])
regional['mdd_id']=regional.mdd_key.map(ids);regional['ratio']=regional.D3/regional.D5;assert regional.mdd_id.notna().all()
put('int_regional_digit_source_v15',regional)
eligible=pd.concat([d[d.status.eq('eligible')][['mdd_id','ratio']].assign(source='castillo_table1_2020'),regional[regional.status.eq('eligible')][['mdd_id','ratio']].assign(source='korea_adult_2014')])
assert eligible.mdd_id.is_unique
j=r.rename(columns={'candidate_ratio':'v14_ratio','candidate_source':'v14_source'}).merge(eligible.rename(columns={'ratio':'new_source_ratio','source':'new_source'}),on='mdd_id',how='left',validate='one_to_one')
j['candidate_ratio']=j.v14_ratio.combine_first(j.new_source_ratio)
j['candidate_source']=np.where(j.v14_ratio.notna(),j.v14_source,j.new_source.fillna('missing'))
# Legacy ratios copied from demonstrably suspect original rows are flagged, not silently discarded or repaired.
bad=d[d.status.ne('eligible') & d.mdd_id.notna()][['mdd_id','ratio','status']].merge(j[['mdd_id','v14_ratio','v14_source']],on='mdd_id')
bad=bad[bad.v14_source.eq('v13_archive') & np.isclose(bad.ratio,bad.v14_ratio,rtol=1e-8,atol=1e-10)]
assert bad.mdd_id.is_unique
j['legacy_anomaly_flag']=j.mdd_id.map(bad.set_index('mdd_id').status)
j['audit_safe_ratio']=j.candidate_ratio.where(j.legacy_anomaly_flag.isna())
j['scope']='candidate ratios; audit_safe_ratio excludes source-linked anomalies; protocol sensitivity still required'
put('int_global_digit_registry_v15',j)
# Japanese supplementary specimen measurements: not digit lengths.
jp=pd.read_csv(P/'maki_specimen_traits.csv');assert len(jp)==813 and jp.ID.is_unique
jp['source_key']=(jp.Genus+' '+jp.Species).map(norm);assert jp.source_key.nunique()==34
jp['mdd_key']=jp.source_key.where(jp.source_key.isin(ids));jp['mdd_id']=jp.mdd_key.map(ids)
jp['source_doi']='10.6620/ZS.2024.63-36'
put('int_maki_specimen_traits_v15',jp)
metrics=['Body weight (g)','Forearm length (mm)','Aspect ratio','Wing loading','Relative wing loading','Wing tip shape index']
for x in metrics:jp[x]=pd.to_numeric(jp[x],errors='coerce')
agg=jp[jp.mdd_id.notna()].groupby(['mdd_id','mdd_key']).agg(n=('ID','count'),**{x:(x,'mean') for x in metrics}).reset_index()
put('int_maki_species_traits_v15',agg)
guild=pd.read_csv(P/'maki_guild_source.csv');assert len(guild)==34
guild['mdd_key']=guild.taxon.map(norm);guild['mdd_id']=guild.mdd_key.map(ids);guild['source_doi']='10.6620/ZS.2024.63-36'
guild['known']=guild.guild.ne('Unknown') & guild.reference.notna()
put('int_maki_guild_source_v15',guild)
g13=q('select * from int_global_functional_registry_v13')
ag=agg.rename(columns={z:'maki_'+re.sub(r'[^a-z0-9]+','_',z.lower()).strip('_') for z in metrics})
gr=g13.merge(ag.drop(columns='mdd_key'),on='mdd_id',how='left',validate='one_to_one').merge(guild[guild.mdd_id.notna()][['mdd_id','guild','known']].rename(columns={'guild':'maki_literature_guild','known':'maki_literature_guild_known'}),on='mdd_id',how='left',validate='one_to_one').merge(j[['mdd_id','candidate_ratio','candidate_source','audit_safe_ratio','legacy_anomaly_flag']],on='mdd_id',validate='one_to_one')
gr['aspect_ratio_candidate']=gr.archive_aspect_ratio.combine_first(gr.maki_aspect_ratio)
gr['aspect_ratio_candidate_source']=np.where(gr.archive_aspect_ratio.notna(),'archive',np.where(gr.maki_aspect_ratio.notna(),'maki_2024','missing'))
put('int_global_functional_registry_v15',gr)
# Salto Morato same 2013-2014 campaign as Carvalho: source data are plant-bat interactions, NOT counts.
presence=pd.read_csv(P/'Morcegos_por_estrato.txt',sep='\t')
presence['site']='Salto Morato';presence['record_unit']='source-listed species-stratum presence; same campaign';presence['source_doi']='10.1002/oik.11609'
put('int_supi_layer_presence_v15',presence)
ir=[]
for f,layer in [('Matriz_dossel.txt','canopy'),('Matriz_sub-dossel.txt','subcanopy'),('Matriz_sub-bosque.txt','understory')]:
 dd=pd.read_csv(P/f,sep='\t',index_col=0)
 for plant,row in dd.iterrows():
  for bat,val in row.items():
   if pd.notna(val):
    assert float(val).is_integer() and val>=0
    ir.append(dict(plant_original=str(plant).strip(),bat_original=str(bat).strip(),layer=layer,interaction_frequency=int(val),site='Salto Morato',source_doi='10.1002/oik.11609',record_unit='number of fecal samples containing plant taxon; not bat capture count'))
ir=pd.DataFrame(ir);put('int_supi_layer_interactions_v15',ir)
new=j[j.v14_ratio.isna() & j.candidate_ratio.notna()]
over=j[j.v14_ratio.notna()&j.new_source_ratio.notna()]
names=set(q('select name from sqlite_master').name)
frame='int_default_frame_v9' if 'int_default_frame_v9' in names else 'int_default_frame_v3'
f=q(f"select distinct landscape_id,concept_key from {frame} where tier='A'")
tax=q('select concept_key,current_key,alert from int_species_current').drop_duplicates('concept_key');f=f.merge(tax,on='concept_key',how='left');f['key']=f.current_key.combine_first(f.concept_key);f.loc[f.alert.notna(),'key']=None
f=f.merge(j[['mdd_key','v14_ratio','candidate_ratio','audit_safe_ratio']],left_on='key',right_on='mdd_key',how='left')
cov=f.groupby('landscape_id').agg(species=('concept_key','nunique'),v14_ratio=('v14_ratio','count'),v15_ratio=('candidate_ratio','count'),audit_safe_ratio=('audit_safe_ratio','count')).reset_index();put('int_forest_digit_coverage_v15',cov)
summary=dict(fixture=a.fixture,castillo_species=len(d),castillo_specimens=int(d.n.sum()),castillo_status=d.status.value_counts().to_dict(),new_ratio_species=len(new),v14_ratio_count=int(j.v14_ratio.notna().sum()),v15_ratio_count=int(j.candidate_ratio.notna().sum()),legacy_anomalies_flagged=int(j.legacy_anomaly_flag.notna().sum()),audit_safe_ratio_count=int(j.audit_safe_ratio.notna().sum()),new_africa_range=int(new.africa_range.sum()),new_asia_range=int(new.asia_range.sum()),overlap=len(over),maki_specimens=len(jp),maki_species=jp.source_key.nunique(),maki_species_exact=len(agg),maki_literature_guild_exact=int((guild.known & guild.mdd_id.notna()).sum()),maki_new_archive_aspect_ratio_species=int(agg.merge(q('select mdd_id,archive_aspect_ratio from int_global_functional_registry_v13'),on='mdd_id').archive_aspect_ratio.isna().sum()),supi_presence_rows=len(presence),supi_interaction_cells=len(ir),supi_positive_interaction_cells=int(ir.interaction_frequency.gt(0).sum()),supi_interaction_sum=int(ir.interaction_frequency.sum()),tier_a_forests=len(cov),tier_a_species_forest_new_coverage=int((cov.v15_ratio-cov.v14_ratio).sum()),new_tier_a_forests=0)
for obj,sql in b.execute("select name,sql from sqlite_master where sql is not null"):
 assert c.execute('select sql from sqlite_master where name=?',(obj,)).fetchone()[0]==sql,obj
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
if not a.fixture:
 assert frame=='int_default_frame_v9' and len(cov)==31
 assert c.execute('select count(*),count(distinct landscape_id) from int_default_frame_v9').fetchone()==(3491,50)
b.close();c.close()
for name,dd in [('new_digit_ratio_v15',new),('castillo_audit_v15',d),('maki_species_traits_v15',agg),('forest_digit_coverage_v15',cov),('regional_digit_source_v15',regional),('supi_layer_interactions_v15',ir),('digit_ratio_overlap_v15',over)]:dd.to_csv(out.parent/(name+'.csv'),index=False)
(out.parent/'result_v15.json').write_text(json.dumps(summary,indent=2,default=int)+'\n');print(json.dumps(summary,indent=2,default=int))
