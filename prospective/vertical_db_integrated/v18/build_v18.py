"""Append original Kenyan/Malagasy Miniopterus adult wing bones, separate metacarpal proxy."""
import sys,pathlib,sqlite3,shutil,hashlib,json,base64,io
import pandas as pd
base,out=map(pathlib.Path,sys.argv[1:3]);assert base.resolve()!=out.resolve();out.parent.mkdir(parents=True,exist_ok=True)
root=pathlib.Path(__file__).parent;raw=root/'v3catno_tibia_wings_new_analysis_2025.csv'
manifest=json.loads((root/'miniopterus_source_manifest.json').read_text())
source_bytes=base64.b64decode((root/(raw.name+'.b64')).read_text().strip(),validate=True)
sha=hashlib.sha256(source_bytes).hexdigest()
assert sha==next(x['sha256'] for x in manifest['files'] if x['name']==raw.name)
d=pd.read_csv(io.BytesIO(source_bytes));assert len(d)==206 and d.catno.is_unique and d.taxon.nunique()==21
assert d[['tib','d2m','d3m','d3p1','d3p2','d4m','d5m']].gt(0).all().all()
d['country_original']=d.country;d['country']=d.country.replace({'Madagasc':'Madagascar'})
assert set(d.country)=={'Kenya','Madagascar'}
d['mdd_key']='miniopterus_'+d.taxon
shutil.copy2(base,out);b=sqlite3.connect(base);c=sqlite3.connect(out)
m=pd.read_sql_query('select mdd_key,id,extinct from int_mdd_chiroptera_species_v11',c);ids=m[m.extinct.eq(0)].set_index('mdd_key').id
alert=pd.read_sql_query('select concept_key,current_key,alert from int_species_current where alert is not null',c)
blocked=set(alert.concept_key)|set(alert.current_key)
d['mdd_id']=d.mdd_key.map(ids).where(~d.mdd_key.isin(blocked))
d['status']=d.mdd_id.notna().map({True:'exact_extant_mdd',False:'unresolved_source_clade_or_alert'})
d['metacarpal3_over_metacarpal5']=d.d3m/d.d5m
d['digit3_measured_segments_sum_mm']=d.d3m+d.d3p1+d.d3p2
d['full_digit3_over_digit5']=None
d['source_doi']=manifest['doi'];d['measurement_scope']='adult wing bones; metacarpal ratio only; D5 phalanges unavailable'
d.to_sql('int_miniopterus_specimen_wing_v18',c,index=False,if_exists='fail')
s=d.groupby(['country','taxon','status'],dropna=False).agg(n=('catno','size'),mdd_id=('mdd_id','first'),metacarpal_ratio_mean=('metacarpal3_over_metacarpal5','mean'),metacarpal_ratio_sd=('metacarpal3_over_metacarpal5','std'),metacarpal3_mean=('d3m','mean'),metacarpal5_mean=('d5m','mean')).reset_index()
s['source_doi']=manifest['doi'];s['scope']='mean individual metacarpal ratio; not full digit ratio'
s.to_sql('int_miniopterus_taxon_wing_v18',c,index=False,if_exists='fail')
r=pd.read_sql_query('select * from int_global_functional_registry_v16',c)
rs=s[s.mdd_id.notna()][['mdd_id','n','metacarpal_ratio_mean','metacarpal_ratio_sd']].rename(columns={'n':'miniopterus_specimens','metacarpal_ratio_mean':'miniopterus_metacarpal_ratio','metacarpal_ratio_sd':'miniopterus_metacarpal_ratio_sd'})
assert rs.mdd_id.is_unique
r=r.merge(rs,on='mdd_id',how='left',validate='1:1')
r.to_sql('int_global_functional_registry_v18',c,index=False,if_exists='fail')
pd.DataFrame([dict(doi=manifest['doi'],sha256=sha,filename=raw.name,license='CC-BY-4.0',scope='Briones et al. 2026 original adult Miniopterus measurements',artifact_id=17423419988)]).to_sql('int_miniopterus_source_v18',c,index=False,if_exists='fail')
for obj,sql in b.execute("select name,sql from sqlite_master where sql is not null"):
 assert c.execute('select sql from sqlite_master where name=?',(obj,)).fetchone()[0]==sql,obj
frame=c.execute('select count(*),count(distinct landscape_id) from int_default_frame_v9').fetchone()
assert frame==(3491,50)
tierA=c.execute("select count(distinct landscape_id) from int_default_frame_v9 where tier='A'").fetchone()[0];assert tierA==31
assert c.execute('pragma integrity_check').fetchone()[0]=='ok';c.commit()
res=dict(specimens=len(d),source_taxa=len(s),exact_species=int(rs.mdd_id.nunique()),exact_specimens=int(d.mdd_id.notna().sum()),unresolved_clades=int(s.mdd_id.isna().sum()),proxy_without_full_ratio=int((r.miniopterus_metacarpal_ratio.notna()&r.audit_safe_ratio.isna()).sum()),full_digit_ratios=int(r.candidate_ratio.notna().sum()),audit_safe_full_digit_ratios=int(r.audit_safe_ratio.notna().sum()),vertical_landscapes=frame[1],tierA_forests=tierA,new_tierA_forests=0,regional_occurrence_table_present=bool(c.execute("select 1 from sqlite_master where name='int_bulk_gbif_regional_occurrence_v12'").fetchone()),source_sha256=sha)
(out.parent/'result_v18.json').write_text(json.dumps(res,indent=2)+'\n');s.to_csv(out.parent/'miniopterus_taxon_wing_v18.csv',index=False);print(json.dumps(res,indent=2))
