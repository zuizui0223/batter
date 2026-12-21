import sys,sqlite3,shutil,json
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent
base,out=map(Path,sys.argv[1:3]); assert base.resolve()!=out.resolve()
shutil.copy2(base,out); b=sqlite3.connect(base); c=sqlite3.connect(out)
g=pd.read_sql('select * from int_guild_concept_v6',c)
e=pd.read_csv(P/'evidence.csv').fillna('')
unknown=g.guild_v6.eq('unknown'); assert len(g)==312 and unknown.sum()==59
assert set(e.concept_key)<=set(g.loc[unknown,'concept_key'])
g['guild_v7']=g.guild_v6;g['status_v7']=g.status_v6;g['v7_modes']='';g['v7_evidence_n']=0
for i,r in g[unknown].iterrows():
 d=e[e.concept_key.eq(r.concept_key)]; a=d[d.decision.eq('accept')]
 g.loc[i,'v7_evidence_n']=len(d)
 g.loc[i,'v7_modes']=';'.join(sorted(set(m for s in d.reported_modes for m in s.split(';') if m)))
 if len(a):
  assert a.typical_guild.nunique()==1 and r.prior_status!='conflict'
  g.loc[i,['guild_v7','status_v7']]=[a.typical_guild.iloc[0],'v7_'+a.evidence_type.iloc[0]]
assert g.loc[~unknown,'guild_v7'].equals(g.loc[~unknown,'guild_v6'])
# New original source: only explicit method captures. No conversion of triple-high net to literal canopy height.
mb=pd.read_csv(P/'mbam_methods.csv'); mb['source']='10.3161/15081109ACC2024.26.2.011'
assert not mb.duplicated(['source_taxon','camp','method']).any()
assert mb.groupby('source_taxon')['count'].sum().loc[['Megaloglossus woermanni','Rousettus aegyptiacus','Hypsignathus monstrosus']].tolist()==[11,10,3]
mb['admission']='auxiliary method counts; not independent paired forest; no unreported zeros'
camps=pd.read_csv(P/'mbam_camps.csv'); assert camps.paired_array.sum()==6
camps['source']=mb.source.iloc[0]
camps['effort_status']='published effort internally inconsistent; per-method observed hours unavailable'
camps['scope']='same massif campaign; not independent validation forests'
# Existing source, normalize effort and distinguish agriculture from forest.
p=pd.read_sql('select * from v5_polillo_source_counts',c)
panels=[]; rows=[]
for code,hab,ge,ue,te,counts in [('P1','agroforest',72,32,12,[77,29,32]),('P2','secondary forest',64,32,8,[20,27,8]),('P3','primary forest',64,32,12,[17,35,31])]:
 cols=[code+'_'+k for k in ['GN','SC','TT']]
 assert p[cols].sum().tolist()==counts
 for _,r in p.iterrows():
  l,u,t=map(int,r[cols]); denom=l/ge+u/ue
  rows.append(dict(panel=code,habitat=hab,source_taxon=r.taxon_original,ground=l,subcanopy=u,tunnel=t,ground_effort=ge,subcanopy_effort=ue,tunnel_effort=te,upper_rate_fraction=(u/ue)/denom if denom else None,scope='derived from existing source table; same campaign'))
 panels.append(dict(panel=code,habitat=hab,ground=counts[0],subcanopy=counts[1],tunnel=counts[2],ground_effort=ge,subcanopy_effort=ue,tunnel_effort=te,upper_rate_fraction=(counts[1]/ue)/(counts[0]/ge+counts[1]/ue)))
poly=pd.DataFrame(rows);pp=pd.DataFrame(panels)
# Existing Nigeria 2019 source; only canopy-only records can be allocated by exact method.
n=pd.read_sql('select * from macro_nigeria2019_site_corrected',c)
ne=pd.read_sql('select * from macro_nigeria2019_effort',c)
nr=[]
for site in ['A2','B2']:
 eff=ne[ne.site.eq(site)].iloc[0]
 assert pd.isna(eff.ground_net_nights) and eff.canopy_net_nights>0
 for _,r in n.iterrows():
  x=pd.to_numeric(r[site],errors='coerce')
  if pd.notna(x) and x>0:
   nr.append(dict(site=site,source_taxon=r.taxon_original,canopy_count=int(x),canopy_net_nights=eff.canopy_net_nights,scope='exact canopy-only site count; no lower effort; derived from existing source'))
nc=pd.DataFrame(nr); assert nc.groupby('site').canopy_count.sum().to_dict()=={'A2':8,'B2':4}
cov=pd.read_sql("select distinct landscape_id,concept_key from int_layer_obs where tier='A'",c).merge(g,on='concept_key',validate='m:1').groupby('landscape_id').agg(before=('guild_v6',lambda x:int(x.ne('unknown').sum())),after=('guild_v7',lambda x:int(x.ne('unknown').sum()))).reset_index()
audit=pd.read_csv(P/'forest_audit.csv')
for key,frame in [('guild_concept',g),('guild_evidence',e),('mbam_method_counts',mb),('mbam_camp_metadata',camps),('polillo_effort_comparison',poly),('polillo_panel_comparison',pp),('nigeria_canopy_only',nc),('forest_intake',audit),('tierA_coverage',cov)]:
 frame.to_sql('int_'+key+'_v7',c,index=False,if_exists='fail'); frame.to_csv(P/(key+'_v7.csv'),index=False)
g[g.guild_v7.eq('unknown')].to_csv(P/'residual_v7.csv',index=False)
c.commit()
tables=[t[0] for t in b.execute("select name from sqlite_master where type='table'")]
for t in tables:
 assert b.execute('select sql from sqlite_master where name=?',(t,)).fetchone()==c.execute('select sql from sqlite_master where name=?',(t,)).fetchone()
 assert b.execute(f'SELECT * FROM "{t}" ORDER BY rowid').fetchall()==c.execute(f'SELECT * FROM "{t}" ORDER BY rowid').fetchall(),t
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
res=dict(base_has_repo_census_v4='int_repo_scan' in tables,prior_tables_unchanged=len(tables),integrity='ok',classified=int(g.guild_v7.ne('unknown').sum()),remaining=int(g.guild_v7.eq('unknown').sum()),new_typical=int((unknown & g.guild_v7.ne('unknown')).sum()),new_evidence_keys=e.concept_key.nunique(),tierA_forests=len(cov),improved_tierA=int(cov.after.gt(cov.before).sum()),new_tierA=0,mbam_aux_taxa=mb.source_taxon.nunique(),mbam_aux_captures=int(mb['count'].sum()),mbam_method_rows=len(mb),mbam_paired_camps=int(camps.paired_array.sum()),polillo_derived_panels=len(pp),nigeria_exact_canopy_captures=int(nc.canopy_count.sum()),total_observation_rows=c.execute('select count(*) from int_layer_obs').fetchone()[0])
(P/'result.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
