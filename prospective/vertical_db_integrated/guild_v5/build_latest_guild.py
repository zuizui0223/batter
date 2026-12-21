"""Add source-checked guild update and regional partial-ID evidence on either v4+guild overlay or later replay."""
import sys,json,sqlite3,shutil
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent
base,out=map(Path,sys.argv[1:3])
assert base.resolve()!=out.resolve()
shutil.copy2(base,out)
c=sqlite3.connect(out); b=sqlite3.connect(base)
read=lambda t:pd.read_sql(f'select * from {t}',c)
g=read('int_guild_concept_v4'); ev=pd.read_csv(P/'species_evidence.csv').fillna('')
unknown=g.updated_guild.eq('unknown')
assert len(g)==312 and unknown.sum()==91 and g.concept_key.is_unique
assert set(ev.concept_key)<=set(g.loc[unknown,'concept_key'])
g['guild_v5']=g.updated_guild;g['status_v5']=g.updated_status
g['v5_added_modes']='';g['v5_evidence_count']=0;g['v5_decision']='prior classification unchanged'
for i,r in g[unknown].iterrows():
 d=ev[ev.concept_key.eq(r.concept_key)]
 g.loc[i,'v5_evidence_count']=len(d)
 g.loc[i,'v5_added_modes']=';'.join(sorted(set(m for s in d.reported_modes for m in s.split(';') if m)))
 a=d[d.decision.eq('accept')]
 if len(a) and a.typical_guild.nunique()==1 and r.prior_status!='conflict':
  g.loc[i,['guild_v5','status_v5','v5_decision']]=[a.typical_guild.iloc[0],'v5_'+a.evidence_type.iloc[0],'source-supported typical guild; not exclusive']
 elif len(d):g.loc[i,'v5_decision']='evidence retained; unresolved or mixed'
 else:g.loc[i,'v5_decision']='no new reliable source in this round'
# Keep contradictory or historical ambiguous evidence separate; no inference from morphology.
assert g.loc[g.concept_key.eq('myotis_albescens'),'guild_v5'].iloc[0]=='unknown'
assert (g.loc[~unknown,'guild_v5']==g.loc[~unknown,'updated_guild']).all()
# Nigeria: original printed totals vs original existing transcribed species rows, do not silently fix.
n=read('v5_nigeria_source_counts'); totals={'harp':1065,'ground':15,'canopy':61};effort={'harp':8693.5,'ground':967.4,'canopy':1842.3}
nr=pd.DataFrame([dict(method=k,effort=effort[k],effort_unit='trap_hour' if k=='harp' else 'm2h',row_sum=int(n[k].sum()),printed_total=v,discrepancy=int(n[k].sum())-v,source='https://doi.org/10.3161/15081109ACC2021.23.2.004',locator='Table 1',scope='Afi and Cross River pooled; not independent forest',status='quarantined discrepancy' if n[k].sum()!=v else 'source effort recovered; pooled only') for k,v in totals.items()])
# Explicit taxonomic spelling correction retained in evidence only.
# Duco: combine only same habitat margins (NOT region-specific). Sharp elementary bounds without assumptions.
sp=read('v4_duco_species_margins'); layers=read('v4_duco_layer_margins')
bounds=[]
for hab,suffix in [('forest_fragment','fragment'),('reforestation','reforestation')]:
 dd=layers[layers.habitat.eq(hab)].set_index('layer'); L,U=int(dd.loc['lower','count']),int(dd.loc['upper','count']); le,ue=dd.loc['lower','effort_m2h'],dd.loc['upper','effort_m2h']
 totals_sp=sp['luzon_'+suffix]+sp['mindanao_'+suffix];assert totals_sp.sum()==L+U
 for tax,num in zip(sp.taxon_original,totals_sp):
  if num<=0:continue
  lo=max(0,int(num)-L);hi=min(int(num),U)
  # Upper richness equals all species in habitat: every observed species occurred upper.
  if dd.loc['upper','richness']==(totals_sp>0).sum():lo=max(lo,1)
  q=lambda u:(u/ue)/(u/ue+(num-u)/le)
  bounds.append(dict(habitat=hab,taxon_original=tax,total=int(num),upper_count_min=lo,upper_count_max=hi,upper_rate_fraction_min=q(lo),upper_rate_fraction_max=q(hi),direction='upper' if q(lo)>.5 else 'lower' if q(hi)<.5 else 'unidentified',source='Duco et al 2023 Tables 2,4',scope='Luzon+Mindanao pooled; marginal constraints; not observed joint counts'))
z=pd.DataFrame(bounds)
audit=pd.read_csv(P/'forest_audit.csv')
cov0=pd.read_sql("select distinct landscape_id,concept_key from int_layer_obs where tier='A'",c).merge(g,on='concept_key',validate='m:1')
cov=cov0.groupby('landscape_id').agg(n_keys=('concept_key','size'),before=('updated_guild',lambda x:int(x.ne('unknown').sum())),after=('guild_v5',lambda x:int(x.ne('unknown').sum()))).reset_index()
g.to_csv(P/'guild_concept_v5.csv',index=False);g[unknown].to_csv(P/'residual91.csv',index=False);nr.to_csv(P/'nigeria_effort_recovery.csv',index=False);z.to_csv(P/'duco_partial_bounds.csv',index=False);cov.to_csv(P/'tierA_guild_coverage.csv',index=False)
for k,d in [('int_guild_evidence_v5',ev),('int_guild_concept_v5',g),('int_nigeria_effort_recovery_v5',nr),('int_duco_partial_bounds_v5',z),('int_forest_intake_v5',audit),('int_tierA_guild_coverage_v5',cov)]: d.to_sql(k,c,index=False,if_exists='fail')
c.commit()
tables=[x[0] for x in b.execute("select name from sqlite_master where type='table'")]
for t in tables:
 assert b.execute('select sql from sqlite_master where name=?',(t,)).fetchone()==c.execute('select sql from sqlite_master where name=?',(t,)).fetchone(),t
 assert b.execute(f'SELECT * FROM "{t}" ORDER BY rowid').fetchall()==c.execute(f'SELECT * FROM "{t}" ORDER BY rowid').fetchall(),t
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
r=dict(base_has_repo_census_v4='int_repo_scan' in tables,prior_tables_unchanged=len(tables),integrity='ok',target_keys=int(unknown.sum()),new_source_keys=int(g.loc[unknown,'v5_evidence_count'].gt(0).sum()),new_typical_guilds=int(g.loc[unknown,'guild_v5'].ne('unknown').sum()),new_mode_evidence_keys=int(g.loc[unknown,'v5_added_modes'].ne('').sum()),legacy_guild_known=int(g.guild_v5.ne('unknown').sum()),remaining_unknown=int(g.guild_v5.eq('unknown').sum()),old_genus_consensus=int(g.prior_status.eq('genus_consensus_only').sum()),newly_improved_tierA_forests=int(cov.after.gt(cov.before).sum()),tierA_forests=len(cov),new_tierA_forests=0,nigeria_row_sums={k:int(n[k].sum()) for k in totals},nigeria_printed_totals=totals,duco_bound_records=len(z),duco_identified_upper=int(z.direction.eq('upper').sum()),duco_identified_lower=int(z.direction.eq('lower').sum()),total_observation_rows=c.execute('select count(*) from int_layer_obs').fetchone()[0])
(P/'result.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
