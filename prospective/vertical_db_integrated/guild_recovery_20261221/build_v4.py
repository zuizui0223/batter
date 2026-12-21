"""Add source-native guild evidence without altering earlier data or promoting candidate forests."""
import sys,sqlite3,shutil,json
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent
base,out=map(Path,sys.argv[1:3])
assert base.resolve()!=out.resolve()
shutil.copy2(base,out)
c=sqlite3.connect(out)
g=pd.read_sql('select * from int_guild_concept order by concept_key',c)
a=pd.read_csv(P/'afrobat_matched.csv').set_index('concept_key')
e=pd.read_csv(P/'elton_matched.csv').set_index('concept_key')
beh=['Flycatching','Gleaning','Hawking','Trawling','Hovering','Perching']
food=['Insectivorous','Frugivorous','Nectarivorous','Carnivorous']
diet=['Diet-Inv','Diet-Vend','Diet-Vect','Diet-Vfish','Diet-Vunk','Diet-Scav','Diet-Fruit','Diet-Nect','Diet-Seed','Diet-PlantO']
old_food={'fruit':'fruit','nectar':'nectar','aerial':'invertebrate','animal_glean':'animal_unspecified','flutter':'invertebrate','trawl':'animal_unspecified','blood':'blood','omnivore':'mixed'}
rows=[]
for r in g.itertuples(index=False):
 k=r.concept_key
 z=dict(concept_key=k,prior_guild=r.guild,prior_status=r.status,prior_source_keys=r.source_keys,updated_guild=r.guild,updated_status=r.status,trophic_guild=old_food.get(r.guild,'unknown'),trophic_evidence=r.status if r.guild!='unknown' else 'none',behavior_modes='',mode_evidence=r.status if r.status=='direct_mode' else 'none',afrobat_typical_food='',afrobat_typical_modes='',afrobat_mode_complete=False,elton_dominant='',elton_certainty='',elton_food_total=None,taxonomy_flag='',decision='')
 if r.status not in ('unresolved','conflict'):
  if r.status=='direct_mode' and r.guild in ('aerial','animal_glean','flutter','trawl'):z['behavior_modes']=r.guild
  rows.append(z);continue
 if k in a.index:
  x=a.loc[k]; fs=[f for f in food if x[f]==2]; ms=[f.lower() for f in beh if x[f]==2]
  z.update(afrobat_typical_food=';'.join(fs),afrobat_typical_modes=';'.join(ms),afrobat_mode_complete=bool(x[beh].notna().all()))
  if fs:
   cats={'Insectivorous':'invertebrate','Frugivorous':'fruit','Nectarivorous':'nectar','Carnivorous':'vertebrate'}
   z.update(trophic_guild=cats[fs[0]] if len(fs)==1 else 'mixed',trophic_evidence='afrobat_preimputation')
  if ms:
   z.update(behavior_modes=';'.join(ms),mode_evidence='afrobat_preimputation_complete' if z['afrobat_mode_complete'] else 'afrobat_preimputation_partial')
  if r.status!='conflict':
   if fs==['Frugivorous'] and x[food].notna().all(): z.update(updated_guild='fruit',updated_status='afrobat_trophic')
   elif fs==['Nectarivorous'] and x[food].notna().all(): z.update(updated_guild='nectar',updated_status='afrobat_trophic')
   elif fs==['Insectivorous'] and z['afrobat_mode_complete'] and len(ms)==1 and ms[0] in ('hawking','gleaning','trawling'):
    z.update(updated_guild={'hawking':'aerial','gleaning':'animal_glean','trawling':'trawl'}[ms[0]],updated_status='afrobat_single_mode')
 if k in e.index:
  x=e.loc[k]; vals=x[diet]; sums=[vals.iloc[0],vals.iloc[1:5].sum(),vals.iloc[5],vals.iloc[6],vals.iloc[7],vals.iloc[8:10].sum()]
  cats=['invertebrate','vertebrate','scavenging','fruit','nectar','other_plant']
  z['elton_certainty']=str(x['Diet-Certainty'])
  if vals.notna().all() and abs(vals.sum()-100)<1e-7:
   dom=cats[sums.index(max(sums))] if max(sums)>50 else 'mixed'
   z.update(elton_dominant=dom,elton_food_total=float(vals.sum()))
   if z['trophic_guild']=='unknown':
    z.update(trophic_guild=dom,trophic_evidence='elton_'+z['elton_certainty'])
   if r.status!='conflict' and z['updated_guild']=='unknown' and dom in ('fruit','nectar') and z['elton_certainty']=='ABC' and k not in a.index:
    z.update(updated_guild=dom,updated_status='elton_ABC_trophic')
 if k in ['molossus_sp','neoeptesicus_cf_orinocensis','rhinolophus_altilolus']: z['taxonomy_flag']='unresolved identification; no fuzzy match'
 if r.status=='conflict': z['decision']='prior guild conflict retained'
 elif z['updated_guild']!='unknown': z['decision']='comparable guild added'
 elif z['behavior_modes']: z['decision']='behavior evidence retained without forced single guild'
 elif z['trophic_guild']!='unknown': z['decision']='diet only; behavior not inferred'
 else: z['decision']='unresolved'
 rows.append(z)
z=pd.DataFrame(rows)
assert len(z)==312 and z.concept_key.is_unique
u=z[z.prior_status.isin(['unresolved','conflict'])].copy()
assert len(u)==134
assert z.loc[z.concept_key.eq('myotis_albescens'),'updated_guild'].iloc[0]=='unknown'
z.to_csv(P/'guild_concept_v4.csv',index=False)
u.to_csv(P/'guild_additions.csv',index=False)
obs=pd.read_sql("select distinct landscape_id,concept_key,method from int_layer_obs where tier='A'",c)
land=pd.read_sql("select landscape_id,country,region from int_landscape",c)
o=obs.merge(z,on='concept_key',how='left',validate='m:1').merge(land,on='landscape_id',how='left',validate='m:1')
cov=[]
for f,d in o.groupby('landscape_id'):
 d=d.drop_duplicates('concept_key')
 p=d.prior_status.isin(['direct_mode','direct_trophic']); n=p|d.updated_status.isin(['afrobat_single_mode','afrobat_trophic','elton_ABC_trophic'])
 t=d.trophic_guild.ne('unknown')&~d.trophic_evidence.isin(['elton_D1','elton_D2','genus_consensus_only','none'])
 cov.append(dict(landscape_id=f,country=d.country.iloc[0],region=d.region.iloc[0],species_keys=len(d),prior_non_genus_guild=int(p.sum()),new_non_genus_guild=int(n.sum()),trophic_non_D_non_genus=int(t.sum()),new_behavior_evidence=int(d.mode_evidence.str.startswith('afrobat').sum()),distinct_non_genus_guilds=int(d.loc[n,'updated_guild'].nunique())))
cov=pd.DataFrame(cov);cov.to_csv(P/'forest_guild_coverage.csv',index=False)
audit=pd.read_csv(P/'forest_intake.csv')
for name,data in [('int_afrobat_guild_source_v4',a.reset_index()),('int_elton_diet_source_v4',e.reset_index()),('int_guild_concept_v4',z),('int_forest_guild_coverage_v4',cov),('int_forest_intake_v4',audit)]:
 data.to_sql(name,c,index=False,if_exists='fail')
c.commit()
# Verify EVERY prior table row and schema by ordered row comparison (no modification).
b=sqlite3.connect(base)
tables=[x[0] for x in b.execute("select name from sqlite_master where type='table'")]
for t in tables:
 assert b.execute('select sql from sqlite_master where name=?',(t,)).fetchone()==c.execute('select sql from sqlite_master where name=?',(t,)).fetchone(),t
 assert b.execute(f'SELECT * FROM "{t}" ORDER BY rowid').fetchall()==c.execute(f'SELECT * FROM "{t}" ORDER BY rowid').fetchall(),t
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
r=dict(target_keys=len(u),prior_status=g.status.value_counts().to_dict(),afrobat_matches=len(a),elton_matches=len(e),union_matched=len(set(a.index)|set(e.index)),new_comparable_guild=int(u.updated_guild.ne('unknown').sum()),new_behavior_evidence=int(u.mode_evidence.str.startswith('afrobat').sum()),new_diet_any=int(u.trophic_guild.ne('unknown').sum()),new_diet_non_D=int((u.trophic_guild.ne('unknown')&~u.trophic_evidence.isin(['elton_D1','elton_D2'])).sum()),decisions=u.decision.value_counts().to_dict(),updated_status=z.updated_status.value_counts().to_dict(),total_non_genus_comparable=int(z.updated_status.isin(['direct_mode','direct_trophic','afrobat_single_mode','afrobat_trophic','elton_ABC_trophic']).sum()),all_comparable_including_genus=int(z.updated_guild.ne('unknown').sum()),candidate_landscapes=len(audit),new_tier_A_landscapes=0,tier_A_landscapes=len(cov),tier_A_species_keys=int(obs.concept_key.nunique()),tier_A_landscapes_with_new_guild=int((cov.new_non_genus_guild>cov.prior_non_genus_guild).sum()),tier_A_landscapes_at_least_two_non_genus_guilds=int((cov.distinct_non_genus_guilds>=2).sum()),unchanged_prior_tables=len(tables),integrity_check='ok',landscape_registry_rows=c.execute('select count(*) from int_landscape').fetchone()[0],observed_landscapes=c.execute('select count(distinct landscape_id) from int_layer_obs').fetchone()[0],observations=c.execute('select count(*) from int_layer_obs').fetchone()[0])
(P/'result.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
