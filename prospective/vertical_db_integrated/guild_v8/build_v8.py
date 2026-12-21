import sys,sqlite3,shutil,json
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parent
base,out=map(Path,sys.argv[1:3]);assert base.resolve()!=out.resolve()
shutil.copy2(base,out);b=sqlite3.connect(base);c=sqlite3.connect(out)
g=pd.read_sql('select * from int_guild_concept_v7',c)
e=pd.read_csv(P/'evidence.csv').fillna('')
unknown=g.guild_v7.eq('unknown');assert len(g)==312 and unknown.sum()==57
assert set(e.concept_key)<=set(g.loc[unknown,'concept_key'])
g['guild_v8']=g.guild_v7;g['status_v8']=g.status_v7;g['v8_modes']='';g['v8_evidence_n']=0
for i,r in g[unknown].iterrows():
 d=e[e.concept_key.eq(r.concept_key)];a=d[d.decision.eq('accept')]
 g.loc[i,'v8_evidence_n']=len(d)
 g.loc[i,'v8_modes']=';'.join(sorted(set(m for s in d.reported_modes for m in s.split(';') if m)))
 if len(a):
  assert a.typical_guild.nunique()==1 and r.prior_status!='conflict'
  g.loc[i,['guild_v8','status_v8']]=[a.typical_guild.iloc[0],'v8_'+a.evidence_type.iloc[0]]
assert g.loc[~unknown,'guild_v8'].equals(g.loc[~unknown,'guild_v7'])
source='https://ruffordorg.s3.amazonaws.com/media/project_reports/25283-1%20Detailed%20Final%20Report.pdf'
d=pd.read_csv(P/'dja_counts.csv');eff=pd.read_csv(P/'dja_effort.csv');h=eff.habitat.tolist()
assert len(d)==24 and not d.source_taxon.duplicated().any()
assert d[h].sum(axis=1).equals(d.published_total)
assert d[h].sum().tolist()==eff.published_total.tolist()
assert d[h].gt(0).sum().tolist()==eff.published_richness.tolist()
assert d.published_total.sum()==322 and eff.nights.sum()==84
counts=d.melt(id_vars='source_taxon',value_vars=h,var_name='habitat',value_name='count')
counts['source_url']=source;counts['locator']='Table 1 pp4-5';counts['scope']='pooled ground and canopy nets; auxiliary horizontal composition'
eff['source_url']=source;eff['scope']='published habitat totals; no stratum-specific effort; do not multiply aggregated effort quantities'
modes=pd.read_csv(P/'field_modes.csv');modes['scope']='behavioral examples; not capture counts; no dominant mode estimate'
tax=pd.read_csv(P/'taxonomy_alerts.csv');audit=pd.read_csv(P/'forest_audit.csv')
cov=pd.read_sql("select distinct landscape_id,concept_key from int_layer_obs where tier='A'",c).merge(g,on='concept_key',validate='m:1').groupby('landscape_id').agg(before=('guild_v7',lambda x:int(x.ne('unknown').sum())),after=('guild_v8',lambda x:int(x.ne('unknown').sum()))).reset_index()
for key,frame in [('guild_concept',g),('guild_evidence',e),('dja_habitat_counts',counts),('dja_habitat_effort',eff),('field_modes',modes),('taxonomy_alerts',tax),('forest_intake',audit),('tierA_coverage',cov)]:
 frame.to_sql('int_'+key+'_v8',c,index=False,if_exists='fail');frame.to_csv(P/(key+'_v8.csv'),index=False)
g[g.guild_v8.eq('unknown')].to_csv(P/'residual_v8.csv',index=False)
c.commit()
tables=[t[0] for t in b.execute("select name from sqlite_master where type='table'")]
for t in tables:
 assert b.execute('select sql from sqlite_master where name=?',(t,)).fetchone()==c.execute('select sql from sqlite_master where name=?',(t,)).fetchone()
 assert b.execute(f'SELECT * FROM "{t}" ORDER BY rowid').fetchall()==c.execute(f'SELECT * FROM "{t}" ORDER BY rowid').fetchall(),t
assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
res=dict(base_has_repo_census_v4='int_repo_scan' in tables,prior_tables_unchanged=len(tables),integrity='ok',classified=int(g.guild_v8.ne('unknown').sum()),remaining=int(g.guild_v8.eq('unknown').sum()),new_typical=int((unknown & g.guild_v8.ne('unknown')).sum()),new_evidence_keys=e.concept_key.nunique(),tierA_forests=len(cov),improved_tierA=int(cov.after.gt(cov.before).sum()),new_tierA=0,dja_taxa=len(d),dja_captures=int(counts['count'].sum()),dja_habitat_rows=len(counts),field_mode_rows=len(modes),taxonomy_alerts=len(tax),total_observation_rows=c.execute('select count(*) from int_layer_obs').fetchone()[0])
(P/'result.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
