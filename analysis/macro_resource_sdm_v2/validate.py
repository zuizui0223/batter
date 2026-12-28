from pathlib import Path
import gzip,json
import pandas as pd,numpy as np
P=Path(__file__).parent;V1=P.parent/'macro_resource_sdm_v1'
c=pd.read_csv(P/'analysis_cells.csv')
q=pd.read_csv(P/'prey_cell_counts.csv.gz')
coarse=pd.read_csv(V1/'prey_cell_counts.csv.gz')
prey=pd.read_csv(P/'prey_candidates.csv')
with gzip.open(P/'gbif_cell_receipts.jsonl.gz','rt') as f:rr=[json.loads(x) for x in f]
assert len(rr)==len(pd.read_csv(P/'cells.csv'))
rec={r['cell']:r for r in rr if r['ok']}
assert len(q)==len(prey)*len(rec)
assert set(q.cell)==set(rec)
for cell,g in q.groupby('cell'):
 r=rec[cell]
 assert int(g.records.sum())==r['total']
 assert {str(k):v for k,v in zip(g.taxonID,g.records) if v>0}==r['counts']
assert set(c.cell)<=set(rec)
# Boundary/timing diagnostic, not equality: children are a subset and not all four are queried.
nest=q.merge(c[['cell','parent']],on='cell').merge(coarse.rename(columns={'cell':'parent','records':'parent_records'}),on=['parent','taxonID'])
v=nest[nest.records>nest.parent_records]
pd.DataFrame([{'paired_prey_cell_rows':len(nest),'child_gt_parent_rows':len(v),'max_excess':int((v.records-v.parent_records).max()) if len(v) else 0}]).to_csv(P/'nested_count_audit.csv',index=False)
# all arms on identical panel x bat x child supports, verified distinct held geography
p=pd.concat([pd.read_csv(f,float_precision='round_trip') for f in sorted(P.glob('held_predictions_*.csv.gz'))],ignore_index=True)
assert p.p.between(0,1).all()
assert not p.duplicated(['panel','bat','cell','model']).any()
assert p.groupby(['panel','bat','cell']).y.nunique().eq(1).all()
assert p.groupby('cell').block.nunique().eq(1).all()
assert p.merge(c[['cell','block']],on='cell',suffixes=('','_check')).eval('block == block_check').all()
ns={'rep_exact':4,'paired_exact':5,'conditional_exact':5,'rep_trait':4,'paired_trait_raw':7,'conditional_incidence':7,'conditional_logcount':7}
for panel,n in ns.items():
 g=p[p.panel.eq(panel)]
 assert g.groupby(['bat','cell']).model.nunique().eq(n).all()
 assert g.groupby(['bat','model']).cell.nunique().ge(10).all()
 # compare macro scores to recomputed rounded probabilities
 g=g.copy();g['loss']=-(g.y*np.log(g.p.clip(1e-9,1-1e-9))+(1-g.y)*np.log((1-g.p).clip(1e-9,1-1e-9)))
 s=g.groupby(['bat','model']).loss.mean().reset_index()
 t=pd.read_csv(P/'species_scores.csv').query('panel==@panel').merge(s,on=['bat','model'])
 assert np.allclose(t.loss,t.logloss,atol=1e-8)
print('PASS',len(c),'cells',len(rec),'successful API receipts',len(q),'prey-cell count rows',len(p),'held-model predictions; child>parent rows',len(v))
