from pathlib import Path
import pandas as pd,numpy as np
P=Path(__file__).resolve().parent
o=pd.read_csv(P/'matched_comparisons.csv');m=pd.read_csv(P/'membership.csv.gz');x=pd.read_csv(P/'deletions.csv.gz')
keys=['source','guild','method','nmin','traits','mode']
assert len(o)==96 and not o.duplicated(keys).any()
assert o.status.value_counts().to_dict()=={'coverage':64,'fit':25,'rank':7}
f=o[o.status=='fit']
assert len(m)==f.rows.sum()
for _,r in f.iterrows():
 q=m
 for k in keys:q=q[q[k]==r[k]]
 assert len(q)==r.rows and q.bat.nunique()==r.species and q.landscape_id.nunique()==r.forests
 assert not q.duplicated(['unit','bat']).any()
 assert q.groupby('unit').bat.nunique().min()>=2
 assert r.contrast_rank-r.full_rank>=3
for name in ['fricke_tree','neobat_tree','fricke_plant_family','arthropod_order']:
 a=f[(f.source==name)&(~f.traits)&(f.nmin==5)&(f['mode']=='equal_1d')]
 assert len(a)==1 and a.food_minus_climate_adj.iloc[0]>0
 q=x[(x.source==name)&(~x.traits)&(x.nmin==5)&(x['mode']=='equal_1d')]
 assert len(q)>0 and q.status.eq('fit').all() and q.food_minus_climate_adj.gt(0).all()
 b=m[(m.source==name)&(~m.traits)&(m.nmin==5)]
 assert set(map(tuple,b[b['mode']=='full'][['unit','bat']].values))==set(map(tuple,b[b['mode']=='equal_1d'][['unit','bat']].values))
print('PASS: 96 configurations, exact common membership, minimum contrast-rank gate, 4 primary equal-dimension deletion directions.')
