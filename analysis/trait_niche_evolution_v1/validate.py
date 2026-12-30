import pandas as pd,numpy as np,xml.etree.ElementTree as ET
from scipy.stats import pearsonr
from scipy.linalg import helmert
ET.parse('comparison.svg')
d=pd.read_csv('panel.csv',index_col=0);p=np.load('matched.npz');keys=p['keys'];trees=p['C']
m=pd.read_csv('members.csv');assert set(keys)==set(m.species)
assert len(trees)==20 and not m.duplicated().any()
assert pd.isna(d.loc['lampronycteris_brachyotis','voice_long'])
s=pd.read_csv('summary.csv');b=pd.read_csv('bivariate.csv.gz')
assert len(s.drop_duplicates(['cohort','trait','niche']))==178
assert len(b)==len(s)*20
a=s.query("panel=='capture' and trait=='finger'").iloc[0]
assert a.n==33 and a.BM_min>0 and a.q_panel<.05 and a.q_all>.05
for k in ('split','adjusted'):
 r=pd.read_csv(k+'.csv');assert len(r)==220 and r.converged.all()
 assert r[['LR_phylo','LR_independent']].min().min()>-1e-4
# Check every BM pair against independently whitened root-free Helmert contrasts.
for label,g in b.groupby('panel'):
 q=d.loc[m[m.panel==label].species]
 ids=pd.Index(keys).get_indexer(q.index);h=helmert(len(q))
 for j,o in g.groupby('tree'):
  c=trees[j][np.ix_(ids,ids)];W=np.linalg.solve(np.linalg.cholesky(h@c@h.T),h)
  x=W@q[o.trait].values;y=W@q[o.niche].values
  assert np.allclose((x*y).sum(0)/np.sqrt((x*x).sum(0)*(y*y).sum(0)),o.BM_r,atol=1e-6)
print('validated',len(b),'BM pairs on 20 trees and 440 covariance fits')
