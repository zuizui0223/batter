import pandas as pd,numpy as np
s=pd.read_csv('scores.csv')
assert not s.duplicated(['forest','method','model','key']).any()
assert s.q.between(0,1).all()
for k,d in s.groupby('model'):
 assert d.obs.count()==253 and d.forest.nunique()==20 and (d.H>0).sum()==622
 assert d.query('H>0').obs.count()==213
 for (f,m),p in d.groupby(['forest','method']):
  seen=set(d[(d.method==m)&(d.forest!=f)&d.obs.notna()].key)
  assert set(p[p.H>0].key)<=seen
l=pd.read_csv('layers.csv')
assert len(l)==22*2*5*4
assert (l.hi>=l.lo).all()
pairs=pd.read_csv('pairs.csv').query('pool=="matched"')
assert (pairs[['D3','integrated','wing','additive','history_only']].max(axis=1)<=pairs.D2+1e-9).all()
for name in ['partner','local','reversal']:
 a=pd.read_csv(name+'.csv')
 assert (a.recovered<=a.observed_flips).all()
 assert (a.accuracy.between(0,1)).all()
print('Checks passed')
