import pandas as pd,numpy as np
from scipy.stats import false_discovery_control
s=pd.read_csv('species.csv')
c=pd.read_csv('grid.csv.gz')
assert len(c)==14470 and len(s)==369
for j in ['30','50','70']:
 assert (c['matched'+j]<=c['wood'+j]+1e-6).all()
 assert s['mean'+j].dropna().between(0,100).all()
assert (s.cells30>=s.cells50).all() and (s.cells50>=s.cells70).all()
f=pd.read_csv('fits.csv.gz')
assert f.groupby(['panel','response','model','term']).size().eq(20).all() and np.isfinite(f.b).all()
a=f.query('panel=="all" and model in ["rain trees mean50","rain trees short50","rain trees spread50"] and term in ["mean50","short50","spread50"]').copy()
a['q']=a.groupby('tree').p.transform(lambda v:false_discovery_control(v))
print(a.groupby(['response','term','n'])[['b','p','q']].median().round(4))
a.groupby(['response','term','n'])[['b','p','q']].median().to_csv('tests.csv')
s.groupby(pd.qcut(s.mean50,4,labels=False))[['freq','mean50','spread50','rain','trees','rh']].agg(['size','mean']).to_csv('quartiles.csv')
print(s[['freq','mean50','spread50','short50','rain','trees','rh']].corr().round(2))
