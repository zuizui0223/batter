import pandas as pd,numpy as np
q=pd.read_csv('sample.csv')
raw=pd.read_csv('comparison.csv')
assert np.allclose(q['wing.1'],raw.wing_diff) and np.allclose(q['kin.1'],raw.phylo)
q=q[(q.same==1)&q.f.isin(pd.read_csv('profiles.csv').f)].copy()
q=q[q.groupby('pair').pair.transform('size')>=2].copy()
q=q['f panel method pair a b gap change range duration wing.1 freq size kin.1 overlap same fruit resource15 rh99_5km'.split()].copy()
q['pair']=pd.factorize(q.pair)[0]
sp=sorted(set(q.a)|set(q.b))
for c in ['a','b']:q[c]=q[c].map(dict(zip(sp,range(len(sp)))))
q.to_csv('design.csv',index=False)
