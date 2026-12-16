import numpy as np,pandas as pd
d=pd.read_table('scores15.tsv').query("scope=='all' and C==1")
p=pd.read_table('predictions15.tsv.gz')
p['loss']=-np.log(np.where(p.truth,p.prob,1-p.prob))
k=['scale','model','colony','round']
a=p.groupby(k).loss.mean()
assert len(a)==64 and np.allclose(a,d.set_index(k).loc[a.index,'loss'],rtol=1e-10)
s=d.groupby(['scale','model','colony'])[['loss','brier','AP']].mean().groupby(level=[0,1]).mean()
s.to_csv('summary15.tsv',sep='\t')
print(s.round(7))
v=pd.read_table('permutations15.tsv')
for j,q in v.groupby('scale'):
 assert len(q)==72 and q.mapping.nunique()==72 and np.isclose(q[q.observed].loss.iloc[0],s.loc[(j,'both'),'loss'])
g=pd.read_table('gains15.tsv')
assert np.allclose(g.query("omit==0 and scope=='all' and C==1 and model=='local'").sort_values('scale').gain,[3.1525,1.8596],atol=.0001)
print(g.query("omit==0 and base=='regional' or (C==1 and scope=='all' and model in ['other','plus'])").round(4).to_string(index=False))
print(pd.read_table('pairs15.tsv').groupby('same_bat_species')[['agree','oppose','tied_trap']].sum())
