import numpy as np,pandas as pd
d=pd.read_csv('opportunities.csv').query('recorded').copy()
r=pd.read_csv('../../paired_vertical_20270101/current.csv')
r=r[r.cluster.isin(d.forest)]
G=pd.read_csv('../inputs/traits.csv').set_index('accepted_key').foraging_group
w=r.drop_duplicates('bat').set_index('bat').ratio
for k in ['a','b']:
 d=d.merge(r.rename(columns={'cluster':'forest_group','bat':k,'upper_share':'y'+k})[['forest_group','method',k,'y'+k]],left_on=['forest','method',k],right_on=['forest_group','method',k],validate='m:1').drop(columns='forest_group')
q=d.ya-d.yb
rng=np.random.default_rng(20270102)
out=[]
for label,sub in [('all',d),('both',d[d.high]),('capture',d[d.method=='capture']),('fruit',d[d.guild=='fruit'])]:
 ids=pd.Index(sorted(set(sub.a)|set(sub.b)))
 a=ids.get_indexer(sub.a);b=ids.get_indexer(sub.b)
 y=(sub.ya-sub.yb).values
 W=(1/sub.groupby('i').a.transform('size')/sub.groupby('forest').i.transform('nunique')/sub.forest.nunique()).values
 for group,gg in [('guild',ids.map(G)),('genus',ids.str.split('_').str[0])]:
  x=np.tile(w.loc[ids].values,(10000,1))
  for g in gg.unique():
   z=gg==g
   x[1:,z]=rng.permuted(x[1:,z],axis=1)
  delta=np.sign(x[:,a]-x[:,b])
  for k,stat in [('rank',.5+.5*(delta@(W*np.sign(y)))),('aligned',delta@(W*y))]:
   out.append([label,group,k,sub.forest.nunique(),len(ids),len(y),stat[0],stat[1:].mean(),(1+sum(stat[1:]>=stat[0]-1e-12))/len(stat)])
o=pd.DataFrame(out,columns='subset shuffle metric forests species records observed expected p_upper'.split())
o.to_csv('ordering.csv',index=False)
print(o.round(4).to_string(index=False))
