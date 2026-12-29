import numpy as np,pandas as pd
from pathlib import Path
P=Path('../forest31_stage_v5')
B=pd.read_csv(P/'inputs/bat_traits.csv.gz').rename(columns={'accepted_key':'bat'})
V=pd.read_csv(P/'outputs/forest_observed_two_layer.csv').query("method=='acoustic'")
L=pd.read_csv(P/'inputs/named_diet_links.csv.gz')
L=L[L.unit.str.contains(r'Andriollo|Bourlat|\|(?:Spain|Portugal|France|Germany|Finland|UK|Southern Europe|Italy|Sweden|Latvia|Belgium|Czech Republic|Portugal and Germany)$')]
D=L.merge(pd.read_csv('traits.csv')).drop_duplicates(['bat','order','prey'])
D=D[~D.order.isin(['Araneae','Isopoda','Opiliones'])]
out=[]; rows=[];rng=np.random.default_rng(197)
cols=['mass_g','peak_frequency_khz','aspect_ratio']
for m in [3,5]:
 q=D.groupby('bat').size_rank.agg(['mean','size']).reset_index().merge(B).dropna(subset=cols)
 z=V.merge(q.loc[q['size']>=m,['bat','mean','size']+cols])
 z=z[z.groupby('forest').bat.transform('size')>=2].copy()
 rows.append(z.assign(minimum=m))
 for omit in ['none']+sorted(z.forest.unique()):
  w=z[z.forest!=omit];b=w.drop_duplicates('bat')
  if len(b)<5:continue
  idx=b.set_index('bat').index.get_indexer(w.bat)
  X=np.log(b[cols].values);y=b['mean'].values
  weights=1/np.sqrt(w.groupby('forest').bat.transform('size').values)
  Z=pd.get_dummies(w.forest,dtype=float).values*weights[:,None]
  A=(np.eye(len(w))-Z@np.linalg.pinv(Z))*weights[None,:]
  def corr(x,y):return x@y/(np.linalg.norm(x)*np.linalg.norm(y,axis=0))
  stats=[]
  for j in [1,2]:
   C=np.c_[np.ones(len(b)),np.delete(X,j,axis=1)]
   R=np.eye(len(b))-C@np.linalg.pinv(C)
   stats.append(corr(R@X[:,j],R@y))
  v=A@w.upper_share.values
  Y=np.column_stack([y]+[rng.permutation(y) for _ in range(9999)])
  r=corr(v,A@Y[idx])
  out.append([m,omit,len(b),len(w),w.forest.nunique(),*stats,r[0],np.mean(abs(r)>=abs(r[0])-1e-10),corr(v,A@X[idx,1]),corr(v,A@X[idx,2])])
pd.concat(rows).to_csv('bridge_rows.csv',index=False)
pd.DataFrame(out,columns=['min','omit','bats','rows','forests','peak_diet_partial','aspect_diet_partial','diet_upper','p_diet_upper','peak_upper','aspect_upper']).to_csv('bridge.csv',index=False)
