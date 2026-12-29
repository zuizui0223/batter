import pandas as pd,numpy as np
from pathlib import Path
P=Path('../forest31_stage_v5');a=pd.read_csv(P/'inputs/named_diet_links.csv.gz');a=a[a.unit.str.contains(r'Andriollo|Bourlat|\|(?:Spain|Portugal|France|Germany|Finland|UK|Southern Europe|Italy|Sweden|Latvia|Belgium|Czech Republic|Portugal and Germany)$')]
t=pd.read_csv('traits.csv'); B=pd.read_csv(P/'inputs/bat_traits.csv.gz').rename(columns={'accepted_key':'bat'})
d=a.merge(t);d=d[~d.order.isin(['Araneae','Isopoda','Opiliones'])]
g=d.groupby(['order','family']);d['family_mean']=g.size_rank.transform('mean') # replaced below with unique-taxon benchmark
d=d.drop(columns='family_mean').merge(d.drop_duplicates(['prey','order']).groupby(['order','family']).size_rank.mean().rename('family_mean').reset_index());d['within']=d.size_rank-d.family_mean
r=[]
for drop in ['none']+sorted(d.order.unique()):
 z=d[d.order!=drop]
 for scale in ['union','study']:
  x=z.drop_duplicates(['bat','order','prey']) if scale=='union' else z
  ix=['bat'] if scale=='union' else ['bat','unit']
  q=x.groupby(ix).agg(n=('prey','size'),size_rank=('size_rank','mean'),family_mean=('family_mean','mean'),within=('within','mean')).reset_index().merge(B).dropna(subset=['mass_g','peak_frequency_khz','aspect_ratio'])
  q=q[q.n>=3]
  if scale=='study':q=q[q.groupby('unit').bat.transform('size')>1]
  if len(q)<6:continue
  M=pd.get_dummies(q.unit,dtype=float).values if scale=='study' else np.ones((len(q),1))
  C=np.c_[M,np.log(q.mass_g),np.log(q.peak_frequency_khz)];A=np.eye(len(q))-C@np.linalg.pinv(C);u=A@np.log(q.aspect_ratio)
  for col in ['size_rank','family_mean','within']:
   v=A@q[col];r.append([drop,scale,col,len(q),q.bat.nunique(),M.shape[1],np.corrcoef(u,v)[0,1],u@v/(u@u)])
out=pd.DataFrame(r,columns=['excluded_order','scale','term','profiles','bats','blocks','partial_r','slope']);out.to_csv('decomposition.csv',index=False);print(out[(out.excluded_order=='none')|((out.term=='size_rank')&(out.scale=='union'))].to_string(index=False))
assert pd.read_csv('flight.csv').males.sum()==456
assert pd.read_csv('height.csv.gz').query("project=='Belgium'").n.sum()==586
assert np.allclose(out.groupby(['excluded_order','scale']).slope.sum(),2*out[out.term=='size_rank'].set_index(['excluded_order','scale']).slope.sort_index())
rng=np.random.default_rng(196);p=[]
for threshold in [3,5]:
 for scale in ['union','study']:
  for omit in ['none','Lepidoptera','Hemiptera','Coleoptera','Diptera']:
   x=d[d.order!=omit].copy()
   if scale=='union':x=x.drop_duplicates(['bat','order','prey']);x=x.copy();x['unit']='union'
   x=x.merge(B[['bat','mass_g','peak_frequency_khz','aspect_ratio']].dropna())
   x=x[x.groupby(['bat','unit']).prey.transform('size')>=threshold]
   x=x[x.groupby('unit').bat.transform('nunique')>=2]
   if x.bat.nunique()<6:continue
   w=x.drop_duplicates(['bat','unit']).reset_index(drop=True)
   s=x.drop_duplicates(['order','prey']).reset_index(drop=True);s['id']=s.index
   a=x.merge(s[['prey','order','id']],on=['prey','order'])
   mat=pd.crosstab([a.bat,a.unit],a.id).reindex(pd.MultiIndex.from_frame(w[['bat','unit']])).values
   mat=mat/mat.sum(1,keepdims=True)
   C=np.c_[pd.get_dummies(w.unit,dtype=float),np.log(w.mass_g),np.log(w.peak_frequency_khz)]
   u=np.log(w.aspect_ratio).values
   u=u-C@np.linalg.lstsq(C,u,rcond=None)[0];weights=(u@mat)/(u@u)
   null=np.zeros(9999)
   for idx in s.groupby(['order','family']).indices.values():
    values=s.size_rank.values[idx];null+=weights[idx]@values[np.argsort(rng.random((len(idx),9999)),axis=0)]
   obs=weights@s.size_rank.values;mu=null.mean();p.append([threshold,scale,omit,len(w),w.bat.nunique(),w.unit.nunique(),len(s),obs,mu,(1+sum(abs(null-mu)>=abs(obs-mu)-1e-12))/10000])
pd.DataFrame(p,columns=['minimum','scale','omit','profiles','bats','units','taxa','slope','null_mean','p_two_sided']).to_csv('family_null.csv',index=False)
sensitivity=[]
for minimum in [3,5]:
 q=d.groupby(['bat','unit']).agg(n=('prey','size'),rank_size=('size_rank','mean')).reset_index().merge(B).dropna(subset=['mass_g','peak_frequency_khz','aspect_ratio'])
 q=q[q.n>=minimum];q=q[q.groupby('unit').bat.transform('size')>1]
 for key in ['unit','bat']:
  for item in sorted(q[key].unique()):
   z=q[q[key]!=item];z=z[z.groupby('unit').bat.transform('size')>1]
   M=np.c_[pd.get_dummies(z.unit,dtype=float),np.log(z.mass_g)]
   X=np.c_[M,np.log(z.peak_frequency_khz),np.log(z.aspect_ratio)]
   sensitivity.append([minimum,key,item,len(z),*np.linalg.lstsq(X,z.rank_size,rcond=None)[0][-2:]])
pd.DataFrame(sensitivity,columns=['min','drop','item','profiles','peak','aspect']).to_csv('delete.csv',index=False)
