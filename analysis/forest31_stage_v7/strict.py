import numpy as np,pandas as pd
d=pd.read_csv('expanded.csv')
s=d.drop_duplicates('bat').reset_index(drop=True)
s['region']=np.where(s.forest.isin(['Amana','BDFFP','Nouragues']),'Neotropics',np.where(s.forest=='Greensboro','NA','Europe'))
s['genus']=s.bat.str.split('_').str[0]
rng=np.random.default_rng(813);out=[]
for minimum,p in pd.read_csv('congener_pairs.csv').query("panel=='all'").groupby('threshold'):
 for drop in ['none']+sorted(p.forest.unique()):
  z=p[p.forest!=drop];block=z.forest+'_'+z.genus
  z=z[block.map(block.value_counts())>1];block=z.forest+'_'+z.genus
  if len(z)-block.nunique()<5:continue
  a=s.set_index('bat').index.get_indexer(z.left);b=s.set_index('bat').index.get_indexer(z.right)
  wt=1/np.sqrt(block.map(block.value_counts()).values)
  ss=s.loc[np.union1d(a,b)]
  for col,other in [('aspect_ratio','peak_frequency_khz'),('peak_frequency_khz','aspect_ratio')]:
   C=np.c_[pd.get_dummies(block,dtype=float),z.mass_g_gap,z[other+'_gap']]*wt[:,None]
   R=(np.eye(len(wt))-C@np.linalg.pinv(C))*wt[None,:]
   X=np.tile(np.log(s[col].values[:,None]),(1,10000))
   for idx in ss.groupby(['region','genus']).groups.values():
    idx=np.array(idx);X[idx,1:]=X[idx,0][np.argsort(rng.random((len(idx),9999)),axis=0)]
   Y=R@z.upper_gap.values;Q=R@abs(X[a]-X[b]);r=Y@Q/(np.linalg.norm(Y)*np.linalg.norm(Q,axis=0));mu=r[1:].mean()
   out.append([minimum,drop,col,r[0],mu,np.mean(abs(r-mu)>=abs(r[0]-mu)-1e-9)])
pd.DataFrame(out,columns='minimum omit term partial_r null_mean p'.split()).to_csv('informative_only.csv',index=False)
