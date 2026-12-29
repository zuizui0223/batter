import pandas as pd,numpy as np
d=pd.read_csv('expanded.csv')
p=pd.read_csv('pairs.csv').query("minimum=='complete_traits'").copy()
rng=np.random.default_rng(711)
d['region']=np.where(d.forest.isin(['Amana','BDFFP','Nouragues']),'Neotropics',np.where(d.forest=='Greensboro','NA','Europe'))
assert d.groupby('bat').region.nunique().max()==1
s=d.drop_duplicates('bat').reset_index(drop=True);s['genus']=s.bat.str.split('_').str[0]
a=s.set_index('bat').index.get_indexer(p.left);b=s.set_index('bat').index.get_indexer(p.right)
w=1/np.sqrt(p.groupby('forest').left.transform('size').values)
X=np.c_[pd.get_dummies(p.forest,dtype=float),p.mass_g_gap,p.aspect_ratio_gap,(s.genus.values[a]==s.genus.values[b]).astype(float)]*w[:,None]
R=(np.eye(len(w))-X@np.linalg.pinv(X))*w[None,:]
v=R@p.height_gap.values
t=np.log(s.peak_frequency_khz.values)
out=[]
for key in [['region'],['region','genus']]:
 A=np.tile(t[:,None],(1,10000))
 for idx in s.groupby(key).indices.values():
  A[idx,1:]=t[idx][np.argsort(rng.random((len(idx),9999)),axis=0)]
 T=R@abs(A[a]-A[b]);r=v@T/(np.linalg.norm(v)*np.linalg.norm(T,axis=0))
 out.append(['+'.join(key),np.any(A!=A[:,[0]],axis=1).sum(),r[0],r[1:].mean(),np.mean(abs(r-r[1:].mean())>=abs(r[0]-r[1:].mean())-1e-10)])
pd.DataFrame(out,columns=['shuffle','movable','partial_r','null_mean','p_centered']).to_csv('adjusted.csv',index=False)
p.groupby('forest').apply(lambda x:x.peak_frequency_khz_gap.corr(x.height_gap),include_groups=False).rename('r').to_csv('forest_r.csv')
