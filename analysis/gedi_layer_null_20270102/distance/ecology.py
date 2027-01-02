"""Within-panel partial slopes, separate from predictive evaluation."""
import pandas as pd,numpy as np
from scipy.stats import t
r=pd.read_csv('../../paired_vertical_20270101/current.csv')
s=r.drop_duplicates('bat').set_index('bat').sort_index().join(pd.read_csv('../inputs/traits.csv',index_col=0))
k=pd.read_csv('../inputs/shared.csv',index_col=0).loc[s.index,s.index].values
z=s[['ratio','long_call','lower_call','mass']];z=((z-z.mean())/z.std()).values
g=s.foraging_group.fillna('unknown').values
q=[]
for (f,h,m),v in r.groupby(['cluster','forest','method']):
 i=s.index.get_indexer(v.bat);a,b=np.triu_indices(len(i),1)
 u,w=i[a],i[b]
 assert not (u==w).any()
 x,y,l,sz=(z[u]-z[w]).T
 mag=np.sqrt((x*x+y*y+l*l)/3)
 q.append(pd.DataFrame(dict(f=f,p=h+'|'+m,m=m,g=['|'.join(sorted(vv)) for vv in zip(g[u],g[w])],same=(g[u]==g[w])&(g[u]!='unknown'),x=abs(x),y=abs(y),l=abs(l),mass=abs(sz),mean=(z[u,3]+z[w,3])/2,kin=k[u,w],mag=mag,xy=x*y/np.maximum(3*mag,1e-10),xl=x*l/np.maximum(3*mag,1e-10),gap=abs(v.upper_share.values[a]-v.upper_share.values[b]))))
d=pd.concat(q,ignore_index=True)
def fit(h,rich,pure=False):
 x=h[['mag','mass','mean','kin','xy','xl']].values
 if pure:x[:,4:]=0
 if rich:x=np.c_[x,h[['x','y','l']].values]
 # absorb panel intercepts by centering
 a=np.c_[x,pd.get_dummies(h.g,dtype=float),h.gap]
 a-=pd.DataFrame(a).groupby(h.p.values).transform('mean').values
 w=np.sqrt(1/h.groupby('p').gap.transform('size')/h.groupby('f').p.transform('nunique')).values
 X=a[:,:-1]*w[:,None]
 L=np.linalg.pinv(X)[[0,4,5]]
 if not pure:assert np.allclose(L@X,np.eye(X.shape[1])[[0,4,5]])
 return L@(a[:,-1]*w)*100
rows=[]
for name,h in [('euclid',d),('euclid_same',d[d.same]),('all',d),('same',d[d.same]),('capture',d[d.m=='capture']),('acoustic',d[d.m=='acoustic']),('axes',d)]:
 rich=name=='axes';pure=name.startswith('euclid');b=fit(h,rich,pure)
 j=np.array([fit(h[h.f!=f],rich,pure) for f in h.f.unique()]);df=len(j)-1;se=j.std(0)*np.sqrt(df);ci=se*t.ppf(.975,df)
 for v,key in enumerate(['magnitude','wing_duration','wing_low']):
  if pure and v>0:continue
  rows.append([name,key,len(j),len(h),b[v],b[v]-ci[v],b[v]+ci[v],2*t.sf(abs(b[v]/se[v]),df)])
 
o=pd.DataFrame(rows,columns='subset term forests rows beta_pp lo hi p'.split())
o.to_csv('ecology.csv',index=False);print(o.round(3).to_string(index=False))
