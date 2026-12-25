"""Exploratory robustness checks for the two initial positive MAE contrasts."""
import pandas as pd,numpy as np,itertools
from pathlib import Path
from scipy.spatial.distance import pdist
root=Path('..') if Path('../links.csv').exists() else Path('.')
d=pd.read_csv(root/'inputs/surveys.csv').query("method=='capture'")
s=pd.read_csv(root/'inputs/species.csv').set_index('taxon_key')
roster=d.groupby('landscape_id').taxon_key.agg(set)
p=pd.read_csv('power.csv').set_index('f').rain
w=pd.read_csv(root/'links.csv').query("group=='bone' and order==1").copy()
w['delta']=100*(abs(w.dif2)-abs(w.dif1))
w['rain']=w.f2.map(p)-w.f1.map(p)
taxa=sorted(set.union(*roster.values)&set(s.lr.dropna().index))
def C(f,i,j):
 sp=sorted((roster[f]-{i,j})&set(taxa))
 return list(itertools.combinations(sp,2)) if len(sp)>=3 else []
peers=[[C(f,r.s1,r.s2) for f in [r.f1,r.f2]] for r in w.itertuples()]
idx={t:i for i,t in enumerate(itertools.combinations(taxa,2))}
mat=np.zeros((len(w),len(idx)))
for i,(a,b) in enumerate(peers):
 if not a or not b:mat[i]=np.nan;continue
 for sign,perm in [(-1,a),(1,b)]:
  for k in perm:mat[i,idx[k]]+=sign/len(perm)
t=s.lr.loc[taxa].values
w['FD']=mat@pdist(t[:,None])
out=[]
def design(a):
 z,k=np.unique(a[['f1','f2']].values.astype(str),axis=0,return_inverse=True)
 k=k.ravel();n=np.bincount(k);E=len(z)
 ok=np.array([[not set(u)&set(v) for v in z] for u in z],float)
 assert ok.sum(1).min()>2
 return ok[:,k]/n[k],k,1/(E*n[k])
def predict(x,y,Q,k):
 if x.ndim==1:
  return x*(Q@(x*y)/(1.1*(Q@(x*x))))[k]
 scale=np.sqrt((Q@(x*x))/Q.sum(1,keepdims=True))
 sx=x[None,:,:]/scale[:,None,:]
 lhs=np.einsum('en,eni,enj->eij',Q,sx,sx)+.1*Q.sum(1)[:,None,None]*np.eye(x.shape[1])
 rhs=np.einsum('en,eni,n->ei',Q,sx,y)
 beta=np.linalg.solve(lhs,rhs[:,:,None])[:,:,0]/scale
 return (x*beta[k]).sum(1)
rng=np.random.default_rng(298)
for col,base in [('rain',w.dropna(subset=['rain'])),('FD',w.dropna(subset=['FD'])),('both',w.dropna(subset=['rain','FD']))]:
 for name in ['all','edges3','other']+sorted(set(base.f1)|set(base.f2)):
  a=base
  if name=='edges3':a=a[a.groupby(['f1','f2']).s1.transform('size')>=3]
  elif name=='other':a=a[(a.s1!='artibeus_lituratus')|(a.s2!='carollia_perspicillata')]
  elif name!='all':a=a[(a.f1!=name)&(a.f2!=name)]
  Q,k,W=design(a);y=a.delta.values
  for feature in (['rain','FD','joint'] if col=='both' else [col]):
   x=a[['rain','FD']].values if feature=='joint' else a[feature].values
   pred=predict(x,y,Q,k)
   gain=(abs(y)-abs(y-pred))@W;hit=(np.where(abs(pred*y)<1e-10,.5,(pred*y>0)*1.))@W
   test=np.nan
   if name=='all' and col=='FD':
    mm=mat[w.index.isin(a.index)]
    more=0
    for _ in range(20):
     xx=mm@np.array([pdist(rng.permutation(t)[:,None]) for _ in range(100)]).T
     z=xx*(Q@(xx*y[:,None])/(1.1*(Q@(xx*xx))))[k,:]
     more+=np.sum((W@(abs(y[:,None])-abs(y[:,None]-z)))>=gain-1e-10)
    test=(more+1)/2001
   out.append([col,feature,name,len(a),len(Q),hit,gain,test])
v=pd.DataFrame(out,columns='support model case rows edges direction gain p_trait'.split())
v.to_csv('robust.csv',index=False)
print(v[v.case.isin(['all','edges3','other'])].round(4).to_string(index=False))
print(v[~v.case.isin(['all','edges3','other'])].groupby(['support','model']).gain.agg(['min','max',lambda x:sum(x>0)]))
