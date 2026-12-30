import numpy as np,pandas as pd
from scipy.linalg import solve_triangular
p=np.load('phylo.npz');C=pd.DataFrame(p['cor'],index=p['accepted_key'],columns=p['accepted_key'])
q=pd.read_csv('members.csv',index_col=0)
m=np.load('ranges.npz')
res=[]
for k,h in q.groupby('panel'):
 if k not in ['wide','six','capture','acoustic']:continue
 n=len(h)
 a=m['mask'][pd.Index(m['keys']).get_indexer(h.index)].astype(float)
 a/=np.linalg.norm(a,axis=1)[:,None]
 K=.5*np.eye(n)+.25*C.loc[h.index,h.index].values+.25*a@a.T
 T=['peak','duration','digit','aspect','loading','mass']
 Y=['rain','temp','fruit','invert','open','short','sparse','upper']
 L=np.linalg.cholesky(K)
 for x in T:
  if h[x].isna().any():continue
  for y in Y:
   if h[y].nunique()<2:continue
   B=pd.get_dummies(h.realm,dtype=float).values
   if x!='mass':B=np.c_[B,h.mass.rank()]
   X=solve_triangular(L,B,lower=True);z=solve_triangular(L,h[[x,y]].rank().values,lower=True)
   z-=X@np.linalg.lstsq(X,z,rcond=None)[0]
   res.append([k,n,x,y,z[:,0]@z[:,1]/np.prod(np.linalg.norm(z,axis=0))])
pd.DataFrame(res,columns='panel n trait niche r'.split()).to_csv('spatial.csv',index=False)
