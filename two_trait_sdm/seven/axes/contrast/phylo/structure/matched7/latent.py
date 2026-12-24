"""PG Gibbs sampler for binomial or beta-binomial upper/lower captures."""
from pathlib import Path
import numpy as np,pandas as pd,io,base64
from scipy.special import expit
from scipy.linalg import solve_triangular
from polyagamma import random_polyagamma
from multiprocessing import Pool
root=Path(__file__).resolve().parent
phy=root if (root/'scores.csv').exists() else root.parent.parent
seven=root if (root/'input.csv').exists() else phy.parent.parent.parent
a=pd.read_csv(seven/'input.csv')
a=a[a.groupby('key').f.transform('nunique')>=2].copy()
a=a.merge(pd.read_csv(phy/'scores.csv').drop(columns='digit'),on='key',validate='many_to_one')
env=pd.read_csv(root/'balanced_profiles.csv').query("scenario=='main'")
a=a.merge(env[['f','G_d30','D_gap7','d30']],on='f',validate='many_to_one')
a['panel']=a.f+'|'+a.p
a['cell']=a.f+'|'+a.key
n=a.total.to_numpy(int);r=a.r.values;off=np.log(r)
y=np.rint(n*a.q.values*r/(1-a.q.values+a.q.values*r)).astype(int)
assert len(a)==70 and n.sum()==4347 and y.sum()==1330 and np.allclose(a.q,y/(y+(n-y)*r))
def standard(k,g):
 t=a.drop_duplicates(g)[k]
 return (a[k].values-t.mean())/t.std()
pc,D,M=[standard(k,'key') for k in ['PC1','digit','log_mass']]
C,G,R=[standard(k,'f') for k in ['G_d30','D_gap7','d30']]
S=pd.get_dummies(a.key,dtype=float);P=pd.get_dummies(a.panel,dtype=float)
Z=pd.get_dummies(a.cell,dtype=float).values
idx=Z.argmax(1)
K=np.load(io.BytesIO(base64.b64decode((phy/'tree.b64').read_bytes())))
names=pd.Index(K['names'])
ix=names.get_indexer(S.columns.str.replace('hsunycteris_thomasi','lonchophylla_thomasi'))
assert min(ix)>=0
m=np.zeros((20,len(names),len(names)))
i,j=np.triu_indices(len(names),1);m[:,i,j]=m[:,j,i]=K['v'][K['code']]
K=(1-m/m.max((1,2))[:,None,None]).mean(0)[np.ix_(ix,ix)]
def design(model):
 X=np.c_[S.values*3,P.values*2]
 if model in ['constant','free']:return X
 c=R if model=='raw' else C
 X=np.c_[X,D*c,M*c,D*G,M*G,pc*G]
 if model!='control':X=np.c_[X,pc*c]
 if model=='phylo':X=np.c_[X,.5*c[:,None]*(S.values@np.linalg.cholesky(K))]
 return X
def tables(y):
 ix=np.repeat(np.arange(len(n)),y)
 return ix,np.arange(y.sum())-np.repeat(y.cumsum()-y,y)
iu,ju=tables(y);il,jl=tables(n-y)
def run(job):
 model,rho,chain,steps,burn,thin=job
 rng=np.random.default_rng(243000+chain+int(rho*10000)+2000*models.index(model))
 X=design(model);b=np.zeros(X.shape[1]);eta=off.copy()
 # Midpoint integration of the half-normal prior on the cell SD.
 grid=np.arange(.005,4,.01) if model!='constant' else np.array([0.])
 prior=-.5*(grid/(.5 if model=='tight' else 1.))**2
 v=grid[:,None]**2
 samples=[]
 for t in range(steps):
  if rho:
   p=expit(eta)*(1/rho-1);q=expit(-eta)*(1/rho-1)
   up=np.bincount(iu,weights=(rng.random(iu.size)<p[iu]/(p[iu]+ju)),minlength=len(n))
   low=np.bincount(il,weights=(rng.random(il.size)<q[il]/(q[il]+jl)),minlength=len(n))
  else:up=y;low=n-y
  w=random_polyagamma(up+low,eta,random_state=rng)
  k=(up-low)*.5-w*off
  W=Z.T@w;h=Z.T@k;A=Z.T@(w[:,None]*X)
  u=h-A@b
  den=1+v*W
  ll=prior+.5*(v/den@(u*u)-np.log(den).sum(1))
  cum=np.cumsum(np.exp(ll-ll.max()))
  sd=grid[np.searchsorted(cum,cum[-1]*rng.random())]
  V=sd**2/(1+sd**2*W)
  precision=np.eye(len(b))+X.T@(w[:,None]*X)-A.T@(V[:,None]*A)
  g=X.T@k-A.T@(V*h)
  L=np.linalg.cholesky(precision)
  b=solve_triangular(L.T,solve_triangular(L,g,lower=True,check_finite=False)+rng.normal(size=len(b)),check_finite=False)
  cell=V*(h-A@b)+np.sqrt(V)*rng.normal(size=len(V))
  eta=off+X@b+cell[idx]
  if t>=burn and (t-burn)%thin==0:
   samples.append(np.r_[sd,b,cell])
 return np.array(samples)
models=['constant','free','control','full','phylo','raw','tight']
configs=[(m,r) for r in [.02,0,.1] for m in models[:4]]+[(m,.02) for m in models[4:]]
def file(m,r):return 'draw_'+m+'_'+str(int(r*100))+'.npz'
if __name__=='__main__':
 import sys
 steps=int(sys.argv[1]) if len(sys.argv)>1 else 6000
 with Pool(8) as pool:
  for i in range(0,len(configs),2):
   jobs=[(m,r,c,steps,steps//3,2) for m,r in configs[i:i+2] for c in range(4)]
   out=pool.map(run,jobs)
   for j,(m,r) in enumerate(configs[i:i+2]):
    x=np.stack(out[j*4:j*4+4])
    np.savez_compressed(file(m,r),draw=x.astype('f4'))
    print(m,r,np.percentile(x[:,:,0],[2.5,50,97.5]),np.percentile(x[:,:,33],[2.5,50,97.5]),flush=True)
