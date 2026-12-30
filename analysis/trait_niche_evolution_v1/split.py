"""Separate two sources of covariance, by restricted likelihood of centered contrasts."""
import numpy as np,pandas as pd
from scipy.optimize import minimize
import sys
from scipy.linalg import null_space
adjusted="--adjusted" in sys.argv
from pathlib import Path
p=np.load('trees.npz' if Path('trees.npz').exists() else 'matched.npz');trees=p['C'];d=pd.read_csv('panel.csv',index_col=0).loc[p['keys']]
assert (d.index==p['keys']).all()
members=pd.read_csv('members.csv')
tasks=[('global','voice_low',v) for v in ('trees','rain','height')]+[('fruit_extended','finger','food_height'),('capture','finger','capture'),('capture','voice_low','capture'),('canopy','voice_low','above'),('canopy','voice_long','above'),('canopy','finger','above'),('canopy_extended','voice_low','above'),('canopy_extended','voice_long','above')]
rows=[]
dest="adjusted.csv" if adjusted else "split.csv"
cache=pd.read_csv(dest) if '--resume' in sys.argv else None
for panel,x,y in tasks:
 q=d.loc[members.query('panel==@panel').species];n=len(q);idx=d.index.get_indexer(q.index)
 W=np.c_[pd.get_dummies(q[["family","realm"]],dtype=float),q.mass] if adjusted else np.ones((n,1))
 h=null_space(W.T).T;X=q[[x,y]].values;X=(X-X.mean(0))/X.std(0)
 for t,A in enumerate(trees):
  if cache is not None:
   rec=cache.query("panel==@panel and x==@x and y==@y and tree==@t").iloc[0]
   if min(rec.LR_phylo,rec.LR_independent)>=0:
    rows.append(rec.tolist());continue
  C=A[np.ix_(idx,idx)]/A[0,0]
  e,U=np.linalg.eigh(h@C@h.T);u,v=(U.T@h@X).T
  # Variances are on the scale of a whole root-to-tip path.
  def fn(z):
   a,b,c,f=z[:4];m=np.sqrt(a*b);o=np.sqrt(c*f)
   xx=e*a+c;yy=e*b+f;xy=e*m*z[4]+o*z[5]
   det=xx*yy-xy**2
   du=(yy*u-xy*v)/det;dv=(xx*v-xy*u)/det
   j=yy/det-du**2;k=xx/det-dv**2;l=-2*(xy/det+du*dv)
   w=np.array([e@j,e@k,j.sum(),k.sum()]);rg=m*(e@l);re=o*l.sum()
   w+=.5*np.array([rg*z[4],rg*z[4],re*z[5],re*z[5]])/z[:4]
   return np.log(det).sum()+u@du+v@dv,np.r_[w,rg,re]
  def fit(fixed=None):
   bounds=[(1e-5,100)]*4+[(-.99999,.99999)]*2
   if fixed:bounds[fixed]=(0,0)
   fits=[minimize(fn,[1,1,r,r,0,0],jac=True,bounds=bounds,method='L-BFGS-B',options={'ftol':1e-10,'maxiter':400}) for r in [.03,.6]]
   return min(fits,key=lambda s:s.fun)
  full=fit();ng=fit(4);ne=fit(5)
  if full.fun>min(ng.fun,ne.fun):
   retry=[minimize(fn,z.x,jac=True,bounds=[(1e-5,100)]*4+[(-.99999,.99999)]*2,method="L-BFGS-B",options={"ftol":1e-12,"maxiter":1000}) for z in (ng,ne)]
   full=min([full,*retry],key=lambda a:a.fun)
  a,b,c,f,r,s=full.x
  rows.append([panel,x,y,t,n,a/(a+c),b/(b+f),r,s,ng.fun-full.fun,ne.fun-full.fun,all(g.success for g in (full,ng,ne))])
 print(panel,x,y,flush=True)
pd.DataFrame(rows,columns='panel x y tree n phylo_fraction_x phylo_fraction_y phylo_r independent_r LR_phylo LR_independent converged'.split()).to_csv("adjusted.csv" if adjusted else "split.csv",index=False)
