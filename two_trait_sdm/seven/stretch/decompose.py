"""Conditional variance components after absorbing species means."""
from coherence import *
import json
from scipy.linalg import null_space,cho_factor,cho_solve
s=json.load(open('../seven/parameters.json'))['fixed']
def estimate(d,rho,axis):
 y=np.log((d.u+.5)/(d.n-d.u+.5)/d.r).values
 V=(1/(d.u+.5)+1/(d.n-d.u+.5))*(1+(d.n-1)*rho)
 B=null_space(pd.get_dummies(d.s,dtype=float).values.T)
 y=B.T@y
 z=np.array([0,0])
 if axis=='joint':z=np.array(s['beta'][1:])
 if axis=='digit':z=np.array([1,0])
 if axis=='band':z=np.array([0,-1])
 t=((d[['digit','band']].values-s['mu'])/s['sd'])@z
 a=t[~d.s.duplicated()];t=(t-a.mean())/a.std(ddof=1)
 def cov(k):
  x=k.values
  return (x[:,None]==x[None,:]).astype(float)
 # a common panel shift; a forest-specific slope; a species x forest residual
 H=cov(d.f)
 A=np.array([B.T@K@B for K in [cov(d.panel),H*np.outer(t,t),H*cov(d.s)]])
 S=B.T@np.diag(V)@B
 def obj(v):
  L=cho_factor(S+np.einsum('i,ijk->jk',v,A),lower=True)
  u=cho_solve(L,y)
  return np.log(np.diag(L[0])).sum()+.5*y@u,.5*np.einsum('ijk,jk->i',A,cho_solve(L,np.eye(len(y)))-np.outer(u,u))
 def fit(mask):
  rs=[minimize(obj,np.array([i]*3),jac=True,method='L-BFGS-B',bounds=[(0,None) if k else (0,0) for k in mask],options={'ftol':1e-12}) for i in [0.,1.]]
  r=min(rs,key=lambda x:x.fun)
  assert r.success or abs(rs[0].fun-rs[1].fun)<1e-6
  return r
 r=fit([1,1,1])
 return [len(d),len(y),*np.sqrt(r.x),*[2*(fit(mask).fun-r.fun) for mask in ([0,1,1],[1,0,1],[1,1,0])]]
d=data('matched')
out=[]
for rho in [0,.02,.05,.10,.15]:
 for axis in ['joint','digit','band']:
  for f in ['none']+(sorted(d.f.unique()) if axis=='joint' else []):
   out.append([rho,axis,f,*estimate(d[d.f!=f],rho,axis)])
a=pd.DataFrame(out,columns='rho axis omitted rows contrasts shift_sd stretch_sd species_forest_sd shift_LR stretch_LR species_forest_LR'.split())
a.to_csv('variance.csv',index=False)
print(a.query("omitted=='none'").round(3).to_string(index=False))
print(a.query("omitted!='none'").groupby('rho').stretch_sd.agg(['min','max']))
# Paired forest resampling only; training folds overlap.
rng=np.random.default_rng(231226)
d=pd.read_csv('forest_scores.csv').query("penalty==0.1")
rows=[]
for k,h in d.groupby(['set','template']):
 for metric in ['gap_mae','q_mae']:
  z=h.pivot(index='f',columns='model',values=metric)
  for a,b in [('prior','shift'),('shift','stretch')]:
   gain=(z[a]-z[b]).values
   rows.append([*k,metric,a,b,len(gain),sum(gain>0),gain.mean(),*np.quantile(rng.choice(gain,size=(10000,len(gain))).mean(1),[.025,.975])])
r=pd.DataFrame(rows,columns='set template metric reference alternative forests wins gain low high'.split())
r.to_csv('bootstrap.csv',index=False)
print(r.iloc[:4])
