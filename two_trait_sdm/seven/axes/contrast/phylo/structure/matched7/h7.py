"""Conditional seven-layer model with binomial / beta-binomial observation and Laplace integration."""
from seven_pc import *
from scipy.special import gammaln,digamma,logsumexp
from scipy.linalg import solve_triangular
import sys,os
from multiprocessing import Pool
from balance import shots
def reference_tables():
 s=shots.copy()
 out=[]
 for name,target,edges in [('gap7','d30',[-1,0,.01,.025,.05,.1,.15,.2,2]),('d30','gap7',[-1,0,.005,.01,.02,.03,.04,.05,.06,.07,.08,.09,.1,.12,.15,2])]:
  grp=pd.cut(s[name],edges,labels=False)
  tab=s.groupby(['f',grp])[target]
  out.append((tab.mean().unstack(),tab.size().unstack().div(s.groupby('f').size(),axis=0)))
 return out
tabs=reference_tables()
def inputs(a,b,model):
 s=a.drop_duplicates('key');f=a.drop_duplicates('f')
 v=pd.concat([a,b],ignore_index=True)
 def traits(h):return np.c_[h.digit,pca(a,h)[0][:,0],h.log_mass]
 D,A,M=((traits(v)-traits(s).mean(0))/traits(s).std(0,ddof=1)).T
 C,G=[v.f.map(mu@wt.loc[f.f].mean()).values for mu,wt in tabs]
 for u in (C,G):
  z=u[:len(a)][~a.f.duplicated()]
  u-=z.mean();u/=z.std(ddof=1);np.clip(u,-2.5,2.5,out=u)
 # The local profile enters separately from the tilt.
 fixed=[np.ones(len(v)),D,A,M]
 if model in ['simple','shared']:fixed=[np.ones(len(v)),D,A,C]
 elif model!='history':fixed+=[C,G,D*C,M*C,D*G,A*G,M*G]
 if model not in ['history','control','shared']:fixed+=[A*C]
 X=np.stack(fixed,1)
 B=v[layers].values;B=(B-B.mean(1,keepdims=True))/.1
 if model=='history':B*=0
 return X,B
def likelihood(t,b,B,w,off,y,n,rho):
 z=(Z-17.5)/15
 u=t[:,None]*z+b*B
 u-=u.max(1,keepdims=True)
 g=np.exp(u)[:,None,:]*w
 h=g.sum(2);g/=h[:,:,None]
 eta=np.log(h[:,1]/h[:,0])+off
 p=expit(eta)
 if rho:
  k=1/rho-1
  x=np.clip(k*p,1e-12,None);v=np.clip(k*expit(-eta),1e-12,None)
  ll=(gammaln(x+y)-gammaln(x)+gammaln(v+n-y)-gammaln(v)).sum()
  score=k*p*(1-p)*(digamma(x+y)-digamma(x)-digamma(v+n-y)+digamma(v))
 else:
  ll=(y*eta-n*np.logaddexp(0,eta)).sum()
  score=y-n*p
 grad=(g[:,1]-g[:,0])*score[:,None]
 return ll,grad@z,(grad*B).sum()
def train(a,b,model,rho,mode,ns,seed):
 assert set(a.f).isdisjoint(b.f)
 rng=np.random.default_rng(seed)
 X,B=inputs(a,b,model)
 N=len(a);J=X.shape[1]
 n=a.total.values;r=a.r.values;off=np.log(r)
 y=np.rint(n*a.q.values*r/(1-a.q.values+a.q.values*r))
 assert np.allclose(y/(y+(n-y)*r),a.q)
 w=W(a,mode)
 s=pd.get_dummies(a.key,dtype=float)
 p=pd.get_dummies(a.panel,dtype=float).values
 cell=pd.get_dummies(a.f+'|'+a.key,dtype=float).values
 sp=s.columns.get_indexer(b.key)
 base=np.c_[X[:N],1.5*s.values,p]
 z=np.zeros(base.shape[1]+cell.shape[1]+1)
 if model=='history':sigmas=[.125,.375,.625,.875,1.125,1.375,1.625,1.875,2.125,2.375]
 else:sigmas=np.arange(.125,2.51,.25)
 fits=[]
 for sd in sigmas:
  R=np.c_[base,sd*cell]
  def fun(u):
   ll,h,g=likelihood(R@u[:-1],u[-1],B[:N],w,off,y,n,rho)
   return .5*u@u-ll,u-np.r_[R.T@h,g]
  res=minimize(fun,z,jac=True,method='L-BFGS-B',options={'ftol':1e-14,'gtol':1e-6,'maxiter':500,'maxls':50})
  if np.max(abs(res.jac))>.001:res=minimize(fun,res.x,jac=True,method='BFGS',options={'gtol':1e-6})
  assert np.max(abs(res.jac))<.001
  z=res.x
  # Hessian of log likelihood in tilt and local-profile coefficient.
  t=R@z[:-1];c=z[-1];eps=1e-4
  def grad(t,c):return likelihood(t,c,B[:N],w,off,y,n,rho)[1:]
  h=(grad(t+eps,c)[0]-grad(t-eps,c)[0])/(2*eps)
  plus,minus=grad(t,c+eps),grad(t,c-eps)
  mix=(plus[0]-minus[0])/(2*eps)
  H=np.eye(len(z))
  H[:-1,:-1]-=R.T@(h[:,None]*R);H[:-1,-1]=H[-1,:-1]=-R.T@mix
  H[-1,-1]-=(plus[1]-minus[1])/(2*eps)
  L=np.linalg.cholesky(H)
  fits.append((sd,-res.fun-.5*sd**2-np.log(np.diag(L)).sum(),z,L))
 weights=softmax([v[1] for v in fits])
 draws=[];scale=[]
 for (sd,_,u,L),count in zip(fits,rng.multinomial(ns,weights)):
  if count:
   draws.append(u+solve_triangular(L.T,rng.normal(size=(len(z),count))).T)
   scale.extend([sd]*count)
 draws=np.vstack(draws);scale=np.array(scale)
 fixed=draws[:,:J]@X[N:].T
 hist=1.5*draws[:,J+np.maximum(sp,0)]*(sp>=0)
 if model=='cold':hist*=0
 # Unseen species, panels and species-forest deviations have zero conditional mode.
 def alloc(t):
  l=softmax(t[:,:,None]*((Z-17.5)/15)+draws[:,-1,None,None]*B[None,N:,:],axis=2)
  h=np.einsum('ijk,jlk->ijl',l,W(b,mode))
  return l,h[:,:,1]/h.sum(2)
 prof,q=alloc(fixed+hist)
 # Propagate new random effects for predictive checks. No held capture outcomes enter this step.
 new=1.5*rng.normal(size=(ns,b.key.nunique()))[:,pd.factorize(b.key)[0]]*(sp<0)
 panel=rng.normal(size=(ns,b.panel.nunique()))[:,pd.factorize(b.panel)[0]]
 ids=pd.factorize(b.f+'|'+b.key)[0]
 err=scale[:,None]*rng.normal(size=(ns,ids.max()+1))[:,ids]
 sim=alloc(fixed+hist+panel+new+err)[1]
 out=np.average(prof,axis=0)
 h=(out[:,None,:]*W(b,mode)).sum(2)
 pred=h[:,1]/h.sum(1)
 assert np.allclose(out.sum(1),1)
 beta=draws[:,J-1] if model not in ['history','control','shared'] else np.full(ns,np.nan)
 return pred,out,sim,dict(sd=np.dot(weights,sigmas),edge=weights[-1],pc=np.mean(beta),seen=(sp>=0).sum())
def task(arg):
 f,model,rho,mode,num=arg
 mask=data.f.isin(f)
 a=data[~mask].copy();b=data[mask].copy()
 pred,Q,sim,info=train(a,b,model,rho,mode,1200,20261224+num)
 return pred,Q,sim,info
forests=sorted(data.f.unique())
folds=[(f,) for f in forests]+list(itertools.combinations(forests,2))
configs=[('full',.02,'split10'),('control',.02,'split10'),('history',.02,'split10'),('full',0,'split10'),('full',.1,'split10'),('full',.02,'native'),('cold',.02,'split10'),('simple',.02,'split10'),('shared',.02,'split10')]
if __name__=='__main__':
 with Pool(5) as pool:
  for i,config in enumerate(configs):
   if i<int(os.environ.get('START',0)):continue
   results=pool.map(task,[(f,*config,k) for k,f in enumerate(folds)])
   np.savez_compressed('tmp_h7_'+str(i)+'.npz',**{str(k)+n:x for k,row in enumerate(results) for n,x in zip(['p','Q','sim'],row[:3])})
   pd.DataFrame([dict(held='|'.join(f),**r[-1]) for f,r in zip(folds,results)]).to_csv('tmp_f_'+str(i)+'.csv',index=False)
   print(i,config,flush=True)

