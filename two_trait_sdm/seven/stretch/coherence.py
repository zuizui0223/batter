"""Retrospective tests of covariance between disjoint pairs."""
import numpy as np,pandas as pd,itertools as it
from scipy.optimize import minimize
from scipy.special import expit
from scipy.sparse import csr_matrix
def data(name):
 if name=='expanded':d=pd.read_csv('expanded.csv')
 else:
  d=pd.read_csv('../seven/input.csv').rename(columns={'total':'n','key':'s'})
  u=d.n*d.q*d.r/(1-d.q+d.q*d.r)
  assert abs(u-u.round()).max()<1e-6
  d['u']=u.round()
 d['q']=d.u/(d.u+(d.n-d.u)*d.r)
 d['panel']=d.f+'|'+d.p
 return d
def make(d):
 # Each quadruplet has exactly three disjoint pairings.
 panels={k:v.set_index('s')['index'] for k,v in d.reset_index().groupby(['f','p'])}
 rows=[];pp=[];ff=[]
 for a,b in it.combinations(panels,2):
  if a[0]==b[0]:continue
  s=sorted(set(panels[a].index)&set(panels[b].index))
  if len(s)<4:continue
  edge=(a[0],b[0])
  if edge not in ff:ff.append(edge)
  for i,j,k,l in it.combinations(s,4):
   for v in [(i,j,k,l),(i,k,j,l),(i,l,j,k)]:
    rows.append([*[panels[a][x] for x in v],*[panels[b][x] for x in v],len(pp)])
  pp.append(ff.index(edge))
 mat=lambda ids:csr_matrix((np.ones(len(ids)),(ids,np.arange(len(ids)))))
 ix=np.array(rows).T
 return ix[:-1],mat(ix[-1]),mat(pp),ff
def divide(x,y):return np.divide(x,y,out=np.full_like(x,np.nan,dtype=float),where=y>0)
def metric(q,plan,stable):
 (a,b,c,d,A,B,C,D),M,N,ff=plan
 x=q[a]-q[b];y=q[c]-q[d];X=q[A]-q[B];Y=q[C]-q[D]
 p=abs(X)-abs(x);r=abs(Y)-abs(y)
 valid=((x*X>1e-10)&(y*Y>1e-10)) if stable else np.ones_like(x,dtype=bool)
 directed=valid&(abs(p)>1e-10)&(abs(r)>1e-10)
 def red(z,k):
  m=divide(M@(z*k),M@k.astype(float))
  return divide(N@np.nan_to_num(m),N@np.isfinite(m).astype(float))
 return {'same':red(p*r>0,directed),'product':red(p*r,valid),'copy_gain':red((abs(p)+abs(r))/2-abs(p-r),valid),'delta':red((abs(p)+abs(r))/2,valid)}
def null(d):
 # species + survey intercept only, effort offset. No species by forest interaction.
 X=pd.get_dummies(d[['panel','s']],dtype=float).values
 n=d.n.values;u=d.u.values;off=np.log(d.r.values)
 def obj(b):
  z=X@b+off
  return n@np.logaddexp(0,z)-u@z+.08*b@b,X.T@(n*expit(z)-u)+.16*b
 fit=minimize(obj,np.zeros(X.shape[1]),jac=True,method='L-BFGS-B',options={'maxiter':3000,'ftol':1e-12})
 assert fit.success
 return expit(X@fit.x+off)[:,None]
if __name__=='__main__':
 rng=np.random.default_rng(2326)
 rows=[];edges=[];sims=[]
 for name in ['matched','expanded']:
  base=data(name)
  for scenario in ['main','n10','no_lituratus','no_perspicillata','no_both']:
   d=base.copy()
   if scenario=='n10':d=d[d.n>=10]
   if scenario in ('no_lituratus','no_both'):d=d[d.s!='artibeus_lituratus']
   if scenario in ('no_perspicillata','no_both'):d=d[d.s!='carollia_perspicillata']
   d=d.reset_index(drop=True)
   plan=make(d);ff=plan[-1]
   for stable in [False,True]:
    z=pd.DataFrame({k:v[:,0] for k,v in metric(d.q.values[:,None],plan,stable).items()})
    z['f'],z['g']=zip(*ff)
    z['set']=name;z['scenario']=scenario;z['stable']=stable
    edges.append(z)
    fs=set(z.f)|set(z.g)
    loo=[z[(z.f!=f)&(z.g!=f)].same.mean() for f in fs]
    rows.append([name,scenario,stable,len(fs),len(ff),len(plan[0][0]),z.same.count(),z.same.mean(),np.nanmin(loo),np.nanmax(loo),z['product'].mean(),z.copy_gain.mean(),z.delta.mean()])
   if scenario!='main':continue
   prob=null(d);n=d.n.values[:,None].astype(int);r=d.r.values[:,None]
   for rho in [0,.02,.10]:
    vals=[]
    for _ in range(100):
     p=prob if not rho else rng.beta(prob*(1/rho-1),(1-prob)*(1/rho-1),size=(len(n),20))
     u=rng.binomial(n,p,size=(len(n),20));q=u/(u+(n-u)*r)
     vals.append(np.array([[np.nanmean(k,axis=0) for k in metric(q,plan,st).values()] for st in (False,True)]))
    for st,block in enumerate(np.concatenate(vals,axis=2)):
     for key,samples in zip(['same','product','copy_gain','delta'],block):
      obs=edges[-2+st][key].mean()
      sims.append([name,rho,st,key,obs,*np.quantile(samples,[.025,.5,.975]),(1+sum(samples>=obs))/2001])
 out=pd.DataFrame(rows,columns='set scenario stable forests forest_pairs contrasts scored_pairs same loo_min loo_max product copy_gain delta'.split())
 out.to_csv('summary.csv',index=False)
 pd.concat(edges).to_csv('edges.csv',index=False)
 pd.DataFrame(sims,columns='set rho stable metric obs lo median hi upper_tail'.split()).to_csv('null.csv',index=False)
