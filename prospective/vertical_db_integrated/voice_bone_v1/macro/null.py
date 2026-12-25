"""Conditional recording-count simulations at fixed species and panel effects."""
import sys,pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent.parent))
from common import *
from scipy.special import expit
from itertools import combinations
rng=np.random.default_rng(251226)
rows=[]
for label,h,x in [('bone',ph,'lr'),('voice',ie,'lb')]+[('omit_'+f,ie[ie.landscape_id!=f],'lb') for f in sorted(ie[ie.n.notna()].landscape_id.unique())]:
 for th in ([1] if label.startswith("omit") else [1,10]):
  a=h[h[x].notna()&(h.n>=th)].copy().reset_index(drop=True)
  a=a[a.groupby('panel_id').q.transform('size')>1].reset_index(drop=True)
  s,sp=pd.factorize(a.taxon_key);p,pn=pd.factorize(a.panel_id);ns=len(sp)
  off=np.log(a.r.values);n=a.n.values.astype(int);y=a.u.values
  def fit(t):
   eta=t[s]+t[ns+p]+off;v=n*expit(eta)-y
   return np.sum(n*np.logaddexp(0,eta)-y*eta)+.08*(t@t),np.r_[np.bincount(s,v),np.bincount(p,v)]+.16*t
  z=minimize(fit,np.zeros(ns+len(pn)),method='L-BFGS-B',jac=True)
  assert z.success
  prob=expit(z.x[s]+z.x[ns+p]+off)
  i,j=dy(a)
  flip=np.where(s[i]<s[j],1,-1)
  pair=np.minimum(s[i],s[j])*ns+np.maximum(s[i],s[j])
  f=pd.factorize(a.landscape_id)[0][i]
  loc,idx=pd.factorize(pair*1000+f)
  v=pd.DataFrame({'key':idx//1000,'index':np.arange(len(idx))})
  w=v.merge(v,on='key').query('index_x < index_y')
  aa=w.index_x.values;bb=w.index_y.values
  ids=pd.factorize(w.key)[0];cnt=np.bincount(loc)
  def calc(q):
   g=np.round(np.bincount(loc,(q[i]-q[j])*flip)/cnt,11)
   valid=(g[aa]*g[bb]!=0)
   weights=np.bincount(ids,valid,minlength=ids.max()+1)
   sel=weights>0
   def avg(x):return (np.bincount(ids,valid*x)[sel]/weights[sel]).mean()
   return sel.sum(),avg(g[aa]*g[bb]>0),100*avg(abs(abs(g[aa])-abs(g[bb])))
  actual=calc(a.q.values)
  for rho in ([.05] if label.startswith("omit") else [0,.02,.05,.10]):
   k=1/rho-1 if rho else 0
   sim=[]
   for _ in range(1999):
    u=rng.binomial(n,rng.beta(prob*k,(1-prob)*k) if k else prob)
    sim.append(calc(u/(u+a.r.values*(n-u))))
   for l,metric in enumerate(['dyads','order','change']):
    r=np.array(sim)[:,l]
    rows.append([label,th,rho,metric,actual[l],r.mean(),*np.quantile(r,[.025,.975]),(1+sum(r>=actual[l]))/2000])
o=pd.DataFrame(rows,columns='group min_n rho outcome observed simulated lo hi upper_tail'.split())
o.to_csv('null.csv',index=False)
print(o.query("outcome=='change'").round(3).to_string(index=False))
