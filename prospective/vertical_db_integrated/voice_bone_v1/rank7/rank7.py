"""Joint, order-preserving vertical allocations. Run inside voice_bone_v1/rank7/."""
from pathlib import Path
import numpy as np,pandas as pd,itertools as it
from scipy.optimize import minimize
from scipy.special import betaln,digamma,expit,softmax
from multiprocessing import Pool
base=Path('../inputs') if Path('../inputs').exists() else Path('.')
d=pd.read_csv(base/'surveys.csv').merge(pd.read_csv(base/'species.csv'),validate='many_to_one').rename(columns={'landscape_id':'f','taxon_key':'s','panel_id':'p'})
d=d[d.f!='Greensboro'].reset_index(drop=True)
assert (d.f.nunique(),d.s.nunique(),d.n.sum())==(30,144,178592)
d['both']=d.lr.notna()&d.lb.notna()
d['ac']=(d.method=='acoustic').astype(int)
g=pd.read_csv('profiles.csv').query("scenario=='primary'").set_index('f')
layers=['d'+str(j) for j in range(0,35,5)]
assert g.n.sum()==18453
forests=sorted(g.index)
folds=[(f,) for f in sorted(d.f.unique())]+list(it.combinations(forests,2))
def fit(tr,te,name,rho=.02,check=False,scale_metric='d30'):
 assert not set(tr.f)&set(te.f)
 h=pd.concat([tr,te],ignore_index=True);n=len(tr)
 A=h.ac.to_numpy()
 s=tr.drop_duplicates('s')
 T=np.column_stack([((h[k]-s[k].mean())/s[k].std()).fillna(0) for k in ['lr','lb']])
 if name=='digit':T[:,1]=0
 if name=='voice':T[:,0]=0
 if name=='history':T*=0
 X=np.column_stack([T,T*A[:,None]])
 if name=='shared':X[:,2:]=0
 ids=pd.factorize(h.s)[0];pan=pd.factorize(h.p)[0]
 S=ids.max()+1;P=pan.max()+1
 J=9+S+P
 sd=np.r_[2.,2.,1.,1.,.65,.65,.35,.35,.4,np.full(S,1.25),np.full(P,.9)]
 # Scale and profile data are available only on matched forests.
 metric='gap7' if name=='gap' else scale_metric
 C2=np.zeros(len(h))
 if metric=='treeTemp':
  assert name=='joint'
  metric='tree'
  t2=g.loc[g.index.isin(tr.f),'temperature']
  C2=((h.f.map(g.temperature)-t2.mean())/t2.std()).fillna(0).clip(-2.5,2.5).to_numpy()
 t=g.loc[g.index.isin(tr.f),metric]
 C=((h.f.map(g[metric])-t.mean())/t.std()).fillna(0).clip(-2.5,2.5).to_numpy()
 if name not in ['upper','gap','joint','shared','trait','density_shift']:C*=0
 B=g[layers].reindex(h.f).fillna(0).values
 B=(B-B.mean(1,keepdims=True))/.1
 if name not in ['joint','profile','shared','trait']:B*=0
 L=np.arange(2.5,35,5);z=(L-17.5)/17.5
 cut=2
 y=tr.u.fillna(0).values;N=tr.n.fillna(0).values
 off=np.log(tr.r.values);k=1/rho-1
 def forward(v,m):
  r=X[:m]@v[2:6]+v[9+ids[:m]]*(name!='trait')
  scale=np.exp(v[6]*C[:m]+v[7]*C2[:m]) if name!='density_shift' else np.ones(m)
  tilt=v[A[:m]]+v[9+S+pan[:m]]+r*scale
  if name=='density_shift':tilt+=v[7]*C[:m]
  u=tilt[:,None]*z+v[8]*B[:m]
  e=np.exp(u-u.max(1,keepdims=True))
  lo=e[:,:cut].sum(1);hi=e[:,cut:].sum(1)
  eta=np.log((hi/(7-cut))/(lo/cut))
  return r,scale,e,lo,hi,eta
 def fn(v):
  r,scale,e,lo,hi,eta=forward(v,n)
  p=expit(eta+off);a=np.maximum(k*p,1e-11);b=np.maximum(k*(1-p),1e-11)
  ll=(betaln(a+y,b+N-y)-betaln(a,b)).sum()
  grad=k*p*(1-p)*(digamma(a+y)-digamma(a)-digamma(b+N-y)+digamma(b))
  # Limousin provides proportions only. Unit-weight fractional cross entropy.
  sub=N==0; q=tr.q.values[sub]
  ll+=np.sum(q*eta[sub]-np.logaddexp(0,eta[sub]))
  grad[sub]=q-p[sub]
  e[:,:cut]/=-lo[:,None];e[:,cut:]/=hi[:,None]
  w=grad*(e@z);ws=w*scale
  G=np.r_[np.bincount(A[:n],w,minlength=2),X[:n].T@ws,
      ws@(r*C[:n])*(name!='density_shift'),w@C[:n]*(name=='density_shift')+ws@(r*C2[:n]),
      grad@np.sum(e*B[:n],axis=1),np.bincount(ids[:n],ws,minlength=S)*(name!='trait'),
      np.bincount(pan[:n],w,minlength=P)]
  return .5*np.sum((v/sd)**2)-ll,v/sd**2-G
 init=np.zeros(J)
 opt=minimize(fn,init,jac=True,method='L-BFGS-B',bounds=[(None,None)]*6+[(-.9,.9)]+[(-.9,.9) if scale_metric=='treeTemp' else (None,None)]+[(None,None)]*(J-8),options={'ftol':1e-11,'maxiter':600})
 assert opt.success,opt.message
 v=opt.x
 r,sc,e,lo,hi,eta=forward(v,len(h))
 Q=e[n:]/e[n:].sum(1,keepdims=True)
 out=te[['f','p','method','s','both','q','n']].copy()
 out['pred']=expit(eta[n:]);out['rank']=r[n:];out['scale']=sc[n:]
 out['height']=Q@L
 for i in range(7):out['layer'+str(i)]=Q[:,i]
 assert np.allclose(Q.sum(1),1)
 assert np.allclose(out.pred,(Q[:,2:].sum(1)/5)/(Q[:,2:].sum(1)/5+Q[:,:2].sum(1)/2))
 if check:return fn,v
 return out,v[:9]
models=['history','digit','voice','fixed','upper','gap','profile','joint','shared','trait','density_shift','noHDC','highRho','captureOnly','noPool']
def task(arg):
 m,fs=arg
 h=d
 if m=='noHDC':h=d[~((d.ac==1)&d.hdc)]
 if m=='captureOnly':h=d[d.ac==0]
 if m=='noPool':h=d[(d.f!='Madre_Selva')|d.p.str.contains('pooled')]
 a=h[~h.f.isin(fs)];b=h[h.f.isin(fs)]
 out,v=fit(a,b,'joint' if m in models[11:] else m,.10 if m=='highRho' else .02)
 return out.assign(model=m,held='|'.join(fs)),[m,'|'.join(fs),*v]
if __name__=='__main__':
 runs=[]
 with Pool(5) as pool:
  for m in models:
   runs.extend(pool.map(task,[(m,fs) for fs in folds if m!='captureOnly' or all(f in set(d[d.ac==0].f) for f in fs)]))
   print(m,flush=True)
 pd.DataFrame([v for _,v in runs],columns='model held capture acoustic digit narrow digit_ac_delta narrow_ac_delta scale shift profile'.split()).to_csv('fits.csv',index=False)
 o=pd.concat([x for x,_ in runs])
 u=o[~o.held.str.contains('[|]')].copy()
 u.to_csv('single.csv.gz',index=False)
 o[o.held.str.contains('[|]')][['model','held','f','p','s','pred','rank']].to_csv('double.csv.gz',index=False)

