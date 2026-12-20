from pathlib import Path
import pandas as pd, numpy as np, itertools as it, sys
from scipy.linalg import qr
here=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else here/'results'
out.mkdir(exist_ok=True,parents=True)
raw=pd.read_csv(here/'captures.csv')
env=pd.read_csv(here/'gedi_metrics.csv')
assert not raw.duplicated(['panel','sp']).any()
assert (raw.n==raw.upper_count+raw.lower_count).all()
def build(b,prior=.5):
 rng=np.random.default_rng(1240)
 b=b.sort_values(['panel','sp']).reset_index(drop=True)
 v=rng.beta(b.upper_count.values+prior,b.lower_count.values+prior,size=(30000,len(b)))
 v=v/(v+(1-v)*b.effort_ratio.values)
 per=[]
 for (f,p),g in b.groupby(['forest','panel']):
  for i,j in it.combinations(g.index,2):
   a,c=b.loc[i],b.loc[j]
   assert a.sp<c.sp
   per.append([a.sp+'|'+c.sp,f,p,abs(a.S-c.S),abs(a.F-c.F),abs(a.A-c.A),a.S>c.S,np.mean(v[:,i]>v[:,j]),np.sign(a.u-c.u),np.log(min(a.n,c.n))])
 per=pd.DataFrame(per,columns='pair forest panel ds df da orient q sign logn'.split())
 f=per.groupby(['pair','forest']).agg(ds=('ds','first'),df=('df','first'),da=('da','first'),orient=('orient','first'),q=('q','mean'),sign=('sign','mean'),logn=('logn','mean'),panels=('panel','size')).reset_index()
 rows=[];focus=[]
 for k,g in f.groupby('pair'):
  if len(g)<2:continue
  for a,c in it.combinations(g.itertuples(),2):
   r=a.q*(1-c.q)+(1-a.q)*c.q
   obs=float(a.sign*c.sign<0) if a.sign*c.sign!=0 else np.nan
   rows.append([k,a.forest,c.forest,a.ds,a.df,a.da,(a.logn+c.logn)/2,r,obs,int(r>=.95)])
  for a in g.itertuples():
   ref=g[g.forest!=a.forest].q.mean()
   focus.append([k,a.forest,a.ds,a.df,a.da,a.logn,a.q*(1-ref)+(1-a.q)*ref,abs(ref-.5)*2,len(g),1-a.q if a.orient else a.q])
 return f,pd.DataFrame(rows,columns='pair f1 f2 ds df da logn rev obs confident'.split()),pd.DataFrame(focus,columns='pair f1 ds df da logn disagreement certainty nf mismatch'.split())
def prep(h,envval,kind,control=True):
 h=h.copy().reset_index(drop=True)
 fs=sorted(envval.index)
 d=h.ds.values
 d=(d-d.mean())/d.std()
 h['zds']=d
 w=1/h.groupby('pair').pair.transform('size').values
 w=np.sqrt(w)
 labels=h.f1.map({f:i for i,f in enumerate(fs)}).values
 if kind.startswith('cross'):
  labels2=h.f2.map({f:i for i,f in enumerate(fs)}).values
  fixed=[np.ones(len(h)),d,h.df.values,h.logn.values]
  if control and h.da.notna().all():fixed.append(h.da.values)
 else:
  labels2=None
  fixed=[*pd.get_dummies(h.pair,dtype=float).values.T,h.logn.values]
  if kind=='focus':fixed.append(h.certainty.values)
 X=np.array(fixed).T*w[:,None]
 Q,R,P=qr(X,mode='economic',pivoting=True)
 Q=Q[:,:np.linalg.matrix_rank(R)]
 return h,w,d,labels,labels2,Q
def fit(h,envval,kind,outcome,perms=9999):
 h=h.dropna(subset=[outcome]).copy()
 h,w,d,l,l2,Q=prep(h,envval,kind)
 y=w*h[outcome].values;y=y-Q@(Q.T@y)
 v=envval.sort_index().values;v=(v-v.mean())/v.std()
 def batches(V):
  g=V[:,l].T
  if l2 is not None:
   g=(g+V[:,l2].T)/2 if kind=='cross' else np.maximum(g,V[:,l2].T)
  X=w[:,None]*g;Z=X*d[:,None]
  X-=Q@(Q.T@X);Z-=Q@(Q.T@Z)
  xx=(X*X).sum(0);zz=(Z*Z).sum(0);xz=(X*Z).sum(0)
  xy=y@X;zy=y@Z
  den=xx*zz-xz*xz
  return np.array([(zz*xy-xz*zy)/den,(xx*zy-xz*xy)/den]).T
 b=batches(v[None,:])[0]
 if perms:
  rng=np.random.default_rng(995)
  V=v[rng.random((perms,len(v))).argsort(axis=1)]
  sim=np.concatenate([batches(V[i:i+300]) for i in range(0,perms,300)])
  p=(1+(np.abs(sim)>=np.abs(b)-1e-12).sum(0))/(perms+1)
 else:p=[np.nan]*2
 return [len(h),h.pair.nunique(),len(v),*b,*p]
results=[];lfo=[];support=[]
for scenario,prior,minn,ar in [('primary',.5,5,True),('grid',.5,5,True),('near',.5,5,True),('tall',.5,5,True),('highQ',.5,5,True),('early',.5,5,True),('expanded',.5,5,False),('min10',.5,10,True),('uniform',1,5,True)]:
 m=env[(env.scenario== (scenario if scenario in ['grid','near','tall','highQ','early'] else 'primary'))&(env.n>=30)&(env.days>=2)].set_index('forest').gap
 b=raw[(raw.n>=minn)&raw.forest.isin(m.index)].copy()
 if ar:b=b.dropna(subset=['A'])
 f,h,j=build(b,prior)
 # Only forests occurring in a repeated pair.
 m=m.loc[sorted(set(h.f1)|set(h.f2))]
 support.append([scenario,len(b),b.sp.nunique(),len(m),h.pair.nunique(),len(h),h.obs.notna().sum(),h.obs.sum(),h.confident.sum()])
 for kind,k,outcome in [('cross',h,'rev'),('crossmax',h,'rev'),('cross',h,'obs'),('cross',h,'confident'),('focus',j[j.nf>=3],'disagreement'),('mismatch',j,'mismatch')]:
  if scenario!='primary' and (kind not in ['cross','focus','mismatch'] or outcome not in ['rev','disagreement','mismatch']):continue
  if k.empty:continue
  mm=m.loc[sorted(set(k.f1)| (set(k.f2) if 'f2' in k else set()))]
  results.append([scenario,kind,outcome,*fit(k,mm,kind,outcome)])
 if scenario=='primary':
  f.to_csv(out/'forest_pairs.csv',index=False)
  h.to_csv(out/'cross_forest.csv',index=False)
  j.to_csv(out/'focal.csv',index=False)
  for ff in m.index:
   k=h[(h.f1!=ff)&(h.f2!=ff)]
   mm=m.loc[sorted(set(k.f1)|set(k.f2))]
   lfo.append([ff,*fit(k,mm,'cross','rev',0)])
  print('primary',support[-1],flush=True)
pd.DataFrame(results,columns='scenario model outcome rows pairs forests beta_gap beta_interaction p_gap p_interaction'.split()).to_csv(out/'models.csv',index=False)
pd.DataFrame(lfo,columns='excluded rows pairs forests beta_gap beta_interaction p_gap p_interaction'.split()).to_csv(out/'leave_forest.csv',index=False)
pd.DataFrame(support,columns='scenario records species forests pairs comparisons observed_n observed_reversals confident'.split()).to_csv(out/'support.csv',index=False)
# Descriptive proximity groups based on the unique repeated dyads, not on outcome.
h=pd.read_csv(out/'cross_forest.csv')
bounds=h.drop_duplicates('pair').ds.quantile([1/3,2/3]).values
h['group']=pd.cut(h.ds,[-np.inf,*bounds,np.inf],labels=['near','middle','far'])
tbl=[]
for k,g in h.groupby('group',observed=True):
 pairmeans=g.groupby('pair').agg(rev=('rev','mean'),obs=('obs','mean'))
 tbl.append([k,len(pairmeans),len(g),pairmeans.rev.mean(),pairmeans.obs.mean(),g.obs.notna().sum(),g.confident.sum()])
pd.DataFrame(tbl,columns='group pairs comparisons mean_posterior_reversal mean_observed_reversal observed_n confident'.split()).to_csv(out/'proximity.csv',index=False)
# Case ledger, including which forest has more canopy-profile valley depth.
m=env[env.scenario=='primary'].set_index('forest').gap
h=h[h.confident==1].copy()
h['gap1']=h.f1.map(m);h['gap2']=h.f2.map(m)
h.to_csv(out/'high_probability_cases.csv',index=False)
