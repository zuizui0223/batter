"""Trait-associated dispersion conditional on observed count centroid; no absolute-height claim."""
from pathlib import Path
import itertools,json
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
O=Path(__file__).resolve().parent; R=O.parents[1]; D=R/'database/tables'
F=['finger','peak','band','mass']
p=pd.read_csv(O.parent/'vertical_niche_v1/profiles.csv')
p=p[p.order=='db_order'].drop_duplicates(['method','forest','source','panel','key'])
raw=pd.read_csv(D/'layer_records.csv.gz',low_memory=False)
# Source Table 1, Silva et al. 2020, doi:10.3390/d12020067.
m=raw.source_id.str.startswith('A2:bdffp_2020')
old=raw.loc[m,['record_id','source_id','name_original','layer','layer_rank','layer_rel','count']].copy()
raw.loc[m,'layer_rank']=raw.loc[m,'layer'].map({'u':0,'lm':1,'um':2,'sc':3})
raw.loc[m,'layer_rel']=raw.loc[m,'layer_rank']/3
for layer,n in [('um',0),('sc',2)]:
 raw.loc[m&(raw.source_id=='A2:bdffp_2020_cf')&(raw.name_original=='micronycteris_sanborni')&(raw.layer==layer),'count']=n
new=raw.loc[m,old.columns].copy()
patch=old.merge(new,on=['record_id','source_id','name_original','layer'],suffixes=('_old','_new'))
patch=patch[(patch.layer_rank_old!=patch.layer_rank_new)|(patch['count_old']!=patch['count_new'])]
if len(patch): patch.to_csv(O/'bdffp_patch.csv',index=False)
assert raw.loc[m].groupby('source_id')['count'].sum().tolist()==[1308,1769]
assert raw.loc[m].groupby(['source_id','layer_rank'])['count'].sum().tolist()==[1045,92,110,61,1316,170,238,45]
# Build count/effort arrays from raw native complete-stratum records, using earlier eligibility and traits.
raw=raw[(raw.primary_representation==1)&raw.accepted_key.notna()]
lookup={k:g for k,g in raw.groupby(['method','landscape_id','source_id','panel','accepted_key'],dropna=False)}
rows=[]
for r in p.itertuples():
 g=lookup[(r.method,r.forest,r.source,r.panel,r.key)].sort_values('layer_rank')
 c=g['count'].to_numpy(float); z=np.linspace(0,1,len(c))
 if len(c)!=r.L or not np.isclose(c.sum(),r.n):raise ValueError(r)
 e=g.effort.to_numpy(float) if r.effort else np.ones(r.L)
 basis='db_effort' if r.effort else 'missing'
 if r.source=='B:san_rafael_4':basis='simultaneous_equal_design'
 if r.source=='A2:southern_three_layers:Paranapiacaba':e=np.full(3,6300.);basis='published_effort'
 if r.source=='A2:southern_three_layers:PedrasGrandes':e=np.array([26910.,26460.,26460.]);basis='published_nonconcurrent'
 obs=c/c.sum(); actual=obs/e;actual/=actual.sum()
 x={k:getattr(r,k) for k in ['method','forest','source','panel','key','block','L','n','family','genus']+F}
 x.update(basis=basis,counts=json.dumps(c.tolist()),efforts=json.dumps(e.tolist()),center_obs=obs@z,center=actual@z,width=np.sqrt(actual@((z-actual@z)**2)),informative=0<obs@z<1)
 rows.append(x)
a=pd.DataFrame(rows)
env=pd.read_csv(O.parent/'gedi_multilayer_expansion_v1/environment_combined.csv')[['forest','upper30_z']]
a=a.merge(env,on='forest',how='left');a.to_csv(O/'profiles.csv',index=False)
# All outcome predictions conditional on known raw centroid, not an unconditional SDM.
# log P(count at stratum) = log effort + alpha*z + beta*(2z-1)^2 - log Z.
# alpha is individually profiled so fitted raw mean equals observed raw mean.
class Data:
 def __init__(self,h):
  self.h=h.reset_index(drop=True);L=int(h.L.max());N=len(h)
  self.z=np.zeros((N,L));self.q=np.zeros((N,L));self.loge=np.full((N,L),-np.inf);self.obs=np.zeros((N,L))
  for i,r in enumerate(h.itertuples()):
   l=r.L;z=np.linspace(0,1,l);self.z[i,:l]=z;self.q[i,:l]=(2*z-1)**2
   e=np.array(json.loads(r.efforts));self.loge[i,:l]=np.log(e/e.mean())
   c=np.array(json.loads(r.counts));self.obs[i,:l]=c/c.sum()
  self.mean=(self.obs*self.z).sum(1);self.oq=(self.obs*self.q).sum(1)
  self.w=1/h.groupby('forest').key.transform('size').to_numpy();self.w/=self.w.sum()
 def predict(self,beta):
  # monotonic root; bounded alpha sufficient for count means and regularized beta.
  lo=np.full(len(beta),-1000.);hi=-lo
  base=self.loge+beta[:,None]*self.q
  mid=np.zeros(len(beta))
  for _ in range(45):
   s=base+mid[:,None]*self.z;s-=s.max(axis=1,keepdims=True)
   p=np.exp(s);p/=p.sum(axis=1,keepdims=True)
   mu=(p*self.z).sum(1);err=mu-self.mean
   if np.max(abs(err))<1e-9:break
   lo=np.where(err<0,mid,lo);hi=np.where(err>=0,mid,hi)
   var=(p*(self.z-mu[:,None])**2).sum(1)
   nxt=mid-err/np.maximum(var,1e-15)
   mid=np.where(abs(err)<1e-10,mid,np.where((nxt>lo)&(nxt<hi),nxt,(lo+hi)/2))
  v=base+mid[:,None]*self.z
  lp=v-logsumexp(v,axis=1,keepdims=True);p=np.exp(lp)
  assert np.max(abs((p*self.z).sum(1)-self.mean))<2e-6
  return p,lp
 def score(self,betas):
  p,lp=self.predict(betas);nll=-(self.obs*np.where(np.isfinite(lp),lp,0)).sum(1)
  eq=(p*self.q).sum(1)
  return nll,eq,p
 def widths(self,p):
  inv=np.exp(-np.where(np.isfinite(self.loge),self.loge,0));s=p*inv;s/=s.sum(1)[:,None]
  mu=(s*self.z).sum(1)
  return np.sqrt((s*(self.z-mu[:,None])**2).sum(1)),s
def design(h,terms):
 d=pd.DataFrame({'intercept':1.,'acoustic':(h.method=='acoustic').astype(float),'detection':(h.method=='detection').astype(float),'layers':(h.L-3)/2},index=h.index)
 for k in F:d[k]=h[k]
 for k in ['finger','peak','band']:d[k+':upper30']=h[k]*h.upper30_z
 return d[terms].to_numpy(float)
B=['intercept','acoustic','detection','layers']
models={'base':B,'size':B+['mass'],'traits':B+F,'drop_finger':B+['peak','band','mass'],'drop_peak':B+['finger','band','mass'],'drop_band':B+['finger','peak','mass'],'bone_voice':B+F+['finger:peak']}
# explicit pair term (not environment) added by wrapper
def X(h,t):
 return np.column_stack([h.finger*h.peak if k=='finger:peak' else design(h,[k])[:,0] for k in t])
def fit(h,terms,ridge):
 d=Data(h);x=X(h,terms);pen=np.ones(len(terms))*ridge;pen[0]=0.001
 def obj(b):
  nll,eq,_=d.score(x@b)
  return d.w@nll+.5*np.sum(pen*b*b),x.T@(d.w*(eq-d.oq))+pen*b
 opt=minimize(obj,np.zeros(len(terms)),jac=True,method='L-BFGS-B',bounds=[(-20,20)]*len(terms),options={'ftol':1e-11,'gtol':1e-7})
 if not opt.success:raise RuntimeError(opt.message)
 return opt.x
def evaluate(h,terms,b):
 d=Data(h);nll,_,pred=d.score(X(h,terms)@b);w,p=d.widths(pred);wo,o=d.widths(d.obs)
 entropy=-(d.obs*np.log(np.maximum(d.obs,1e-300))).sum(1)
 sq=(w-wo)**2
 gaps=[]
 for _,g in h.reset_index(drop=True).groupby('block'):
  for i,j in itertools.combinations(g.index,2):
   gaps.append((np.minimum(p[i],p[j]).sum()-np.minimum(o[i],o[j]).sum())**2)
 return np.mean(nll-entropy),np.mean(sq),np.mean(gaps) if gaps else np.nan
def gate(h,minsp):
 h=h[(h.n>=10)].dropna(subset=F).copy()
 h=h[h.groupby('block').key.transform('size')>=minsp]
 h=h[h.informative].copy()
 return h[h.groupby('block').key.transform('size')>=max(2,minsp-1)]
# Synthetic verification only; independently specified generating curvature with unequal effort.
if '--self-test' in __import__('sys').argv:
 from scipy.special import softmax
 rng=np.random.default_rng(9);rows=[]
 for forest in range(4):
  for i,f in enumerate(np.linspace(-1,1,12)):
   z=np.linspace(0,1,5);e=np.array([2,1,3,1,2]);alpha=rng.uniform(-2,2)
   p=softmax(np.log(e)+alpha*z+(.4+1.4*f)*(2*z-1)**2)
   c=rng.multinomial(5000,p)
   rows.append(dict(forest=str(forest),block=str(forest),key=str(i),L=5,method='capture',counts=json.dumps(c.tolist()),efforts=json.dumps(e.tolist()),finger=f,peak=0.,band=0.,mass=0.,upper30_z=0.))
 h=pd.DataFrame(rows);b=fit(h,['intercept','finger'],.00001);print('expected slope 1.4, recovered',b[1]);assert abs(b[1]-1.4)<.15
 raise SystemExit(0)
sets={'all8':(a,4),'effort_design':(a[a.basis.isin(['db_effort','simultaneous_equal_design','published_effort'])],4),'capture':(a[a.method=='capture'],4),'exclude_bdffp':(a[a.forest!='BDFFP'],4),'min3':(a,3),'GEDI':(a[a.upper30_z.notna()],4),'GEDI_effort':(a[a.upper30_z.notna()&a.basis.isin(['db_effort','simultaneous_equal_design','published_effort'])],4),'effort_min3':(a[a.basis.isin(['db_effort','simultaneous_equal_design','published_effort'])],3),'GEDI_effort_min3':(a[a.upper30_z.notna()&a.basis.isin(['db_effort','simultaneous_equal_design','published_effort'])],3)}
sets['within_panel']=(a,4)
sets['within_panel_effort']=(a[a.basis.isin(['db_effort','simultaneous_equal_design','published_effort'])],3)
cov=[];cv=[];coef=[];foldcoef=[]
for name,(h,mins) in sets.items():
 h=gate(h,mins)
 if name.startswith('within_panel'):
  h[F]=h[F]-h.groupby('block')[F].transform('mean')
 cov.append([name,len(h),h.key.nunique(),h.forest.nunique(),h.block.nunique(),'|'.join(sorted(h.forest.unique()))])
 if h.forest.nunique()<3:continue
 mm=models.copy() if name in ['all8','effort_min3'] else {k:v for k,v in models.items() if k in ['base','size','traits','bone_voice']}
 if name.startswith('GEDI'):
  mm={'base':B,'traits':B+F,'peak_env':B+F+['peak:upper30'],'band_env':B+F+['band:upper30'],'joint_env':B+F+['peak:upper30','band:upper30']}
 print(name,len(h),h.forest.nunique(),flush=True)
 for ridge in ([.01,.001] if name in ['all8','GEDI','effort_min3'] else [.01]):
  for model,terms in mm.items():
   b=fit(h,terms,ridge)
   coef.extend([[name,ridge,model,t,v] for t,v in zip(terms,b)])
   for f in sorted(h.forest.unique()):
    te=h[h.forest==f];tr=h[h.forest!=f]
    for split in ['forest','forest_genus']:
     k=tr if split=='forest' else tr[~tr.genus.isin(te.genus)]
     k=k[k.groupby('block').key.transform('size')>=2]
     if k.forest.nunique()<2 or len(k)<8:continue
     beta=fit(k,terms,ridge)
     foldcoef.extend([[name,ridge,model,split,f,t,v] for t,v in zip(terms,beta)])
     cv.append([name,ridge,model,split,f,len(te),k.forest.nunique(),*evaluate(te,terms,beta)])
pd.DataFrame(cov,columns=['sample','profiles','species','forests','panels','names']).to_csv(O/'coverage.csv',index=False)
pd.DataFrame(coef,columns=['sample','ridge','model','term','beta']).to_csv(O/'effects.csv',index=False)
v=pd.DataFrame(cv,columns=['sample','ridge','model','holdout','forest','profiles','train_forests','kl','width_mse','overlap_mse']);v.to_csv(O/'holdout.csv',index=False)
v.groupby(['sample','ridge','holdout','model']).agg(folds=('forest','nunique'),kl=('kl','mean'),width_mse=('width_mse','mean'),overlap_mse=('overlap_mse','mean')).reset_index().to_csv(O/'summary.csv',index=False)

pd.DataFrame(foldcoef,columns=['sample','ridge','model','holdout','forest','term','beta']).to_csv(O/'fold_effects.csv',index=False)
