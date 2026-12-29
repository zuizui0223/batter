"""Regional recording-proxy conditional diet comparison; positive links only."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
P=Path(__file__).parent;V=P.parent/'macro_resource_sdm_v2';D=P.parent/'trait_interaction_resource_v1'
B=['mass_g','t3','t5','peak_frequency_khz','call_bandwidth_khz'];E=['size_center','forest_center','dispersal_center']
p=pd.read_csv(V/'prey_candidates.csv').sort_values('taxonID').reset_index(drop=True)
b=pd.read_csv(D/'bat_features.csv.gz').dropna(subset=B+['genus','family']).set_index('accepted_key')
k=p.taxonID.to_numpy();ix={n:i for i,n in enumerate(k)};N=len(k)
# Candidate attributes standardized inside fixed candidate universe; missing gets neutral value.
X=p[E].apply(lambda x:(x-x.mean())/x.std()).fillna(0).to_numpy()
masks=[np.flatnonzero(p.order.eq(o)) for o in sorted(p.order.unique())]
ac=pd.read_csv(P/'country_counts.csv').pivot(index='country',columns='taxonID',values='records').reindex(columns=k)
assert ac.notna().all().all()
raw=np.log1p(ac.to_numpy());A=raw.copy()
for mask in masks:A[:,mask]-=A[:,mask].mean(axis=1,keepdims=True)
a=pd.DataFrame(A,index=ac.index,columns=k)
d=pd.read_csv(V/'diet_links.csv').drop_duplicates(['accepted_key','study','country','taxonID'])
d=d[d.country.isin(ac.index)&d.accepted_key.isin(b.index)].copy()
# Exclude uninformative singleton-order links from target; eligibility of >=3 distinct prey across regions.
valid_orders=set(p.order.value_counts().loc[lambda x:x>1].index)
d=d[d.order.isin(valid_orders)]
elig=d.groupby('accepted_key').taxonID.nunique()
d=d[d.accepted_key.isin(elig[elig>=3].index)]
cases=[];q=[]
for (bat,study,country),g in d.groupby(['accepted_key','study','country']):
 y=np.zeros(N);y[[ix[t] for t in g.taxonID]]=1/g.taxonID.nunique()
 cases.append([bat,b.loc[bat,'genus'],study,country,len(g),g.taxonID.nunique()])
 q.append(y)
C=pd.DataFrame(cases,columns=['bat','genus','study','country','links','prey']);Q=np.asarray(q)
C.to_csv(P/'cases.csv',index=False)
AT=a.loc[C.country].to_numpy()
BT=b.loc[C.bat,B].to_numpy()
arms={'generic':([],0),'generic_avail':([],1),'traits':(list(range(5)),0),'traits_avail':(list(range(5)),1),
'mass_avail':([0],1),'dIII_avail':([0,1],1),'dV_avail':([0,2],1),'acoustic_avail':([0,3,4],1),
'generic_offset':([],2),'traits_offset':(list(range(5)),2)}
def weights(c):
 n=c.bat.nunique()
 return (1/c.groupby('bat').bat.transform('size')/n).to_numpy()
def fit(tr,te,arm):
 ids,mode=arms[arm];w=weights(C.iloc[tr]);trainQ=Q[tr];testQ=Q[te]
 # One effective species weight total scaled to number of species for smoothed prior.
 f=(trainQ*w[:,None]).sum(0)*C.iloc[tr].bat.nunique()
 lp=np.log(f+1/N)
 mat=b.loc[C.iloc[tr].bat.unique(),B].to_numpy();mu=mat.mean(0);sd=mat.std(0);sd[sd<1e-10]=1
 z=(BT[tr][:,ids]-mu[ids])/sd[ids];zt=(BT[te][:,ids]-mu[ids])/sd[ids]
 nmain=X.shape[1];nint=len(ids)*nmain;dim=nmain+nint+(mode==1)
 def design(v,z,avail):
  s=lp[None,:]+np.tile(X@v[:nmain],(len(z),1))
  if ids:s+=z@v[nmain:nmain+nint].reshape(len(ids),nmain)@X.T
  if mode:s+=avail*(v[-1] if mode==1 else 1)
  return s
 def normalize(s):
  l=s.copy()
  for ii in masks:l[:,ii]-=logsumexp(s[:,ii],axis=1,keepdims=True)
  return l
 def loss(v):
  logp=normalize(design(v,z,AT[tr]));err=np.exp(logp)
  for ii in masks:err[:,ii]*=trainQ[:,ii].sum(1,keepdims=True)
  err=(err-trainQ)*w[:,None]
  g=err.sum(0)@X
  if ids:g=np.r_[g,(z.T@err@X).ravel()]
  if mode==1:g=np.r_[g,np.sum(err*AT[tr])]
  return -np.sum(trainQ*logp*w[:,None])+.1*np.dot(v,v),g+.2*v
 r=minimize(loss,np.zeros(dim),jac=True,method='L-BFGS-B',options={'maxiter':300,'ftol':1e-12,'gtol':1e-7})
 assert r.success,(arm,r.message)
 pred=normalize(design(r.x,zt,AT[te]))
 assert all(np.allclose(np.exp(pred[:,ii]).sum(1),1) for ii in masks)
 return -np.sum(pred*testQ,axis=1),r.x,float(np.max(np.abs(r.jac))),lp,mu,sd
scores=[];audit=[];skips=[];models=[]
for split in ['genus','country','joint']:
 groups=list(C.genus.unique()) if split=='genus' else list(C.country.unique()) if split=='country' else list(C[['genus','country']].drop_duplicates().itertuples(index=False,name=None))
 for g in sorted(groups):
  if split=='genus':test=C.genus.eq(g);train=~test
  elif split=='country':test=C.country.eq(g);train=~test
  else:test=C.genus.eq(g[0])&C.country.eq(g[1]);train=C.genus.ne(g[0])&C.country.ne(g[1])
  tr=np.flatnonzero(train);te=np.flatnonzero(test);group='|'.join(g) if split=='joint' else g
  nt=C.iloc[tr].bat.nunique();ng=C.iloc[tr].genus.nunique()
  if nt<10 or ng<3:skips.append([split,group,len(te),nt,ng]);continue
  for arm in arms:
   l,coef,grad,lp,mu,sd=fit(tr,te,arm)
   for j,v in zip(te,l):scores.append([split,group,j,C.iloc[j].bat,C.iloc[j].genus,C.iloc[j].country,arm,v])
   audit.append([split,group,arm,len(tr),nt,ng,len(te),grad,float(coef[-1]) if arms[arm][1]==1 else np.nan])
   models.append({'split':split,'held':group,'arm':arm,'coef':coef.tolist(),'logprior':lp.tolist(),'mu':mu.tolist(),'sd':sd.tolist()})
S=pd.DataFrame(scores,columns=['split','held','case','bat','genus','country','arm','logloss'])
S.to_csv(P/'case_scores.csv.gz',index=False,compression={'method':'gzip','mtime':0})
pd.DataFrame(audit,columns=['split','held','arm','training_cases','training_bats','training_genera','test_cases','max_gradient','availability_beta']).to_csv(P/'optimizer_audit.csv',index=False)
pd.DataFrame(skips,columns=['split','held','test_cases','training_bats','training_genera']).to_csv(P/'excluded_folds.csv',index=False)
(P/'models.json').write_text(json.dumps(models,separators=(',',':')))
M=S.groupby(['split','arm','bat']).logloss.mean().reset_index()
o=M.groupby(['split','arm']).agg(bats=('bat','nunique'),loss=('logloss','mean')).reset_index()
for i,row in o.iterrows():
 t=S[S.split.eq(row.split)&S.arm.eq(row.arm)];o.loc[i,'cases']=t.case.nunique();o.loc[i,'countries']=t.country.nunique();o.loc[i,'genera']=t.genus.nunique();o.loc[i,'folds']=t.held.nunique()
o.to_csv(P/'scores.csv',index=False)
gains=[]
for split in S.split.unique():
 m=M[M.split.eq(split)].pivot(index='bat',columns='arm',values='logloss')
 for base,alt in [('generic','generic_avail'),('generic','traits'),('generic_avail','traits_avail'),('traits','traits_avail'),('generic_avail','mass_avail'),('generic_avail','dIII_avail'),('generic_avail','dV_avail'),('generic_avail','acoustic_avail'),('generic_offset','traits_offset'),('generic','generic_offset')]:
  delta=m[base]-m[alt];gains.append([split,base,alt,len(delta),delta.mean(),sum(delta>0)])
g=pd.DataFrame(gains,columns=['split','base','added','bats','mean_gain','positive_bats'])
g.to_csv(P/'gains.csv',index=False)
print('cases',len(C),'bats',C.bat.nunique(),'genera',C.genus.nunique(),'countries',C.country.nunique(),'links',len(d),'prey',d.taxonID.nunique());print(o.to_string(index=False));print(g.to_string(index=False))
