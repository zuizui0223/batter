"""Forecast differences of absolute effort-adjusted upper-share gaps between two unseen forests."""
from pathlib import Path
import pandas as pd,numpy as np,itertools
from scipy.spatial.distance import pdist
from scipy.stats import rankdata
root=Path('..') if Path('../links.csv').exists() else Path('.')
L=pd.read_csv(root/'links.csv')
S=pd.read_csv(root/'inputs/species.csv').set_index('taxon_key')
D=pd.read_csv(root/'inputs/surveys.csv')
env=pd.read_csv('locations.csv').set_index('f').join(pd.read_csv('power.csv').set_index('f')[['temperature','rain','rainCV']]).join(pd.read_csv('grid.csv').set_index('landscape_id')[['layers','height','total']])
if Path('modis.csv').exists():
 m=pd.read_csv('modis.csv')
 env=env.join(m[m['product']=='MOD17A3HGF'].set_index('f')['mean'].rename('npp')).join(m[m['product']=='MOD44B'].set_index('f')[['mean','loss']].rename(columns={'mean':'tree'}))
env.to_csv('environment.csv')
rng=np.random.default_rng(20261225)
results=[];preds=[]
def evaluate(group,v,name,scope):
 x=v.dropna(subset=[name+'1',name+'2']).copy()
 x['dx']=x[name+'2']-x[name+'1']
 x['y']=100*(abs(x.dif2)-abs(x.dif1))
 forests,ei=np.unique(x[['f1','f2']].values.flatten(),return_inverse=True)
 i,j=ei.reshape(-1,2).T
 edges,k=np.unique(np.column_stack([i,j]),axis=0,return_inverse=True)
 k=k.ravel();E=len(edges);F=len(forests)
 if not E:return
 a,b=edges.T
 train=((a[:,None]!=a)&(a[:,None]!=b)&(b[:,None]!=a)&(b[:,None]!=b))
 n=np.bincount(k)
 y=x.y.values; dx=x.dx.values
 avg=lambda z: np.bincount(k,z)/n
 W=1/(E*n[k])
 # Least squares through origin on signed differences, equal forest-pair weights.
 # Fixed mild ridge of 10% of design sum of squares.
 def ratio(u,d):return np.divide(u,d*1.1,out=np.zeros_like(u),where=d>1e-14)
 slope=ratio(train@avg(dx*y),train@avg(dx**2))
 est=dx*slope[k]
 assert not any(train.diagonal())
 if train.sum(1).min()<3 or F<5:return
 hit=lambda e:np.where((abs(e)<1e-10)|(abs(y)<1e-10),.5,(e*y>0).astype(float))
 gain=abs(y)-abs(y-est);acc=hit(est)
 loo=np.array([np.mean(avg(gain)[(a!=f)&(b!=f)]) for f in range(F)])
 perm=np.nan
 if scope=='stable' and name in env.columns:
  z=env.loc[forests,name].values
  assert np.allclose(z[j]-z[i],dx)
  # Refit every fold after shuffling whole landscape covariates.
  more=0
  for chunk in range(20):
   u=rng.permuted(np.tile(z,(100,F)),axis=1)
   xx=u[:,b]-u[:,a]
   beta=ratio((xx*avg(y))@train.T,(xx**2)@train.T)
   nullgain=(abs(y)-abs(y-(xx*beta)[:,k]))@W
   more+=np.sum(nullgain>=gain@W-1e-10)
  perm=(more+1)/2001
 x['pred']=est;x['gain']=gain;x['acc']=acc
 dy=x.groupby(['s1','s2'])[['gain','acc']].mean()
 results.append([group,scope,name,F,E,len(x),len(dy),np.mean(slope>0),acc@W,abs(y)@W,abs(est)@W,abs(y-est)@W,gain@W,dy.acc.mean(),dy.gain.mean(),loo.min(),loo.max(),perm])
 if scope=='stable':
  preds.append(pd.DataFrame(dict(group=group,metric=name,f1=forests[a],f2=forests[b],n=n,actual=avg(y),pred=avg(est),gain=avg(gain),accuracy=avg(acc),slope=slope)))
for group,h in L.groupby('group'):
 method,trait=('capture','lr') if group=='bone' else ('acoustic','lb')
 roster=D[D.method==method].groupby('landscape_id').taxon_key.agg(set)
 def community(s1,s2,f):
  peers=sorted(roster[f]-{s1,s2})
  r=S.reindex(peers)[trait].dropna().values
  return len(peers),pdist(r[:,None]).mean() if len(r)>=3 else np.nan
 for j in '12':
  h[['richness'+j,'dispersion'+j]]=[community(s,t,f) for s,t,f in zip(h.s1,h.s2,h['f'+j])]
  for c in env.columns[3:]:h[c+j]=h['f'+j].map(env[c])
 robust=h[(h.s1!='artibeus_lituratus')|(h.s2!='carollia_perspicillata')]
 for scope,q in [('stable',h[h.order==1]),('all',h),('other',robust[robust.order==1])]:
  for c in list(env.columns[3:])+['richness','dispersion']:evaluate(group,q,c,scope)
out=pd.DataFrame(results,columns='group scope predictor forests edges rows dyads positive direction fixed magnitude mae gain dyad_direction dyad_gain min_omit_gain max_omit_gain p_gain'.split())
p=out.p_gain.dropna().sort_values()
out.loc[p.index,'holm']=np.minimum(1,np.maximum.accumulate(p.values*np.arange(len(p),0,-1)))
out.to_csv('transfer.csv',index=False)
pd.concat(preds).to_csv('forecasts.csv',index=False)
print(out.query("scope=='stable'").round(3).to_string(index=False))
