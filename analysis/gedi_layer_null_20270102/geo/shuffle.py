"""Exact per-shot means and conditional draws of forest totals under random height order."""
import numpy as np,pandas as pd
from itertools import combinations
from functools import lru_cache
from pathlib import Path
B=9999
rng=np.random.default_rng(20270102)
@lru_cache(None)
def law(n,k):
 # Every arrangement of k low bins corresponds to k!(n-k)! permutations of the PAVD vector
 vals=[]
 for a in combinations(range(n),k):
  st=0;mx=0
  for j in range(n):
   st=st+1 if j in a else 0
   mx=max(mx,st)
  vals.append((5*mx,int(mx<k)))
 u,c=np.unique(vals,axis=0,return_counts=True)
 return u,c/c.sum()
def shuffle(v,N,cut):
 valid=np.arange(6)<N[:,None]
 low=valid&(v<cut)
 k=low.sum(1)
 score=np.zeros(len(v));run=score.copy()
 for j in range(6):
  run=(run+1)*low[:,j];score=np.maximum(score,run)
 obs=np.array([5*score.sum(),(score<k).sum()])
 mu=np.zeros(2);sim=np.zeros((B,2))
 for (a,b),m in zip(*np.unique(np.c_[N,k],axis=0,return_counts=True)):
  counts.append([radius,s.forest,cut,a,b,m])
  u,p=law(a,b)
  mu+=m*(p@u)
  sim+=rng.multinomial(m,p,size=B)@u
 return obs,mu,sim,k
out=[];sims={};counts=[]
def add(metric,obs,mu,sim,num,vol,inform):
 samples=(sim-mu)/num
 key=f'{radius}_{s.forest}_{metric}';sims[key]=samples
 out.append([radius,s.forest,metric,num,inform,vol,obs/num,mu/num,(obs-mu)/num,samples.std(),(1+(abs(samples)>=abs((obs-mu)/num)-1e-12).sum())/(B+1)])
sites=pd.read_csv('gedi_profiles.csv').query("support=='5km'")
prev=pd.read_csv('profiles.csv').set_index(['f','radius'])
for s in sites.itertuples():
 if s.forest not in prev.index.get_level_values(0):continue
 d=pd.read_csv(Path('raw')/(s.forest+'.csv.gz'),dtype={'shot_number':'uint64'}).drop_duplicates('shot_number')
 dist=111.2*np.hypot(d.latitude-s.lat,(d.longitude-s.lon)*np.cos(np.deg2rad(s.lat)))
 c=['pavd_z_'+str(i) for i in range(1,7)]
 p=d[c]
 ok=d.l2b_quality_flag_rel3.eq(1)&d.sensitivity.between(.9,1)&d.pgap_theta.between(0,1)&d.rh_99.between(5,90)&np.isfinite(p).all(axis=1)&p.ge(0).all(axis=1)&p.sum(axis=1).gt(0)
 for radius in [5,2]:
  h=d[ok&(dist<=radius)]
  if len(h)<30 or h.time.nunique()<2:continue
  old=prev.loc[s.forest,radius]
  v=h[c].values;N=np.minimum(6,(h.rh_99.values//5).astype(int))
  assert len(v)==old.shots
  for cut in [.1,.05,.15]:
   obs,mu,sim,k=shuffle(v,N,cut)
   suffix=str(round(cut*100))
   assert np.isclose(5*k.mean(),old['amount'+suffix])
   for j,m in enumerate(['run','frag']):
    assert np.isclose(obs[j]/len(v),old[m+suffix])
    add(m+suffix,obs[j],mu[j],sim[:,j],len(v),5*k.mean(),int(((k>1)&(k<N)).sum()))
  vv=np.where(np.arange(6)<N[:,None],v,np.inf);sv=np.sort(vv,axis=1)
  use=(N>=4)&(sv[:,1]<sv[:,2])
  if use.sum()>=30:
   ix=np.argsort(vv[use],axis=1)
   for n,cnt in zip(*np.unique(N[use],return_counts=True)):counts.append([radius,s.forest,0,n,2,cnt])
   obs=(abs(ix[:,0]-ix[:,1])==1).sum()
   mu=(2/N[use]).sum()
   sim=sum(rng.binomial(cnt,2/n,size=B) for n,cnt in zip(*np.unique(N[use],return_counts=True)))
   assert np.isclose((obs-mu)/use.sum(),old.adj)
   add('adj',obs,mu,sim,use.sum(),old.amount10,use.sum())
o=pd.DataFrame(out,columns='radius f metric shots informative amount observed expected excess null_sd p_shot'.split())
o.to_csv('null_profiles.csv',index=False)
np.savez_compressed('draws.npz',**sims)
print(o.query('radius==5 and metric=="run10"').round(4).to_string(index=False))

pd.DataFrame(counts,columns='radius f cut n k count'.split()).to_csv('counts.csv',index=False)
