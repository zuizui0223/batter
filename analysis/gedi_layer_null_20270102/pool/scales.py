"""Run in pool. Community draws and within-panel guild-slot permutations."""
import pool as p
import numpy as np,pandas as pd
def holm(x):
 a=x.to_numpy();i=np.argsort(a);out=np.empty_like(a);out[i]=np.minimum(1,np.maximum.accumulate(a[i]*np.arange(len(a),0,-1)));return out
N=p.B+1
traits=p.z[['ratio','lower_call','long_call']].values
names=['wing','low','long','sound','combined']
meta=pd.DataFrame(p.pan,columns=['forest','method'])
results=[];sites=[];sensitivity=[]
def measure(X,seed):
 rng=np.random.default_rng(seed)
 arr=np.zeros((len(p.pan),N,5,3));counts=np.zeros(len(p.pan))
 for i,m,g,k,n in p.cells():
  if n<2 or g=='unclassified':continue
  f=p.pan[i][0]
  h=p.raw.query('cluster==@f and method==@m').set_index('bat')
  j=np.where(p.obs[i]&(p.g==g))[0]
  y=h.loc[p.ids[j],'upper_share'].values
  assert np.isfinite(y).all()
  u=k[np.where(X[:,i,k])[1].reshape(N-1,n)]
  # Randomize identities against the same observed height slots in every draw.
  a=np.vstack([j,rng.permuted(u,axis=1)])
  l,r=np.triu_indices(n,1)
  dy=y[l]-y[r];counts[i]+=len(l)
  dx=traits[a[:,l]]-traits[a[:,r]]
  dist=np.concatenate([np.abs(dx),np.sqrt((dx[:,:,1:]**2).mean(2,keepdims=True)),np.sqrt((dx**2).mean(2,keepdims=True))],axis=2)
  arr[i,:,:,0]+=dist.sum(1)
  # Within-guild covariance of separation in trait and height space.
  arr[i,:,:,1]+=np.einsum('ijk,j->ik',dist,abs(dy)-abs(dy).mean())
  arr[i,:,:3,2]+=np.einsum('ijk,j->ik',np.sign(dx),np.sign(dy))
 assert (counts>0).all() and counts.sum()==589
 arr/=counts[:,None,None,None]
 arr[:,:,:3,2]=.5+.5*arr[:,:,:3,2]
 return arr
def analyze(label,A,sub):
 ix=meta.index if sub=='all' else meta.index[meta.method==sub]
 forests=sorted(meta.loc[ix].forest.unique())
 v=np.stack([A[ix[meta.loc[ix].forest==f]].mean(0) for f in forests])
 def score(x):
  return (1+np.sum(x[1:]>=x[0]-1e-10))/N
 for j,t in enumerate(names):
  H,V,R=v[:,:,j,:].transpose(2,0,1)
  # Symmetric thresholds including observed draw, with ties excluded.
  smaller=H<H.mean(1,keepdims=True)-1e-10
  bigger=V>V.mean(1,keepdims=True)+1e-10
  ordered=R>.5+1e-10
  tests={'distance':-H,'separation':V,'both':(smaller&bigger)*1.}
  if j<3:tests.update(rank=R,cluster_rank=(smaller&ordered)*1.)
  if sub=='all' and label!='local':
   # Require both signs within the very same method, then count a forest at most once.
   h=A[:,:,j,0];q=A[:,:,j,1]
   hit=(h<h.mean(1,keepdims=True)-1e-10)&(q>q.mean(1,keepdims=True)+1e-10)
   tests['same_method']=np.stack([hit[meta.forest==f].any(0) for f in forests])*1.
  if sub=='all':
   for k,f in enumerate(forests):
    sites.append([label,t,f,H[k,0],H[k,1:].mean(),H[k].std()>1e-10,V[k,0],V[k,1:].mean(),V[k].std()>1e-10,R[k,0] if j<3 else np.nan,smaller[k,0],bigger[k,0],ordered[k,0] if j<3 else None])
  for metric,M in tests.items():
   if label=='local' and metric not in ['rank','separation']:continue
   count=metric in ['both','cluster_rank','same_method']
   z=M.sum(0) if count else M.mean(0)
   y=-z if metric=='distance' else z
   results.append([label,sub,t,metric,len(forests),int((M.std(1)>1e-10).sum()),y[0],y[1:].mean(),*np.quantile(y[1:],[.025,.975]),score(z)])
   if sub=='all' and label=='fixed':
    for k,f in enumerate(forests):
     tmp=np.delete(M,k,0).mean(0)
     sensitivity.append([t,metric,f,tmp[0]-tmp[1:].mean(),score(tmp)])
for label,fix in [('fixed',True),('climate',False),('local',None)]:
 X=np.broadcast_to(p.obs,(N-1,*p.obs.shape)) if fix is None else list(p.draw(fix,218054))[-1][1]
 A=measure(X,1351)
 for sub in ['all','capture','acoustic']:analyze(label,A,sub)
o=pd.DataFrame(results,columns='null subset trait metric forests varying observed expected q025 q975 p'.split())
o['holm']=o.groupby(['null','subset','metric']).p.transform(holm)
o.to_csv('scales.csv',index=False)
pd.DataFrame(sites,columns='null trait forest H H0 H_var V V0 V_var rank clustered separated ordered'.split()).to_csv('scale_sites.csv',index=False)
pd.DataFrame(sensitivity,columns='trait metric omit effect_positive_for_prediction p'.split()).to_csv('scale_omit.csv',index=False)
print(o.query("subset=='all'").round(5).to_string(index=False))
