"""Run in pool. Compare alternative trait combinations within a guild."""
import pool as p
import numpy as np,pandas as pd
from scipy.stats import t
from itertools import combinations
N=p.B+1
Z=p.z[['long_call','ratio','mass','lower_call']].values
def matrices(X,seed):
 rng=np.random.default_rng(seed)
 rows=[];stats=[]
 for i,m,g,k,n in p.cells():
  if n<2 or g=='unclassified':continue
  f=p.pan[i][0]
  j=np.where(p.obs[i]&(p.g==g))[0]
  y=p.raw.query('cluster==@f and method==@m').set_index('bat').loc[p.ids[j],'upper_share'].values
  u=k[np.where(X[:,i,k])[1].reshape(N-1,n)]
  a=np.vstack([j,rng.permuted(u,axis=1)])
  l,r=np.triu_indices(n,1)
  for v,w in zip(l,r):
   rows.append([f,i,m,g,p.ids[j[v]],p.ids[j[w]],abs(y[v]-y[w]),y[v],y[w]])
  x,w=(Z[a[:,l],:2]-Z[a[:,r],:2]).transpose(2,0,1)
  opp=(x*w < -1e-12)
  score=-2*x*w/np.maximum(x*x+w*w,1.e-12)
  stats.append(np.stack([opp,score,opp&(np.minimum(abs(x),abs(w))>=.5)]))
 d=pd.DataFrame(rows,columns='forest panel method guild a b gap ya yb'.split())
 assert len(d)==589
 return d,np.concatenate(stats,2)
out=[]
def report(lab,d,S):
 for name,idx in [('all',d.index),('capture',d.index[d.method=='capture']),('acoustic',d.index[d.method=='acoustic']),('insect',d.index[d.guild.isin(['aerial','animal_glean'])]),('fruit',d.index[d.guild=='fruit'])]:
  for cut in ([.05,.1,.15,.2] if name=='all' else [.1]):
   h=d.loc[idx];h=h[h.gap<=cut+1.e-12]
   wt=1/h.groupby('panel').a.transform('size')/h.groupby('forest').panel.transform('nunique')/h.forest.nunique()
   for j,met in enumerate(['opposed','balance','both_large']):
    r=S[j][:,h.index]@wt.values
    out.append([lab,name,cut,met,h.forest.nunique(),len(h),len(h.drop_duplicates(['a','b'])),S[j,0,h.index].sum(),r[0],r[1:].mean(),*np.quantile(r[1:],[.025,.975]),(1+sum(r[1:]>=r[0]-1e-10))/N,(1+sum(r[1:]<=r[0]+1e-10))/N])
for name,fix in [('local',None),('climate',False),('fixed',True)]:
 X=np.broadcast_to(p.obs,(N-1,*p.obs.shape)) if fix is None else list(p.draw(fix,11598))[-1][1]
 d,S=matrices(X,711)
 report(name,d,S)
 if name=='local':
  d[['opposed','balance','both_large']]=S[:,0].T
  d.to_csv('comp_pairs.csv',index=False)
o=pd.DataFrame(out,columns='null subset threshold metric forests records pairs raw_sum observed expected q025 q975 p_upper p_lower'.split())
o.to_csv('comp_null.csv',index=False)
print(o.query("subset=='all' and threshold==.1").round(4).to_string(index=False))
