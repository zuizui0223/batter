"""Whole-forest permutations, recomputing all double holdout slopes for each draw."""
from predict import frame,layer,out
from scipy.linalg import null_space
import numpy as np,pandas as pd,itertools
rng=np.random.default_rng(22861)
rows=[]
for case in ['main','phyllo','omit','n10']:
 d=frame(case)
 fs=sorted(d.f.unique())
 env=layer.center(d.drop_duplicates('f').set_index('f').loc[fs,layer.P].values)
 E=np.vstack([env,rng.permuted(np.tile(env,(4999,1)),axis=1)])
 for axis in ['digit','band']:
  acc={'all':[],'omit_pair':[]}
  for f,g in itertools.combinations(fs,2):
   x=d[d.f==f];y=d[d.f==g]
   if len(set(x.key)&set(y.key))<2:continue
   a=d[~d.f.isin([f,g])]
   while True:
    n=len(a)
    a=a[a.groupby("key").f.transform("nunique")>=2]
    a=a[a.groupby(["f","p"]).key.transform("size")>=2]
    if len(a)==n:break
   N=pd.get_dummies(pd.DataFrame(dict(panel=a.f+'|'+a.p,s=a.key)),dtype=float).values
   Q=null_space(N.T).T
   X=(E[:,[fs.index(h) for h in a.f]]*a[axis].values)@Q.T
   slope=X@(Q@a.q.values)/(X*X).sum(1)
   assert np.isfinite(slope).all()
   panel={'all':[],'omit_pair':[]}
   for p,u in x.groupby('p'):
    for o,v in y.groupby('p'):
     j=u.merge(v,on='key',suffixes=['1','2'])
     i,k=np.triu_indices(len(j),1)
     diff=(j.q2-j.q1).values
     obs=diff[i]-diff[k]
     t=j[axis+'1'].values
     pred=(slope*(E[:,fs.index(g)]-E[:,fs.index(f)]))[:,None]*(t[i]-t[k])
     for target in panel:
      ok=np.ones(len(i),bool)
      if target=='omit_pair':
       ok=np.array([{j.key.iloc[l],j.key.iloc[r]}!={'artibeus_lituratus','carollia_perspicillata'} for l,r in zip(i,k)],dtype=bool)
      if ok.any():panel[target].append((abs(obs)-abs(obs-pred))[:,ok].mean(1))
   for target in panel:
    if panel[target]:acc[target].append(np.mean(panel[target],0))
  for target,items in acc.items():
   g=np.mean(items,0)
   rows.append([case,axis,target,len(items),g[0],*np.quantile(g[1:],[.025,.5,.975]),np.mean(g>=g[0]-1e-12)])
s=pd.DataFrame(rows,columns='case axis score forest_pairs gain null_lo null_median null_hi upper_tail'.split())
a=pd.read_csv(out/'response.csv').query("rho==-1")
for row in s.query("score=='all'").itertuples():
 assert np.isclose(row.gain,a[(a['case']==row.case)&(a.model==row.axis)].gain.item())
s.to_csv(out/'validation.csv',index=False)
print(s.round(4).to_string(index=False))

