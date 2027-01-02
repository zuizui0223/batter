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

C=pd.read_csv('counts.csv')
sims={}
for (radius,f,cut),d in C.groupby(['radius','f','cut'],sort=False):
 key=f'{radius}_{f}_'
 if cut==0:
  sim=sum(rng.binomial(r.count,2/r.n,size=B) for r in d.itertuples())
  mu=sum(2*r.count/r.n for r in d.itertuples())
  sims[key+'adj']=(sim-mu)/d['count'].sum()
 else:
  mu=np.zeros(2);sim=np.zeros((B,2))
  for r in d.itertuples():
   u,p=law(r.n,r.k)
   mu+=r.count*(p@u)
   sim+=rng.multinomial(r.count,p,size=B)@u
  for j,m in enumerate(['run','frag']):
   sims[key+m+str(round(cut*100))]=(sim[:,j]-mu[j])/d['count'].sum()
np.savez_compressed('draws.npz',**sims)
