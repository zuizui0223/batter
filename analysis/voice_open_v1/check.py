"""python3 check.py : main numbers again with scipy only, no shared code"""
import pandas as pd,numpy as np; from scipy.stats import spearmanr
T=pd.read_csv('inputs/traits.csv').set_index('accepted_key'); f=lambda k,c:np.nanmean([np.log(T[c].get(s,np.nan)) for s in k.split('+')])
def go(nm,d,seed=5,mn=4):
    d=d[~d.family.isin(['Rhinolophidae','Hipposideridae','Rhinonycteridae'])&~d.key.isin(['pteronotus_parnellii','pteronotus_alitonus','pteronotus_rubiginosus'])].copy(); u=pd.DataFrame({k:dict(p=-f(k,'peak'),b=-f(k,'band'),d=f(k,'dur')) for k in d.key.unique()}).T; z=(u-u.mean())/u.std(); v=z.mean(axis=1)[z.notna().sum(axis=1)>=2]; g=[h for _,h in d[d.key.isin(v.index)].groupby('region') if len(h)>=mn]; use=sorted({k for h in g for k in h.key}); v=v[use]
    def m(v): 
        a=[np.arctanh(np.clip(spearmanr(v[h.key],h.y)[0],-.97,.97)) for h in g]; w=[max(len(h)-3,1) for h in g]; return np.dot(a,w)/np.sum(w)
    o=m(v); r=np.random.default_rng(seed); n=1500; c=sum(abs(m(pd.Series(r.permutation(v.values),index=v.index)))>=abs(o)-1e-12 for _ in range(n)); print(f'{nm:34s} rho {np.tanh(o):+.3f} regions {len(g)} species {len(v)} P {(c+1)/(n+1):.4f}')
A=pd.read_csv('results/all_rows.csv'); go('planned test (4 new regions)',pd.read_csv('results/main_rows.csv')); go('nets and sight',pd.read_csv('results/no_recorder_rows.csv')); go('gaps and above canopy',A[A.kind!='open land']); go('gaps',A[A.kind=='gap']); go('open land',A[A.kind=='open land'])
