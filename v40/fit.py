from pathlib import Path
from itertools import combinations
from collections import defaultdict
import sys
import numpy as np
import pandas as pd
from scipy.special import expit
out=Path(__file__).resolve().parent
root=out.parent
sys.path.insert(0,str(root/'v38'))
from run import rate,expected
rng=np.random.default_rng(401217)
d=pd.read_csv(root/'v39/main.csv')
s=pd.read_csv(root/'v34/structure.csv').set_index('landscape_id')
assert set(d.landscape_id)==set(s.index) and s.index.is_unique
f=pd.read_csv(sys.argv[1])
assert len(f)==12000
f=f.iloc[rng.choice(len(f),3000,replace=False)]
loc=f[['mu'+str(i) for i in d.i]].values+f[['b'+str(j) for j in d.j]].values
sd=np.exp(f.alpha.values[:,None]+f.beta.values[:,None]*d.x.values)
eta=loc+sd*rng.normal(size=(len(f),d.cell.nunique()))[:,d.cell]
n=d.count_total.values.astype(int);r=d.effort_ratio.values
u=np.vstack([d.upper_count.values.astype(int),rng.binomial(n,expit(eta+np.log(r)))])
y=rate(u,n,r)
info=[];responses=[]
for sp,g in d.groupby('taxon_key'):
    groups=defaultdict(list)
    for a,b in combinations(g.index,2):
        A,B=d.landscape_id[a],d.landscape_id[b]
        if A==B:continue
        vals,idx=np.unique(u[:,a]+u[:,b],return_inverse=True)
        noise=np.array([expected(float(n[a]),float(n[b]),float(k),r[a],r[b]) for k in vals])[idx]
        diff=abs(y[:,a]-y[:,b])
        for cut in [5,10]:
            if min(n[a],n[b])>=cut:groups[cut,A,B].append((diff-noise,diff[0]))
    for (cut,A,B),v in groups.items():
        e=np.mean([t[0] for t in v],axis=0)
        info.append([sp,g.x.iloc[0],cut,A,B,len(v),np.mean([t[1] for t in v]),e[0]])
        responses.append(e)
pairs=pd.DataFrame(info,columns='species x cut A B panels raw excess'.split())
Y=np.array(responses)
results=[];deletes=[];support=[]
def fit(p,m,label,unit,pairFE=False):
    p=p[p.groupby('species').species.transform('size')>=3].copy()
    if p.empty:return
    names=np.unique(p[['A','B']].values)
    val=s.loc[names,m].values/unit
    a,b=[np.searchsorted(names,p[k]) for k in ['A','B']]
    w=1/p.groupby('species').species.transform('size').values
    x=p.x.values
    S=pd.get_dummies(p.species).values.astype(float)
    if pairFE:S=np.c_[S,pd.get_dummies(p.A+'|'+p.B).values.astype(float)]
    P=np.eye(len(p))-S@np.linalg.pinv(S*np.sqrt(w[:,None]))*np.sqrt(w)
    delta=abs(val[a]-val[b])
    X=np.c_[delta,delta*x]
    if pairFE:X=X[:,1:]
    if np.linalg.matrix_rank(P@X)<X.shape[1]:return
    L=np.linalg.pinv((P@X)*np.sqrt(w[:,None]))*np.sqrt(w)@P
    beta=L@Y[p.index,0]
    if label.startswith('drop'):
        deletes.append([m,label,len(names),p.species.nunique(),beta[-1]])
        return
    assert np.allclose(L@S,0,atol=1e-8) and np.allclose(L@X,np.eye(X.shape[1]))
    perm=np.array([rng.permutation(val) for _ in range(9999)])
    D=abs(perm[:,a]-perm[:,b])
    Z=(D*x)@P.T
    if not pairFE:
        H=D@P.T
        Z-=H*((Z*H*w).sum(1)/(H**2*w).sum(1))[:,None]
    sim=Z@(w*Y[p.index,0])/(Z**2*w).sum(1)
    assert np.isfinite(sim).all()
    rep=L[-1]@Y[p.index,1:]
    base=np.nan if pairFE else beta[0]
    results.append([m,label,unit,len(names),p.species.nunique(),len(p),base,beta[-1],base-beta[-1],base+beta[-1],
        (1+(abs(sim)>=abs(beta[-1])).sum())/10000,*np.quantile(rep,[.025,.5,.975]),np.mean(rep<=beta[-1]),L[-1]@p.raw.values])
for m,unit in [('canopy_m',10),('spread_m',1)]:
    pairs[m]=abs(pairs.A.map(s[m])-pairs.B.map(s[m]))
    g=pairs.dropna(subset=[m])
    p=g[g.cut==5]
    for sp,j in p.groupby('species'):
        support.append([m,sp,len(set(j.A)|set(j.B)),len(j),j[m].min(),j[m].max(),j.x.iloc[0]])
    fit(p,m,'main',unit)
    fit(p,m,'pairFE',unit,True)
    fit(g[g.cut==10],m,'ten',unit)
    fit(p[~p.species.isin(['myotis_nigricans','saccopteryx_bilineata'])],m,'low2',unit)
    for name in sorted(set(p.A)|set(p.B)):fit(p[(p.A!=name)&(p.B!=name)],m,'dropF_'+name,unit)
    for sp in sorted(p.species.unique()):fit(p[p.species!=sp],m,'dropS_'+sp,unit)
def save(table,name):
    table.to_csv(out/(name+'.csv'),index=False,float_format='%.10g')
save(pairs,'pairs')
save(pd.DataFrame(support,columns='metric species forests pairs min_gap max_gap x'.split()),'support')
save(pd.DataFrame(deletes,columns='metric deletion forests species interaction'.split()),'deletions')
res=pd.DataFrame(results,columns='metric model unit_m forests species pairs slope interaction low high perm_two pred025 pred50 pred975 pred_lower raw_interaction'.split())
save(res,'results')
print(res.round(3).to_string(index=False))
