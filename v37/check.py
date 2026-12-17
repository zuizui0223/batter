"""Influence of species on temporal contrasts. Enumeration helpers from v29/analysis.py."""
import sys
from pathlib import Path
dest=Path(__file__).resolve().parent
sys.path.insert(0,str(dest.parent/'v29'))
from samples import amana,tai,rate,metrics
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.special import softmax,expit,logit
from scipy.stats import binom,betabinom
from scipy.optimize import least_squares
def tables(n,m,U,target):
    # Convolve feasible prefixes, pruning with exact remaining supports.
    lo=np.maximum(U-m,0);hi=np.minimum(U,n)
    order=np.argsort(hi-lo)
    cur=np.empty((1,0),dtype=np.int16)
    rem=np.array([target])
    for pos,j in enumerate(order):
        rest=order[pos+1:]
        amin=np.maximum(lo[j],rem-hi[rest].sum())
        amax=np.minimum(hi[j],rem-lo[rest].sum())
        mult=amax-amin+1
        assert (mult>0).all()
        ix=np.repeat(np.arange(len(cur)),mult)
        start=(mult.cumsum()-mult)[ix]
        add=amin[ix]+np.arange(len(ix))-start
        cur=np.column_stack([cur[ix],add.astype(np.int16)])
        rem=rem[ix]-add
    assert not rem.any()
    return cur[:,np.argsort(order)]

def fit(n,m,U,T):
    active=(U>0)&(U<n+m)
    nn,mm,uu=[x[active] for x in (n,m,U)]
    def residual(z):
        a=nn*expit(z[:-1]);b=mm*expit(z[:-1]+z[-1])
        return np.r_[a+b-uu,a.sum()+n[U==n+m].sum()-T]
    sol=least_squares(residual,np.r_[logit(uu/(nn+mm)),0.],gtol=1e-12,xtol=1e-12,ftol=1e-12)
    assert max(abs(sol.fun))<1e-7
    p=U/(n+m);q=p.copy()
    p[active]=expit(sol.x[:-1]);q[active]=expit(sol.x[:-1]+sol.x[-1])
    return p,q

def mass(n,m,U,T,X,rho):
    p,q=fit(n,m,U,T)
    logw=np.zeros(len(X))
    for j in range(len(n)):
        if U[j]==0 or U[j]==n[j]+m[j]:continue
        k=np.arange(max(0,U[j]-m[j]),min(n[j],U[j])+1)
        def pdf(count,size,mean):
            if rho==0:return binom.logpmf(count,size,.5)
            conc=1/rho-1
            return betabinom.logpmf(count,size,conc*mean,conc*(1-mean))
        vector=pdf(k,n[j],p[j])+pdf(U[j]-k,m[j],q[j])
        logw+=vector[X[:,j]-k[0]]
    return softmax(logw)


def scores(a,b):
    k=a.shape[1]
    lower=np.zeros(len(a))
    sums=np.zeros((len(a),k))
    for i,j in combinations(range(k),2):
        x=a[:,i]-a[:,j]; y=b[:,i]-b[:,j]
        change=(abs(x)-abs(y))*(x*y>1e-10)
        lower+=np.where(x*y>1e-10,np.minimum(b[:,i],b[:,j])-np.minimum(a[:,i],a[:,j]),0)
        sums[:,i]+=change
        sums[:,j]+=change
    total=sums.sum(1)/2
    den=k*(k-1)/2
    return np.column_stack([total/den,(total-sums.max(1))/((k-1)*(k-2)/2),lower/den,(total-lower)/den,(2*lower-total)/den])

prev=pd.read_csv(dest.parent/'v29/partition.csv')
rows=[];refs=[];summary=[]
for site,fn in [('Amana',amana),('Tai',tai)]:
 for cut in [5,10]:
    d,r=fn(cut)
    k=len(d);keys=d.index.tolist()
    a,b=metrics(d,r)
    details=[]
    for num in [0,1,2]:
        for omit in combinations(range(k),num):
            ids=[i for i in range(k) if i not in omit]
            c=[]
            for i,j in combinations(ids,2):
                if (a[i]-a[j])*(b[i]-b[j])<=1e-10:continue
                h,l=sorted([i,j],key=lambda z:-a[z])
                c.append([a[h]-b[h],b[l]-a[l]])
            x=np.array(c).reshape(-1,2)
            delta=x.sum(1)
            count=len(ids)*(len(ids)-1)//2
            item=dict(site=site,cut=cut,removed=num,excluded=' / '.join(keys[i] for i in omit),pairs=count,
                      stable=len(c),narrower=sum(delta>1e-10),upper_down=x[:,0].sum()/count,lower_up=x[:,1].sum()/count,
                      contribution=delta.sum()/count,stable_mean=delta.mean() if len(c) else np.nan)
            details.append(item);rows.append(item)
    frame=pd.DataFrame(details)
    original=prev.query("site==@site and cut==@cut and status=='same'").iloc[0]
    assert np.allclose(frame.iloc[0][['stable','narrower','stable_mean','contribution']].astype(float),
                       [original.pairs,original.narrower,original.delta,original.contribution])
    for num,g in frame.groupby('removed'):
        worst=g.loc[g.contribution.idxmin()]
        summary.append(dict(site=site,cut=cut,removed=num,subsets=len(g),positive=sum(g.contribution>1e-9),
           min_value=worst.contribution,max_value=g.contribution.max(),excluded_min=worst.excluded,
           stable_mean_min=g.stable_mean.min(),stable_mean_max=g.stable_mean.max(),
           upper_min=g.upper_down.min(),upper_max=g.upper_down.max(),lower_min=g.lower_up.min(),lower_max=g.lower_up.max()))
    n,u,m,v=d[['n','u','m','v']].values.T
    U=u+v;T=u.sum()
    X=tables(n,m,U,T)
    y=np.vstack([scores(rate(z,n,r[0]),rate(U-z,m,r[1])) for z in np.array_split(X,1+len(X)//10000)])
    obs=y[(X==u).all(1)][0]
    assert np.allclose(obs[:2],[details[0]['contribution'],frame[frame.removed==1].contribution.min()])
    assert np.allclose(obs[2:4],[details[0]['lower_up'],details[0]['upper_down']])
    for rho in [0,.05,.144]:
        w=mass(n,m,U,T,X,rho)
        for label,t,q in zip(['all','minimum_after_one_removal','lower_up','upper_down','lower_minus_upper'],y.T,obs):
            hi=w[t>=q-1e-9].sum();lo=w[t<=q+1e-9].sum()
            refs.append(dict(site=site,cut=cut,rho=rho,term=label,tables=len(X),obs=q,expected=w@t,upper=hi,two=min(1,2*min(hi,lo))))
for fname,rr in [('deletions',rows),('summary',summary),('conditional',refs)]:
    tab=pd.DataFrame(rr);tab.to_csv(dest/(fname+'.csv'),index=False)
    if fname=='deletions':tab=tab[tab.removed==0]
    if fname=='conditional':tab=tab[(tab.rho!=.05)&(tab.term!='all')]
    print(tab.round(3).to_string(index=False))
