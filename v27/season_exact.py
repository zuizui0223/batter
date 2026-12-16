"""Enumerate all Amanã terra firme tables with the observed margins.
'Binomial' results condition out both species intercepts and a common seasonal shift.
The beta-binomial sensitivity fixes nuisance means to the binomial additive fit.
"""
from common import z,out,rate
import sqlite3
from itertools import combinations
from scipy.special import gammaln,betaln,expit,softmax
from scipy.optimize import brentq
import numpy as np
import pandas as pd
db=sqlite3.connect(':memory:')
db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
t=pd.read_sql("SELECT panel_id,taxon_original,layer,count FROM native_observations WHERE view_id='amana_capture_annex'",db)
db.close()
d=t.pivot(index='taxon_original',columns=['panel_id','layer'],values='count').astype(int)
assert d.shape==(60,10) and d.sum().sum()==1242

def margins(n,m,U,T):
    # Generate the largest support coordinate by subtraction, avoid a full grid.
    lo=np.maximum(0,U-m); hi=np.minimum(n,U); lengths=hi-lo+1
    last=lengths.argmax()
    rest=np.delete(np.arange(len(n)),last)
    dims=tuple(lengths[rest])
    res=[]
    for i in range(0,np.prod(dims),100000):
        part=np.array(np.unravel_index(np.arange(i,min(i+100000,np.prod(dims))),dims)).T+lo[rest]
        final=T-part.sum(1)
        keep=(final>=lo[last])&(final<=hi[last])
        cur=np.empty((keep.sum(),len(n)),np.int16)
        cur[:,rest]=part[keep]
        cur[:,last]=final[keep]
        res.append(cur)
    states=np.vstack(res)
    assert (states.sum(1)==T).all() and np.all((states>=lo)&(states<=hi))
    return states
def fitted(n,m,U,T):
    # At fixed period effect, solve species score equations. Then match the seasonal total.
    def eta(b):
        low=np.full(len(n),-70.);high=-low
        for _ in range(100):
            x=(low+high)/2
            inc=n*expit(x)+m*expit(x+b)<U
            low=np.where(inc,x,low);high=np.where(inc,high,x)
        return x
    coef=brentq(lambda b:sum(n*expit(eta(b)))-T,-25,25)
    alpha=eta(coef)
    p,q=expit(alpha),expit(alpha+coef)
    assert np.allclose(n*p+m*q,U) and np.isclose((n*p).sum(),T)
    return p,q
def logbin(n,x):return gammaln(n+1)-gammaln(x+1)-gammaln(n-x+1)
def weights(n,m,U,x,p,q,rho):
    score=np.zeros(len(x))
    for j in range(len(n)):
        a=np.arange(max(0,U[j]-m[j]),min(n[j],U[j])+1)
        b=U[j]-a
        w=logbin(n[j],a)+logbin(m[j],b)
        if rho and len(a)>1:
            k=1/rho-1
            w+=betaln(a+p[j]*k,n[j]-a+(1-p[j])*k)+betaln(b+q[j]*k,m[j]-b+(1-q[j])*k)
        score+=w[x[:,j]-a.min()]
    return softmax(score)
def gap(a,b):
    return sum(abs(abs(a[...,i]-a[...,j])-abs(b[...,i]-b[...,j]))
               for i,j in combinations(range(a.shape[-1]),2))/(a.shape[-1]*(a.shape[-1]-1)/2)
# Exploratory signed compression after inspecting the absolute changes.
def width(a):
    return sum(abs(a[...,i]-a[...,j]) for i,j in combinations(range(a.shape[-1]),2))/(a.shape[-1]*(a.shape[-1]-1)/2)
signed=[]
res=[]
for cut in [5,10]:
    k=d[(d.tf_dry.sum(axis=1)>=cut)&(d.tf_wet.sum(axis=1)>=cut)]
    n=k.tf_dry.sum(axis=1).values;m=k.tf_wet.sum(axis=1).values
    u=k.tf_dry.high.values;v=k.tf_wet.high.values
    U=u+v;T=u.sum()
    X=margins(n,m,U,T)
    assert ((X==u).all(1)).sum()==1
    p,q=fitted(n,m,U,T)
    for r in [.3,1]:
        stat=gap(rate(u,n,r),rate(v,m,r))
        s=gap(rate(X,n,r),rate(U-X,m,r))
        order=np.argsort(s)
        lowflow=width(rate(u,n,r));highflow=width(rate(v,m,r))
        comp=lowflow-highflow
        signed_null=width(rate(X,n,r))-width(rate(U-X,m,r))
        co=np.argsort(signed_null)
        for rho in [0,.005,.01,.02,.05,.10,.144]:
            w=weights(n,m,U,X,p,q,rho)
            lo,hi=s[order[np.searchsorted(np.cumsum(w[order]),[.025,.975])]]
            ll,hh=signed_null[co[np.searchsorted(np.cumsum(w[co]),[.025,.975])]]
            p1=w[signed_null>=comp-1e-10].sum()
            p2=w[signed_null<=comp+1e-10].sum()
            signed.append([cut,r,rho,lowflow,highflow,comp,w@signed_null,ll,hh,p1,min(1.,2*min(p1,p2))])
            res.append([cut,r,len(n),len(X),rho,stat,w@s,lo,hi,w[s>=stat-1e-10].sum()])
tab=pd.DataFrame(res,columns='threshold effort_ratio taxa tables rho observed mean q025 q975 upper_tail'.split())
tab.to_csv(out/'season_exact.csv',index=False)
print(tab[tab.effort_ratio==.3].round(6).to_string(index=False))

post=pd.DataFrame(signed,columns='threshold effort_ratio rho low_water high_water low_minus_high mean q025 q975 upper_tail double_tail'.split())
post.to_csv(out/'season_signed.csv',index=False)
print(post[post.effort_ratio==.3].round(5).to_string(index=False))
