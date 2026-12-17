from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from math import comb
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parents[1]/'v29'))
from samples import amana,tai,metrics
ref=pd.read_csv(out.parent/'summary.csv')
def f(x,y):
    assert (x+y>0).all()
    return 100*x/(x+y)
def split(x,y,z,w):
    up=(f(z,y)-f(x,y)+f(z,w)-f(x,w))/2
    return up,f(z,w)-f(x,y)-up
def exact(i,j,e,h):
    return binomtest(int(j),int(i+j),h/(e+h)).pvalue if i+j else 1.
def holm(p):
    order=np.argsort(p)
    return np.minimum(1,np.maximum.accumulate(np.asarray(p)[order]*np.arange(len(p),0,-1)))[np.argsort(order)]
rows=[];species=[];omit=[]
for site,fun,E in [('Amana',amana,(264,880,264,880)),('Tai',tai,(1080,972,1800.75,1201.25))]:
 for cut in [5,10]:
    d,r=fun(cut)
    a,b=metrics(d,r)
    higher=(a[:,None]<a)&(b[:,None]<b)
    k=higher.sum(1)
    N=comb(len(d),2)
    c=np.array([d.u,d.n-d.u,d.v,d.m-d.v])
    x,y,z,w=100*c/np.array(E)[:,None]
    np.testing.assert_allclose([f(x,y),f(z,w)],[a,b])
    u,l=split(x,y,z,w)
    check=ref.query("site==@site and cut==@cut and removed==0").lower_min.item()
    assert np.isclose(k@(u+l)/N,check)
    t=pd.DataFrame(dict(site=site,cut=cut,key=d.index,k=k,U0=c[0],L0=c[1],U1=c[2],L1=c[3],
        upper0=x,lower0=y,upper1=z,lower1=w,share0=a,share1=b,upper_pp=u,lower_pp=l,
        weighted_upper=k*u/N,weighted_lower=k*l/N))
    p=np.array([[exact(i,j,E[h],E[h+2]) for i,j in zip(c[h],c[h+2])] for h in range(2)])
    t['p_upper'],t['p_lower']=p
    t['holm_upper'],t['holm_lower']=holm(p.flatten()).reshape(p.shape)
    species.append(t)
    for j,key in enumerate(d.index):
        weights=k-higher[:,j]
        weights[j]=0
        omit.append([site,cut,key,weights.sum(),weights@u/comb(len(d)-1,2),weights@l/comb(len(d)-1,2)])
    for scale in ([1,.8,1.2] if site=='Amana' else [1]):
        U,L=split(x,y,z/scale,w/scale)
        gain=k*(b>a)
        for mode,q,den in [('rising_only',gain,gain.sum()),('all_pairs',k,N),('stable',k,k.sum()),('unique',(k>0).astype(int),(k>0).sum())]:
            rows.append([site,cut,scale,mode,den,q@U/den,q@L/den,q@(U+L)/den])
for name,df in [('summary',pd.DataFrame(rows,columns='site cut effort1_scale mode denominator upper lower total'.split())),
 ('species',pd.concat(species)),('omit',pd.DataFrame(omit,columns='site cut excluded stable_pairs upper lower'.split()))]:
    df.to_csv(out/(name+'.csv'),index=False,float_format='%.9g')
