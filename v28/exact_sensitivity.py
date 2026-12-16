"""Within-genus tests for >=10 captures and different-genus partners.

Rebuild the full permutation pool at each count cutoff, retaining taxa compared
in at least one panel before imposing the different-genera restriction.
"""
from itertools import permutations
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
import exact as ex


def setup(k):
    d=ex.b[ex.b.count_total>=k].copy()
    d=d[d.groupby('panel_id').taxon_key.transform('size')>=2]
    ids=np.unique(d.idx)
    if k==5:
        assert len(ids)==40
        return d,ex.N,ex.compress
    groups=[ids[ex.gene[ids]==g] for g in np.unique(ex.gene[ids])]
    perms=[np.array(list(permutations(group))) for group in groups]
    n=ex.prod(map(len,perms))
    assert k==10 and len(ids)==32 and n==55296
    r=np.full((n,len(ex.taxa)),np.nan)
    j=np.arange(n)
    for m in perms:
        r[:,m[0]]=ex.r[m[j%len(m)]]
        j//=len(m)
    assert np.array_equal(r[0,ids],ex.r[ids])
    def compressed(taxa):
        # Use one column per actual focal or partner species in this panel.
        local,inv=np.unique(r[:,taxa],axis=0,return_inverse=True)
        assert np.isfinite(local).all()
        return local,inv.ravel()
    return d,n,compressed


def panel(t,k,between,compressed):
    t=t.sort_values('idx')
    ids=t.idx.to_numpy()
    rr,inv=compressed(ids)
    x=100*t.upper_count.to_numpy()/(t.upper_count+t.lower_count*t.effort_ratio).to_numpy()
    pr=hypergeom.pmf(np.arange(k+1),t.count_total.to_numpy()[:,None],t.upper_count.to_numpy()[:,None],k)
    prob=pr@((1+np.sign(np.subtract.outer(np.arange(k+1),np.arange(k+1))))/2)@pr.T
    val=np.zeros((len(rr),3))
    count=np.zeros(len(rr),dtype=np.int16)
    for i,a in enumerate(x):
        partners=ex.gene[ids]!=ex.gene[ids[i]] if between else ids!=ids[i]
        if partners.sum()<2:
            continue
        y=np.column_stack([abs(a-x),a-x,prob[i]-.5])[partners]
        cmp=rr[:,i,None]/rr[:,partners]
        acc=np.zeros_like(val)
        arms=np.zeros_like(count)
        for sign in (1,-1):
            dif=cmp if sign==1 else 1./cmp
            near=(dif>1)&(dif<=1.05)
            far=dif>1.05
            n0,n1=near.sum(axis=1),far.sum(axis=1)
            use=(n0>0)&(n1>0)
            if not use.any():
                continue
            acc[use]+=(far[use]@y/n1[use,None]-near[use]@y/n0[use,None])*[1,sign,sign]
            arms+=use
        val+=acc/np.maximum(1,arms)[:,None]
        count+=arms>0
    return (val/np.maximum(1,count)[:,None])[inv],(count>0)[inv]


def sensitivity(k,between):
    d,n,fn=setup(k)
    forest=np.zeros((n,3))
    nf=np.zeros(n,dtype=np.int16)
    for _,g in d.groupby('landscape_id'):
        local=np.zeros_like(forest)
        npanel=np.zeros_like(nf)
        for _,t in g.groupby('panel_id'):
            if len(t)<3:
                continue
            score,ok=panel(t,k,between,fn)
            local+=score
            npanel+=ok
        forest+=local/np.maximum(1,npanel)[:,None]
        nf+=npanel>0
    assert nf.min()>0
    data=forest/nf[:,None]
    rows=[]
    for name,x in zip(['absolute','signed','expected'],data.T):
        u=(x>=x[0]-1e-10).sum()
        rows.append([k,'different_genera' if between else 'all',name,d.taxon_key.nunique(),
                     nf[0],nf.min(),nf.max(),x[0],x.mean(),*np.quantile(x,[.025,.975]),u,n,u/n])
    return rows


if __name__=='__main__':
    result=[]
    for k,between in [(10,False),(10,True),(5,True)]:
        result.extend(sensitivity(k,between))
    cols=('min_n subset outcome taxa observed_forests min_forests max_forests observed '
          'mean q025 q975 upper_count permutations upper_tail')
    table=pd.DataFrame(result,columns=cols.split())
    print(table.to_string(index=False))
    table.to_csv(ex.out/'exact_sensitivity.csv',index=False)
