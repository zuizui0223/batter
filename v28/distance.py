"""Match the focal taxon and direction within panels. Inspect gap and rank together."""
from support import balanced, out
import numpy as np
import pandas as pd

def same_focal(x):
    # Order by R. y_hi and y_lo are effort-standardized upper proportions.
    t=x.copy()
    t['distance']=np.log(t.gap)/np.log(1.05)
    t['signed']=100*(t.y_hi-t.y_lo)
    t['absolute']=t.signed.abs()
    t['tied']=(t.hit==.5).astype(float)
    odds=lambda s:np.log((t['upper_count_'+s]+.5)/(t['count_total_'+s]-t['upper_count_'+s]+.5))
    t['logodds']=odds('hi')-odds('lo')
    return pd.concat([t.assign(focal=t.taxon_hi,side=1),t.assign(focal=t.taxon_lo,side=-1)],ignore_index=True)

groups=['forest','panel','focal','side']
outcomes=['signed','absolute','tied','hit','expected','tie','logodds']
def mean_forest(x):
    return x.groupby(level=[0,1,2]).mean().groupby(level=[0,1]).mean().groupby(level=0).mean()
def matched(t):
    arm=t.groupby(groups+['near'])[outcomes].mean().unstack().dropna()
    f=mean_forest(arm)
    return f.xs(True,axis=1,level=1),f.xs(False,axis=1,level=1)
def slope(t):
    # Within focal species, side and panel, centered regression. Give each forest
    # the same total weight, with equal panels, focals and directions nested below.
    u=t.groupby(groups).distance.transform('nunique')
    x=t[u>1].copy()
    v=['distance']+outcomes
    z=x[v]-x.groupby(groups)[v].transform('mean')
    cross=z.mul(z.distance,axis=0)
    means=mean_forest(cross.groupby([x[g] for g in groups]).mean())
    fit=means.mean()
    assert fit.distance>0
    drop=means.sum()-means
    loo=drop.div(drop.distance,axis=0)
    return len(means),fit/fit.distance,loo

if __name__=='__main__':
    result=[]
    per_forest=[]
    continuous=[]
    for k in (5,10):
        x=balanced(k)
        for subset,sel in [('all',x),('different_genera',x[x.between])]:
            a=same_focal(sel)
            a['near']=a.gap<=1.05
            n,f=matched(a)
            contrast=f-n
            for v in outcomes:
                d=contrast[v]
                delete=(d.sum()-d)/(len(d)-1)
                result.append([k,subset,v,len(n),n[v].mean(),f[v].mean(),d.mean(),sum(d>0),delete.min(),delete.max()])
                for s in n.index:
                    per_forest.append([k,subset,v,s,n.loc[s,v],f.loc[s,v],contrast.loc[s,v]])
            L,r,loo=slope(a)
            for v in outcomes:
                continuous.append([k,subset,v,L,r[v],loo[v].min(),loo[v].max()])
    s=pd.DataFrame(result,columns='min_n subset outcome forests near far far_minus_near n_positive min_drop max_drop'.split())
    s.to_csv(out/'separation.csv',index=False)
    pd.DataFrame(per_forest,columns='min_n subset outcome forest near far far_minus_near'.split()).to_csv(out/'byforest.csv',index=False)
    h=pd.DataFrame(continuous,columns='min_n subset outcome forests slope_per_1_05 min_drop max_drop'.split())
    h.to_csv(out/'gradient.csv',index=False)
    print(s[s.subset=='all'].round(4).to_string(index=False))
    print(h[h.subset=='all'].round(4).to_string(index=False))
