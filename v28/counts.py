"""Additional count diagnostics. Integrate exactly over possible rarefied upper counts."""
from distance import groups,mean_forest,same_focal
from support import balanced,b, out
from scipy.stats import hypergeom
import numpy as np
import pandas as pd

def diagnostic(k):
    w=balanced(k)
    r=w.panel.map(b.groupby('panel').effort_ratio.first()).values[:,None]
    steps=np.arange(k+1)
    share=steps/(steps+r*(k-steps))
    probs=[]
    p=[]
    var=[]
    for side in ['hi','lo']:
        n=w['count_total_'+side].values
        u=w['upper_count_'+side].values
        probs.append(hypergeom.pmf(steps[None,:],n[:,None],u[:,None],k))
        p.append(u/n)
        var.append(p[-1]*(1-p[-1])/(n-1))
    expected=np.einsum('bi,bij,bj->b',probs[0],abs(share[:,:,None]-share[:,None,:]),probs[1])
    w['balanced_pp']=100*expected
    w['corrected_sq_pp']=10000*((p[0]-p[1])**2-var[0]-var[1])
    w['raw_sq_pp']=10000*(p[0]-p[1])**2
    w['near']=w.gap<=1.05
    x=same_focal(w)
    columns=['balanced_pp','raw_sq_pp','corrected_sq_pp']
    y=x.groupby(groups+['near'])[columns].mean().unstack().dropna()
    f=mean_forest(y)
    for v in columns:
        n=f[v][True]
        z=f[v][False]
        gap=z-n
        omit=(gap.sum()-gap)/(len(gap)-1)
        yield [k,v,len(gap),n.mean(),z.mean(),gap.mean(),sum(gap>0),omit.min(),omit.max()]

s=pd.DataFrame([z for k in [5,10] for z in diagnostic(k)],
               columns='min_n outcome forests near far difference positive min_drop max_drop'.split())
s.to_csv(out/'counts.csv',index=False)
print(s.round(3).to_string(index=False))
