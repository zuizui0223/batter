"""Check fixed rule holding panel, focal taxon and direction constant."""
import pandas as pd
import numpy as np
from support import balanced, out

def anchored(x,threshold):
    s=x.assign(near=x.gap<=threshold)
    y=pd.concat([s.assign(focal=s.taxon_hi,side='higher'),s.assign(focal=s.taxon_lo,side='lower')])
    groups=['forest','panel','focal','side']
    arm=y.groupby(groups+['near']).agg(hit=('hit','mean'),expected=('expected','mean')).unstack().dropna()
    t=arm.groupby(level=[0,1,2]).mean()
    p=t.groupby(level=[0,1]).mean()
    f=p.groupby(level=0).mean()
    rows=[len(f),len(p),len(t.index.get_level_values(2).unique()),len(t),len(arm)]
    for col in ['hit','expected']:
        u=f[col]
        rows+=[u[True].mean(),u[False].mean(),(u[False]-u[True]).mean(),sum(u[False]>u[True])]
    return rows

if __name__=='__main__':
    res=[]
    removes=[]
    for k in [5,10]:
        x=balanced(k)
        for threshold in [1.025,1.05,1.10]:
            for lab,y in [('all',x),('between',x[x.between])]:
                res.append([k,threshold,lab,*anchored(y,threshold)])
                if threshold==1.05 and lab=='all':
                    for unit in ['forest','taxon','genus']:
                        if unit=='forest':a=b=y.forest
                        elif unit=='taxon':a,b=y.taxon_hi,y.taxon_lo
                        else:a,b=y.taxon_hi.str.split('_').str[0],y.taxon_lo.str.split('_').str[0]
                        for v in sorted(set(a)|set(b)):
                            g=y[(a!=v)&(b!=v)]
                            removes.append([k,unit,v,*anchored(g,threshold)])
    cols='forests panels focal_taxa focal_panels focal_sides raw_near raw_far raw_diff raw_pos balanced_near balanced_far balanced_diff positive_forests'.split()
    d=pd.DataFrame(res,columns=['k','ratio','subset']+cols)
    d.to_csv(out/'anchor.csv',index=False)
    z=pd.DataFrame(removes,columns=['k','unit','omitted']+cols)
    z.to_csv(out/'anchor_drop.csv',index=False)
    print(d.round(4).to_string(index=False))
    print(z.groupby(['k','unit']).balanced_diff.agg(['min','max']))
