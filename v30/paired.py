"""Compare changes between exactly the same two forests on disjoint genera."""
from itertools import combinations
import numpy as np
import pandas as pd
from analysis import load,out,keys

def compare(t,minimum):
    x=t.groupby(keys+['forest','gh','gl']).actual.mean().reset_index()
    values=[]
    for f,g in combinations(sorted(set(x.forest)),2):
        h=x[x.forest==f].merge(x[x.forest==g],on=keys+['gh','gl'],validate='1:1')
        if len(h)<minimum+1:continue
        drop=h.actual_y-h.actual_x
        for i,r in h.iterrows():
            ref=~h.gh.isin([r.gh,r.gl])&~h.gl.isin([r.gh,r.gl])
            if sum(ref)<minimum:continue
            values.append([f,g,r.taxon_hi,r.taxon_lo,drop[i],drop[ref].mean(),sum(ref)])
    z=pd.DataFrame(values,columns='f g taxon_hi taxon_lo focal other refs'.split())
    if z.empty:return
    z['agree']=.5+.5*np.sign(z.focal*z.other)
    z['null']=z.focal**2
    z['full']=(z.focal-z.other)**2
    z['half']=(z.focal-.5*z.other)**2
    cols=['agree','null','full','half']
    def metrics(z):
        m=z.groupby(['f','g'])[cols].mean().mean()
        return [m.agree,1-m.full/m.null,1-m.half/m.null]
    forests=set(z.f)|set(z.g)
    delete=[metrics(z[(z.f!=v)&(z.g!=v)]) for v in forests if ((z.f!=v)&(z.g!=v)).any()]
    limits=(np.min(delete,axis=0)[0],np.max(delete,axis=0)[0]) if delete else (np.nan,np.nan)
    return [len(forests),len(z[['f','g']].drop_duplicates()),len(z[keys].drop_duplicates()),len(z),*metrics(z),*limits]

rows=[]
for k,t in load().groupby('cutoff'):
    for name,g in [('repeat',t[t.repeat]),('any',t)]:
        for m in (3,1,6):
            r=compare(g,m)
            if r:rows.append([k,name,m,*r])
s=pd.DataFrame(rows,columns='k sample min_ref forests forest_pairs dyads comparisons agree mse_reduction half_reduction min_agree_drop max_agree_drop'.split())
print(s.round(3).to_string(index=False))
s.to_csv(out/'paired.csv',index=False)
