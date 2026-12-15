import numpy as np,pandas as pd
from pathlib import Path
from scipy.stats import betabinom
o=Path(__file__).resolve().parent
g=pd.read_csv(o/'rows.csv').query("scenario_id=='nominal_6_7'").reset_index(drop=True)
b=pd.read_csv(o/'pairs.csv').query("sc=='nominal_6_7'").copy()
ids={(r.panel_id,r.taxon_key):i for i,r in g.iterrows()}
for c in 'ij':b[c+'id']=[ids[t] for t in zip(b.panel,b[c])]
def pmf(r):
    n=r.total_count;k=1/.144-1;p=r.predicted_mean_fraction
    return np.arange(n+1)/n,betabinom.pmf(np.arange(n+1),n,p*k,(1-p)*k)
z=[pmf(r) for r in g.itertuples()]
def expected(i,j):
    x,a=z[i];y,c=z[j]
    return 100*a@np.abs(x[:,None]-y)@c
b['expected']=[expected(i,j) for i,j in zip(b.iid,b.jid)]
b['adj']=b.observed-b.expected
results=[]
for cutoff in [5,10]:
    t=b[(g.total_count.values[b.iid]>=cutoff)&(g.total_count.values[b.jid]>=cutoff)]
    for sp in ['none']+sorted(set(t.i)|set(t.j)):
        d=t[(t.i!=sp)&(t.j!=sp)].copy()
        d['side']=np.sign(d.dist-d.groupby('panel').dist.transform('median'))
        h=d[d.side!=0].groupby(['forest','panel','side']).adj.mean().unstack().dropna().groupby(level=0).mean()
        diff=h[-1]-h[1]
        if sp=='none':diff.to_csv(o/f'forest_gap_{cutoff}.csv')
        results.append([cutoff,sp,len(diff),diff.mean(),sum(diff>0)])
r=pd.DataFrame(results,columns=['cutoff','removed','forests','adj','positive'])
r.to_csv(o/'deletion.csv',index=False)
print(r.groupby('cutoff').adj.agg(['min','max'])); print(r.groupby('cutoff').apply(lambda d:d.nsmallest(2,'adj'),include_groups=False))
