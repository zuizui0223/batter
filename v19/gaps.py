import pandas as pd,numpy as np
from pathlib import Path
o=Path(__file__).resolve().parent
p=pd.read_csv(o/'pairs.csv')
a=pd.read_csv(o/'rows.csv')
rows=[]
for sc,g in a.groupby('scenario_id'):
    g=g.reset_index(drop=True)
    rng=np.random.default_rng(20261216)
    for rho in [0,.092,.144,.209]:
      for cutoff in [5,10]:
        d=p[p.sc==sc].copy()
        ids={(r.panel_id,r.taxon_key):i for i,r in g.iterrows() if r.total_count>=cutoff}
        for col in 'ij':d[col]=[ids.get(t,-1) for t in zip(d.panel,d[col])]
        d=d[(d.i>=0)&(d.j>=0)].copy()
        d['side']=np.sign(d.dist-d.groupby('panel').dist.transform('median'))
        d=d[d.side!=0].copy()
        n=g.total_count.values
        pr=g.predicted_mean_fraction.values
        prob=rng.beta(pr*(1/rho-1),(1-pr)*(1/rho-1),(10000,len(n))) if rho else pr
        draws=100*rng.binomial(n,prob,(10000,len(n)))/n
        gaps=np.abs(draws[:,d.i]-draws[:,d.j])
        d['expected']=gaps.mean(axis=0)
        d['excess']=d.observed-d.predicted
        d['adjusted']=d.observed-d.expected
        h=d.groupby(['forest','panel','side'])[['observed','predicted','expected','excess','adjusted']].mean().groupby(level=[0,2]).mean().unstack()
        weights=1/d.groupby(['panel','side']).i.transform('size')/d.groupby('forest').panel.transform('nunique')/len(h)
        sim=gaps@(-d.side*weights).values
        obs=(d.observed*(-d.side*weights)).sum()
        for k in ['observed','predicted','expected','excess','adjusted']:
            b=h[k];delta=(b[-1]-b[1]).values
            rows.append([sc,rho,cutoff,len(h),d.panel.nunique(),len(d),k,b[-1].mean(),b[1].mean(),delta.mean(),*np.quantile(rng.choice(delta,(50000,len(delta))).mean(1),[.025,.975]),sum(delta>0),*np.quantile(sim,[.025,.975]),obs])
r=pd.DataFrame(rows,columns=['sc','rho','minN','forests','panels','pairs','metric','near','far','contrast','lo','hi','positive','simlo','simhi','obs'])
r.to_csv(o/'gaps.csv',index=False)
print(r.query("sc=='nominal_6_7' and metric=='adjusted'").round(2).to_string(index=False))
