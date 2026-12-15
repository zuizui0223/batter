from pathlib import Path
import pandas as pd,numpy as np
o=Path(__file__).resolve().parent
p=pd.read_csv(o/'pairs.csv')
rows=[]
for sc,g in p.groupby('sc'):
    for k in ['correct','error','observed','predicted']:
        b=[]
        for (f,panel),d in g.groupby(['forest','panel']):
            d=d.dropna(subset=[k])
            if len(d)<2:continue
            lo=d[d.dist<d.dist.median()];hi=d[d.dist>d.dist.median()]
            if len(lo) and len(hi):b.append([f,lo[k].mean(),hi[k].mean()])
        a=pd.DataFrame(b,columns=['forest','near','far']).groupby('forest').mean()
        delta=(a.near-a.far).values
        rows.append([sc,k,len(b),len(a),a.near.mean(),a.far.mean(),delta.mean(),*np.quantile(np.random.default_rng(20261216).choice(delta,(50000,len(a))).mean(1),[.025,.975])])
r=pd.DataFrame(rows,columns=['sc','metric','panels','forests','near','far','difference','lo','hi'])
r.to_csv(o/'paircheck.csv',index=False)
print(r.round(3).to_string(index=False))
