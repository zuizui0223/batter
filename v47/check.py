from pathlib import Path
import pandas as pd
import numpy as np
out=Path(__file__).resolve().parent
p=pd.read_csv(out/'pairs.csv')
r=pd.read_csv(out/'results.csv')
f=pd.read_csv(out/'folds.csv')
for cut in (5,10):
    a=r[(r.cut==cut)&(r.metric=='diet')].set_index('model')
    assert a.loc['matched','rows']==a.loc['gedi','rows']
    assert a.loc['matched','unadjusted']==a.loc['gedi','unadjusted']
    g=p[p.cut==cut].dropna(subset=['geo','canopy_m','ratio'])
    g=g[g.groupby('species').species.transform('size')>=3]
    assert len(g)==a.loc['main','rows']
    x=g[['geo','canopy_m','ratio','diet','excess']]
    z=(x-x.groupby(g.species).transform('mean')).values
    z/=np.sqrt(g.groupby('species').species.transform('size').values[:,None])
    assert np.isclose(np.linalg.lstsq(z[:,:4],z[:,4],rcond=None)[0][-1]/10,a.loc['main','adjusted'])
for t in r.itertuples():
    h=f[(f.cut==t.cut)&(f.metric==t.metric)&(f.model==t.model)]
    assert len(h)==t.forests==h.forest.nunique()
    assert np.isclose(h.gain.mean(),t.gain) and (h.gain>0).sum()==t.wins
print('v47 passed')
