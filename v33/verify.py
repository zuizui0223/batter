from pathlib import Path
import sys
import pandas as pd
import numpy as np
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import raw,clean
def read(name):return pd.read_csv(out/(name+'.csv'))
y=clean.set_index(['panel_id','taxon_key'])
counts=raw[raw.panel_id.isin(clean.panel_id)].set_index(['panel_id','taxon_key']).count_total.to_dict()
def frac(r):return 100*r.upper_count/(r.upper_count+r.effort_ratio*r.lower_count)
def gap(p,a,b):return abs(frac(y.loc[(p,a),:]) - frac(y.loc[(p,b),:]))
def check(a,b,c,drop):
    xx=clean[~clean.landscape_id.isin(drop)&clean.taxon_key.isin([a,b,c])].copy()
    xx['share']=frac(xx)
    r=xx.groupby(['taxon_key','landscape_id']).share.mean().groupby(level=0)
    v=r.mean().reindex([a,b,c])
    n=r.size().reindex([a,b,c],fill_value=0).min()
    if n==0:return 'unknown',0
    if v.round(9).nunique()<3:return 'tie',n
    return ('inside' if v.median()==v[c] else 'outside'),n
for r in read('triads').itertuples():
    assert check(r.A,r.B,r.third,[r.forest])==(r.external,r.ref_min)
d=read('macro')
assert len(d)==228
for r in d.itertuples():
    assert len({r.A,r.B,r.C,r.E})==4 and r.forest1!=r.forest2
    c,n=check(r.A,r.B,r.C,[r.forest1,r.forest2])
    e,m=check(r.A,r.B,r.E,[r.forest1,r.forest2])
    assert (c,e,min(n,m))==(r.typeC,r.typeE,r.ref_min)
    assert np.allclose([gap(p,r.A,r.B) for p in [r.p,r.q]],[r.gap1,r.gap2])
    if {c,e}=={'inside','outside'}:
        a,b=(r.C,r.E) if c=='inside' else (r.E,r.C)
        direction=counts[r.q,a]*counts[r.p,b]-counts[r.p,a]*counts[r.q,b]
        if direction:assert np.isclose(r.gap_oriented,np.sign(direction)*(r.gap2-r.gap1),atol=1e-6)
        else:assert np.isnan(r.gap_oriented)
    else:assert np.isnan(r.gap_oriented)
f=d[d.ref_min>=2].dropna(subset=['gap_oriented'])
weights=np.ones(len(f))
k=['A','B','C','E','forest1','forest2']
for keys in [k,k[:4],k[:2]]:
    sums=pd.Series(weights,index=f.index).groupby([f[col] for col in keys]).transform('sum')
    weights/=sums.values
assert len(f)==55 and np.isclose(weights.sum(),22)
assert np.isclose(np.average(f.gap_oriented,weights=weights),read('macro_summary')['mean'][0])
assert len(read('pairs').query('gap_oriented<0'))==18
print('PASS: external positions, 228 rows, 55 contrasts, 22 equally weighted pairs')
