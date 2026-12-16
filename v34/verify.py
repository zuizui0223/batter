from pathlib import Path
import sys
import pandas as pd
import numpy as np
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import clean
def read(n):return pd.read_csv(out/(n+'.csv'))
s=read('structure').set_index('landscape_id')
v=pd.read_csv(out.parent/'v33/macro.csv').query('ref_min>=2').dropna(subset=['gap_oriented'])
assert len(v)==55 and s.v33.sum()==8
def mean(f,col):
    k=['A','B','C','E','forest1','forest2']
    return f.groupby(k)[col].mean().groupby(level=[0,1,2,3]).mean().groupby(level=[0,1]).mean().mean()
assert np.isclose(mean(v,'gap_oriented'),-18.6549954)
for r in read('adjustment').itertuples():
    d=v[(v.forest1!=r.omit)&(v.forest2!=r.omit)].copy()
    d['x']=np.sign(d.share_diff)*(d.forest2.map(s[r.metric])-d.forest1.map(s[r.metric]))
    d=d.dropna(subset=['x'])
    assert len(d)==r.rows and np.isclose(mean(d,'gap_oriented'),r.raw)
    d['res']=d.gap_oriented-r.adjusted-r.slope*d.x
    d['prod']=d.res*d.x
    assert abs(mean(d,'res'))<1e-5 and abs(mean(d,'prod'))<1e-5
c=read('contrasts')
for cut,f in c.groupby('cut'):
    a=clean[clean.count_total>=cut].copy()
    a['y']=100*a.upper_count/(a.upper_count+a.lower_count*a.effort_ratio)
    Y=a.pivot(index='panel_id',columns='taxon_key',values='y')
    loc=a.groupby('panel_id').landscape_id.first()
    for (i,j),g in f.groupby(['A','B']):
        dif=(Y[i]-Y[j]).abs().groupby(loc).mean().dropna()
        assert len(g)==len(dif)*(len(dif)-1)//2
        assert np.allclose(g.dy,g.forest2.map(dif)-g.forest1.map(dif))
for r in read('training').itertuples():
    x=c[(c.cut==r.cut)&~c.forest1.isin([r.a,r.b])&~c.forest2.isin([r.a,r.b])].copy()
    x['delta']=x.forest2.map(s[r.metric])-x.forest1.map(s[r.metric])
    x=x.dropna()
    x['test']=x.delta*(x.dy-r.slope*x.delta)
    assert abs(x.groupby(['A','B']).test.mean().mean())<1e-5
for r in read('matched').itertuples():
    b=read('blocks')
    b=b[(b.method==r.method)&~b.unambiguous]
    assert np.isclose(r.matched,np.average(b.estimate,weights=b.information))
print('PASS: v33, regression residuals, species contrasts, held-out fits and block weights')
