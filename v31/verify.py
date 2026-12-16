from pathlib import Path
from math import comb,isclose
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
old=pd.read_csv(root.parent/'v27/results/repeat_species.csv')
time=pd.read_csv(root.parent/'v29/species.csv')
d=pd.read_csv(root/'inputs.csv')
pairs=pd.read_csv(root/'pairs.csv')
for row in d.itertuples():
    if row.family=='time' and row.cut==5:
        a=time[(time.site==row.forest)&(time.key==row.key)]
        assert np.allclose([row.first,row.second],a[['first_pct','second_pct']].values[0])
    if row.forest!='Tai':
        a=old[(old.p==row.p)&(old.q==row.q)&(old.taxon==row.key)&(old.threshold==row.cut)]
        assert len(a)==1 and np.allclose([row.first,row.second,row.n,row.m],a[['y_p','y_q','n_p','n_q']].values[0])
def gap(a,x,b,y):
    return abs(100*x/(x+a.r1*(a.n-x))-100*y/(y+b.r1*(b.n-y)))
def rev(a,x):
    z=a.u+a.v-x
    return 100*z/(z+a.r2*(a.m-z))
def wt(a,x):
    return comb(a.n,x)*comb(a.m,a.u+a.v-x) if 0<=x<=a.n and 0<=a.u+a.v-x<=a.m else 0
assert len(pairs)==160
for row in pairs.itertuples():
    m=d[(d.p==row.p)&(d.q==row.q)&(d.cut==row.cut)].set_index('key')
    a,b=m.loc[row.A],m.loc[row.B]
    assert abs(row.change-(abs(rev(a,a.u)-rev(b,b.u))-gap(a,a.u,b,b.u)))<1e-6
    den=num=0
    for x in range(a.n+1):
        y=a.u+b.u-x
        w=wt(a,x)*wt(b,y)
        if w:
            den+=w
            if abs(abs(rev(a,x)-rev(b,y))-gap(a,x,b,y))>=abs(row.change)-1e-7:num+=w
    assert isclose(num/den,row.p_exact,abs_tol=1e-9)
assert pairs.p_exact_holm.min()>.05
ind=pd.read_csv(root/'individual.csv')
assert len(ind)==45
for r in pd.read_csv(root/'triads.csv').itertuples():
    f=ind[(ind.cut==r.cut)&(ind.limit==r.limit)&((ind.q=='tf_wet')==(r.family=='time'))]
    means=f.groupby(['A','B','third']).gap_detected_minus_other.mean()
    assert len(means)==r.triads and np.isclose(means.mean(),r.mean)
    assert 0<r.same_random<=r.valid_random<=199999
print('PASS: v27/v29 overlap, 160 integer enumerations, 8 triad summaries')
