from pathlib import Path
import sys
import pandas as pd
import numpy as np
from scipy.stats import nchypergeom_fisher
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import clean
P=clean.set_index(['panel_id','taxon_key'])
d=pd.read_csv(out/'rows.csv')
p=pd.read_csv(out/'pairs.csv')
a=pd.read_csv(out/'audit.csv')
old=pd.read_csv(out.parent/'v33/pairs.csv')
assert len(d)==55 and len(p)==22 and len(a)==55 and d.groupby(['A','B']).H.nunique().max()==1
assert np.allclose(p.merge(old,on=['A','B'],validate='1:1').eval('shrink+gap_oriented'),0,atol=1e-6)
assert np.allclose(d.shrink,d.upper+d.lower) and np.allclose(d.shrink,d.H_down+d.L_up+d.reversal)
assert np.isclose(d.weight@d.shrink,18.6549954)
assert len(d[d.shrink>1e-8])==42 and len(p[p.shrink>1e-8])==18
f=p[p.shrink>1e-8]
assert ((f.H_down>0)&(f.L_up<=0)).sum()==14
assert ((f.H_down>0)&(f.L_up>0)).sum()==3
assert ((f.H_down<=0)&(f.L_up>0)).sum()==1
for r in d.itertuples():
    pm=[]
    for tag in ['H','L']:
        x,y=[P.loc[(name,getattr(r,tag)),:] for name in [r.low,r.high]]
        for j,row in enumerate([x,y]):
            assert np.isclose(getattr(r,tag+str(j)),100*row.upper_count/(row.upper_count+row.lower_count*row.effort_ratio))
        n,m,s=int(x.count_total),int(y.count_total),int(x.upper_count+y.upper_count)
        i=np.arange(max(0,s-m),min(n,s)+1)
        w=nchypergeom_fisher.pmf(i,n+m,s,n,x.effort_ratio/y.effort_ratio)
        assert np.isclose(w.sum(),1)
        pm.append((100*i/(i+x.effort_ratio*(n-i)),100*(s-i)/(s-i+y.effort_ratio*(m-s+i)),w))
    (h,j,u),(l,k,v)=pm
    assert np.isclose(a.expected_shrink[r.Index],sum(np.sum(abs(hh-l)*v-abs(jj-k)*v)*ww for hh,jj,ww in zip(h,j,u)),atol=1e-7)
print('PASS 55 rows, 22 v33 pairs, endpoint and rank identities, Fisher conditional expectations')
