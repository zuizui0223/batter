import sys
from pathlib import Path
import numpy as np,pandas as pd
H=Path(__file__).resolve().parent
OUT=H/'dedup' if '--dedup' in sys.argv else H
r=lambda n:pd.read_csv((OUT if n not in ['current.csv','comparison.csv'] else H)/n)
m=r('map7.csv.gz')
assert not m.duplicated(['axis','id']).any() and (m.n>=5).all()
assert m.filter(regex='^layer').shape[1]==7
assert m.filter(regex='^layer').apply(lambda v:v.between(0,1).all()).all()
o=r('held7.csv.gz')
assert not o.duplicated(['model','p','s']).any()
assert o.f.nunique()==30 and np.allclose(o.filter(regex='^layer').sum(axis=1),1)
v=r('fd7.csv')
for _,row in r('validation.csv').iterrows():
 h=v[(v.axis==row.axis)&(v.model==row.model)&(v.method==row.method)].groupby('forest')[['observed','predicted']].mean()
 assert len(h)==row.forests and (h.observed*h.predicted>0).sum()==row.sign_match
 assert np.isclose((h.observed-h.predicted).abs().mean(),row.mae)
for n in ['current.csv','comparison.csv']:
 e=r(n)
 assert e.p.between(0,1).all() and np.isfinite(e.b).all()
print('Verified',len(m),'cell-axis rows and',len(o),'held predictions')
