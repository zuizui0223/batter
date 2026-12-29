"""Independent saved-output audit; no raw inputs needed."""
from pathlib import Path
import pandas as pd,numpy as np,hashlib
p=Path(__file__).resolve().parent
m=pd.read_csv(p/'macro_cases.csv');assert len(m)==128 and m.forest.nunique()==20 and m.bat.nunique()==55
assert not m.duplicated(['forest','bat','method']).any() and m.y.between(0,1).all()
g=pd.read_csv(p/'gedi_profiles.csv');assert len(g)==63 and g.query("support=='5km'").shots.sum()==35204
z=pd.read_csv(p/'gedi_cases.csv.gz');assert len(z)==79 and len(z.query("method=='capture'"))==59
a=pd.read_csv(p/'macro_predictions.csv.gz')
key=['analysis','scenario','ridge','method','split','forest','bat']
assert not a.duplicated(key+['model']).any() and a.p.between(0,1,inclusive='neither').all()
assert (a.train_forests>=3).all() and (a.train_species>=5).all()
loss=-(a.y*np.log(a.p.clip(1e-9,1-1e-9))+(1-a.y)*np.log1p(-a.p.clip(1e-9,1-1e-9)))
assert np.allclose(a.loss,loss)
for _,q in a.groupby(key[:5]):assert q.groupby('model').size().nunique()==1 and q.groupby(key).model.nunique().nunique()==1
k=key[:5]+['model']
s=a.groupby(k+['forest']).loss.mean().groupby(k).mean().sort_index()
r=pd.read_csv(p/'macro_scores.csv').set_index(k).loss.sort_index()
assert s.index.equals(r.index) and np.allclose(s,r)
l=pd.read_csv(p/'local_predictions.csv.gz');assert not l.duplicated(['cohort','ridge','plot','bat','model']).any()
assert l.groupby(['cohort','ridge','plot','bat']).model.nunique().eq(7).all()
k=['cohort','ridge','model']
s=l.groupby(k+['bat']).loss.mean().groupby(k).mean().sort_index()
r=pd.read_csv(p/'local_scores.csv').set_index(k).loss.sort_index()
assert s.index.equals(r.index) and np.allclose(s,r)
b=pd.read_csv(p/'sonar_benchmark.csv')
assert len(b)==27 and b.bat.nunique()==9 and np.isclose(abs(b.our_model_range_m-b.published_model_range_m).mean(),1.1926935612143548)
print(f'PASS: {len(a)} macro held-out predictions, {len(l)} local held-out predictions, 27 range comparisons; equal arm support and independently recomputed scores.')
