"""Independent invariants on saved predictions and source receipts."""
from pathlib import Path
import hashlib
import numpy as np,pandas as pd
O=Path(__file__).resolve().parent;R=O.parents[1]
for r in pd.read_csv(O/'input_receipts.csv').itertuples():
    b=(R/r.path).read_bytes()
    assert hashlib.sha256(b).hexdigest()==r.sha256
    assert hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()==r.git_blob
d=pd.read_csv(O/'diet_predictions.csv')
assert not d.duplicated(['spec','split','key','model']).any()
assert d.groupby(['spec','split','key']).model.nunique().eq(3).all()
assert (d.loc[d.split.eq('genus'),'hold']==d.loc[d.split.eq('genus'),'genus']).all()
assert (d.loc[d.split.eq('key'),'hold']==d.loc[d.split.eq('key'),'key']).all()
assert d.predicted.between(0,1).all()
np.testing.assert_allclose(d.se,(d.predicted-d.observed)**2)
ds=pd.read_csv(O/'diet_scores.csv').set_index(['spec','split','model'])
np.testing.assert_allclose(ds.mse.sort_index(),d.groupby(['spec','split','model']).se.mean().sort_index())
p=pd.read_csv(O/'capture_predictions.csv' if (O/'capture_predictions.csv').exists() else O/'capture_predictions.csv.gz')
p['held_genus']=p.held_genus.fillna('')
ids=['spec','subset','split','forest','held_genus','block','key']
assert p.groupby(ids).model.nunique().eq(10).all()
assert not p.duplicated(ids+['model']).any()
assert (p.loc[p.split.eq('forest_genus'),'genus']==p.loc[p.split.eq('forest_genus'),'held_genus']).all()
assert p.prob_observed.between(0,1).all()
assert p.prob_equal_effort.between(0,1).all()
assert (p[['upper_e','lower_e','n']]>0).all().all()
assert p.upper_n.between(0,p.n).all()
# Reconstruct observation probabilities from equal-effort predictions.
a=p.prob_equal_effort; r=p.upper_e/p.lower_e
np.testing.assert_allclose(p.prob_observed,r*a/(1-a+r*a),atol=1e-12)
v=p.prob_observed.clip(1e-14,1-1e-14)
loss=-(p.upper_n/p.n)*np.log(v)-(1-p.upper_n/p.n)*np.log1p(-v)
np.testing.assert_allclose(p.logloss,loss,atol=1e-11)
w=p.groupby(['spec','subset','split','forest','model']).logloss.mean()
f=pd.read_csv(O/'capture_forest_scores.csv' if (O/'capture_forest_scores.csv').exists() else O/'capture_forest_scores.csv.gz').set_index(w.index.names).logloss
np.testing.assert_allclose(w.sort_index(),f.sort_index(),atol=1e-12)
# All per-fold mean-only proxy predictions must equal independent leave-genus diet means.
for spec,g in p.groupby('spec'):
    a=d[(d.spec.eq(spec))&(d.split.eq('genus'))&(d.model.eq('intercept'))].drop_duplicates('key')
    # Every genus in capture cohort has an observed diet in the Stage A eligible set.
    for (axis,gen),h in g.groupby(['split','genus']):
        vals=a[a.genus.ne(gen)].observed
        np.testing.assert_allclose(h.mean_tree,vals.mean(),atol=1e-12)
# Coarse diagnostic: identical cases and held group matches.
c=pd.read_csv(O/'coarse_predictions.csv.gz')
assert c.groupby(['target','spec','split','key']).model.nunique().eq(3).all()
assert not c.duplicated(['target','spec','split','key','model']).any()
for axis,col in [('species','key'),('genus','genus'),('family','family')]:
    u=c[c.split.eq(axis)];assert (u.held==u[col]).all()
np.testing.assert_allclose(c.se,(c.predicted-c.observed)**2)
print('PASS: input source hashes, identical cohorts and holdout labels, exact native effort and loss, crossfit null, aggregate scores, coarse diagnostic.')
