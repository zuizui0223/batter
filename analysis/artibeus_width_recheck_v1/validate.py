from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
O=Path(__file__).resolve().parent;R=O.parents[1]
m=pd.read_csv(O/'verified_target_measurements.csv')
part=pd.read_csv(O/'measured_partial_digits.csv').set_index('species')
for v in m[m.group=='pooled'].itertuples():
    assert np.isnan(v.FIII3)
    p=part.loc[v.key]
    np.testing.assert_allclose([v.n,v.M3,v.FI3,v.FII3,v.M5,v.FI5,v.FII5],[p.n,p.M3,p.FI3,p.FII3,p.M5,p.FI5,p.FII5])
a=m[m.group!='pooled']; D3=a[['M3','FI3','FII3','FIII3']].sum(axis=1);D5=a[['M5','FI5','FII5']].sum(axis=1)
ratio=np.average(D3,weights=a.n)/np.average(D5,weights=a.n)
orig=pd.read_csv(R/'analysis/trait_completion_v1/trait_overlay.csv').query("key=='artibeus_fimbriatus' and trait=='finger'").iloc[0]
np.testing.assert_allclose(ratio,orig.value,rtol=1e-12)
p=pd.read_csv(O/'profiles.csv')
assert set(p.method)=={'capture','acoustic'} and p.L.min()>=3 and p.n.min()>=10
assert p[p.key=='artibeus_obscurus'].finger.isna().all()
assert p[p.key=='artibeus_fimbriatus'][['peak','band']].isna().all().all()
assert p[p.key=='artibeus_fimbriatus'].finger.notna().all()
c=pd.read_csv(O/'coverage.csv');b=pd.read_csv(O/'block_tests.csv')
pri=c[c.primary];assert len(pri)==2 and (pri.forests==3).all() and (pri.species==10).all() and (pri.rows==16).all()
assert pri.contains_obscurus.all() and not pri.contains_fimbriatus.any()
assert not c[~c.coverage_gate].inference.any()
s=b[b.primary].set_index('outcome')
np.testing.assert_allclose(s.loc[['width','spread'],'partial_r2'],[.118023,.044063],atol=2e-6)
assert (s.p_holm==1).all()
assert b.merge(c,on=['cohort','outcome','tree','primary']).query("not inference").p.isna().all()
h=pd.read_csv(O/'holdout.csv')
assert len(h)==6 and h.groupby('outcome').held_forest.nunique().eq(3).all()
assert (h.groupby('outcome').mse_full.mean()>h.groupby('outcome').mse_mass.mean()).all()
for x in pd.read_csv(O/'input_receipts.csv').itertuples():
    assert hashlib.sha256((R/x.path).read_bytes()).hexdigest()==x.sha256,x.path
print('PASS: source components; original full ratio; target missingness; native-effort/method gates; inferential gates; matched results and 6 holdout folds; input hashes')
