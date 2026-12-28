"""Check exact input bytes, environmental joins, held-forest predictions and metric replays."""
from pathlib import Path
import hashlib,itertools
import numpy as np
import pandas as pd
O=Path(__file__).resolve().parent;R=O.parents[1]
def rd(x):return pd.read_csv(O/x,low_memory=False)
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
for r in rd('input_receipts.csv').itertuples():
    f=R/r.path;assert f.stat().st_size==r.bytes and sha(f)==r.sha256,r.path
rr=rd('raw_receipts.csv');assert len(rr)==11 and rr.status.eq('retrieved').all()
for r in rr.itertuples():
    f=O/'raw'/(r.forest+'.csv.gz')
    if f.exists():
        assert sha(f)==r.sha256 and pd.read_csv(f,dtype={'shot_number':'uint64'}).shot_number.nunique()==r.raw_unique_shots
e=rd('environment_all.csv');a=rd('environment_new.csv')
assert len(a)==44 and not a.duplicated(['forest','support']).any()
assert e.query("support=='primary' and eligible").forest.nunique()==29
assert e.query("support=='primary' and eligible and origin=='new'").forest.nunique()==11
assert set(a.forest)==set(rr.forest)
assert a.merge(rr,left_on=['forest','raw_sha256'],right_on=['forest','sha256']).shape[0]==len(a)
np.testing.assert_allclose(e.gradient,e.upper-e.lower)
d=rd('base_profiles.csv.gz')
assert d.query("method=='capture'").shape[0]==559
assert d.query("method=='acoustic'").shape[0]==90
assert not d.duplicated(['block','key']).any()
assert d.y.between(0,1).all()
np.testing.assert_allclose(d.y,(d.upper_n/d.upper_e)/(d.upper_n/d.upper_e+d.lower_n/d.lower_e),atol=1e-14)
F=rd('folds.csv.gz') if (O/'folds.csv.gz').exists() else rd('folds.csv')
parts=sorted(O.glob('predictions.part*.csv.gz'))
P=pd.concat([pd.read_csv(p) for p in parts],ignore_index=True) if parts else rd('predictions.csv.gz')
C=rd('coverage.csv');S=rd('summary.csv');G=rd('paired_gains.csv.gz') if (O/'paired_gains.csv.gz').exists() else rd('paired_gains.csv');E=rd('fe.csv')
idc=['method','cohort','trait_set','scenario','genus_exclusion','held','kind']
assert not F.duplicated(idc).any() and not P.duplicated(idc+['key','block']).any()
assert np.isfinite(P[['observed','predicted']]).all().all()
assert F.apply(lambda r:r.held not in r.train_forest_ids.split(';') and r.train_forests==len(r.train_forest_ids.split(';')),axis=1).all()
grouped=P.groupby(idc)
m=grouped.apply(lambda z:pd.Series({'mse':((z.observed-z.predicted)**2).mean(),'test_rows':len(z)}),include_groups=False).reset_index()
j=F.merge(m,on=idc,suffixes=('_a','_b'),validate='1:1')
assert len(j)==len(F)==len(m)
np.testing.assert_allclose(j.mse_a,j.mse_b,atol=1e-12)
assert j.test_rows_a.eq(j.test_rows_b).all()
assert P.groupby(idc+['block'])[['observed','predicted']].sum().abs().to_numpy().max()<1e-10
# Each model sees identical held cases and target values.
assert (P.groupby(idc[:-1]+['block','key']).kind.nunique()==6).all()
assert P.groupby(idc[:-1]+['block','key'])['observed'].agg(lambda x:x.max()-x.min()).max()<1e-12
ss=F.groupby(idc[:-2]+['kind']).agg(mse=('mse','mean'),folds=('held','nunique')).reset_index()
j=S.merge(ss,on=idc[:-2]+['kind'],suffixes=('_a','_b'),validate='1:1')
assert len(j)==len(S)==len(ss)
np.testing.assert_allclose(j.mse_a,j.mse_b,atol=1e-12);assert j.folds_a.eq(j.folds_b).all()
for k in ['mass','mean','gradient','both','pgap']:np.testing.assert_allclose(G[k+'_gain'],G.height-G[k],atol=1e-12)
np.testing.assert_allclose(G.gradient_conditional_gain,G['mean']-G.both,atol=1e-12)
# FE confidence limits are either both finite or both withheld, never fabricated on insufficient deletions.
assert E.lo.isna().eq(E.hi.isna()).all()
z=E.dropna(subset=['lo','hi']);assert ((z.lo<=z.beta)&(z.beta<=z.hi)).all()
print(f'PASS raw={rr.raw_unique_shots.sum()} landscapes=29 capture=559 acoustic=90 cells={len(C)} folds={len(F)} predictions={len(P)} FE_rows={len(E)}')
