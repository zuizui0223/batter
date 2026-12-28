"""Regression and commonality algebra checks; run after both empirical scripts."""
import numpy as np,pandas as pd
import run as M
# Exact orthogonal synthetic contrast system: wing=4, acoustic=2, residual=1 after mass.
rng=np.random.default_rng(123)
Q,_=np.linalg.qr(rng.normal(size=(12,5)))
X=Q[:,:4];Y=X@np.array([2.,1.,1.,3.])+Q[:,4]
_,_,p=M.decomposition((X,Y,np.zeros((2,12,12))),np.zeros(2))
np.testing.assert_allclose([p['total'],p['wing_unique'],p['acoustic_unique'],p['shared']],[6/7,4/7,2/7,0],atol=1e-10)
print('PASS synthetic commonality partition')
P=pd.read_csv(M.O/'variance_partition.csv')
np.testing.assert_allclose(P.total,P.wing_unique+P.acoustic_unique+P.shared,atol=1e-12)
assert (P[['wing_unique','acoustic_unique','total']]>=-1e-9).all().all()
E=pd.read_csv(M.O/'pr134_replay.csv');assert len(E)==16 and E.abs_difference.max()<1e-10
T=pd.read_csv(M.O/'block_tests.csv');q=T[T.primary];assert len(q)==12 and (q.p_holm==1).all()
C=pd.read_csv(M.O/'coverage.csv');assert not C[(C['sample']=='native_effort')&(C.outcome=='width')].fit.any()
rot=pd.read_csv(M.O/'acoustic_pca_rotation.csv');assert len(rot)==8
print('PASS partition identities, 16-coefficient replay, 12 corrected primary tests, width gates, 8 rotation tests')
# No values assigned: hypothetical two-target recovery for effort-verified fruit width.
h=M.sets[('native_effort','capture')];h=h[(h.guild=='fruit') & h.key.isin(M.ix) & h.width.notna()]
keys=['artibeus_obscurus','artibeus_fimbriatus']
for key in keys: assert key in h.key.values
keep=h[M.F].notna().all(axis=1)|h.key.isin(keys)
q=h[keep].copy();q=q[q.groupby('block').key.transform('nunique')>=2]
print('hypothetical coverage if both direct trait sets acquired:',len(q),'rows,',q.key.nunique(),'species,',q.forest.nunique(),'forests; no fitted model')
