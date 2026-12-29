"""Independent checks on frozen inputs, matrix and key ecological result tables."""
from pathlib import Path
import hashlib
import numpy as np,pandas as pd
from scipy.stats import rankdata
P=Path(__file__).resolve().parent;O=P/'outputs';I=P/'inputs'
def rd(n):return pd.read_csv(O/n,low_memory=False)
d=rd('global_species_matrix.csv.gz');C=rd('climate_summary.csv.gz')
assert len(d)==1476 and d.accepted_key.is_unique
assert len(C)==1097 and C.accepted_key.is_unique and C.phylacine_name.is_unique
assert d.climate_primary.eq(d.climate_cells.ge(10)).all()
assert int(d.climate_primary.sum())==902 and int(d.diet_primary.sum())==839
assert d.complete_climate_diet.eq(d.climate_primary&d.diet_primary).all() and d.complete_climate_diet.sum()==714
assert (C.climate_cells<=C.range_cells).all()
for z in [1,4,12,15,5,6]:
 np.testing.assert_allclose(C[f'bio{z}_width'],C[f'bio{z}_q95']-C[f'bio{z}_q05'],rtol=1e-10,atol=1e-10,equal_nan=True)
 assert (C[f'bio{z}_q05']<=C[f'bio{z}_q50']).where(C[f'bio{z}_q05'].notna(),True).all()
D=['diet_invertebrate_pct','diet_vert_endo_pct','diet_vert_ecto_pct','diet_fish_pct','diet_vert_unknown_pct','diet_scavenge_pct','diet_fruit_pct','diet_nectar_pct','diet_seed_pct','diet_plantother_pct']
a=d[d.diet_primary];assert a.diet_certainty.eq('certainty ABC').all() and a.diet_estimated.eq(False).all()
np.testing.assert_allclose(a[D].sum(1),100)
q=d[d.complete_climate_diet];assert (q.diet_effective_categories<1.000001).sum()==584
assert d.digit3_mm.notna().eq(d.digit5_mm.notna()).all() and d.digit3_mm.notna().sum()==192 and q.digit3_mm.notna().sum()==152
np.testing.assert_allclose(d.digit_ratio,d.digit3_mm/d.digit5_mm,equal_nan=True)
assert d.loc[d.family.eq('Pteropodidae'),'peak_frequency_khz'].isna().all()
assert not rd('range_name_audit.csv').dropna(subset=['accepted_key']).accepted_key.duplicated().any()
t=np.load(O/'phylo_cor.npz');A=t['cor'];assert len(t['accepted_key'])==1097 and A.shape==(1097,1097)
assert set(t['accepted_key'])==set(C.accepted_key) and np.allclose(A,A.T) and np.allclose(A.diagonal(),1)
Pp=rd('pairwise.csv');V=rd('joint_niche_variance.csv');F=rd('digit_conditional.csv')
assert len(Pp)==2240 and len(V)==720 and len(F)==298
assert not Pp.duplicated(['cohort','trait','niche','method']).any()
assert not V.duplicated(['scenario','trait_set','method','domain']).any()
np.testing.assert_allclose(V.increment,V.full_r2-V.base_r2,atol=1e-12)
assert V.partial_r2.between(-1e-10,1+1e-10).all()
# Independent rank-adjusted coefficients for temperature vs digits, and same-row multivariate R2.
r=q.dropna(subset=['mass_g','digit3_mm','digit5_mm','bio1_q50'])
for x in ['digit3_mm','digit5_mm']:
 z=np.column_stack([np.ones(len(r)),rankdata(r.mass_g)])
 a=np.column_stack([rankdata(r[x]),rankdata(r.bio1_q50)]);a-=z@np.linalg.lstsq(z,a,rcond=None)[0]
 ref=Pp.query("cohort=='matched_primary' and niche=='bio1_q50' and method=='mass_adjusted' and trait==@x").iloc[0]
 assert ref.n==len(r);np.testing.assert_allclose(ref.rho,np.corrcoef(a.T)[0,1],atol=1e-10)
z=np.log(r[['mass_g','digit3_mm','digit5_mm']]);z=(z-z.mean())/z.std(ddof=0)
u=rankdata(r.bio1_q50);u=(u-u.mean())/u.std();X=np.column_stack([np.ones(len(r)),z]);b=np.linalg.lstsq(X,u,rcond=None)[0]
ref=F.query("cohort=='all' and niche=='bio1_q50' and method=='mass'").iloc[0]
np.testing.assert_allclose([ref.beta3,ref.beta5],b[-2:],atol=1e-10)
p=rd('documented_food_pairs_dedup.csv.gz');s=rd('documented_food_studies_dedup.csv')
assert len(p)==299 and len(s)==81 and not s.duplicated(['study_norm','kind']).any()
np.testing.assert_allclose(p.jaccard_distance,1-p.shared/(p.labels_a+p.labels_b-p.shared))
assert ((p.broad_diet_hellinger==0)&(p.jaccard_distance>=.5)).sum()==56
# Verify original snapshot hashes when raw bytes are available; no raw redistribution required.
for r in rd('input_receipts.csv').itertuples():
 f=I/r.file
 if f.exists():assert f.stat().st_size==r.bytes and hashlib.sha256(f.read_bytes()).hexdigest()==r.sha256,r.file
print('PASS: 1476 extant rows, 714 climate-diet, 2240 associations, 720 matched multivariate domain estimates, 298 conditional digit effects, 299 documented pairs (81 dedup representations)')
