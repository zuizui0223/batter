"""Exact compact redistribution plus final checks; no synthetic forests or absences."""
from pathlib import Path
import numpy as np,pandas as pd,hashlib,json
P=Path(__file__).resolve().parent;O=P/'outputs'
def rd(n):return pd.read_csv(O/n)
S=rd('column_summary.csv.gz');L=rd('diet_3d_columns.csv.gz');C=rd('registered_target_support.csv.gz');M=rd('matched_capture_rows.csv.gz');F=rd('forest31_coverage.csv')
k=['scope','forest','bat_key','panel','model'];key=k+['bin_type','bin_id']
assert F.forest.nunique()==31 and (F.target_species==19).all() and len(C)==(19+9)*31*3
assert not S.duplicated(k).any() and not L.duplicated(key).any() and len(L)==16*len(S)
assert np.isfinite(L[['conditional_mass','climate_layer_score','resource_affinity','climate_food_layer_index']]).all().all() and L.conditional_mass.between(0,1).all()
su=L.groupby(k+['bin_type']).agg(norm=('conditional_mass','sum'),H=('climate_score','first'),D=('climate_layer_score','sum'),aff=('resource_affinity','first'),food=('climate_food_layer_index','sum'))
assert np.allclose(su.norm,1,atol=1e-12) and np.allclose(su.H,su.D,atol=1e-12) and np.allclose(su.food,su.H*su.aff,atol=1e-12)
pr=S.query("scope=='stature19' and panel=='presence_union_15km' and model=='external_diet'")
obs=M.query("scope=='stature19' and panel=='presence_union_15km'")
assert len(pr)==361 and pr.forest.nunique()==19 and pr.bat_key.nunique()==19 and pr.parent_matched_observed.sum()==len(obs)==96
assert len(obs[obs.groupby('forest').forest.transform('size').gt(1)])==95
A=rd('held_forest_calibrated_columns.csv.gz');su2=A.groupby(k).agg(n=('calibrated_mass','sum'),h=('climate_score','first'),d=('calibrated_climate_layer_score','sum'))
assert np.allclose(su2.n,1) and np.allclose(su2.h,su2.d)
t=A[A.upper_bin].groupby(k).agg(n=('calibrated_mass','sum'),p=('pred_upper','first'))
assert np.allclose(t.n,t.p)
idc=rd('food_identity_columns.csv.gz');idq=rd('food_identity_support.csv.gz')
assert np.allclose(idc.groupby(['panel','forest','bat_key','bin_type']).conditional_mass.sum(),1,atol=1e-12)
assert idq[idq.eligible].exact_local_food_taxa.ge(2).all() and idq[~idq.eligible].identity_upper.isna().all()
# Full float64 NPZ; metadata is not a row of observations.
meta=S.sort_values(k).reset_index(drop=True);meta.insert(0,'column_id',np.arange(len(meta)))
wide=L.pivot(index=k,columns=['bin_type','bin_id'],values='conditional_mass').sort_index(axis=1).reindex(pd.MultiIndex.from_frame(meta[k]))
assert wide.shape==(len(S),16) and np.isfinite(wide.to_numpy()).all()
meta.to_csv(O/'column_index.csv.gz',index=False,compression={'method':'gzip','mtime':0})
np.savez_compressed(O/'diet_3d_mass.npz',mass=wide.to_numpy(np.float64),bin_types=np.array([x[0] for x in wide.columns]),bin_ids=np.array([x[1] for x in wide.columns]))
p=L.query("scope=='stature19' and panel=='presence_union_15km' and model=='external_diet'")
p.to_csv(O/'diet_3d_primary_19species.csv.gz',index=False,compression={'method':'gzip','mtime':0})
report=dict(parent='4e17284a849dc1600db266a610f80fd165b397fc',plan_sha256=hashlib.sha256((P/'PLAN.md').read_bytes()).hexdigest(),registered_forests=len(F),fixed_target_support_rows=len(C),primary_species=pr.bat_key.nunique(),primary_forests=pr.forest.nunique(),primary_columns=len(pr),primary_layer_rows=len(p),primary_matched_capture_rows=len(obs),primary_within_forest_contrast_rows=95,primary_within_forest_contrast_forests=17,all_raw_columns=len(S),all_raw_layers=len(L),mass_sum_max_error=float(np.max(np.abs(su.norm-1))),calibrated_columns=len(su2),cal_mass_error=float(np.max(np.abs(su2.n-1))),identity_primary_projected_pairs=int(idq.query("panel=='presence_union_15km'").eligible.sum()),identity_all_layer_rows=len(idc),validation='PASS')
(O/'validation.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
