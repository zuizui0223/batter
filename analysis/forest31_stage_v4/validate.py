from pathlib import Path
import pandas as pd,numpy as np,hashlib
P=Path(__file__).resolve().parent;I=P/'inputs';O=P/'outputs'
t=pd.read_csv(I/'trawling_stage_counts.csv')
assert t.trials.sum()==569 and t.attacks.le(t.trials).all()
assert t.query("experiment=='lab'").trials.sum()==348 and t.query("experiment=='field'").trials.sum()==221
assert t.query("experiment=='lab' and target_height_cm>=20").attacks.sum()==295
assert t.correct_target.dropna().le(t.loc[t.correct_target.notna(),'attacks']).all()
assert t.query("target_height_cm==10").correct_target.isna().all()
a=pd.read_csv(O/'trawl_digitization_audit.csv');assert len(a)==83 and a.pixel_count.eq(a.transcribed_count).all() and a.rounding_residual.abs().max()<.25
u=pd.read_csv(O/'trawling_stage_decomposition.csv');assert np.allclose(u.difference,u.attack_stage_difference+u.target_discrimination_difference)
z=pd.read_csv(I/'fruit_attraction_counts.csv');assert z[['piper_hispidum_attempts','ficus_insipida_attempts']].sum().sum()==923
p=pd.read_csv(I/'Piper_ripefruit_VOCmeans_total_shannon_abundance.csv');assert p.shape==(22,254)
r=pd.read_csv(O/'fruit_same_resource_registry.csv');assert len(r)==31*15*3 and not r.duplicated(['forest','bat_key','panel']).any()
x=pd.read_csv(O/'fruit_same_resource_3d.csv.gz');k=['forest','bat_key','arm'];assert len(x.groupby(k))==285*4
assert np.allclose(x.groupby(k).conditional_mass.sum(),1) and np.allclose(x.groupby(k).climate_layer_score.sum(),x.groupby(k).climate_score.first())
b=pd.read_csv(O/'same_resource_observed_species_pairs.csv.gz');assert b.query("panel=='presence_union_15km' and arm=='joint'").shape[0]==204 and np.allclose(b.query("arm=='resource'").modeled_gap,0)
o=pd.read_csv(O/'experimental_odor_3d_columns.csv.gz');k=['scope','forest','bat_key','arm'];assert np.allclose(o.groupby(k).conditional_mass.sum(),1)
q=pd.read_csv(O/'experimental_odor_observed_pairs.csv');assert q.query("scope=='exact_two_species' and panel=='presence_union_15km' and assay=='oil_oil' and arm=='odor'").forest.nunique()==1
assert q.query("scope=='genus_extrapolation' and panel=='presence_union_15km' and assay=='oil_oil' and arm=='odor'").forest.nunique()==8
for line in (P/'PARENT_SHA256SUMS').read_text().splitlines():
 h,f=line.split('  ',1);assert hashlib.sha256((P/f).read_bytes()).hexdigest()==h,f
print('PASS: registered 31×15 support, figure-count and stage decomposition audit, exact/genus and protocol separation, normalized columns, source and parent hashes.')
