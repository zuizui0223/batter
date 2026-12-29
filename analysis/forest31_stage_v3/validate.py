from pathlib import Path
import pandas as pd,numpy as np,hashlib,json
P=Path(__file__).resolve().parent;O=P/'outputs'
assert pd.read_csv(P/'inputs/abr_individual_frequency.csv').shape[0]==638
assert pd.read_csv(P/'inputs/flight_acceleration_species.csv').shape[0]==15
assert pd.read_csv(P/'inputs/moth_capture_trials.csv').shape[0]==348
r=pd.read_csv(O/'forest31_registered_support.csv');assert len(r)==589 and r.forest.nunique()==31 and r.bat_key.nunique()==19 and not r.duplicated(['forest','bat_key']).any()
x=pd.read_csv(O/'stage_3d_columns.csv.gz');k=['forest','bat_key','arm'];groups=x.groupby(k);assert len(groups)==228*4
assert np.allclose(groups.conditional_mass.sum(),1) and np.allclose(groups.climate_layer_score.sum(),groups.climate_score.first())
assert x.height_hi_m.max()<=30 and x.height_lo_m.min()==0 and x.conditional_mass.ge(0).all()
assert x[['D_weighted','C']].ge(0).all().all() and x[['D_weighted','C']].le(1+1e-12).all().all()
s=pd.read_csv(O/'scenario_column_summary.csv.gz');y=s.query("scenario=='no_acoustic'").pivot(index=['forest','bat_key'],columns='arm',values='upper')
assert np.allclose(y.food,y.food_D) and np.allclose(y.food_C,y.food_DC)
assert not pd.read_csv(O/'insect_same_period_plot_scenarios.csv').climate_score.notna().any()
b=pd.read_csv(O/'insect_bdffp_partial_columns.csv');assert not b.matched_bat_period.any() and np.allclose(b.groupby(['bat_key','arm']).conditional_mass.sum(),1)
assert json.load(open(O/'diagnostics.json'))['paired_forests']==17
for line in (P/'PARENT_SHA256SUMS').read_text().splitlines():
 h,f=line.split('  ',1);assert hashlib.sha256((P/f).read_bytes()).hexdigest()==h,f
print('PASS: registered support, common-support 3D normalization, scenario invariants, distinct insect protocols, parent-input hashes')
