"""Independent structural and model-membership validation on materialized output."""
from pathlib import Path
import sqlite3,json
import pandas as pd
p=Path(__file__).parent;o=p/'outputs';i=p/'inputs'
s=json.loads((o/'summary.json').read_text())
f=pd.read_csv(o/'forest31_coverage.csv');d=pd.read_csv(o/'forest_species_bridge.csv.gz');g=pd.read_csv(o/'global_functional_species.csv.gz');m=pd.read_csv(o/'model_support.csv');c=pd.read_csv(o/'model_coefficients.csv');mm=pd.read_csv(o/'model_membership.csv.gz')
assert len(f)==f.forest.nunique()==31 and len(d)==360 and d.forest.nunique()==30 and d.bat_key.nunique()==141
assert set(f.forest)-set(d.forest)=={'Tolima'}
assert not d.duplicated(['forest','method','bat_key']).any() and (d.n>=5).all() and d.upper_share.between(0,1).all()
assert len(g)==1476 and g.bat_key.is_unique and set(d.bat_key)<=set(g.bat_key)
assert f.gedi_5km.sum()==27 and f.gedi_2km.sum()==25 and f.gedi_old_5km.sum()==21
assert f.named_diet_rows.gt(0).sum()==4 and f.paired_layer_resource.sum()==1
assert not f.all_local_resource_diet_structure_acoustic_same_period.any()
assert pd.read_csv(i/'gedi_new_receipts.csv').raw_shots.sum()==67546
assert pd.read_csv(i/'gedi_profiles.csv').query("source == 'new GFZ GEDIDB V003' and support == '5km'").shots.sum()==30967
assert not m.model.duplicated().any() and not c.duplicated(['model','term']).any() and set(c.model)<=set(m.model)
assert len(m)==s['attempted_models'] and m.status.eq('fit').sum()==s['fit_models']
for prefix in ['fruit_stature_capture','fruit_width_capture','insect_taxon_PC1_acoustic']:
 a=set(map(tuple,mm.loc[mm.model.eq(prefix+'_broad_climate'),['group','bat_key']].to_numpy()))
 b=set(map(tuple,mm.loc[mm.model.eq(prefix+'_broad_food'),['group','bat_key']].to_numpy()))
 assert a==b and a
r=c.query("model == 'fruit_stature_capture_broad_food' and term == 'food_axis'").iloc[0]
assert .18<r.beta<.20 and r.lo>0
if (o/'Forest31_bridge.sqlite').exists():
 with sqlite3.connect(o/'Forest31_bridge.sqlite') as db:
  assert db.execute('pragma integrity_check').fetchone()[0]=='ok'
  assert db.execute('select count(*) from forest_species_bridge').fetchone()[0]==360
print('Forest31 validation PASS: fixed frame, exact keys, source counts, distinct models, nested support, SQLite.')
