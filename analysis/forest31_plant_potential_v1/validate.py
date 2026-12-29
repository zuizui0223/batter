from pathlib import Path
import json, sqlite3
import numpy as np, pandas as pd
P=Path(__file__).parent;O=P/'outputs';I=P/'inputs'
s=json.loads((O/'summary.json').read_text());assert (s['forests'],s['vertical_rows'],s['bat_species'])==(31,360,141)
assert len(pd.read_csv(O/'coverage31.csv'))==31
native=pd.read_csv(O/'morro_native_layer_summary.csv')
assert native.all_stems.tolist()==[273,394,258];assert native.confirmed_fleshy_stems.tolist()==[157,190,110]
m=pd.read_csv(O/'local_plant_resource_membership.csv.gz');assert m[m.panel.str.startswith('presence_')].weight.eq(1).all()
assert not m[m.fleshy_confirmed].fruit_conflict.fillna(False).any()
a=pd.read_csv(O/'resource_potential_profiles.csv.gz');assert a.upper_share_potential.between(0,1).all();assert a.weighted_completeness.between(0,1.0000001).all()
l=pd.read_csv(O/'layer_potential_bins.csv.gz')
assert np.allclose(l.groupby(['forest','panel','mode']).share.sum(),1)
r=pd.read_csv(O/'within_species_results.csv.gz')
z=r[(r.panel=='presence_union_15km')&(r['mode']=='annual_unweighted')&(r.frac==.8)&(r.threshold=='absolute_10m')&r.controls.eq('rh99+upper_pavd_share')].iloc[0]
assert (z.rows,z.species,z.forests)==(113,21,21) and np.isclose(z.beta,.927458852,atol=1e-6)
ms=pd.read_csv(O/'matched_scale_results.csv')
z=ms[(ms.source=='presence_union')&(ms.min_species==5)&(ms.controls=='rh99+upper_pavd_share')]
assert len(z)==2 and z.rows.eq(80).all() and z.species.eq(17).all() and z.forests.eq(17).all()
assert z.sort_values('radius_km').beta.iloc[0]<0<z.sort_values('radius_km').beta.iloc[1]
assert not a[a['mode'].eq('phenology')].eligible.any()
assert len(pd.read_csv(O/'matched_scale_forest_bootstrap.csv'))==500
with sqlite3.connect(O/'Forest31_plant_potential.sqlite') as c:assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
print('PASS: fixed response frame; native count reconciliation; presence weights; no conflict leakage; normalized layer allocation; matched scale; phenology support gate; 500 forest bootstrap; SQLite integrity.')
