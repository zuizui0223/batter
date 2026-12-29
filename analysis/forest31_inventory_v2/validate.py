from pathlib import Path
import pandas as pd,numpy as np
p=Path(__file__).parent;I=p/'inputs';O=p/'outputs'
d=pd.read_csv(I/'inventory_taxon_rows.csv.gz');c=pd.read_csv(O/'coverage31.csv');r=pd.read_csv(O/'within_species_results.csv');z=pd.read_csv(O/'within_species_membership.csv.gz');m=pd.read_csv(O/'vertical_profiles.csv')
assert c.forest.nunique()==len(c)==31
exact=d[d.scope.eq('named_forest_historical')]
assert exact.forest.nunique()==7 and exact.weight.sum()==8900
expected={'Carlos_Botelho':540,'Madre_Selva':376,'RioDoce':800,'SaltoMorato':668,'Morro_do_Elefante':925,'Nouragues':2050,'Paracou':3541}
assert exact.groupby('forest').weight.sum().to_dict()==expected
assert d.query("scope=='adjacent_forest'").weight.sum()==1992
assert d.query("forest=='Caparu'").shape[0]==45
assert d.query("forest=='Catuaba'").shape[0]==37
assert np.allclose(m.groupby(['forest','scope','mode']).relative_share.sum(),1)
q=z.query("scope=='primary' and threshold=='absolute_10m' and factor==0.8")
assert (len(q),q.bat_key.nunique(),q.forest.nunique())==(40,12,6)
assert q.groupby('bat_key').forest.nunique().min()>=2
assert set(q.forest)<=set(expected)
assert not q.duplicated(['forest','bat_key']).any()
t=r.query("scope=='primary' and threshold=='absolute_10m' and factor==0.8 and controls=='rh99+upper_pavd_share'").set_index('model')
assert np.allclose(t.loc[['count','presence','regional15'],'beta'],[-1.745323,-3.066150,3.525169],atol=1e-5)
assert (t.rows==40).all()
assert (r.query("scope=='primary' and controls=='rh99+upper_pavd_share' and model=='presence'").beta<0).all()
assert (r.query("scope=='primary' and controls=='rh99+upper_pavd_share' and model=='regional15'").beta>0).all()
print('PASS: published census totals, scope separation, 31-forest denominator, normalized vertical potential, common bat membership and replicated coefficients')
