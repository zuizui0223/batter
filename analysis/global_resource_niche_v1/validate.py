import pandas as pd,numpy as np
from pathlib import Path
O=Path('outputs')
a=pd.read_csv(O/'fricke_zero_audit.csv').iloc[0]
assert a.raw_zero+a.raw_positive==a.raw_bat_rows==18654
assert a.globi_exact_positive+a.globi_exact_zero_only+a.globi_exact_unmatched==a.globi_exact_study_species_links
assert a.globi_exact_zero_only==6183
# corrected source rows have exact positive original occurrence in at least one study/site; direct filter audited in prepare
p=pd.read_csv(O/'species_resource_profiles.csv.gz')
assert not p.duplicated(['dataset','domain','metric','gate','bat']).any()
g=p[p.gate.eq('primary')];assert g.bat.nunique()==79
assert set(g.bat)<=set(pd.read_csv(O/'resource_axis_matrix.csv.gz').accepted_key)
m=pd.read_csv(O/'resource_axis_matrix.csv.gz');assert m.accepted_key.is_unique and len(m)==1476
assert (g.matched_study_species<=g.exact_study_species).all()
assert (g.matched_study_species>=2*g.studies).all()
assert (g.matched_study_species>=.5*g.exact_study_species).all()
r=pd.read_csv(O/'macro_associations.csv.gz');r=r[r.status.eq('ok')]
assert r.trait_given_climate.between(-1e-9,1+1e-9).all() and r.df.ge(5).all()
l=pd.read_csv(O/'legacy_fricke_sensitivity.csv');assert l.drop(columns='panel').iloc[0].equals(l.drop(columns='panel').iloc[1])
z=pd.read_csv(O/'palm_extension_coverage.csv');assert z.bat_species.max()==14
print('PASS original zero gate, exact-resource coverage, 1476-key matrix, 79 primary profiles, model df, earlier coarse comparison unchanged, PalmTraits coverage')
