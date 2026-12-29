import pandas as pd,numpy as np
from pathlib import Path
o=Path('outputs')
m=pd.read_csv(o/'global_extended_matrix.csv.gz')
p=pd.read_csv(o/'profiles.csv.gz')
s=pd.read_csv(o/'species_coverage.csv.gz')
assert len(m)==1476 and m.accepted_key.is_unique
assert not p.duplicated(['dataset','domain','resolution','accepted_key','prey_label']).any()
assert np.allclose(p.groupby(['dataset','domain','resolution','accepted_key']).study_equal_weight_share.sum(),1)
assert set(p.accepted_key)<=set(m.accepted_key)
assert set(p.dataset)=={'batbase','pest','frugivore','neobat'}
assert len(set(s[s.dataset.eq('batbase')].accepted_key))==371
assert m.loc[m.accepted_key.isin(s[s.dataset.eq('batbase')].accepted_key),'complete_climate_diet'].sum()==292
x=pd.read_csv(o/'same_record_resolution.csv')
assert (x.delta>0).all()
a=pd.read_csv(o/'trait_associations.csv'); ok=a.status.eq('ok')
for c in ['trait_given_climate_R2','climate_given_trait_R2']:
 assert a.loc[ok,c].between(0,1).all()
assert a.loc[ok,'residual_df'].ge(5).all()
print('PASS 1476 unique global rows, 371 fine-taxonomy keys, 292 joint, profile normalization, finite matched comparisons and residual-df gates')
