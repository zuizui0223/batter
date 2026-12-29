import pandas as pd
from pathlib import Path
BASE=Path('../global_functional_niche_atlas_v1') if Path('../global_functional_niche_atlas_v1').exists() else Path('../global_macro')
m=pd.read_csv(BASE/'outputs/global_species_matrix.csv.gz').set_index('accepted_key')
p=pd.read_csv('outputs/species_resource_profiles.csv.gz').query("gate=='primary'").copy()
a=p.pivot(index='bat',columns=['dataset','metric'],values=['mean','breadth','studies','matched_study_species','exact_study_species'])
a.columns=['resource_'+'_'.join(c) for c in a.columns]
b=pd.read_csv('outputs/palm_conditioned_profiles.csv').pivot(index='bat',columns='metric',values=['mean','studies','n_matched'])
b.columns=['palm_conditioned_'+'_'.join(c) for c in b.columns]
# Companion keyed 1476 rows, do not duplicate climate/traits parent matrix. Unknown stays NA.
out=m[['name','family','realm','climate_primary','diet_primary','complete_climate_diet']].join(a,how='left').join(b,how='left')
out.to_csv('outputs/resource_axis_matrix.csv.gz',compression={'method':'gzip','mtime':0})
print('primary union',p.bat.nunique(),'palm conditioned union',len(b),'all distinct',len(set(p.bat)|set(b.index)))
