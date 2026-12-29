from pathlib import Path
import pandas as pd
P=Path(__file__).parent; root=P.parent; I=P/'inputs'
m=pd.read_csv(root/'global_macro/outputs/global_species_matrix.csv.gz')
m=m[m.genus=='Myotis'].copy()
cols=['accepted_key','name','realm','climate_primary','bio1_mean','bio12_mean','bio4_mean','bio15_mean','bio1_width','bio12_width','bio4_width','bio15_width','forearm_mm','mass_g','digit3_mm','digit5_mm','digit_basis','peak_frequency_khz','peak_frequency_khz_basis','dit' if False else 'diet_primary','diet_invertebrate_pct','foraging_group','aspect_ratio','wing_loading_N_m2']
m[cols].to_csv(I/'parent_myotis_species.csv',index=False)
v=pd.read_csv(root/'global_vertical/outputs/vertical_profiles.csv.gz')
v[v.accepted_key.isin(m.accepted_key)].to_csv(I/'parent_myotis_vertical.csv',index=False)
p=pd.read_csv(root/'global_fine/outputs/profiles.csv.gz')
p=p[p.accepted_key.isin(m.accepted_key)&p.dataset.eq('batbase')&p.domain.eq('arthropod')&p.resolution.eq('order')]
p.to_csv(I/'parent_myotis_food.csv',index=False)
r=pd.read_csv(root/'global_resource/outputs/species_resource_profiles.csv.gz')
r[r.bat.isin(m.accepted_key)&r.dataset.eq('batbase')].to_csv(I/'parent_myotis_resource.csv',index=False)
