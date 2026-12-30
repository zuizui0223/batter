import pandas as pd
p='../trait_niche_evolution_v1/inputs/'
pd.read_csv(p+'capture_records.csv')[['bat','forest','upper']].to_csv('capture.csv',index=False)
pd.read_csv(p+'atlas.csv.gz',index_col=0)[['digit3_mm','digit5_mm','forearm_mm','digit_basis']].dropna(subset=['digit3_mm','digit5_mm']).to_csv('bones.csv')
