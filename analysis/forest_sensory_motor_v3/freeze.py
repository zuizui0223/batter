import pandas as pd
keys=pd.read_csv('../forest_wing_segments_v2/community.csv').bat.unique()
pd.read_csv('../trait_niche_evolution_v1/panel.csv',index_col=0).reindex(keys)[['mass','voice_low','voice_long','family','rain','plant_share','trees','food_height','realm']].to_csv('niches.csv')
b=pd.read_csv('../digit_function_v1/bones.csv',index_col=0);b[b.index.isin(keys)].to_csv('totals.csv')
