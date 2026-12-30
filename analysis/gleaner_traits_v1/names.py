import pandas as pd,numpy as np
n=pd.read_csv('../trait_niche_evolution_v1/names.csv');t=np.load('../forest_wing_segments_v2/subset.npz')
n=n.set_index('accepted_key').loc[t['keys']].reset_index()
for name in ['Tonatia_saurophila','Pipistrellus_subflavus','Cynomops_planirostris']:
 n.loc[len(n)]=[name.lower().replace('pipistrellus','perimyotis'),name]
n.to_csv('names.csv',index=False)
