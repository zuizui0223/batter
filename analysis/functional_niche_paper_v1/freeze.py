import numpy as np,pandas as pd
m=pd.read_csv('../forest_sensory_motor_v3/members.csv',index_col=0)
u=m.query("group=='core' and method in ['pooled','capture'] or group in ['strict','alternate','total'] and method=='pooled'").copy()
v=pd.read_csv('../trait_niche_evolution_v1/panel.csv',index_col=0)
u=u.join(v[['above','beetles','flies','moths']])
u.to_csv('input.csv')
t=np.load('../forest_wing_segments_v2/subset.npz');k=np.isin(t['keys'],u.index)
np.savez_compressed('phylo.npz',keys=t['keys'][k],C=t['C'][:,k][:,:,k])
print(u.groupby(['group','method'])[['trees','above','beetles']].count())
