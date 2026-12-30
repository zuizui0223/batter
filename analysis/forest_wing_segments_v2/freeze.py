import pandas as pd,numpy as np
p='../trait_niche_evolution_v1/'
s=pd.read_csv('community.csv').bat.unique()
z=pd.read_csv(p+'panel.csv',index_col=0)
z=z.loc[z.index.isin(s),['family','mass','voice_low','voice_long','aspect','loading']]
z['FA']=pd.read_csv(p+'inputs/traits.csv.gz',index_col=0).forearm_mm
z.to_csv('traits.csv')
t=np.load(p+'trees.npz');i=np.isin(t['keys'],z.index);np.savez_compressed('subset.npz',keys=t['keys'][i],C=t['C'][:,i][:,:,i])
