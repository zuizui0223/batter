import numpy as np,pandas as pd
p=np.load('trees.npz');d=pd.read_csv('panel.csv',index_col=0)
# Lossless pruning for offline model fits with the published panels.
s=pd.read_csv('members.csv').species
k=d.index.isin(s)
print(k.sum())
np.savez_compressed('matched.npz',C=p['C'][:,k][:,:,k],keys=p['keys'][k])
