import pandas as pd,numpy as np
from model import cohort,keys,Cs
tags='capture fruit acoustic sound_core sound capture_phyllo fruit_phyllo fruit_ptero sound_measured joint'.split()
r=[]
for tag in tags:
 z=cohort(tag)[0];print(tag,len(z),z.family.nunique(),z.realm.nunique())
 r.extend((tag,k) for k in z.index)
d=pd.DataFrame(r,columns=['panel','species']);d.to_csv('members.csv',index=False)
m=keys.isin(d.species)
np.savez_compressed('trees.npz',C=Cs[:,m][:,:,m],keys=keys[m].to_numpy(str))
