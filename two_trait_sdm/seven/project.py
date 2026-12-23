import json,numpy as np,pandas as pd
from scipy.special import softmax
from test import Z,T,design,center
grid=np.load('../cube.npz')
p=np.load('pavd.npz')['P'].astype(float)
H=grid['score'].astype(float).sum(2)
assert H.shape==(17007,18) and np.isfinite(H).sum()==257173
traits=pd.read_csv('../allocation.csv').set_index('key').loc[grid['species'],T].values
s=json.load(open('parameters.json'))['joint']
out=[]
for x in traits:
 D=design(np.tile(x,(len(p),1)),p,s,'joint')
 out.append(softmax(D@s['beta'],axis=1))
q=np.stack(out,axis=1)
score=(H[:,:,None]*q).astype('f4')
assert np.allclose(score.sum(2),H,atol=2e-7,equal_nan=True)
assert np.allclose(q.sum(2),1)
C=center(p)
extra=(C<s['limits'][0])|(C>s['limits'][1])
print('outside centroid',extra.sum(),np.isfinite(H[extra]).sum(),s['limits'])
np.savez_compressed('forest7.npz',score=score,coordinates=grid['coordinates'],species=grid['species'],bounds_m=np.c_[Z-2.5,Z+2.5],outside_centroid=extra)
height=np.where(np.isfinite(H),q@Z,np.nan)
summary=pd.DataFrame(dict(species=grid['species'],supported=np.isfinite(height).sum(0),mean_m=np.nanmean(height,0),sd_m=np.nanstd(height,0),p05_m=np.nanpercentile(height,5,axis=0),p95_m=np.nanpercentile(height,95,axis=0)))
summary.to_csv('projection.csv',index=False)
print(summary.round(2))
