"""Full-fit grid scenario. Independent of held-forest predictions."""
from seven_pc import *
base=Path('../../../../../')
grid=np.load('cube.npz' if Path('cube.npz').exists() else base.parent/'cube.npz')
P=np.load('pavd.npz' if Path('pavd.npz').exists() else base/'pavd.npz')['P'].astype(float)
horizontal=grid['score'].astype(float).sum(2)
a=data.copy()
a[layers]=F.set_index('f').loc[a.f,['p'+str(i) for i in range(7)]].values
_,_,s=fit(a,a,'split10','integrated',.1,'grid')
v=np.array(s['beta'])
sp=a.drop_duplicates('key').set_index('key').loc[grid['species']].reset_index()
D,A=((np.column_stack([sp.digit,pca(a,sp)[0][:,0]])-s['mu'][:2])/s['sd'][:2]).T
C=np.clip((P[:,-1]-s['base'])/s['spread'],-2.5,2.5)
B=(P-P.mean(1,keepdims=True))/.1
tilt=(v[0]+v[1]*D+v[2]*A)[None,:]+C[:,None]*(v[3]+v[4]*A)
q=softmax(tilt[:,:,None]*(Z-17.5)/15+v[5]*B[:,None,:],axis=2)
assert np.allclose(softmax(design(a,a,s,'integrated')@v,axis=1),fit(a,a,'split10','integrated',.1,'grid')[1])
for i in range(len(sp)):
 b=pd.concat([sp.iloc[[i]]]*2,ignore_index=True)
 b['f']=['a','b'];b[layers]=P[[0,-1]]
 assert np.allclose(q[[0,-1],i,:],softmax(design(a,b,dict(s,c={'a':P[0,-1],'b':P[-1,-1]}),'integrated')@v,axis=1))
score=(q*horizontal[:,:,None]).astype('f4')
assert np.allclose(score.sum(2),horizontal,atol=2e-7,equal_nan=True)
outside=(P[:,-1]<a.d30.min())|(P[:,-1]>a.d30.max())
assert score.shape==(17007,18,7) and np.isfinite(score).sum()==1800211
np.savez_compressed('pc7_atlas.npz',coordinates=grid['coordinates'],species=grid['species'],bounds_m=np.c_[Z-2.5,Z+2.5],score=score,outside_density=outside)
json.dump(dict(beta=v.tolist(),mu=s['mu'].tolist(),sd=s['sd'].tolist(),base=s['base'],spread=s['spread'],limits=[a.d30.min(),a.d30.max()],outside=int(outside.sum()),locations=len(P)),open('pc7_grid.json','w'),indent=2)
print(score.shape,outside.sum(),s['beta'])
