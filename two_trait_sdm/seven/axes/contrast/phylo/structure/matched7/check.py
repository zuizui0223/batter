"""Landscape-label diagnostic under a global null of no linkage."""
from test import *
a=filter_d(data(),True)
a['pc']=pca(d,a)[0][:,0]
fields=['digit','pc','log_mass']
sp=a.drop_duplicates('key')[fields]
traits=((a[fields]-sp.mean())/sp.std()).values
fs=a.drop_duplicates('f').set_index('f')
ix=fs.index.get_indexer(a.f)
n=a.total.values;r=a.r.values
u=np.rint(n*a.q.values*r/(1-a.q.values+a.q.values*r))
y=np.log((u+.5)/(n-u+.5)/r)
w=1/np.sqrt((1/(u+.5)+1/(n-u+.5))*(1+(n-1)*.02))
N=pd.get_dummies(a[['key','panel']],dtype=float).values
Q=null_space((N*w[:,None]).T).T*w
Y=Q@y
rng=np.random.default_rng(241226)
perms=np.vstack([np.arange(len(fs)),rng.permuted(np.tile(np.arange(len(fs)),(9999,1)),axis=1)])
e=fs[['d30','gap7']]
Z=((e-e.mean())/e.std()).values
U=np.column_stack([Z.sum(1),Z[:,0]-Z[:,1]])
U/=U.std(axis=0,ddof=1)
stats=[]
for block in np.array_split(perms,40):
 X=np.stack([(u[:,ix]*v)@Q.T for u in U[block].transpose(2,0,1) for v in traits.T],axis=2)
 Xt=X.transpose(0,2,1)
 G=np.linalg.inv(Xt@X)
 bet=(G@Xt)@Y
 residual=Y-(X@bet[:,:,None])[:,:,0]
 C=G[:,[1,4]][:,:,[1,4]]*(residual**2).sum(1)[:,None,None]/(len(Y)-6)
 b=bet[:,[1,4]]
 stats.extend(np.column_stack([abs(b)/np.sqrt(np.diagonal(C,axis1=1,axis2=2)),np.einsum('ij,ijk,ik->i',b,np.linalg.inv(C),b)]))
s=np.array(stats)
r=pd.DataFrame(dict(term=['shared','difference','omnibus'],statistic=s[0],p=(s>=s[0]).mean(0),max_p=[*((s[:,:2].max(1)[:,None]>=s[0,:2]).mean(0)),np.nan]))
print(r)
r.to_csv('permutation.csv',index=False)
