"""Landscape-label diagnostic under a global null of no linkage."""
from acoustic import *
a=filter_d(panel(metrics()),True)
a['pc']=pca(d,a)[0][:,0]
fields=['digit','log_mass']+calls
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
e=fs[['G_d30','D_gap7']]
Z=((e-e.mean())/e.std()).values
U=Z.copy()
U/=U.std(axis=0,ddof=1)
stats=[]
for block in np.array_split(perms,80):
 A=np.stack([(u[:,ix]*v)@Q.T for u in U[block].transpose(2,0,1) for v in traits.T],axis=2)
 out=[]
 for j in [2,3,4,None]:
  X=A[:,:,[0,1,j,5,6,j+5]] if j else A
  Xt=X.transpose(0,2,1)
  G=np.linalg.inv(Xt@X)
  bet=(G@Xt)@Y
  residual=Y-(X@bet[:,:,None])[:,:,0]
  se=np.sqrt(np.diagonal(G,axis1=1,axis2=2)*(residual**2).sum(1)[:,None]/(len(Y)-X.shape[2]))
  out.append(abs(bet/se)[:,2:3 if j else 5])
 stats.append(np.column_stack(out))
s=np.vstack(stats)
rows=[]
for label,m in zip(['single','joint'],np.hsplit(s,2)):
 for i,k in enumerate(calls):rows.append([label,k,m[0,i],(m[:,i]>=m[0,i]).mean(),(m.max(1)>=m[0,i]).mean()])
r=pd.DataFrame(rows,columns='model trait abs_t p max_p'.split())
r.to_csv('acoustic_perm.csv',index=False)
print(r)
