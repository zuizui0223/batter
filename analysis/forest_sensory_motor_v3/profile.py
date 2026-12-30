exec(open('compare.py').read().split("for g in ['core'")[0])
results=[]
for group,method in [('core','pooled'),('core','capture'),('total','pooled')]:
 u=panel(group,method)
 idx=pd.Index(tr['keys']).get_indexer(u.index)
 y=u[['dry','plant_share','upper']].values
 v=u[['voice_low','voice_long']].values if group=='core' else u[['voice_low']].values
 b=u[['MC','PH']].values if group=='core' else u[['ratio']].values
 x0=np.c_[np.ones(len(u)),u[[s for s in ['mass','FA','rec'] if u[s].nunique()>1]],pd.get_dummies(u[['realm','source']],drop_first=True,dtype=float)]
 X=np.c_[x0,v,b]
 assert np.linalg.matrix_rank(X)==X.shape[1]
 for j,C in enumerate(trees):
  K=C[np.ix_(idx,idx)]/C[0,0];e,V=np.linalg.eigh(K)
  a=np.arange(21)/20;r=1+a[:,None]*(e-1)
  Y=V.T@y
  def rss(M):
   U=V.T@M
   A=U.T@(U[None,:,:]/r[:,:,None])
   B=np.linalg.solve(A,U.T@(Y[None,:,:]/r[:,:,None]))
   return np.sum((Y-U@B)**2/r[:,:,None],axis=1)
  rf=rss(X);r0=rss(x0);va=(rss(np.c_[x0,b])-rf)/r0;vb=(rss(np.c_[x0,v])-rf)/r0
  opt=np.argmin(len(u)*np.log(rf/len(u))+np.log(r).sum(1)[:,None],axis=0)
  for k,name in enumerate(['dry','plant_share','upper']):
   i=opt[k];results.append([group,method,name,j,a[i],va[i,k],vb[i,k],vb[i,k]-va[i,k]])
f=pd.DataFrame(results,columns='group method axis tree lambda sound wing delta'.split())
f.to_csv('profile.csv',index=False);print(f.groupby(['group','method','axis']).median().round(3))
