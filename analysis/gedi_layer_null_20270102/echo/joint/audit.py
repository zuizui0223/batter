from synergy import *
b,C,f,K,J=prep(B)
y=C@b.upper_share.values
assert len(b)==222 and len(np.unique(f))==20
rng=np.random.default_rng(446)
groups=b.groupby('forest').method.apply(lambda m:tuple(sorted(set(m))))
idx=np.tile(np.arange(len(groups)),(5000,1))
for g in sorted(set(groups)):
 j=np.where([v==g for v in groups])[0]
 idx[1:,j]=rng.permuted(idx[1:,j],axis=1)
idx=idx[:,groups.index.get_indexer(f)]
rows=[];omit=[];sens=[];simple=[]
for k in ['density','run5','order5','run10']:
 X=design(b,C,k,'short')
 beta,q=fit(y,X,K,J)
 # Hold covariance fixed at the environment-free REML estimates during shuffles.
 _,q0=fit(y,X[:,:5],K,J)
 Z=X[:,[0,1,2,3,4]]
 z=E.loc[groups.index,k]*(1 if k=='density' else -1)
 z=((z-z.mean())/z.std()).values
 assert np.allclose(Z*z[idx[0],None],X[:,5:])
 w=cho_solve(cho_factor(np.eye(len(y))+q0[0]*K+q0[1]*J),np.eye(len(y)))
 co=[]
 for u in np.array_split(idx,100):
  A=np.concatenate([np.broadcast_to(Z,(len(u),*Z.shape)),Z*z[u,None]],axis=2)
  V=A.transpose(0,2,1)@w
  co.extend(np.linalg.solve(V@A,(V@y)[...,None])[:,-1,0])
 r=np.array(co)
 rows.append([k,r[0],np.quantile(r[1:],.025),np.quantile(r[1:],.975),(1+sum(abs(r[1:])>=abs(r[0])))/len(r)])
 if k!='run5':continue
 for sp in sorted(b.bat.unique()):
  bb,c,ff,kk,jj=prep(B[B.bat!=sp])
  xx=design(bb,c,k,'short')
  omit.append([sp,fit(c@bb.upper_share.values,xx,kk,jj)[0][-1]])
 for mode in ['curved','guild','baseline','repeat']:
  e=b.forest.map(pd.Series(z,index=groups.index)).values
  if mode=='curved':
   U=b[['short','small']].values**2
   G=C@np.c_[U,U*e[:,None]]
  elif mode=='guild':
   U=pd.get_dummies(b.guild,dtype=float).values[:,1:]
   G=C@np.column_stack([U*b.short.values[:,None],U*b.small.values[:,None],U*(b.short*b.small).values[:,None]])
  elif mode=='repeat':
   G=C@pd.get_dummies(b.bat,dtype=float).values
  else:G=np.empty((len(y),0))
  # Use projection for redundant nuisance columns.
  def estimate(i):
   A=np.c_[X[i,:-1],G[i],X[i,-1]]
   V=np.eye(i.sum())+q[0]*K[i][:,i]+q[1]*J[i][:,i]
   L=np.linalg.cholesky(V);A=np.linalg.solve(L,A)
   r=np.linalg.pinv(A)[-1]
   assert np.allclose(r@A,np.eye(A.shape[1])[-1])
   return r@np.linalg.solve(L,y[i])
  v=estimate(np.ones(len(y),bool))
  jack=np.array([estimate(f!=u) for u in np.unique(f)])
  half=t.ppf(.975,19)*np.std(jack)*np.sqrt(19)
  sens.append([mode,v,v-half,v+half])
 for percentile in [.25,.5,.75]:
  a=b.drop_duplicates('bat').small.quantile(percentile)
  m=beta[5]+a*beta[-1]
  jack=[]
  for u in np.unique(f):
   i=f!=u;v=fit(y[i],X[i],K[i][:,i],J[i][:,i])[0]
   jack.append(v[5]+a*v[-1])
  half=t.ppf(.975,19)*np.std(jack)*np.sqrt(19)
  simple.append([percentile,a,m,m-half,m+half])
for path,labels,r in [('shuffle','metric estimate null025 null975 p',rows),('species','omitted estimate',omit),('robust','mode estimate lo hi',sens),('slopes','small_quantile small_z slope lo hi',simple)]:
 o=pd.DataFrame(r,columns=labels.split());o.to_csv(path+'.csv',index=False)
 print(o if len(o)<10 else o.estimate.describe())
