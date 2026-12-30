exec(open('compare.py').read().split("for g in ['core'")[0])
u=panel('core','pooled')
assert len(u)==48 and u.index.is_unique
assert len(x)==149 and x.source.isin(['H','CT','MX']).sum()==60
assert u[['voice_low','voice_long','MC','PH','plant_share','dry','upper']].notna().all().all()
# Independently recompute fixed-score deletions for diet by direct GLS on each reduced dataset
v=pd.get_dummies(u[['source','realm']],drop_first=True,dtype=float)
M=np.c_[np.ones(len(u)),u[['mass','FA','rec']],v]
ix=pd.Index(tr['keys']).get_indexer(u.index)
C=trees[:,ix][:,:,ix];C=.5*(np.eye(len(ix))+C/C[:,0,0][:,None,None])
D=[]
for j in range(len(u)):
 take=np.arange(len(u))!=j
 L=np.linalg.cholesky(C[:,take][:,:,take])
 y=np.linalg.solve(L,u.plant_share.values[take,None])
 def e(F):
  B=np.linalg.solve(L,F[take])
  return ((y-B@(np.linalg.pinv(B)@y))**2).sum((1,2))
 D.append(np.median((e(np.c_[M,u[['voice_low','voice_long']]])-e(np.c_[M,u[['MC','PH']]]))/e(M)))
a=pd.read_csv('effects.csv').dropna(subset=['q']).set_index('axis').loc['plant_share']
assert np.allclose([min(D),max(D),np.std(D)*np.sqrt(47)],[a.looMin,a.looMax,a.jackSE])
print('Passed',min(D),max(D))
