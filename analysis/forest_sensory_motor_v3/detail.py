exec(open('compare.py').read().split("for g in ['core'")[0])
u=panel('core','pooled')
print(pd.crosstab(u.family,u.plant_share))
print(u.groupby('realm').size())
print(u[['ratio','MC','PH','plant_share','upper']].corr().round(2))
print(u.groupby('source').plant_share.agg(['size','mean']))
for m,v in [('phyllo',u[u.family=='Phyllostomidae']),('noH',u[u.source!='H']),('Honly',u[u.source=='H'])]:score(v,m,'pooled','pair',.5)
f=pd.DataFrame(out,columns='group method design lambda n k axis sound wing difference treeMin treeMax jackSE p looMin looMax'.split())
print(f[['group','n','axis','sound','wing','p']].round(3));f.to_csv('subset_tests.csv',index=False)
for g,v in [('core',u),('phyllo',u[u.family=='Phyllostomidae']),('capture',panel('core','capture')),('strict',panel('strict','pooled'))]:
 y=v[['dry','plant_share','upper']];y=(y-y.mean())/y.std()
 t0=pd.Index(tr['keys']).get_indexer(v.index);C=trees[:,t0][:,:,t0];W=np.linalg.inv(.5*C/C[:,0,0][:,None,None]+.5*np.eye(len(v)))
 y['diet_minus_upper']=y.plant_share-y.upper;res=[]
 for design,terms in [('pair',['MC','PH']),('allocation',['ratio','contrast'])]:
  v=v.copy();v['contrast']=v.PH-v.MC
  T=v[['voice_low','voice_long']+terms]
  A=np.c_[np.ones(len(v)),v[[c for c in ['mass','FA','rec'] if v[c].nunique()>1]],pd.get_dummies(v[['source','realm']],drop_first=True,dtype=float),(T-T.mean())/T.std()]
  assert np.linalg.matrix_rank(A)==A.shape[1]
  coef=np.linalg.solve(A.T@W@A,A.T@W@y.values);r=y.values-A@coef
  se=np.sqrt(np.diagonal(np.linalg.inv(A.T@W@A),axis1=1,axis2=2)[:,:,None]*np.sum(r*(W@r),axis=1)[:,None,:]/(len(v)-A.shape[1]))
  for j,k in enumerate(T.columns,-4):
   for i,l in enumerate(y.columns):res.append([design,k,l,np.median(coef[:,j,i]),np.median(2*t.sf(abs(coef[:,j,i]/se[:,j,i]),len(v)-A.shape[1]))])
 a=pd.DataFrame(res,columns=['model','term','axis','b','p']);a.to_csv(g+'_slopes.csv',index=False);print(a[a.term.isin(['MC','PH','contrast','ratio'])].round(4))
