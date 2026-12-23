from fit import *
rng=np.random.default_rng(241226)
rows=[]
for endpoint in ['rank','response']:
 y,X,B,V,info,labels=build(d,endpoint)
 b,G,*_=reml(y,X,B,V)
 for label,L in [('digit',np.array([1,0,0])),('PC1',np.array([0,1,0])),('contrast',np.array([1,-1,0]))]:
  X0=X@null_space(L[None,:])
  beta,_,_,cov=reml(y,X0,B,V)
  noise=np.linalg.cholesky(cov)@rng.standard_normal((len(y),999))
  obs=abs(L@b)/np.sqrt(L@G@L)
  sims=[]
  for yy in (noise+(X0@beta)[:,None]).T:
   est,A,*_=reml(yy,X,B,V)
   sims.append(abs(L@est)/np.sqrt(L@A@L))
  p=(1+sum(np.array(sims)>=obs))/1000
  rows.append([endpoint,label,obs,p])
  print(rows[-1],flush=True)
a=pd.DataFrame(rows,columns=['endpoint','term','abs_t','p'])
order=np.argsort(a.p.values)
a.loc[order,'holm6']=np.minimum(1,np.maximum.accumulate(a.p.values[order]*np.arange(6,0,-1)))
a.to_csv('bootstrap.csv',index=False)

