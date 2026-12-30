from common import *
T=D[D.group=='total']
out=[]
for axis in ['above','beetles','flies','moths']:
 u=T.dropna(subset=[axis])
 for mode in ['base','family','animal']+['omit_'+s for s in u.index]:
  if mode=='animal' and axis=='above':continue
  z=u[u.plant_share==0] if mode=='animal' else u.drop(mode[5:]) if mode.startswith('omit_') else u
  i=pd.Index(tr['keys']).get_indexer(z.index);assert i.min()>=0
  X=np.c_[np.ones(len(z)),z[['mass','FA','ratio']]]
  if mode=='family':X=np.c_[X,pd.get_dummies(z.family,drop_first=True,dtype=float)]
  X=np.c_[X,z[['voice_low','voice_long']]];y=z[axis].values;n=len(z)
  K=C[:,i][:,:,i];lam=np.linspace(0,1,21)[None,:,None,None];V=(1-lam)*np.eye(n)+lam*K[:,None];W=np.linalg.inv(V)
  def rs(A):
   e=y[:,None]-A@np.linalg.solve(A.T@W@A,A.T@W@y[:,None]);return (e.swapaxes(-1,-2)@W@e)[:,:,0,0]
  R=rs(X);j=np.arange(len(C)),np.argmin(n*np.log(R/n)+np.linalg.slogdet(V)[1],axis=1)
  gain=1-R[j]/rs(X[:,:-2])[j];df=n-X.shape[1]
  p=f.sf(gain/(1-gain)*df/2,2,df)
  out.append([axis,mode,n,np.median(gain),np.median(p)])
r=pd.DataFrame(out,columns='axis mode n partial p'.split());ok=r['mode']=='base'
r.loc[ok,'q']=bh(r.loc[ok,'p']);r.to_csv('acoustic.csv',index=False)
print(r[~r['mode'].str.startswith('omit')]);print(r[r['mode'].str.startswith('omit')].groupby('axis').p.max())
