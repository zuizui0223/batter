from model import *
from scipy.linalg import eigh
from scipy.stats import t
z=pd.read_csv('species.csv',index_col=0)
W=pd.read_csv('membership.csv.gz').pivot(index='species',columns='eco',values='share').fillna(0).loc[z.index].values
assert np.allclose(W.sum(1),1)
ix=pd.Index(tr['keys']).get_indexer(z.index)
out=[]
for label,w in [('ecoregion',W),('grid',r['mask'].astype(float))]:
 w=w/np.linalg.norm(w,axis=1)[:,None];K=w@w.T
 for j,C in enumerate(tr['C']):
  C=C[np.ix_(ix,ix)]/C[0,0];n=len(z)
  A=np.c_[np.ones(n),pd.get_dummies(z[['family','realm']],dtype=float),z.mass]
  u,s,_=np.linalg.svd(A,full_matrices=False);u=u[:,s>1e-7]
  B=.6*C+.4*np.eye(n)
  l,V=eigh(K,B);l=l.clip(0)
  for x in ['rain','RH']:
   X=z[[x+'_'+k for k in ['bio','eco','local']]+['voice_low']].values
   Y=V.T@np.c_[u,(X-X.mean(0))/X.std(0)]
   h=np.arange(0,.81,.02);v=1+h[:,None]*(l-1)
   R=Y.T@(Y[None,:,:]/v[:,:,None])
   inv=np.linalg.inv(R[:,:-1,:-1]);g=R[:,:-1,-1]
   beta=(inv@g[:,:,None])[:,:,0];rss=R[:,-1,-1]-(g*beta).sum(1)
   k=Y.shape[1]-1
   score=(n-k)*np.log(rss/(n-k))+np.log(v).sum(1)-np.linalg.slogdet(inv)[1]
   a=score.argmin();se=(np.diag(inv[a])*rss[a]/(n-k))**.5
   out.append([label,j,x,h[a],score[0]-score[a],beta[a,-2],2*t.sf(abs(beta[a,-2]/se[-2]),n-k),beta[a,-1]])
o=pd.DataFrame(out,columns='kernel tree axis shared devGain eco_beta p local_beta'.split())
o.to_csv('overlap.csv',index=False)
print(o.groupby(['kernel','axis']).median())
