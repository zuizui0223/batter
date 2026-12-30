"""Distinguish FIXED fitted distributions. Not a refit bootstrap."""
from run import *
from scipy.linalg import solve_continuous_lyapunov
def sim(L,p,rng,B):
 a,b,q,r=np.exp(p[:4]);w=q*r*np.tanh(p[6])
 A=np.array([[a,-p[4]*np.sqrt(a*b)],[-p[5]*np.sqrt(a*b),b]])
 S=solve_continuous_lyapunov(A,[[q*q,w],[w,r*r]])
 n=len(L)+1;T=np.r_[np.zeros(n),L[:,2]]
 child=L[:,:2].astype(int).ravel();par=np.repeat(np.arange(n,2*n-1),2)
 t=T[par]-T[child]
 # one off-diagonal drift is zero
 u=np.exp(-a*t);v=np.exp(-b*t)
 h=(u-v)/(a-b) if abs(a-b)>1e-8 else -t*u
 F=np.stack([u,h*A[0,1],h*A[1,0],v],axis=1).reshape(-1,2,2)
 G=np.linalg.cholesky(S-F@S@F.transpose(0,2,1)+1e-13*np.eye(2))
 X=np.empty((2*n-1,2,B));X[-1]=np.linalg.cholesky(S)@rng.normal(size=(2,B))
 X[child]=G@rng.normal(size=(len(child),2,B))
 for i in range(len(child)-1,-1,-1):X[child[i]]+=F[i]@X[par[i]]
 return np.ascontiguousarray(X[:n].transpose(2,0,1))
if __name__=='__main__':
 rng=np.random.default_rng(1229);B=500
 df=pd.read_csv('base.csv');out=[]
 for (tag,j),g in df.groupby(['tag','tree']):
  L,_=inputs(tag,j)
  for (t,x),d in g.groupby(['trait','niche']):
   f=d.set_index('model')
   p,r=f.loc[['NtoT','TtoN'],cols[-7:]].to_numpy(dtype=float).copy(order='C')
   for name,l,h in [('NtoT',p,r),('TtoN',r,p)]:
    n=len(L)+1
    gap=np.array([score(n,L,Y,h,0.)-score(n,L,Y,l,0.) for Y in sim(L,l,rng,B)])
    out.append([tag,j,t,x,name,B,np.mean(gap>0)+.5*np.mean(gap==0),np.mean(gap>2),gap.mean()/2])
 pd.DataFrame(out,columns='tag tree trait niche truth B correct decisive KL_est'.split()).to_csv('distinguish.csv',index=False)
