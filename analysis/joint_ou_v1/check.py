from run import *
from scipy.linalg import expm,solve_continuous_lyapunov
from scipy.cluster.hierarchy import cophenet
for tag in ['capture','fruit','sound']:
 L,Z=inputs(tag,0);T=squareform(cophenet(L));n=len(T)
 Y=np.column_stack(list(Z.values())[:2])
 for c,d in [(.5,0),(0,.2),(-.7,.8),(.7,.7)]:
  p=np.array([-2.,-2.,-.8,-1.,c,d,.4])
  a,b,q,r=np.exp(p[:4]);w=q*r*np.tanh(p[6])
  A=np.array([[a,-c*np.sqrt(a*b)],[-d*np.sqrt(a*b),b]])
  S=solve_continuous_lyapunov(A,[[q*q,w],[w,r*r]])
  t,i=np.unique(T.ravel(),return_inverse=True);F=np.stack([expm(-A*x) for x in t])
  K=(F@S@F.transpose(0,2,1))[i].reshape(n,n,2,2).transpose(0,2,1,3).reshape(n*2,n*2)
  for eta in [0.,.25]:
   V=K+np.diag(np.diag(K))*eta
   dev=np.linalg.slogdet(V)[1]+Y.ravel()@np.linalg.solve(V,Y.ravel())
   assert abs(dev-score(n,L,Y,p,eta))<1e-6
print('24 dense likelihood checks passed')
