from run import *
from scipy.linalg import expm,solve_continuous_lyapunov
def system(a,b,d,k,r):
 A=np.array([[a,-(d==1)*k*np.sqrt(a*b)],[-(d==2)*k*np.sqrt(a*b),b]])
 return A,solve_continuous_lyapunov(A,[[1.,r],[r,1.]])
for tag in ['capture','fruit','sound']:
 L,z,Z=inputs(tag,0);n=len(z)
 Y=np.column_stack([Z[k] for k in pairs(tag)[0]])
 t,ix=np.unique(squareform(cophenet(L)),return_inverse=True)
 for a,b in [(.07,.2),(.12,.12)]:
  for d,e in [(1,2),(2,1),(2,2),(0,0)]:
   o=np.zeros(2);val=score(n,L,Y,a,b,10,d,e,-.72,.5,-.3,o)
   A,S=system(a,b,d,-.72,-.3);B,R=system(a,b,e,.5,-.3)
   cov=[]
   for age in t:
    F=expm(-B*min(10,age))@expm(-A*max(0,age-10))
    H=expm(-B*max(0,10-age))
    cov.append(F@(R+H@(S-R)@H.T)@F.T)
   K=np.array(cov)[ix].reshape(n,n,2,2).transpose(0,2,1,3).reshape(2*n,2*n)
   y=(Y/o).ravel()
   dev=np.linalg.slogdet(K)[1]+2*n*np.log(o).sum()+y@np.linalg.solve(K,y)
   assert abs(dev-val)<1e-5,(dev,val)
print('24 likelihood checks passed')
