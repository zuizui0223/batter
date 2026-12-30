"""Integrate residual uncertainty in stochastic BM predictor histories at fitted timing parameters."""
from model import *
from scipy.linalg import eigh
from scipy.optimize import minimize
f=pd.read_csv('main.csv',keep_default_na=False,na_values=[''])
out=[]
for tag in ['capture','fruit','sound_core','sound']:
 z,ys,xs,sub,A,X,Y=data(tag);n,p=A.shape;ids=keys.get_indexer(z.index)
 for j,c in enumerate(Cs):
  C=c[np.ix_(ids,ids)];K,B,L=history(C,X,0)
  Q=X.T@B/(n-1)
  for row in f.query("panel==@tag and model=='OU' and env!='null' and tree==@j").itertuples():
   m=sub[row.env];ii=[xs.index(x) for x in m];y=Y[:,ys.index(row.trait)]
   # Conditional covariance of alpha-weighted BM path integrals.
   a=np.log(2)/row.half;J=K-kern(C,a);H=kern(C,2*a)
   R=K-2*kern(C,a)+H-J@cho_solve((L,True),J)
   V=(1-row.noise)*H/H[0,0]+np.eye(n)*row.noise
   e,P=eigh((R+R.T)/2,V,check_finite=False)
   assert e.min()>-1e-6
   e=e.clip(0)
   W=P.T@np.c_[A,(J@B)[:,ii]];o=P.T@y;G=Q[np.ix_(ii,ii)]
   b=np.linalg.lstsq(W,o,rcond=None)[0]
   ld=2*np.log(cholesky(V).diagonal()).sum()
   v=np.mean((o-W@b)**2)
   assert abs(row.dev-n*np.log(v)-ld)<1e-4
   def fun(z):
    w=z[:-1];s=np.exp(z[-1]);gb=G@w[p:]
    var=s+e*(w[p:]@gb);r=o-W@w;u=r/var;g=1/var-u*u
    grad=-2*W.T@u;grad[p:]+=2*(e@g)*gb
    return np.log(var).sum()+r@u+ld,np.r_[grad,s*g.sum()]
   R0=np.linalg.qr(W,mode='reduced')[1]
   M=solve_triangular(R0,np.eye(len(b)),lower=False)*np.sqrt(v)
   def convert(x):return np.r_[b+M@x[:-1],x[-1]]
   def pre(x):
    w,g=fun(convert(x));return w,np.r_[g[:-1]@M,g[-1]]
   opt=minimize(pre,np.r_[np.zeros(len(b)),np.log(v)],jac=True,method='L-BFGS-B',bounds=[(None,None)]*len(b)+[(-25,8)],options={'maxiter':1800,'ftol':1e-11})
   if not opt.success:
    opt=minimize(pre,opt.x,jac=True,method='L-BFGS-B',bounds=[(None,None)]*len(b)+[(-25,8)],options={'maxiter':3000,'ftol':1e-9,'maxls':60})
   opt.x=convert(opt.x)
   assert opt.success,opt.message
   out.append(dict(panel=tag,tree=j,trait=row.trait,env=row.env,aicc=opt.fun-n+penalty(n,row.k),**dict(zip(m,opt.x[p:-1]))))
 print(tag,len(out),flush=True)
 pd.DataFrame(out).to_csv('integrated.csv',index=False)
