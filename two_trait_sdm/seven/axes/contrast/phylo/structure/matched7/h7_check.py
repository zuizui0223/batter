"""Held-out leakage and implementation checks."""
from h7 import *
from scipy.optimize import check_grad
rng=np.random.default_rng(2324)
fold=('Amana','BDFFP')
a=data[~data.f.isin(fold)];b=data[data.f.isin(fold)]
alt=b.copy()
alt[['q','total','r']]=[.5,10000,20]
first=train(a,b,'full',.02,'split10',400,52)
second=train(a,alt,'full',.02,'split10',400,52)
for x,y in zip(first[:3],second[:3]):assert np.array_equal(x,y)
for rho in [0,.02,.1]:
 X,B=inputs(a,b,'full');X=X[:len(a)];B=B[:len(a)]
 n=a.total.values;r=a.r.values
 y=np.rint(n*a.q.values*r/(1-a.q.values+a.q.values*r))
 def both(x):
  v,h,g=likelihood(X@x[:-1],x[-1],B,W(a,'split10'),np.log(r),y,n,rho)
  return v,np.r_[X.T@h,g]
 u=rng.normal(size=X.shape[1]+1)*.2
 err=check_grad(lambda x:both(x)[0],lambda x:both(x)[1],u,epsilon=1e-6)
 assert err/np.linalg.norm(both(u)[1])<1e-4
 print('Relative gradient error',rho,err/np.linalg.norm(both(u)[1]))
z=pd.read_csv('h7_cube.csv')
assert np.allclose(z.filter(regex='^share').sum(1),1)
assert np.allclose(z.filter(regex='^score').sum(1,min_count=7),z.H,equal_nan=True)
for k in [0,1,2,7,8]:
 t=pd.read_csv('h7_tests.csv').query("config==@k and subset=='all'").iloc[0]
 assert t.comparisons==284 and t.stable_comparisons==205 and t.edges==45
print('Holdout invariance, score sums, evaluation support OK')
