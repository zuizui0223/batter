from synergy import *
from scipy.special import expit
b,C,f,K,J=prep(B);y=C@b.upper_share.values
out=[]
for k in ['run5','density']:
 X=design(b,C,k,'short')
 z=E[k]*(1 if k=='density' else -1)
 e=b.forest.map((z-z.mean())/z.std()).values
 a=b.short.values;w=b.small.values
 for name,score in [('bottleneck',np.minimum(a,w)),('product',expit(a)*expit(w)),('either',np.maximum(a,w))]:
  base=np.c_[X[:,[0,1,2,3,5,6,7,8]],C@score]
  A=np.c_[base,C@(score*e)]
  est=fit(y,A,K,J)[0][-1]
  jack=[]
  for u in np.unique(f):
   i=f!=u
   jack.append(fit(y[i],A[i],K[i][:,i],J[i][:,i])[0][-1])
  s=np.std(jack)*np.sqrt(19)
  out.append([k,name,est,est-t.ppf(.975,19)*s,est+t.ppf(.975,19)*s,2*t.sf(abs(est/s),19)])
o=pd.DataFrame(out,columns='metric proxy estimate lo hi p'.split())
# max and min encode the same contrast with reversed sign, conditional on both main gradients
assert np.allclose(o.query("proxy=='either'").estimate.values,-o.query("proxy=='bottleneck'").estimate.values,atol=1e-4)
o[o.proxy!='either'].to_csv('mechanism.csv',index=False)
print(o)
