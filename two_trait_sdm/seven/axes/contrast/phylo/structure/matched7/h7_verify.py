"""Independent capture-only assessment of held-out forecasts."""
from h7 import *
from h7_score import scorer
from scipy.special import betaln
e=pd.read_csv('h7_pairs.csv')
index=pd.MultiIndex.from_frame(data[['f','p','key']])
def ids(k,j):
 v=index.get_indexer(pd.MultiIndex.from_frame(e[['f'+j,'p'+j,k]]))
 assert min(v)>=0
 return v
loc=[ids(k,j) for j in '12' for k in 'ab']
def gaps(q):
 i,j,k,l=loc
 x=q[:,i]-q[:,j];y=q[:,k]-q[:,l]
 return x*y>0,abs(y)-abs(x)
def weight(v):
 w=1/v.groupby(['f1','f2','p1','p2']).a.transform('size')
 w/=w.groupby([v.f1,v.f2]).transform('sum')
 return (w/w.sum()).values
s=e.stable==1;w=weight(e[s]);allw=weight(e)
n=data.total.values;r=data.r.values
y=np.rint(n*data.q.values*r/(1-data.q.values+data.q.values*r))
assert np.allclose(y/(y+(n-y)*r),data.q)
rng=np.random.default_rng(1124)
def reference(rho,shape):
 q=(np.arange(4000)+.5)/4000
 p=r[:,None]*q/(r[:,None]*q+1-q)
 if rho:
  v=1/rho-1
  ll=betaln(p*v+y[:,None],(1-p)*v+(n-y)[:,None])-betaln(p*v,(1-p)*v)
 else:ll=np.log(p)*y[:,None]+np.log1p(-p)*(n-y)[:,None]
 mass=softmax(ll+(shape-1)*np.log(q*(1-q)),axis=1)
 draws=np.column_stack([rng.choice(q,4000,p=m) for m in mass])
 return gaps(draws)
def stack(fits,obs=False):
 # Each double holdout has new forest effects drawn independently of the test observations.
 q=np.zeros((1200,len(e)))
 st=np.zeros_like(q)
 for k,fold in enumerate(folds[10:],10):
  b=data[data.f.isin(fold)]
  x=fits[str(k)+'sim']
  if obs:
   p=np.clip(x*b.r.values/(1-x+x*b.r.values),1e-9,1-1e-9)
   p=rng.beta(p*49,(1-p)*49)
   u=rng.binomial(b.total.values.astype(int),p)
   x=u/(u+(b.total.values-u)*b.r.values)
  v=((e.f1==fold[0])&(e.f2==fold[1])).values
  i,j,h,l=[data.index[b.index].get_indexer(a[v]) for a in loc]
  assert min(np.r_[i,j,h,l])>=0
  t=x[:,i]-x[:,j];z=x[:,h]-x[:,l]
  st[:,v]=t*z>0
  q[:,v]=abs(z)-abs(t)
 return st,q
preds={'old':pd.read_csv('pc7_dyads.csv').estimate.values,'constant':np.zeros(len(e))}
predres=[];probrows=[]
for i in [0,1,2,7,8]:
 with np.load('tmp_h7_'+str(i)+'.npz') as z:
  # One point prediction for every double-forest comparison.
  point=np.zeros(len(e))
  for k,fold in enumerate(folds[10:],10):
   b=data[data.f.isin(fold)]
   x=z[str(k)+'p']
   v=((e.f1==fold[0])&(e.f2==fold[1])).values
   ij=[b.index.get_indexer(a[v]) for a in loc]
   assert min(np.concatenate(ij))>=0
   ia,ib,ic,id_=ij
   point[v]=abs(x[ic]-x[id_])-abs(x[ia]-x[ib])
  if i==0:assert np.allclose(point,e.estimate)
  preds[configs[i][0]]=point
  st,q=stack(z)
  _,obs=stack(z,True)
  for label,u in [('latent',q),('observed',obs)]:
   median=np.median(u[:,s],axis=0)
   target=e.delta.values[s]
   prob=((u[:,s]>1e-10)+.5*(abs(u[:,s])<=1e-10)).mean(0)
   nz=abs(target)>1e-10
   hit=np.where(abs(prob-.5)<1e-9,.5,(prob-.5)*target>0)
   probrows.append([i,label,abs(median)@w,abs(target-median)@w,hit[nz]@w[nz]/w[nz].sum(),((prob[nz]-(target[nz]>0))**2)@w[nz]/w[nz].sum()])

  lo,hi=np.quantile(obs,[.05,.95],axis=0)
  dlt=e.delta.values
  predres.append([i,st.mean(0)@allw,abs(q).mean(0)@allw,abs(obs).mean(0)@allw,((lo<=dlt)&(dlt<=hi))@allw,(hi-lo)@allw,abs(dlt)@allw])
pd.DataFrame(probrows,columns='config target median_magnitude median_mae direction brier'.split()).to_csv('h7_prob.csv',index=False)
pd.DataFrame(predres,columns='config latent_stability latent_magnitude replicated_magnitude coverage90 width90 observed_magnitude'.split()).to_csv('h7_uncertainty.csv',index=False)
rows=[]
for rho,shape in [(.02,1),(.02,.5),(0,1),(.10,1)]:
 stable,delta=reference(rho,shape)
 for case in ['fixed','latent']:
  if case=='fixed':
   target=delta[:,s];wt=w
  else:
   target=delta
   wt=stable*allw
   wt/=wt.sum(axis=1,keepdims=True)
  def avg(x):return (x*wt).sum(1)
  ref=avg(abs(target))
  for name,q in preds.items():
   f=q[s] if case=='fixed' else q
   err=avg(abs(f-target));hit=avg(np.where(abs(f)<1e-10,.5,f*target>0))
   rows.append([rho,shape,case,name,ref.mean(),avg(np.broadcast_to(abs(f),target.shape)).mean(),err.mean(),hit.mean(),(err<ref).mean(),*np.percentile(ref-err,[2.5,97.5])])
pd.DataFrame(rows,columns='rho prior subset model target_magnitude forecast_magnitude mae direction p_lower_mae gain_lo gain_hi'.split()).to_csv('h7_reference.csv',index=False)
