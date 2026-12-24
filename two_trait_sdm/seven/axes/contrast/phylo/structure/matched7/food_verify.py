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
from food_h7 import ctx,fit_local,configs_food
pred=pd.read_csv('food_predictions.csv')
idcols=['f1','p1','f2','p2','a','b']
pred=pred.set_index(idcols).reindex(pd.MultiIndex.from_frame(e[idcols]))
assert np.allclose(pred.delta.values[s],e.delta[s])
rows=[];loo=[]
for km in [10,25,5]:
 u=ctx.dropna(subset=['local'+str(km)+'_2'])
 for typ in ['H','known']:
  t=u.dropna(subset=[typ])
  use=s&e.f1.isin(t.f)&e.f2.isin(t.f)&e.a.isin(t.key)&e.b.isin(t.key)
  z=e[use]
  if len(z)==0:continue
  for m in [-7,0,1,2,3,4,5,10,11,12,13,15,16]:
   q=pred[str(m)].values
   for k in sorted(set(z.f1)|set(z.f2)):
    test=use&(e.f1!=k)&(e.f2!=k)
    if not test.any():continue
    w=weight(e[test]);delta=e.delta.values[test]
    loo.append([km,typ,m,k,(q[test]*delta>0)@w,abs(q[test]-delta)@w])
  rng=np.random.default_rng(1124)
  for rho in [0,.02,.10]:
   st,dlt=reference(rho,1)
   dlt=dlt[:,use];w=weight(z)
   base=pred['-7'].values[use]
   for m in [-7,0,1,2,3,4,5,10,11,12,13,15,16]:
    q=pred[str(m)].values[use]
    direction=((dlt*q>0)+.5*(dlt*q==0))@w
    gain=(abs(dlt-base)-abs(dlt-q))@w
    rows.append([km,typ,rho,m,direction.mean(),*np.percentile(direction,[2.5,97.5]),(abs(dlt-q)@w).mean(),gain.mean(),(gain>0).mean()])
pd.DataFrame(rows,columns='km type rho model direction lo hi mae gain p_gain'.split()).to_csv('food_error.csv',index=False)
pd.DataFrame(loo,columns='km type model omit direction mae'.split()).to_csv('food_loo.csv',index=False)
# Deliberately change the held responses and total effort.
test=data.f.isin(['BDFFP','SaltoMorato'])
a=data[~test];b=data[test]
for m in [2,5]:
 x=fit_local(a,b,configs_food[m],.02,'split10',1200,121)
 y=fit_local(a,b.assign(total=2000,r=22,q=.5),configs_food[m],.02,'split10',1200,121)
 assert np.array_equal(x[0],y[0])
print('No change after perturbing held counts and effort')
