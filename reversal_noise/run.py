"""Forest contrasts and vertical rank reversals."""
from pathlib import Path
import sys,sqlite3
import numpy as np,pandas as pd
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'v27'))
from common import clean
u=pd.read_csv(p.parent/'v42/coverage.csv',index_col=0).dropna(subset=['v42'])
ratio=u.groupby('canonical').v42.first()
from scipy.special import expit
from scipy.stats import binom,betabinom
from scipy.optimize import brentq,minimize
g=pd.read_csv(p.parent/'reversal48/profiles.csv',index_col=0)
H=g.filter(regex='^pavd_').values
V=(H/H.sum(1)[:,None]).cumsum(1)*5
D=np.abs(V[:,None]-V[None,:]).sum(2)
def setup(cut=5,drop=''):
 d=clean[clean.taxon_key.isin(u.index)&(clean.count_total>=cut)&(clean.landscape_id!=drop)].copy().reset_index(drop=True)
 d['a']=d.taxon_key.map(u.canonical)
 d['i']=d.index
 b=d.merge(d,on=['panel_id','landscape_id'],suffixes=['','2'])
 b=b[b.a<b.a2].rename(columns={'a2':'b','landscape_id':'f'}).sort_values(['a','b','f'])
 b['k']=b.groupby(['a','b','f']).ngroup()
 m=b.drop_duplicates('k')[['a','b','f','k']]
 z=m.merge(m,on=['a','b'],suffixes=['','2'])
 z=z[z.f<z.f2].sort_values(['a','b','f','f2']).copy()
 z['x']=abs(z.a.map(ratio)-z.b.map(ratio))
 t=z[z.f.isin(g.index)&z.f2.isin(g.index)].copy()
 t['distance']=D[g.index.get_indexer(t.f),g.index.get_indexer(t.f2)]
 return d,b,z,t

def simulate(d,rho,B,shift):
 # Exact conditional draw under the effort-only binomial null.
 n=d.count_total.to_numpy(int)
 y=d.upper_count.to_numpy(int)
 off=np.log(d.effort_ratio.values)
 rng=np.random.default_rng(5321)
 out=np.zeros((B,len(n)),int)
 if shift:
  X=pd.get_dummies(d[['a','panel_id']]).values.astype(float)
  def loss(v):
   eta=X@v+off
   return (n@np.logaddexp(0,eta)-y@eta+0.005*v@v,X.T@(n*expit(eta)-y)+.01*v)
  fit=minimize(loss,np.zeros(X.shape[1]),jac=True,method='L-BFGS-B',options={'ftol':1e-13,'maxiter':3000})
  assert fit.success
  off=off+X@fit.x
 for idx in d.groupby('a').indices.values():
  idx=idx[np.argsort(n[idx],kind='stable')]
  total=y[idx].sum()
  if len(idx)==1 or total in (0,n[idx].sum()):
   out[:,idx]=y[idx]
   continue
  f=brentq(lambda a:n[idx]@expit(off[idx]+a)-total,-60,60)
  mu=expit(off[idx]+f)
  probs=[]
  for j,m in zip(idx,mu):
   k=np.arange(n[j]+1)
   probs.append(binom.pmf(k,n[j],m) if rho==0 else betabinom.pmf(k,n[j],m*(1/rho-1),(1-m)*(1/rho-1)))
  tail=[None]*len(idx)
  tail[-1]=probs[-1]
  for a in reversed(range(len(idx)-1)):
   tail[a]=np.convolve(probs[a],tail[a+1])
  left=np.full(B,total)
  for a,j in enumerate(idx[:-1]):
   for s in np.unique(left):
    pos=np.where(left==s)[0]
    start=max(0,s-len(tail[a+1])+1)
    k=np.arange(start,min(s,n[j])+1)
    cdf=np.cumsum(probs[a][k]*tail[a+1][s-k])
    assert cdf[-1]>0
    out[pos,j]=k[np.searchsorted(cdf,rng.random(len(pos))*cdf[-1])]
   left-=out[:,j]
  out[:,idx[-1]]=left
  assert (out[:,idx].sum(1)==total).all()
 assert ((out>=0)&(out<=n)).all()
 return np.vstack([y,out])

def stats(data,counts,check):
 d,b,z,t=data
 n=d.count_total.to_numpy(int)
 i,j=b.i.values,b.i2.values
 S=np.add.reduceat(np.sign(counts[:,i]*n[j]-counts[:,j]*n[i]),np.flatnonzero(~b.k.duplicated()),axis=1)
 results={}
 for q,name in [(z,'all'),(t,'gedi')]:
  prod=S[:,q.k.values]*S[:,q.k2.values]
  ix=np.flatnonzero(~q.duplicated(['a','b']))
  def sums(a):return np.add.reduceat(a,ix,axis=1)
  count=sums((prod!=0).astype(int))
  ok=count>=(1 if name=='all' else 3)
  rev=prod<0
  def avg(v):return sums(v)/np.maximum(count,1)*ok
  x=q.x.values[ix]*10
  Y=avg(rev.astype(float))
  def mean(v):return (v*ok).sum(1)/ok.sum(1)
  results[name+'_pairs']=ok.sum(1)
  results[name+'_rate']=100*mean(Y)
  results[name+'_slope']=100*(mean(Y*x)-mean(Y)*mean(x))/(mean(x*x)-mean(x)**2)
  if name=='all':
   for tag,mask in [('small',x<=.32574086+1e-9),('large',x>=1.5863367)]:
    results[tag]=100*Y[:,mask].sum(1)/ok[:,mask].sum(1)
   results['quartile_diff']=results['small']-results['large']
   continue
  dist=q.distance.values
  X=(x/10-.0268926965)/(.123141658-.0268926965)
  L=avg(dist*(prod!=0))
  var=avg(dist**2*(prod!=0))-L*L
  cov=avg(dist*rev)-L*Y
  beta=(mean(cov*X)*mean(var)-mean(cov)*mean(var*X))/(mean(var*X**2)*mean(var)-mean(var*X)**2)
  results['small_minus_large']=-100*1.94576466*beta
  results['gedi_reversals']=(sums(rev.astype(int))*ok).sum(1)
  results['gedi_rows']=(count*ok).sum(1)
  results['gedi_raw']=100*results['gedi_reversals']/results['gedi_rows']
  if check:
   keep=np.repeat(ok[0],np.diff(np.r_[ix,len(q)]))&(prod[0]!=0)
   ref=pd.read_csv(p.parent/'reversal48/contrasts.csv')
   pd.testing.assert_frame_equal(q[keep].assign(y=rev[0,keep].astype(float))[ref.columns].reset_index(drop=True),ref)
   assert abs(beta[0]*194.576466+7.438232)<1e-5
   assert abs(results['all_slope'][0]+7.04)<.01
 return pd.DataFrame(results)
rows=[]
for label,cut,drop in [('base',5,''),('min10',10,''),('noAmana',5,'Amana')]:
 data=setup(cut,drop)
 for shift,rho in [(False,0),(True,0),(True,.02),(True,.05),(True,.1),(True,.2)]:
  counts=simulate(data[0],rho,4999,shift)
  r=pd.concat([stats(data,c,label=='base' and a==0) for a,c in enumerate(np.array_split(counts,10))],ignore_index=True)
  for key in r:
   obs=r[key][0]
   v=r[key].values[1:]
   rows.append([label,shift,rho,key,obs,v.mean(),*np.quantile(v,[.025,.975]),(1+sum(v>=obs))/len(r),(1+sum(v<=obs))/len(r)])
  print(label,shift,rho,flush=True)
pd.DataFrame(rows,columns=['set','shift','rho','metric','obs','expected','lo','hi','upper','lower']).to_csv(p/'tests.csv',index=False,float_format='%.8g')
r=pd.read_csv(p.parent/'v27/results/repeat_species.csv').query("threshold==5 and (kind=='season' or (forest=='Madre_Selva' and kind=='habitat'))")
out=[]
for forest,v in r.groupby('forest'):
 e=.3 if forest=='Amana' else 1.5
 def prop(y,n):
  a=y*e/(100-y+y*e)
  np.testing.assert_allclose(a*n,np.round(a*n),atol=1e-6)
  return a
 a,b=prop(v.y_p,v.n_p),prop(v.y_q,v.n_q)
 cross=(a+b)/2-a*b
 s=1/v.n_p+1/v.n_q
 num=(a-b)**2-cross*s
 den=cross*(2-s)
 loo=(num.sum()-num)/(den.sum()-den)
 out.append([forest,len(v),num.sum()/den.sum(),loo.min(),loo.max()])
pd.DataFrame(out,columns=['forest','species','rho','omit_min','omit_max']).to_csv(p/'repeat.csv',index=False)
