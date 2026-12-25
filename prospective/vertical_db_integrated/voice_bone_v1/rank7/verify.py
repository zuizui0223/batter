from rank7 import *
from scipy.optimize._numdiff import approx_derivative
held=d.f.isin(['Amana','BDFFP'])
a,b=d[~held],d[held]
x,_=fit(a,b,'joint')
y,_=fit(a,b.assign(n=500,u=10,r=.3,q=.11),'joint')
assert np.array_equal(x.pred,y.pred)
fn,v=fit(a,b,'joint',check=True)
v=v+np.random.default_rng(9).normal(0,.03,v.shape)
diff=np.max(np.abs(approx_derivative(lambda w:fn(w)[0],v)-fn(v)[1]))
print('Gradient discrepancy',diff)
assert diff<.001
c=pd.read_csv('paired.csv').query("method=='capture' and stable").copy()
old=pd.read_csv('h7_pairs.csv').query("stable==1").copy()
old['held']=old.f1+'|'+old.f2
for j in ['1','2']:c['t'+j]=c['p'+j].str.split('|',regex=False).str[2]
for j in ['a','b']:old[j]=old[j].replace({'hsunycteris_thomasi':'lonchophylla_thomasi'})
old[['sa','sb']]=np.sort(old[['a','b']].values,axis=1)
key=['held','sa','sb','t1','t2']
u=c.merge(old.rename(columns={'p1':'t1','p2':'t2'})[key+['delta','estimate','correct_both']],on=key,validate='one_to_one',suffixes=('','_old'))
assert len(u)==205 and np.allclose(u.delta,u.delta_old)
def weights(h):
 w=1/h.groupby(['held','p1','p2']).sa.transform('size')
 return (w/w.groupby(h.held).transform('sum')/h.held.nunique()).values
w=weights(u)
for name,q,r in [('previous',u.estimate,u.correct_both),('joint',u.forecast,u.right)]:
 print(name,w@((q*u.delta>0)+.5*(abs(q)<1e-9)),w@abs(q-u.delta),w@r,w@abs(u.delta))
u[key+['delta','estimate','forecast','correct_both','right']].to_csv('matched.csv',index=False)
# Independent reference, fixing observed stable set, drawing each record once per sample.
t=d[(d.ac==0)&d.f.isin(forests)].reset_index(drop=True)
inds=pd.MultiIndex.from_frame(t[['p','s']])
ix=[inds.get_indexer(pd.MultiIndex.from_frame(c[['p'+j,'s'+l]])) for j in '12' for l in 'ab']
assert np.min(ix)>=0
rng=np.random.default_rng(20261225)
q=(np.arange(3000)+.5)/3000
ans=[]
for rho in [.02,.10]:
 k=1/rho-1
 def draw(y,n,r):
  p=q*r/(q*r+1-q)
  return rng.choice(q,size=3000,p=softmax(betaln(k*p+y,k*(1-p)+n-y)-betaln(k*p,k*(1-p))))
 z=np.stack([draw(h.u,h.n,h.r) for h in t.itertuples()])
 i,j,l,m=ix
 change=np.abs(z[l]-z[m])-np.abs(z[i]-z[j])
 for nm,mask in [('stable',np.ones(len(c),bool)),('complete',c.complete.values)]:
  pred=c.forecast.values[mask,None];w=weights(c[mask]);delta=change[mask]
  dr=w@((pred*delta>0)+.5*(pred*delta==0))
  gain=w@(abs(delta)-abs(delta-pred))
  ans.append([rho,nm,dr.mean(),*np.quantile(dr,[.025,.975]),gain.mean(),(gain>0).mean()])
v=pd.DataFrame(ans,columns='rho scope direction lo hi mae_gain p_improve'.split())
print(v);v.to_csv('reference.csv',index=False)
