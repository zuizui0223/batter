from extend import *
def detail(a):return run(a,True)
def weights(h):
 w=1/h.groupby(['held','p1','p2']).sa.transform('size')
 return (w/w.groupby(h.held).transform('sum')/h.held.nunique()).values
c=test.copy()
with Pool(5) as pool:
 for name in ['profile','d30','rain','temperature','npp','tree','loss','layers','treeTemp']:
  pred=pd.concat(pool.map(detail,[(name,fs) for fs in folds if len(fs)==2]))
  assert pred.index.is_unique and set(pred.index)==set(c.index)
  c[name]=pred.pred/100
assert np.allclose(c.d30,c.forecast,atol=1e-7)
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
 for name in ['profile','d30','rain','temperature','npp','tree','loss','layers','treeTemp']:
  pred=c[name].values[:,None];w=weights(c)
  dr=w@((pred*change>0)+.5*(pred*change==0))
  gain=100*(w@(abs(change)-abs(change-pred)))
  ans.append([rho,name,dr.mean(),*np.quantile(dr,[.025,.975]),gain.mean(),(gain>0).mean()])
v=pd.DataFrame(ans,columns='rho metric direction lo hi gain p_improve'.split())
print(v);v.to_csv(folder/'uncertainty.csv',index=False)
