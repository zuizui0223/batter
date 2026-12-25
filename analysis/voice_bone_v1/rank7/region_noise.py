from regions import *
a=pd.read_csv('region_pairs.csv.gz').query('stable')
c=a[a.model=='within'].copy()
keys=['held','p1','p2','sa','sb']
for name,h in a.groupby('model'):
 c[name]=h.set_index(keys)['shift'].reindex(pd.MultiIndex.from_frame(c[keys])).values/100
assert not c[models].isna().any().any()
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
 for name in models:
  pred=c[name].values[:,None];w=weight(c)
  dr=w@((pred*change>0)+.5*(pred*change==0))
  gain=100*(w@(abs(change)-abs(change-pred)))
  ans.append([rho,name,dr.mean(),*np.quantile(dr,[.025,.975]),gain.mean(),(gain>0).mean()])
v=pd.DataFrame(ans,columns='rho metric direction lo hi gain p_improve'.split())
v.to_csv('region_noise.csv',index=False)
print(v.round(3))
