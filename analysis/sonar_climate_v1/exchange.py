from stats import *
rng=np.random.default_rng(208)
out=[];details=[]
for tag,z in subsets(Z).items():
 for epoch in (['warm','night','2015','2020','2024'] if tag=='all' else ['warm']):
  if not Path(epoch+'.npz').exists():continue
  meta=np.load(epoch+'.npz');freq=meta['f'];ix=Z.index.get_indexer(z.index)
  for block in ['family_realm','genus','mass']:
   label=z.family+'_'+z.realm if block!='genus' else z.index.str.split('_').str[0]
   if block=='mass':label=label+'_'+np.floor(z.mass/.5).astype(str)
   group=[np.flatnonzero(label==q) for q in pd.unique(label) if sum(label==q)>1]
   idx=np.concatenate(group);B=4999
   perm=np.tile(np.arange(len(z)),(B,1))
   for i in group:perm[:,i]=i[np.argsort(rng.random((B,len(i))),axis=1)]
   for j,model in enumerate(['standard','weak','strong','small'] if epoch=='warm' else ['standard'],1):
    G=np.array([np.interp(z.freq,freq,v) for v in meta['grid'][:,j,ix].T])
    actual=G.diagonal();expected=np.full(len(z),np.nan)
    for i in group:expected[i]=G[np.ix_(i,i)].mean(1)
    gain=np.mean((actual-expected)[idx])
    null=(G[idx,perm[:,idx]]-expected[idx]).mean(1)
    out.append([tag,epoch,block,model,len(idx),len(group),actual[idx].mean(),expected[idx].mean(),gain,*np.quantile(null,[.025,.975]),(1+(null>=gain-1e-12).sum())/(B+1),(1+(np.abs(null)>=abs(gain)-1e-12).sum())/(B+1)])
    if tag=='all' and epoch=='warm' and model=='standard':
     for i in idx:details.append([z.index[i],block,actual[i],expected[i],actual[i]-expected[i]])
a=pd.DataFrame(out,columns='panel weather block model n groups observed expected gain null025 null975 p_better p_two'.split())
a.to_csv('exchange.csv',index=False);pd.DataFrame(details,columns='species block observed expected gain'.split()).to_csv('details.csv',index=False)
print(a.query('model=="standard" and weather=="warm"').round(5).to_string(index=False))
