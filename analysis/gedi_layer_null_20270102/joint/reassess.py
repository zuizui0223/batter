from paired import *
V=collapse(D)
def stats(v,k):
 sig=np.sign(v[k].values)
 co=v.co.values;pre=co-v.delta.values
 return np.array([sig@(np.sign(co.round(7))-np.sign(pre.round(7)))/len(v)/2,sig@(co/abs(co).sum()-pre/abs(pre).sum())/2,sig@v.delta/len(v)])
def test(v,k):
 base=v.co-v.delta
 names=pd.Index(sorted(set(v.a)|set(v.b)))
 ia=names.get_indexer(v.a);ib=names.get_indexer(v.b)
 x=z.loc[names,dict(wing='ratio',low='lower_call',long='long_call')[k]].values
 co=v.co.values;pre=base.values
 R=np.c_[(np.sign(co.round(7))-np.sign(pre.round(7)))/len(v)/2,(co/abs(co).sum()-pre/abs(pre).sum())/2,v.delta/len(v)]
 a=stats(v,k)
 assert np.allclose(a,np.sign(x[ia]-x[ib])@R)
 null=[]
 for group in [names.map(G),names.str.split('_').str[0]]:
  rng=np.random.default_rng(20270102);X=np.tile(x,(9999,1))
  for h in group.unique():
   idx=group==h
   X[:,idx]=rng.permuted(X[:,idx],axis=1)
  T=np.sign(X[:,ia]-X[:,ib])@R
  null.append(np.minimum(1,2*np.minimum(1+(T>=a-1e-10).sum(0),1+(T<=a+1e-10).sum(0))/10000))
 return a,*null
for name,h in [('same',D[D.same]),('fruit',D[D.fruit]),('other',D[~D.same]),('cap',D[D.same&(D.method=='capture')]),('anchor4',D[D.same&(D.n>=4)])]:
 v=collapse(h);h=h[h.pair.isin(v.index)]
 f=set(h.f)|set(h.u);J=[collapse(h[(h.f!=i)&(h.u!=i)]) for i in f]
 for k in ['wing','low','long'] if name=='same' else ['wing']:
  a,p1,p2=test(v,k)
  half=np.std([stats(u,k) for u in J],0)*np.sqrt(len(J)-1)*t.ppf(.975,len(J)-1)
  print(name,k,len(v),np.round(a,4),np.round(half,4),p1,p2)
 if name=='same':
  for d in ['delta','raw']:
   for y in [v.co-v[d],v.co]:
    print(d,'share',np.sum((np.sign(v.wing)*y).clip(lower=0))/abs(y).sum())
  print('raw',stats(v.assign(delta=v.raw),'wing'))
