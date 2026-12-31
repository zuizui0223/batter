from split import *
out=[]
def check(v,label,perm=1999):
 h=data(v);h=h[h.stable].copy()
 a,b=ends(h,'stable')
 f,ix=permutations(v,perm)
 vals=f.op.values
 A=f.index.get_indexer(h.forestA);B=f.index.get_indexer(h.forestB)
 pair=pd.factorize(h.pair)[0]
 def calc(o):
  sign=np.sign(o[B]-o[A])
  k=sign*(a+b)>1e-9
  if not k.any():return [np.nan]*3
  ids=pair[k];w=sign[k]/np.bincount(ids)[ids]/len(np.unique(ids))
  l=w@a[k];u=w@b[k]
  return [l/(l+u)-.5,l-u,l+u]
 stat=np.array([calc(vals[j]) for j in ix])
 for i,term in enumerate(['lower_fraction_minus_half','asymmetry','compression']):
  t=stat[:,i]
  out.append([label,term,t[0],np.nanmedian(t[1:]),np.nanquantile(t[1:],.025),np.nanquantile(t[1:],.975),np.mean(abs(t)>=abs(t[0])-1e-10)])
check(panel(),'main',4999)
for m in ['nonEU','fruit','insects','capture','acoustic','bones']:check(panel(mode=m),m)
check(panel(cut=10),'n10');check(panel('ten'),'ten')
check(repeated(c.dropna(subset=['guild']).merge(e.query('label=="main"'),on='forest')),'unfiltered')
q=pd.DataFrame(out,columns='case term observed null_median null_lo null_hi p'.split());q.to_csv('selected.csv',index=False)
print(q[q.term=='asymmetry'].round(4))
