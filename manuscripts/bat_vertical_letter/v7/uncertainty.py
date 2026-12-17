import numpy as np,pandas as pd
d=pd.read_csv('sound/detail_predictions.csv')
e=pd.read_csv('sound/expanded.csv').query("scheme=='panel' and fruit==True")
keys=set((p,t) for p,r in zip(e.panel,e.pair) for t in r.split('|'))
f=d[[i in keys for i in zip(d.panel,d.taxon)]]
assert len(f)==45
rng=np.random.default_rng(20261217)
cols=['m7_1','m6_1','m3_1','detail','noS','noPF']
out=[]
for label,q in [('Total',d),('Fruit',f)]:
 z=q[cols].sub(q.y,axis=0)
 g=[q.forest,q.panel]
 if label=='Fruit':z-=z.groupby(g).transform('mean')
 a=(z**2).groupby(g).mean().groupby(level=0).mean()
 idx=rng.integers(len(a),size=(50000,len(a)))
 for b,c,trait,diet in [('m3_1','m7_1','Digit ratio','Plant'),('m6_1','m7_1','Frequency','Plant'),('noS','detail','Digit ratio','Ten'),('noPF','detail','Frequency','Ten'),('m7_1','detail','Change diet','Both')]:
  x,y=a[b].to_numpy(),a[c].to_numpy()
  lo,hi=np.percentile(100*(1-y[idx].mean(1)/x[idx].mean(1)),[2.5,97.5])
  out.append([label,diet,trait,x.mean(),y.mean(),100*(1-y.mean()/x.mean()),lo,hi,sum(y<x),len(x)])
t=pd.DataFrame(out,columns='target diet trait baseline full gain lo hi wins n'.split())
t.to_csv('paired.csv',index=False)
print(t.round(2))
