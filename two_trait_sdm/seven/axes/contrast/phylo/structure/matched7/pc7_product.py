"""Checks of conditional 3D scores on the horizontal overlap."""
import numpy as np,pandas as pd
a=pd.read_csv('pc7_held.csv').dropna(subset=['H'])
c=pd.read_csv('pc7_cube.csv').dropna(subset=['H'])
x=a.merge(c,on=['f','key'],validate='many_to_one')
H=x.H_x.values
assert np.allclose(x.H_y,H)
W=np.array([[.5,.5,0,0,0,0,0],[0,0,.2,.2,.2,.2,.2]])
def apply(z):
 u=z@W.T
 return u[:,1]/u.sum(1)
assert np.allclose(apply(x[['score'+str(i) for i in range(7)]].values),x.pred)
assert len(x)==36
def tv(v,p):
 return abs(v-p).sum()/2
rows=[]
for (f,p),v in x.groupby(['f','p']):
 def weights(q):
  return (v.H_x.values[:,None]*np.column_stack([1-q,q]))/v.H_x.sum()
 y=weights(v.q.values)
 pred=weights(v.pred.values)
 base=weights(np.full(len(v),.5))
 rows.append([f,p,len(v),tv(y,pred),tv(y,base)])
r=pd.DataFrame(rows,columns='f p n tv equal_tv'.split())
r.to_csv('pc7_product.csv',index=False)
print(r.groupby('f').mean(numeric_only=True).mean())
from seven_pc import data,evaluate,summary
out=[]
for model in ['shared','integrated']:
 out.append(dict(model=model,**summary(*evaluate(data,'split10',model,.01,'weak'))))
pd.DataFrame(out).to_csv('pc7_weak.csv',index=False)
