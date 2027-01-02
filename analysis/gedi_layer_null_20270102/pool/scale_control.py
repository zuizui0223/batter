"""Complementary fixed-assemblage tests. Run after scales.py."""
import numpy as np,pandas as pd,sys
sys.path.insert(0,'../joint')
import traits as t
def holm(x):
 a=x.to_numpy();i=np.argsort(a);out=np.empty_like(a);out[i]=np.minimum(1,np.maximum.accumulate(a[i]*np.arange(len(a),0,-1)));return out
d=pd.read_csv('opportunities.csv').query('recorded').copy()
for c in ['a','b']:
 d=d.merge(t.raw[t.raw.cluster.isin(d.forest)].drop(columns='forest').rename(columns={'cluster':'forest','bat':c,'upper_share':c+'y'})[['forest','method',c,c+'y']],on=['forest','method',c],validate='m:1')
assert len(d)==589
a=d.ia.values;b=d.ib.values
Y=abs(d.ay-d.by);keys=[d.i,d.guild]
y=(Y-Y.groupby(keys).transform('mean')).values
B=9999;rng=np.random.default_rng(303)
out=[]
for shuffle,groups in [('guild',t.g),('genus',t.ids.str.split('_').str[0].values)]:
 u=np.tile(np.arange(len(t.ids)),(B+1,1))
 used=np.unique(np.r_[a,b])
 for g in sorted(set(groups[used])):
  ix=used[groups[used]==g]
  u[1:,ix]=rng.permuted(u[1:,ix],axis=1)
 for j,key in enumerate(['wing','low','long']):
  z=t.z.iloc[:,j].values
  D=abs(z[u[:,a]]-z[u[:,b]])
  for m in ['all','capture','acoustic']:
   h=d if m=='all' else d[d.method==m]
   w=1/h.groupby('i').a.transform('size')/h.groupby('forest').i.transform('nunique')/h.forest.nunique()
   r=D[:,h.index]@(w.values*y[h.index])
   out.append([shuffle,key,m,r[0],r[1:].mean(),(1+(r[1:]>=r[0]-1e-12).sum())/(1+B)])
o=pd.DataFrame(out,columns='shuffle trait subset observed expected p'.split())
o['holm']=o.groupby(['shuffle','subset']).p.transform(holm)
o.to_csv('scale_control.csv',index=False)
print(o.round(5))
# Simultaneous slopes, conditional on observed assemblages, randomize height slots.
C=np.c_[abs(t.z.values[a]-t.z.values[b]),d.kin]
C=pd.DataFrame(C);C-=C.groupby(keys).transform('mean')
Z=np.zeros((len(d),B+1))
for (i,g),h in d.groupby(['i','guild']):
 v=pd.concat([h.set_index('a').ay,h.set_index('b').by])
 v=v[~v.index.duplicated()]
 U=rng.permuted(np.tile(v.values,(B,1)),axis=1)
 U=np.vstack([v.values,U])
 Z[h.index]=abs(U[:,v.index.get_indexer(h.a)]-U[:,v.index.get_indexer(h.b)]).T
assert np.allclose(Z[:,0],Y)
rows=[]
for m in ['all','capture','acoustic']:
 h=d if m=='all' else d[d.method==m]
 w=np.sqrt(1/h.groupby('i').a.transform('size')/h.groupby('forest').i.transform('nunique')).values
 x=C.values[h.index]*w[:,None]
 R=np.linalg.pinv(x)@(Z[h.index]*w[:,None])*100
 for k,key in enumerate(['wing','low','long','mass','kin']):
  r=R[k];rows.append([m,key,r[0],np.quantile(r[1:],.025),np.quantile(r[1:],.975),(1+(r[1:]>=r[0]-1e-10).sum())/(B+1)])
o=pd.DataFrame(rows,columns='subset trait slope_pp null025 null975 p'.split())
o['holm']=o.groupby('subset').p.transform(holm)
o.to_csv('scale_partial.csv',index=False)
print(o.round(4))
