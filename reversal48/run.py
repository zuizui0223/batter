"""Forest contrasts and vertical rank reversals."""
from pathlib import Path
import sys,sqlite3
import numpy as np,pandas as pd
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parent/'v27'))
from common import clean
u=pd.read_csv(p.parent/'v42/coverage.csv',index_col=0).dropna(subset=['v42'])
ratio=u.groupby('canonical').v42.first()
pairs=['a','b']
def reconstruct(cut=5):
 d=clean[clean.taxon_key.isin(u.index)&(clean.count_total>=cut)].copy()
 d['a']=d.taxon_key.map(u.canonical)
 assert not d.duplicated(['panel_id','a']).any()
 m=d[['panel_id','landscape_id','a','upper_count','count_total']]
 b=m.merge(m,on=['panel_id','landscape_id'],suffixes=['','2'])
 b=b[b.a<b.a2].rename(columns={'a2':'b','landscape_id':'f'})
 b['s']=np.sign(b.upper_count*b.count_total2-b.upper_count2*b.count_total)
 b=b.groupby(pairs+['f'],as_index=False).s.mean()
 b=b[b.s!=0]
 z=b.merge(b,on=pairs,suffixes=['','2'])
 z=z[z.f<z.f2].copy()
 z['y']=(z.s*z.s2<0).astype(float)
 z['x']=abs(z.a.map(ratio)-z.b.map(ratio))
 z['w']=1/z.groupby(pairs).y.transform('size')
 return z.reset_index(drop=True)
def summary(z):
 return z.groupby(pairs,as_index=False).agg(x=('x','first'),y=('y','mean'),n=('y','size'))
z=reconstruct()
ref=pd.read_csv(p.parent/'v45/pairs.csv').set_index(pairs)
h=summary(z).set_index(pairs)
np.testing.assert_allclose(h[['x','y','n']],np.c_[ref.delta,1-ref.stable,ref.forest_pairs])
g=pd.read_csv(p/'profiles.csv',index_col=0)
food=pd.read_csv(p/'food.csv',index_col=0).score
from common import z as db
c=sqlite3.connect(':memory:')
c.deserialize(db.read('BatVerticalDB_v0.9_design.sqlite'))
coord=pd.read_sql('select landscape_id,lat,lon from forest_coordinate_candidates',c).groupby('landscape_id').mean()
c.close()
def subset(z):
 return z[z.f.isin(g.index)&z.f2.isin(g.index)].copy()
def run(q,label,metric='profile',B=9999,adjust=False):
 q=q[q.groupby(pairs).y.transform('size')>=3].sort_values(pairs+['f','f2']).copy()
 F=pd.Index(sorted(set(q.f)|set(q.f2)))
 i,j=F.get_indexer(q.f),F.get_indexer(q.f2)
 H=g.loc[F].filter(regex='^pavd_').values
 H=H/H.sum(1)[:,None]
 V={'profile':H.cumsum(1)*5,'height':g.loc[F,['height']].values,
 'density':g.loc[F,['total']].values,'strata':H[:,:2].sum(1,keepdims=True)}[metric]
 D=np.abs(V[:,None]-V[None,:]).sum(2)
 n=q.groupby(pairs).size().values
 w=1/np.repeat(n,n)
 def center(a):
  return a-np.repeat(np.add.reduceat(a,np.r_[0,n.cumsum()[:-1]],axis=-1)/n,n,axis=-1)
 x=q.x.values
 lo,hi=np.quantile(q.drop_duplicates(pairs).x,[.25,.75])
 X=(x-lo)/(hi-lo)
 y=center(q.y.values)*100
 scale=np.diff(np.quantile(D[np.triu_indices(len(F),1)],[.25,.75]))[0]
 rng=np.random.default_rng(482)
 perm=np.vstack([np.arange(len(F)),rng.random((B,len(F))).argsort(1)])
 params=[]
 if adjust:
  lat,lon=np.radians(coord.loc[F].values).T
  a=center(np.log1p(12742*np.arcsin(np.sqrt(np.sin((lat[i]-lat[j])/2)**2+np.cos(lat[i])*np.cos(lat[j])*np.sin((lon[i]-lon[j])/2)**2))))
 if label=='food_proxy':
  gap=abs(q.a.map(food)-q.b.map(food)).values
 for r in np.array_split(perm,B//400+1):
  d=center(D[r[:,i],r[:,j]])/scale
  terms=[d,d*X]
  if adjust:terms.extend([np.broadcast_to(t,d.shape) for t in [a,a*X]])
  if label=='food_proxy':terms=[d*gap,d*gap*X,d,d*X]
  A=np.stack(terms,axis=1)
  C=(A*w)@A.transpose(0,2,1)
  params.append((np.linalg.pinv(C)@((A*w)@y)[...,None])[:,:,0])
 b=np.vstack(params)
 out=dict(test=label,metric=metric,forests=len(F),species=len(set(q.a)|set(q.b)),pairs=len(n),comparisons=len(q),reversed=int(q.y.sum()),variable=int((q.groupby(pairs).y.nunique()>1).sum()),q25=lo,q75=hi,env_iqr=scale,low=b[0,0],high=b[0,0]+b[0,1],interaction=b[0,1],p_two=np.mean(abs(b[:,1])>=abs(b[0,1])) if B else np.nan)
 if label=='main':
  q['distance']=D[i,j]
  q.to_csv(p/'contrasts.csv',index=False,columns=['a','b','f','f2','x','y','distance'])
  assert np.allclose(b[0],np.linalg.lstsq(np.c_[center(D[i,j]),center(D[i,j])*X]*np.sqrt(w[:,None])/scale,y*np.sqrt(w),rcond=None)[0])
 return out
t=subset(z)
k=t[t.a.isin(food.index)&t.b.isin(food.index)]
results=[run(t,'main'),run(t,'geography',adjust=True),run(subset(reconstruct(10)),'min10'),run(t,'centroid','height'),run(t,'total','density'),run(k,'food_subset'),run(k,'food_proxy','strata')]
pd.DataFrame(results).to_csv(p/'tests.csv',index=False,float_format='%.9g')
drops=[run(t[(t.f!=f)&(t.f2!=f)],f,B=0) for f in sorted(set(t.f)|set(t.f2))]
pd.DataFrame(drops).to_csv(p/'omit.csv',index=False,float_format='%.9g')
r=t[(t.f!='Amana')&(t.f2!='Amana')]
ids=r[r.groupby(pairs).y.transform('size')>=3][pairs].drop_duplicates()
both=t.merge(ids,on=pairs)
seq=[run(both,'matched_with'),run(r,'matched_without')]
# Fixed effects for both species pair and landscape pair. Distance main effect absorbed.
q=pd.read_csv(p/'contrasts.csv')
W=np.sqrt(1/q.groupby(pairs).y.transform('size').values)
M=np.column_stack([pd.get_dummies(q.a+'|'+q.b),pd.get_dummies(q.f+'|'+q.f2)])*W[:,None]
U,S,_=np.linalg.svd(M,full_matrices=False)
U=U[:,S>1e-9]
F=pd.Index(sorted(set(q.f)|set(q.f2)))
i,j=F.get_indexer(q.f),F.get_indexer(q.f2)
H=g.loc[F].filter(regex='^pavd_').values
V=(H/H.sum(1)[:,None]).cumsum(1)*5
D=np.abs(V[:,None]-V[None,:]).sum(2)
perm=np.vstack([np.arange(len(F)),np.random.default_rng(482).random((9999,len(F))).argsort(1)])
m=results[0]
A=D[perm[:,i],perm[:,j]]*W*q.x.values/(m['q75']-m['q25'])/m['env_iqr']
A-=(A@U)@U.T
coef=A@(100*q.y.values*W)/(A*A).sum(1)
seq.append(dict(m,test='two_way',low=np.nan,high=np.nan,interaction=coef[0],p_two=np.mean(abs(coef)>=abs(coef[0]))))
pd.DataFrame(seq).to_csv(p/'checks.csv',index=False,float_format='%.9g')
