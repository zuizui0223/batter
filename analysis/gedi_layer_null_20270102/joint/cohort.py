import numpy as np,pandas as pd
from scipy.stats import t
D=pd.read_csv('matches.csv.gz')
b=pd.read_csv('../../paired_vertical_20270101/current.csv').drop_duplicates('bat').set_index('bat').join(pd.read_csv('../inputs/traits.csv').set_index('accepted_key'))
P=D.drop_duplicates('pair').set_index('pair')[['method','a','b','wing','size','kin','food','same','fruit','low','long']].copy()
P['guild']=['+'.join(sorted([b.foraging_group[i],b.foraging_group[j]])) for i,j in zip(P.a,P.b)]
P['capture']=(P.method=='capture').astype(float)
P['mass']=(P.a.map(b.mass)+P.b.map(b.mass))/2
P['dwing']=abs(P.wing)
P['sound']=np.exp(-(P.low**2+P.long**2)/4)
P['joint']=P.sound*P.food
M=pd.read_csv('../inputs/diet_matrix.csv',index_col=0)
P['fine']=[np.minimum(M.loc[i].values,M.loc[j].values).sum() for i,j in zip(P.a,P.b)]
P['finejoint']=P.fine*P.sound
P['minimum']=np.minimum(P.food,P.sound)
A=pd.read_csv('../geo/null_profiles.csv').query("radius==5 and metric=='adj'").set_index('f')
for k in ['amount','excess']:D[k]=D.f.map(A[k])-D.u.map(A[k])
E=['rh99_5km','pgap_5km','middle_5km','resource15','amount','excess']
D[E]=D[E].abs()
def collapse(d,n=0,raw=False):
 names=['co','delta','raw']+E[:n]
 x=d.groupby(['pair','f','side','u'])[names].mean().groupby(level=[0,1,2]).mean()
 r=(x.xs(1,level=2)+x.xs(-1,level=2)).dropna()
 r.co/=2
 key='raw' if raw else 'delta'
 r['sitegap']=abs(r.co)-abs(r.co-r[key])
 v=r.groupby(level=0).mean()
 v=v[r.groupby(level=0).size()>=2].join(P)
 w=np.sign(v.wing)
 for name,y in [('pre',v.co-v[key]),('post',v.co)]:
  v[name]=w*y
  v[name+'rank']=.5+.5*np.sign(v[name].round(7))
 v['rank']=v.postrank-v.prerank
 v['aligned']=v.post-v.pre
 v['gap']=abs(v.post)-abs(v.pre)
 return v
Y=['rank','gap','aligned','sitegap']
v0=collapse(D);assert len(v0)==484 and v0.same.sum()==133
cut=v0[v0.same].joint.quantile([1/3,2/3]).values
def describe(v):
 return [len(v),v.food.mean(),v.sound.mean(),v.prerank.mean(),v.postrank.mean(),v['rank'].mean(),abs(v.pre).mean(),abs(v.post).mean(),v.gap.mean(),v.sitegap.mean(),v.pre.clip(lower=0).sum()/abs(v.pre).sum(),v.post.clip(lower=0).sum()/abs(v.post).sum(),(v['rank']==1).sum(),(v['rank']==-1).sum()]
def group(v):return pd.cut(v.joint,[-1,*cut,2],labels=['low','mid','high'])
v0['band']=group(v0)
v0.to_csv('pairs.csv')
