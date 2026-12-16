from pathlib import Path
import sqlite3,sys
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import archive,z,raw,rate
cols=['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
t=archive.query('joint_JDF==1 and digit_unflagged==1')[['taxon_key']+cols].drop_duplicates().set_index('taxon_key').sort_index()
assert len(t)==29 and t.index.is_unique
D=cdist(t/t.std(),t/t.std())
db=sqlite3.connect(':memory:')
db.deserialize(z.read('BatVerticalDB_v0.9_design.sqlite'))
x=pd.read_sql("select * from native_observations where view_id='amana_capture_annex'",db)
x['key']=x.taxon_original.str.lower().str.replace(' ','_',regex=False)
panels={}
for p in ['igapo_dry','tf_dry','varzea_dry']:
    m=x[x.panel_id==p].pivot(index='key',columns='layer',values='count')
    assert len(m)==60 and m.notna().all().all()
    panels[p]=pd.DataFrame(dict(n=m.high+m.low,u=m.high,r=.3))
for p in ['flooded2012','nonflooded2012']:
    m=raw[(raw.landscape_id=='Madre_Selva')&(raw.condition==p)].set_index('taxon_key')
    assert len(m)==41 and m.index.is_unique and (m.effort_ratio==1.5).all() and (m.upper_count+m.lower_count==m.count_total).all()
    panels[p]=pd.DataFrame(dict(n=m.count_total,u=m.upper_count,r=m.effort_ratio))
for p,m in panels.items():
    m['y']=rate(m.u,m.n,m.r)
def build(p,q,cut):
    a,b=[panels[v].reindex(t.index) for v in (p,q)]
    ids=np.flatnonzero((a.n>=cut)&(b.n>=cut))
    if len(ids)<2:return
    i,j=np.array(list(combinations(ids,2))).T
    g,h=[abs(m.y.values[i]-m.y.values[j]) for m in (a,b)]
    return a,b,i,j,g,h
def setup(forest,cut):
    combos=list(combinations(list(panels)[:3],2)) if forest=='Amana' else [('flooded2012','nonflooded2012')]
    maps={}; rows=[]
    for p,q in combos:
        result=build(p,q,cut)
        if result is None: continue
        a,b,i,j,g,h=result
        delta=h-g
        for l,(u,v) in enumerate(zip(i,j)):
            other=np.arange(len(i))!=l
            dis=~np.isin(i,[u,v])&~np.isin(j,[u,v])
            adj=lambda mask:delta[l]-delta[mask].mean() if mask.any() else np.nan
            ix=maps.setdefault((u,v),len(maps))
            rows.append((ix,p,q,a,b,g[l],h[l],adj(other),adj(dis)))
    return np.array(list(maps)).T,rows

def analyze(forest,cut,limit,P,record):
    indices,rows=setup(forest,cut)
    if not rows:return
    i,j=indices
    d=np.maximum(D[P[:,i,None],P[:,None,:]],D[P[:,j,None],P[:,None,:]])
    d[:,np.arange(len(i)),i]=np.inf
    d[:,np.arange(len(i)),j]=np.inf
    H=d.argsort(axis=2,kind='stable')[:,:,:3]
    assert not ((H==i[None,:,None])|(H==j[None,:,None])).any()
    cnt=np.zeros_like(H)
    scores=np.zeros((*H.shape,2))
    for l,p,q,a,b,g,h,adj,dis in rows:
        keys=H[:,l]
        x,y=a.n.values[keys],b.n.values[keys]
        s=((y>=limit).astype(int)-(x>=limit))*np.isfinite(x+y)
        cnt[:,l]+=abs(s)
        scores[:,l]+=s[:,:,None]*np.array([h-g,adj])
        if record:
            for k,sign in zip(keys[0],s[0]):
                details.append(dict(forest=forest,cut=cut,limit=limit,p=p,q=q,A=t.index[i[l]],B=t.index[j[l]],third=t.index[k],n1=a.n.iloc[k],n2=b.n.iloc[k],first=g,second=h,switch=sign if np.isfinite(a.n.iloc[k]+b.n.iloc[k]) else None,change=sign*(h-g) if sign else None,adjusted=sign*adj if sign else None,disjoint=sign*dis if sign else None))
    n=(cnt>0).sum(axis=(1,2))
    score=(scores/np.maximum(cnt,1)[:,:,:,None]).sum(axis=(1,2))/np.maximum(n,1)[:,None]
    return np.column_stack([n,score])

details=[]; groups={}
rng=np.random.default_rng(320016)
for batch in range(20):
    P=rng.permuted(np.tile(np.arange(len(t)),(5000,1)),axis=1)
    if batch==0:P[0]=np.arange(len(t))
    for forest in ['Madre_Selva','Amana']:
        for cut in [5,10,4]:
            for limit in [1,5]:
                res=analyze(forest,cut,limit,P,batch==0)
                if res is not None: groups.setdefault((forest,cut,limit),[]).append(res)
df=pd.DataFrame(details)
df.to_csv(out/'candidates.csv',index=False,float_format='%.10g')
summary=[]
for (forest,cut,limit),parts in groups.items():
    z0=np.concatenate(parts)
    n=z0[0,0]
    same=z0[:,0]==n
    m=df[(df.forest==forest)&(df.cut==cut)&(df.limit==limit)]
    f=m[m.change.notna()]
    r=dict(forest=forest,cut=cut,limit=limit,eligible_pairs=len(m[['A','B']].drop_duplicates()),switch_pairs=len(f[['A','B']].drop_duplicates()),third_species=f.third.nunique(),triads=int(n))
    if n:
        tri=f.groupby(['A','B','third'])[['change','adjusted','disjoint']].mean()
        assert len(tri)==n and np.allclose(tri.mean().values[:2],z0[0,1:],equal_nan=True)
        r.update(expand=(tri.change>0).sum(),**tri.mean().to_dict(),disjoint_n=tri.disjoint.count(),pair_equal=tri.groupby(level=[0,1]).change.mean().mean(),third_equal=tri.groupby(level=2).change.mean().mean(),matched=int(same.sum()-1))
        for l,name in [(1,'raw'),(2,'adjusted')]:
            if np.isfinite(z0[same,l]).all(): r['upper_'+name]=(z0[same,l]>=z0[0,l]-1e-8).mean()
    summary.append(r)
pd.DataFrame(summary).to_csv(out/'results.csv',index=False,float_format='%.9g')
