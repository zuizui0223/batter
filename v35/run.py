from pathlib import Path
import sys
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import raw,clean,archive,rate
cols=list(raw.filter(regex='^det_'))
food=raw[raw.diet_complete==1][['taxon_key']+cols].drop_duplicates().set_index('taxon_key')/100
assert food.index.is_unique and np.allclose(food.sum(axis=1),1)
v=pd.read_csv(out.parent/'v33/macro.csv').query('ref_min>=2').dropna(subset=['gap_oriented']).copy()
assert len(v)==55
v['mid']=np.where(v.typeC=='inside',v.C,v.E)
v['outer']=np.where(v.typeC=='outside',v.C,v.E)
rng=np.random.default_rng(2026121735)
def weights(d):
    d=d.copy()
    d['w']=1.
    for n in [6,4,2]:
        d.w/=d.groupby(['A','B','C','E','forest1','forest2'][:n]).w.transform('sum')
    return d.w.to_numpy()/d.w.sum()
def overlap(d,third):
    return np.minimum.reduce([food.reindex(d[c]).values for c in ['A','B',third]])
for role in ['mid','outer']:
    x=overlap(v,role)
    v[role+'_share']=x.sum(axis=1)
    for k in ['fruit','nect','inv']:
        v[role+'_'+k]=x[:,cols.index('det_'+k)]
v['relative']=v.mid_share-v.outer_share
v['direction']=np.sign(v.share_diff)
v.to_csv(out/'triads.csv',index=False,float_format='%.9g')
def slope(d,k,adjust=False,sim=False):
    w=weights(d)
    X=np.ones((len(d),1))
    if adjust:
        X=np.column_stack([X,pd.get_dummies(d.p+'||'+d.q,dtype=float).values*d.direction.values[:,None]])
    z=np.sqrt(w)[:,None]*X
    Q=(np.eye(len(w))-z@np.linalg.pinv(z))*np.sqrt(w)
    y=Q@d.gap_oriented.values
    def calc(a):
        a=Q@a
        den=(a*a).sum(axis=0)
        return np.divide(.1*(y@a),den,out=np.full(np.shape(den),np.nan),where=den>1e-11)
    b=float(calc(d[k].values))
    res=dict(metric=k,adjust=adjust,rows=len(d),pairs=d.groupby(['A','B']).ngroups,positive_pairs=d[d[k]>1e-9].groupby(['A','B']).ngroups,
        low=d[k].min(),high=d[k].max(),slope=b)
    if sim and np.isfinite(b):
        taxa=sorted((set(d.A)|set(d.B)|set(d.mid)|set(d.outer))&set(food.index))
        F=food.loc[taxa].values
        ids={c:pd.Index(taxa).get_indexer(d[c]) for c in ['A','B','mid','outer']}
        sims=[]
        for rep in range(50):
            p=rng.permuted(np.tile(np.arange(len(taxa)),(1000,1)),axis=1)
            def shared(c):
                a=np.minimum.reduce([F[p[:,ids[j]]] for j in ['A','B',c]])
                if k in ('mid_share','relative','outer_share'):return a.sum(axis=2)
                return a[:,:,cols.index('det_'+k.split('_')[1])]
            x=shared('outer') if k=='outer_share' else shared('mid')
            if k=='relative': x-=shared('outer')
            sims.extend(calc(x.T))
        g=np.array(sims)
        g=g[np.isfinite(g)]
        res.update(valid=len(g),lower=(1+(g<=b+1e-9).sum())/(len(g)+1),lo=np.quantile(g,.025),hi=np.quantile(g,.975))
    return res
results=[];drops=[]
for k in ['mid_share','relative','outer_share','mid_fruit','mid_nect','mid_inv']:
    d=v.dropna(subset=[k])
    for adj in [False,True]:
        results.append(slope(d,k,adj,k in ['mid_share','relative']))
    if k in ['mid_share','relative']:
        for name in sorted(set(d.forest1)|set(d.forest2)):
            drops.append(dict(kind='forest',omit=name,**slope(d[(d.forest1!=name)&(d.forest2!=name)],k)))
        for name in sorted(set(d.A)|set(d.B)|set(d.mid)|set(d.outer)):
            drops.append(dict(kind='species',omit=name,**slope(d[~d[['A','B','mid','outer']].eq(name).any(axis=1)],k)))
pd.DataFrame(results).to_csv(out/'slopes.csv',index=False,float_format='%.9g')
pd.DataFrame(drops).to_csv(out/'deletions.csv',index=False,float_format='%.9g')
