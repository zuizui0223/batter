from pathlib import Path
import sys
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import raw,clean
def read(name):return pd.read_csv(out/(name+'.csv'))
food=raw[raw.diet_complete==1].drop_duplicates('taxon_key').set_index('taxon_key').filter(regex='^det_')/100
v=read('triads')
for r in v.itertuples():
    for role in ['mid','outer']:
        x=food.reindex([r.A,r.B,getattr(r,role)]).to_numpy()
        assert np.isclose(np.min(x,axis=0).sum(),getattr(r,role+'_share'),equal_nan=True)
for r in read('slopes').itertuples():
    d=v.dropna(subset=[r.metric]).copy()
    d['w']=1.
    for k in [['A','B','C','E','forest1','forest2'],['A','B','C','E'],['A','B']]:
        d.w/=d.groupby(k).w.transform('sum')
    Z=np.column_stack([d[r.metric],np.ones(len(d))])
    if r.adjust:Z=np.column_stack([Z,pd.get_dummies(d.p+'::'+d.q,dtype=float).values*d.direction.values[:,None]])
    w=np.sqrt(d.w.values)
    assert np.isclose(np.linalg.lstsq(Z*w[:,None],w*d.gap_oriented,rcond=None)[0][0]/10,r.slope,atol=1e-6)
res=[]
for cut in [5,10]:
    d=read('community_'+str(cut))
    b=clean[clean.taxon_key.isin(food.index)&(clean.count_total>=cut)].copy()
    b['y']=100*b.upper_count/(b.upper_count+b.effort_ratio*b.lower_count)
    for p,f in d.groupby('panel'):
        g=b[b.panel_id==p].set_index('taxon_key')
        diet=food.loc[g.index].to_numpy()
        for r in f.itertuples():
            assert np.isclose(abs(g.y[r.A]-g.y[r.B]),r.gap)
            keep=~g.index.isin([r.A,r.B])
            shared=np.minimum(diet[keep],np.minimum(food.loc[r.A].values,food.loc[r.B].values)).sum(axis=1)
            assert np.isclose(shared.mean(),r.equal_sum) and np.isclose(np.average(shared,weights=g.count_total[keep]),r.count_sum)
    assert np.allclose(d.groupby(['A','B']).w.sum(),1)
    z=pd.get_dummies(d[['pair','panel']].astype(str),dtype=float).values
    w=np.sqrt(d.w.values)
    U,S,V=np.linalg.svd(z*w[:,None],full_matrices=False)
    U=U[:,S>1e-8]
    def resid(x):
        wx=w[:,None]*np.asarray(x).reshape(len(w),-1)
        return wx-U@(U.T@wx)
    y=resid(d.gap).ravel()
    for r in read('community').query("omit=='none' and cut==@cut").itertuples():
        x=resid(d[r.weight+'_'+r.metric]).ravel()
        assert np.isclose(x@y/(x@x)/10,r.slope,atol=1e-6)
    for k in ['sum','fruit','inv','nect']:
        equal=d['equal_'+k]
        shift=d['count_'+k]-equal
        X=resid(np.column_stack([equal,shift]))
        beta=np.linalg.lstsq(X,y,rcond=None)[0]
        res.append(dict(cut=cut,metric=k,equal=beta[0]/10,deviation=beta[1]/10,partial_R2=1-np.sum((y-X@beta)**2)/(y@y)))
pd.DataFrame(res).to_csv(out/'components.csv',index=False,float_format='%.9g')
print('PASS 55 quartet rows, 1292 community records across two thresholds, all main coefficients')
