"""Independent reconstruction and refits for the continuous absolute-gap result."""
from pathlib import Path
from itertools import combinations
import sys
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v26'))
from phylo import b

def assemble(k):
    rows=[]
    for panel,g in b[b.count_total>=k].groupby('panel_id'):
        for i,j in combinations(g.itertuples(),2):
            h,l=sorted([i,j],key=lambda u:-u.R)
            def y(u):
                return 100*u.upper_count/(u.upper_count+(u.count_total-u.upper_count)*u.effort_ratio)
            rows.append([h.taxon_key,l.taxon_key,h.landscape_id,panel,
                        abs(np.log(i.R)-np.log(j.R)),abs(y(i)-y(j)),min(i.count_total,j.count_total)])
    x=pd.DataFrame(rows,columns='taxon_hi taxon_lo forest panel distance abs_pp min_n'.split())
    count=x.groupby(['taxon_hi','taxon_lo']).forest.transform('nunique')
    x['visits']=count
    return x

def refit(x):
    a=x.taxon_hi.str.split('_').str[0]
    b=x.taxon_lo.str.split('_').str[0]
    forest,names=pd.factorize(x.forest)
    panel=pd.factorize(x.panel)[0]
    genus=pd.Index(sorted(set(a)|set(b)))
    A,B=genus.get_indexer(a),genus.get_indexer(b)
    fs=forest[np.unique(panel,return_index=True)[1]]
    y=x.abs_pp.values
    X=np.column_stack([np.ones(len(x)),x.distance.values])
    scores=[]
    def get_w(ids):
        npair=np.bincount(panel[ids],minlength=len(fs))
        npanel=np.bincount(fs[npair>0],minlength=len(names))
        w=1/npair[panel[ids]]/npanel[forest[ids]]
        return w/w.sum()
    folds=[]
    for (site,g,h),ids in x.groupby([forest,A,B]).indices.items():
        train=(forest!=site)&(A!=g)&(B!=g)&(A!=h)&(B!=h)
        folds.append((ids,train))
    drops=[('all','none',np.ones(len(x),bool))]
    drops.extend(('forest',name,forest!=idx) for idx,name in enumerate(names))
    drops.extend(('genus',name,(A!=idx)&(B!=idx)) for idx,name in enumerate(genus))
    for unit,drop,keep in drops:
        m=np.full(len(x),np.nan)
        r=np.full(len(x),np.nan)
        for ids,train in folds:
            target=ids[keep[ids]]
            if not len(target):continue
            use=train&keep
            w=get_w(use)
            Z=np.sqrt(w)
            coef=np.linalg.lstsq(Z[:,None]*X[use],Z*y[use],rcond=None)[0]
            m[target]=w@y[use]
            r[target]=np.clip(X[target]@coef,0,100)
        assert np.isfinite(m[keep]).all() and np.isfinite(r[keep]).all()
        if unit=='all':
            assert np.allclose(m,x['mean']) and np.allclose(r,x.linear)
            print(len(x),'max absolute difference',max(abs(r-x.linear)))
        checks=[(unit,keep)]
        if unit=='all':
            checks+=[('repeat_ge3',x.visits.to_numpy()>=3),('repeat_ge2',x.visits.to_numpy()>=2),('twice',x.visits.to_numpy()==2),
                     ('once',x.visits.to_numpy()==1),('nonties',y>1e-10)]
        for label,mask in checks:
            t=x[mask]
            w=get_w(mask)
            e=m[mask]-y[mask]
            a=r[mask]-y[mask]
            scores.append([label,drop,len(t),t.forest.nunique(),len(t[['taxon_hi','taxon_lo']].drop_duplicates()),
                          w@abs(e),w@abs(a),1-(w@a**2)/(w@e**2)])
    return scores

if __name__=='__main__':
    h=pd.read_csv(out/'gap_predictions.csv')
    rows=[]
    pieces=[]
    for k,n in [(5,833),(10,394)]:
        x=assemble(k)
        t=x.merge(h[h.cutoff==k],on=['taxon_hi','taxon_lo','panel','forest'],validate='1:1')
        assert len(x)==len(t)==n and np.allclose(t.abs_pp,t.actual)
        rows.extend([[k,*r] for r in refit(t)])
        # Keep original weights for an additive breakdown by frequency of observation.
        f=(1/t.groupby('panel').forest.transform('size')/
           t.groupby('forest').panel.transform('nunique')/t.forest.nunique())
        loss=(t.abs_pp-t['mean'])**2
        gain=loss-(t.abs_pp-t.linear)**2
        for label,test in [('once',t.visits==1),('twice',t.visits==2),('ge3',t.visits>=3)]:
            u=f[test]
            pieces.append([k,label,int(sum(test)),u.sum(),u@gain[test]/(f@loss),
                           u@gain[test]/(u@loss[test])])
    pc=pd.DataFrame(pieces,columns='cutoff group records weight contribution conditional_gain'.split())
    pc.to_csv(out/'contribution.csv',index=False)
    s=pd.DataFrame(rows,columns='cutoff unit dropped records forests dyads baseline_mae model_mae mse_reduction'.split())
    s.to_csv(out/'refit.csv',index=False)
    print(s[s.dropped=='none'].round(4).to_string(index=False))
    print(s[s.dropped!='none'].groupby(['cutoff','unit']).mse_reduction.agg(['min','max']))
    g=pd.read_csv(out/'gap.csv').query("rule=='linear' and subset=='all' and weight=='forest'")
    assert np.allclose(g.mse_reduction,s[s.unit=='all'].mse_reduction)
    assert np.allclose(g.mse_reduction,pc.groupby('cutoff').contribution.sum())
    exact=pd.read_csv(out/'exact.csv').set_index('outcome')
    q=pd.read_csv(out/'separation.csv').query("min_n==5 and subset=='all'").set_index('outcome')
    assert np.allclose(exact.observed,q.loc[exact.index,'far_minus_near'])
    z=pd.read_csv(out/'exact_sensitivity.csv')
    e=z.merge(pd.read_csv(out/'separation.csv'),on=['min_n','subset','outcome'],validate='1:1')
    assert len(e)==9 and np.allclose(e.observed,e.far_minus_near)
    assert np.array_equal(e.observed_forests,e.forests)
    pred=pd.read_csv(out/'predictions.csv')
    primary=pd.read_csv(out/'primary.csv')
    for row in primary.itertuples():
        a=pred[(pred.model==row.model)&(pred.cohort==row.cohort)&
               (pred.abs_loggap<=np.log(1.05)+1e-12)].dropna(subset=['extra']).copy()
        assert len(a)==row.records
        a['delta']=np.logaddexp(0,-a.obs*a.base)-np.logaddexp(0,-a.obs*a.extra)
        score=a.groupby(['forest','panel']).delta.mean().groupby(level=0).mean()
        assert np.isclose(score.mean(),row.gain_forest)
        assert np.isclose(a.groupby(['forest','a','b']).delta.mean().groupby(level=[1,2]).mean().mean(),row.gain_dyad)
        assert sum((a.base*a.obs<0)&(a.extra*a.obs>0))==row.corrected
        assert sum((a.base*a.obs>0)&(a.extra*a.obs<0))==row.newly_wrong
    print('Reaggregated',len(primary),'primary rows and matched 9 exact sensitivity rows')
