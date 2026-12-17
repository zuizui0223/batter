from pathlib import Path
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
p=pd.read_csv(out/'pairs.csv')
res=pd.read_csv(out/'results.csv')
d=pd.read_csv(out.parent/'v39/main.csv')
old=pd.read_csv(out.parent/'v38/species.csv').query("method=='capture' and cut==5 and omit=='none' and WL==WL").set_index('species')
assert not p.duplicated(['species','A','B','cut']).any()
assert (p.A<p.B).all()
assert np.allclose(p.query('cut==5').groupby('species').excess.mean(),old.sort_index().excess,atol=1e-7,rtol=0)
assert len(res)==8 and res.perm_two.between(0,1).all()
rows=[]
for v in res[res.model.isin(['main','low2','ten'])].itertuples():
    m=v.metric
    g=p[p.cut.eq(10 if v.model=='ten' else 5)].dropna(subset=[m]).copy()
    if v.model=='low2':g=g[~g.species.isin(['saccopteryx_bilineata','myotis_nigricans'])]
    g=g[g.groupby('species').species.transform('size')>=3].copy()
    assert len(g)==v.pairs and g.species.nunique()==v.species
    g['gap']=g[m]/v.unit_m
    g['interaction']=g.gap*g.x
    for name in ['all']+sorted(set(g.A)|set(g.B)):
        test=(g.A==name)|(g.B==name)
        tr=g[~test];te=g[test].copy()
        assert name not in set(tr.A)|set(tr.B)
        assert set(te.species)<=set(tr.species)
        W=1/np.sqrt(tr.groupby('species').species.transform('size').values)
        X=pd.get_dummies(tr.species,dtype=float)
        T=pd.get_dummies(te.species,dtype=float).reindex(columns=X.columns,fill_value=0)
        for k in ['baseline','gap','interaction']:
            if k!='baseline':
                X[k]=tr[k];T[k]=te[k]
            B,_,rank,_=np.linalg.lstsq(X.values*W[:,None],tr.excess.values*W,rcond=None)
            assert rank==len(B)
            if name=='all':
                if k=='interaction':assert abs(B[-1]-v.interaction)<1e-5
                continue
            te[k+'_err']=abs(te.excess-T.values@B)
        if name!='all':
            mae=te.groupby('species')[['baseline_err','gap_err','interaction_err']].mean().mean()
            rows.append([m,v.model,name,len(te),te.species.nunique(),*mae])
folds=pd.DataFrame(rows,columns='metric model held_out pairs species baseline gap interaction'.split())
folds['gain']=folds.gap-folds.interaction
folds.to_csv(out/'folds.csv',index=False,float_format='%.10g')
print(folds.groupby(['metric','model']).agg({'baseline':'mean','gap':'mean','interaction':'mean','gain':['mean',lambda x:(x>0).sum(),'size']}))
