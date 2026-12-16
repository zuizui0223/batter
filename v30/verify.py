"""Verify local references independently; reuse a single draw per species and panel."""
from analysis import load,keys,out
import pandas as pd
import numpy as np
import sys
sys.path.insert(0,str(out.parent/'v28'))
from support import b

d=load().query("repeat")
local=pd.read_csv(out/'local_predictions.csv')
for k,x in d.groupby('cutoff'):
    table=x.groupby(keys+['forest']).actual.mean().unstack()
    expected={}
    for p,g in x.groupby('panel'):
        f=g.forest.iloc[0]
        prior=table.drop(columns=f).mean(axis=1)
        records={(r.taxon_hi,r.taxon_lo):r.actual for r in g.itertuples()}
        for pair,y in records.items():
            genus={s.split('_')[0] for s in pair}
            others=[v-prior.at[t] for t,v in records.items()
                    if all(s.split('_')[0] not in genus for s in t)]
            if others:expected[(p,*pair)]=[y,prior.at[pair],np.mean(others),len(others)]
    t=local[local.k==k]
    assert len(expected)==len(t)
    for r in t.itertuples():
        assert np.allclose(expected[(r.panel,r.taxon_hi,r.taxon_lo)],[r.actual,r.prior,r.shift,r.n_ref])
    print('Verified references',k,len(t))
s=pd.read_csv(out/'decomposition.csv')
assert np.allclose(s.base_mse-s.fitted_mse,s.delta_mse)
assert np.allclose(s.base_center-s.fitted_center+s.base_change-s.fitted_change,s.delta_mse)
t=d.query('cutoff==5 and nmin>=10')
obs=b[b.count_total>=10].sort_values(['panel','taxon']).set_index(['panel','taxon'])
def ids(s):
    return np.array([obs.index.get_loc(j) for j in zip(t.panel,t['taxon_'+s])])
i,j=ids('hi'),ids('lo')
u=obs.upper_count.to_numpy(int)
l=obs.lower_count.to_numpy(int)
r=obs.effort_ratio.to_numpy()
w=(1/t.groupby('panel').panel.transform('size')/t.groupby('forest').panel.transform('nunique')/t.forest.nunique()).values
assert np.isclose(w.sum(),1)
truth=pd.read_csv(out/'thinning.csv').query('design=="all" and high and weight=="forest"')
rng=np.random.default_rng(20261216)
summary=[]
for k in [5,10]:
    sims=[]
    for _ in range(100):
        z=rng.hypergeometric(u,l,k,size=(200,len(obs)))
        perc=100*z/(z+(k-z)*r)
        y=abs(perc[:,i]-perc[:,j])
        sims.append(np.column_stack([((y-t[c].values)**2)@w for c in ['mean','linear']]))
    a,v=np.vstack(sims).T
    q=truth[truth.draw==k].iloc[0]
    assert all(abs(dist.mean()-target)<6*dist.std()/np.sqrt(len(dist))
               for dist,target in [(a,q.base_mse),(v,q.fitted_mse)])
    g=1-v/a
    summary.append([k,len(g),q.mse_reduction,1-v.mean()/a.mean(),*np.quantile(g,[.025,.5,.975]),np.mean(g>0)])
m=pd.DataFrame(summary,columns='k draws exact_ratio_of_means simulated_ratio_of_means q025 median q975 positive_fraction'.split())
m.to_csv(out/'draws.csv',index=False)
print(m)
