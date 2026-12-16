"""Exact within-genus label permutations for the expanded v25 LD3/LD5 rule.

Usage: python genus_exact.py.
One assignment per species, fixed across all forests and panels, including repeated pairs.
Upper-tail probabilities include ties and the observed assignment. No multiplicity adjustment.
"""
from itertools import permutations
from math import prod
import numpy as np
import pandas as pd
from phylo import data,c,out

taxa=sorted(set(data.a)|set(data.b))
gen=np.array([s.split('_')[0] for s in taxa])
ratio=np.array((c.LD3/c.LD5).loc[taxa])
assert len(set(ratio))==len(taxa)
ix={s:i for i,s in enumerate(taxa)}
i,j=data.a.map(ix).values,data.b.map(ix).values
truth=(data.hit.values*2-1)*np.sign(ratio[i]-ratio[j])
groups=[np.flatnonzero(gen==g) for g in np.unique(gen) if np.sum(gen==g)>1]
perms=[np.array(list(permutations(ratio[ids]))) for ids in groups]
n=prod(map(len,perms))
assert n==1492992
low=np.array([min(ratio[gen==g]) for g in gen])
high=np.array([max(ratio[gen==g]) for g in gen])
variable=(low[i]<high[j])&(high[i]>low[j])
pairs,back=np.unique(np.column_stack((i,j)),axis=0,return_inverse=True)
back=back.ravel()
ii,jj=pairs.T
use=np.isin(np.arange(len(ii)),back[variable])
assert sum(use)==105
weights=[]
design=[]
masks={'all':np.ones(len(data),bool),'variable':variable,'congeners':data.congeneric.values,
       'between_variable':~data.congeneric.values&variable}
forests=sorted(data.forest.unique())
for s in forests:
    masks['omit_'+s]=(data.forest!=s).values
for tag,mask in masks.items():
    x=data.loc[mask]
    for k in ['forest','dyad']:
        if tag.startswith('omit_') and k=='dyad':
            continue
        if k=='forest':
            w=1/x.groupby(['forest','panel']).hit.transform('size')/x.groupby('forest').panel.transform('nunique')/x.forest.nunique()
        else:
            w=1/x.groupby(['a','b','forest']).hit.transform('size')/x.groupby(['a','b']).forest.transform('nunique')/len(x[['a','b']].drop_duplicates())
        assert np.isclose(w.sum(),1.)
        weights.append(np.bincount(back[mask],weights=w.values*truth[mask],minlength=len(ii)))
        design.append([tag,k,len(x),len(x[['a','b']].drop_duplicates()),x.forest.nunique(),(w*x.hit).sum()])
weights=np.column_stack(weights)
# Accuracy = 1/2 + 1/2 times the weighted concordance of predicted and observed signs.
offset=.5+.5*np.sign(ratio[ii[~use]]-ratio[jj[~use]])@weights[~use]
weights=.5*weights[use]
results=np.empty((n,len(design)))
step=8192
for k in range(0,n,step):
    index=np.arange(k,min(n,k+step))
    assignment=np.tile(ratio,(len(index),1))
    for ids,choices in zip(groups,perms):
        assignment[:,ids]=choices[index%len(choices)]
        index//=len(choices)
    signs=np.sign(assignment[:,ii[use]]-assignment[:,jj[use]])
    results[k:k+step]=offset+signs@weights
stats=[]
for row,v in zip(design,results.T):
    assert np.isclose(row[-1],v[0])
    upper=np.count_nonzero(v>=v[0]-1e-10)
    stats.append([*row,v.mean(),*np.quantile(v,[.025,.975]),upper,n,upper/n])
r=pd.DataFrame(stats,columns='set weight records dyads forests observed null_mean null_q025 null_q975 upper_count assignments upper_tail'.split())
print(r.round(6).to_string(index=False))
r.to_csv(out/'genus_exact.csv',index=False)
