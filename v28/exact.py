"""Exact within-genus reference distribution. Run python v28/exact.py.

Compress permutations inducing identical assignments within each panel, then
use a common full assignment index to combine all panels before taking tails.
"""
from pathlib import Path
from itertools import permutations
from math import prod
import base64
import io
import sys
import zipfile

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

out=Path(__file__).resolve().parent
root=Path(sys.argv[1]) if len(sys.argv)>1 else out.parent
p=root/'prospective'
z=p/'bat_vertical_db/consolidation/v13/frozen_inputs.zip.b64'
with zipfile.ZipFile(io.BytesIO(base64.b64decode(z.read_bytes()))) as archive:
    a=pd.read_csv(archive.open('pair_decisions_v09.csv'))
w=p/'macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer/wing_convergence'
c=pd.read_csv(w/'castillo2020_table1_means.csv',index_col='species').query("flag=='ok'")
b=a.query("method=='capture' and paired_counts_known==1 and binomial_archive_key==1 and effort_ratio_consistent==1 and effort_ratio>0 and absolute_effort_ratio_conflict==0 and digit_unflagged==1 and count_total>=5")
b=b[b.taxon_key.isin(c.index)&~b.landscape_id.isin(['Pinkaiti','Catuaba','Tolima','PedrasGrandes'])].copy()
b=b[b.groupby('panel_id').taxon_key.transform('size')>=2].copy()
assert (b.upper_count+b.lower_count==b.count_total).all()
assert not b.duplicated(['panel_id','taxon_key']).any()
assert b.groupby('panel_id').landscape_id.nunique().max()==1
assert b.groupby('panel_id').effort_ratio.nunique().max()==1
assert sum(n*(n-1)//2 for n in b.groupby('panel_id').size())==833
taxa=sorted(set(b.taxon_key))
gene=np.array([t.split('_')[0] for t in taxa])
b['idx']=pd.Index(taxa).get_indexer(b.taxon_key)
r=(c.LD3/c.LD5).loc[taxa].to_numpy()
assert len(r)==len(set(r))==40
assert np.min(abs(r[:,None]/r-1.05))>1e-12
choices=[np.array(list(permutations(np.flatnonzero(gene==g))),dtype=np.int16)
         for g in sorted(set(gene))]
N=prod(map(len,choices))
assert N==1492992
# Integer j in [0,N) encodes all genus-specific assignments in mixed radix.
# The same j recurs in every panel and forest. j=0 retains the original order.
all_j=np.arange(N,dtype=np.int32)


def compress(ids):
    parts=[]
    stride=1
    n=1
    inv=np.zeros(N,dtype=np.int32)
    for m in choices:
        keep=np.isin(m[0],ids)
        if keep.any():
            block,lookup=np.unique(m[:,keep],axis=0,return_inverse=True)
            ntypes=len(block)
            assert np.all(np.bincount(lookup.ravel())==len(m)//ntypes)
            if ntypes>1:
                inv+=n*lookup.ravel()[(all_j//stride)%len(m)]
            columns=np.searchsorted(ids,m[0,keep])
            parts.append((columns,n,block))
            n*=ntypes
        stride*=len(m)
    assert stride==N and np.all(np.bincount(inv)==N//n)
    local=np.empty((n,len(ids)),dtype=np.int16)
    for cols,base,block in parts:
        local[:,cols]=block[(np.arange(n)//base)%len(block)]
    assert np.array_equal(local[inv[0]],ids)
    return r[local],inv


def local_stat(t):
    t=t.sort_values('idx')
    ratios,inv=compress(t.idx.to_numpy())
    m=len(ratios)
    gap=100*t.upper_count.to_numpy()/(t.upper_count+t.lower_count*t.effort_ratio).to_numpy()
    # Marginal probability of success at five captures per species with ties half.
    pr=hypergeom.pmf(np.arange(6),t.count_total.to_numpy()[:,None],t.upper_count.to_numpy()[:,None],5)
    test=(1+np.sign(np.subtract.outer(np.arange(6),np.arange(6))))/2
    prob=pr@test@pr.T
    assert np.allclose(prob+prob.T,1)
    contributions=np.zeros((m,3))
    focals=np.zeros(m,dtype=np.int16)
    sides=np.zeros(m,dtype=np.int16)
    # Hold the species fixed, partition its partners by ratio direction and distance.
    for i,a in enumerate(gap):
        row=ratios[:,i,None]
        val=np.column_stack([abs(a-gap),a-gap,prob[i]-.5])
        focal=np.zeros((m,3))
        ns=np.zeros(m,dtype=np.int16)
        for direction in [1,-1]:
            other=(row>ratios) if direction==1 else (row<ratios)
            far=(row>1.05*ratios) if direction==1 else (ratios>1.05*row)
            near=other & ~far
            n1=near.sum(axis=1)
            n2=far.sum(axis=1)
            use=(n1>0)&(n2>0)
            if not np.any(use):
                continue
            # Each partner in the far arm receives +1/n2 and each near partner -1/n1.
            weights=far[use]/n2[use,None]-near[use]/n1[use,None]
            focal[use]+=(weights@val)*[1,direction,direction]
            ns+=use
        contributions+=focal/np.maximum(ns,1)[:,None]
        focals+=ns>0
        sides+=ns
    valid=focals>0
    panel=contributions/np.maximum(focals,1)[:,None]
    return panel[inv],valid[inv],focals[inv],sides[inv],m


def main():
    total=np.zeros((N,3))
    nf=np.zeros(N,dtype=np.int16)
    npan=np.zeros_like(nf)
    nfocus=np.zeros_like(nf)
    nsides=np.zeros_like(nf)
    details=[]
    for name,h in b.groupby('landscape_id'):
        sums=np.zeros_like(total)
        np_here=np.zeros_like(nf)
        for label,t in h.groupby('panel_id'):
            if len(t)<3:
                continue
            panel,valid,focals,sides,m=local_stat(t)
            sums+=panel
            np_here+=valid
            nfocus+=focals
            nsides+=sides
            details.append([name,label,len(t),m,valid.sum(),focals[0],sides[0],*panel[0]])
        total+=sums/np.maximum(1,np_here)[:,None]
        nf+=np_here>0
        npan+=np_here
    assert nf.min()>0 and [nf[0],npan[0],nfocus[0],nsides[0]]==[11,13,98,145]
    stats=total/nf[:,None]
    assert np.isfinite(stats).all()
    results=[]
    for key,x in zip(['absolute','signed','expected'],stats.T):
        tail=(x>=x[0]-1e-10).sum()
        results.append([key,x[0],x.mean(),*np.quantile(x,[.025,.975]),tail,N,tail/N,
                        nf.min(),np.median(nf),nf.max(),npan.min(),npan.max(),nfocus.min(),nfocus.max(),nsides.min(),nsides.max()])
    col=('outcome observed mean q025 q975 upper_count permutations upper_tail '
         'min_forests median_forests max_forests min_panels max_panels min_focals max_focals min_sides max_sides')
    f=pd.DataFrame(results,columns=col.split())
    print(f.to_string(index=False))
    print('Eligible forest counts', np.unique(nf,return_counts=True))
    print('Eligible panel counts', np.unique(npan,return_counts=True))
    f.to_csv(out/'exact.csv',index=False)
    pd.DataFrame(details,columns=('forest panel taxa combinations eligible_assignments observed_focals '
                                 'observed_sides absolute signed expected').split()).to_csv(out/'exact_panels.csv',index=False)

if __name__=='__main__':
    main()
