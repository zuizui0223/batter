"""Geographically crossed, equal-weight source/year/pair/physical-block comparison."""
import argparse
import itertools
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'fit'))
from paired import attributes, construct, fitted, get_weights, load_data


def groups_in_common(a,b):
    keys=[list(zip(*attributes(d,True))) for d in (a,b)]
    shared=set(keys[0]) & set(keys[1])
    return [np.fromiter((k in shared for k in kk),bool,len(kk)) for kk in keys]


def subset(d, groups):
    """Select already sampled groups without changing their endpoint draws."""
    group_ids=np.flatnonzero(groups)
    z=d['z'][groups[d['gi']]].copy()
    z[:,4]=np.searchsorted(group_ids,z[:,4])
    blocks,gb=np.unique(d['gb'][group_ids],return_inverse=True)
    sel=dict(d)
    for key,val in zip(('sa','sb','ca','cb','gi'),z.T):
        sel[key]=val
    sel.update(z=z, gb=gb, block=gb[z[:,4]], block_keys=[d['block_keys'][i] for i in blocks],
               years=[d['years'][i] for i in group_ids],sources=[d['sources'][i] for i in group_ids],
               ng=len(group_ids),nb=len(blocks))
    return sel


def count_patterns(n):
    for choices in itertools.combinations_with_replacement(range(n),n):
        counts=np.bincount(choices,minlength=n)
        paths=math.factorial(n)//math.prod(math.factorial(i) for i in counts)
        yield counts,paths


def weight_audit(ctx,weights):
    accum=[]
    for m,gm,w in zip(ctx['models'],ctx['maps'],weights):
        acc=pd.DataFrame(dict(stratum=gm['group_pair'][m.group],block=gm['group_block'][m.group],w=w))
        accum.append(acc.groupby(['stratum','block']).w.sum())
    assert accum[0].index.equals(accum[1].index)
    return float((accum[0]-accum[1]).abs().max())


def one(task):
    mode,count,paths=task
    p,b=np.ones(CTX['n_providers']),np.ones(CTX['n_blocks'])
    if mode=='provider':
        p=count
    else:
        b=count
    v=fitted(CTX,p,b)
    return count,paths,None if v is None else (v[1]-v[0],float(np.corrcoef(*v)[0,1]))


def weighted_quantile(x,w,q):
    order=np.argsort(x)
    return float(x[order[np.searchsorted(np.cumsum(w[order]),q)]])


def summarize(results,point,total):
    assert sum(paths for _,paths,_ in results)==total
    complete=[(n,p,x) for n,p,x in results if x is not None]
    v=np.stack([x[0] for _,_,x in complete])
    r=np.array([x[1] for _,_,x in complete])
    paths=np.array([p for _,p,_ in complete])
    w=paths/paths.sum()
    ans=dict(patterns=len(results),supported_patterns=len(v),supported_probability=paths.sum()/total,
             all_possible_ordered_resamples=total,complete_ordered_resamples=int(paths.sum()))
    ans['conditional_pearson_percentiles_025_50_975']=[weighted_quantile(r,w,q) for q in (.025,.5,.975)]
    for k,c in [('point',point),('conditional_mean', w@v)]:
        ns=((v-c)**2).sum(axis=1)
        ans[k]={'q95':weighted_quantile(ns,w,.95), 'tail':float(np.sum(w[ns>=point@point]))}
    return ans


def main(workers):
    global CTX
    a,b,roster,_=load_data()
    keep=groups_in_common(a,b)
    sa,sb=[subset(d,m) for d,m in zip((a,b),keep)]
    CTX=construct(sa,sb,roster,True)
    assert not len(CTX['clusters'][0]) and not len(CTX['clusters'][1])
    ps,bs=[np.ones(CTX[k],dtype=int) for k in ('n_providers','n_blocks')]
    ws=get_weights(CTX,ps,bs)
    assert weight_audit(CTX,ws)<1e-12
    points=[]
    for m,w in zip(CTX['models'],ws):
        sl,m.full,_=m.fit(w);points.append(sl)
    dt=points[1]-points[0]
    species=roster.iloc[CTX['ids']].species.to_list()
    report={'species':species,'omitted_species':sorted(set(roster.species)-set(species)),
        'providers':len(ps),'blocks':len(bs),'shared_provider_year_pair_strata':len(CTX['pairs']),
        'shared_provider_year_pair_block_strata':sa['ng'],'species_pairs':len({k[1:3] for k in CTX['pairs']}),
        'south_comparisons':len(sa['z']),'north_comparisons':len(sb['z']),
        'south_endpoint_cells':int(len(np.unique(np.r_[sa['ca'],sa['cb']]))),
        'north_endpoint_cells':int(len(np.unique(np.r_[sb['ca'],sb['cb']]))),
        'south_north_max_abs_stratum_weight_error': weight_audit(CTX,ws),
        'squared_distance': float(dt@dt),'rms_change':float(np.sqrt(np.mean(dt**2))),
        'slope_pearson':float(np.corrcoef(*points)[0,1])}
    pd.DataFrame({'species':species,'south':points[0],'north':points[1],'delta':dt}).to_csv(HERE/'slopes.csv',index=False)
    with ProcessPoolExecutor(max_workers=workers,mp_context=get_context('fork')) as pool:
        for mode,units in [('provider',len(ps)),('block',len(bs))]:
            jobs=[(mode,counts,paths) for counts,paths in count_patterns(units)]
            results=list(pool.map(one,jobs,chunksize=3))
            report[mode]=summarize(results,dt,units**units)
            drops=[]
            for i in range(units):
                counts=np.ones(units,dtype=int);counts[i]=0
                _,_,value=one((mode,counts,1))
                if value is not None:
                    diff,corr=value
                    drops.append({'index':i+1,'pearson':corr,'rms':float(np.sqrt(np.mean(diff**2)))})
            report[mode]['leave_one_connected']=drops
    (HERE/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=4)
    main(p.parse_args().workers)
