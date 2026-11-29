"""Post hoc paired sensitivity to changing weights on exactly matched observations.

Use identical matched rows and identical bootstrap draw IDs. The benchmark is
the historical equal-block/equal-group weighting, on the same observations
eligible for the strict provider/pair/year estimator in each resample.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
import json

import numpy as np
import pandas as pd

from paired import HERE, construct, get_weights, load_data, mults


def historical_weights(ctx, provider_m, block_m, balanced):
    weights=[]
    for m,gm,bal in zip(ctx["models"],ctx["maps"],balanced):
        b=gm["group_block"]
        pg=ctx['provider'][gm["group_pair"]]
        use=bal[m.group_first]>0
        copies=provider_m[pg]*use
        block_groups=np.bincount(b,weights=copies,minlength=ctx["n_blocks"])
        norm=block_m[block_groups>0].sum()
        g=np.divide(block_m[b]*copies,norm*block_groups[b],where=block_groups[b]>0,out=np.zeros(len(b)))
        w=g[m.group]/m.count[m.group]
        assert np.isclose(w.sum(),1) and np.array_equal(w>0,bal>0)
        weights.append(w)
    return weights


def metrics(w):
    pts=[m.fit(v)[0] for m,v in zip(CTX['models'],w)]
    return np.sqrt(np.mean((pts[1]-pts[0])**2)), np.corrcoef(*pts)[0,1]


def one(task):
    mode,it=task
    pm,bm=mults(CTX,mode,it)
    balanced=get_weights(CTX,pm,bm)
    if balanced is None or any(m.counts(w[m.group_first]>0)[1]!=1 for m,w in zip(CTX['models'],balanced)):
        return [it,np.nan,np.nan]
    return [it,*metrics(historical_weights(CTX,pm,bm,balanced))]


def main(workers):
    global CTX
    a,b,roster,_=load_data()
    CTX=construct(a,b,roster,True)
    p=np.ones(CTX['n_providers'],dtype=int);bm=np.ones(CTX['n_blocks'],dtype=int)
    balanced=get_weights(CTX,p,bm)
    base=historical_weights(CTX,p,bm,balanced)
    for m,w in zip(CTX['models'],base):
        _,m.full,_=m.fit(w)
    out={}
    for mode in ['block','provider']:
        archive=pd.read_csv(HERE/'provider_pair_year'/f'{mode}_difference_draws.csv')
        with ProcessPoolExecutor(max_workers=workers,mp_context=get_context('fork')) as pool:
            fits=pd.DataFrame(pool.map(one,[(mode,it) for it in archive.draw],chunksize=10),columns=['draw','base_rms','base_pearson'])
        assert np.array_equal(fits.base_rms.notna(),archive.connected)
        names=roster.species.tolist()
        fits['matched_rms']=np.sqrt(np.mean(archive[names].to_numpy()**2,axis=1))
        fits['matched_pearson']=archive.pearson
        result={}
        for label in ['rms','pearson']:
            change=fits['matched_'+label]-fits['base_'+label]
            result[label+'_change_percentiles']=change.quantile([.025,.5,.975]).tolist()
        out[mode]=result
    out['note']='Point change and paired conditional percentile bootstrap distributions are descriptive diagnostics of the weighting choice on identical rows. They do not estimate a causal fraction attributable to provider composition.'
    (HERE/'weight_change.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=5)
    main(p.parse_args().workers)
