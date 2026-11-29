"""Paired regional fits conditional on common data provider and taxon pair."""
import argparse
import hashlib
import json
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/"north/fit"))
from network import Model
sys.path.insert(0, str(HERE.parent/"input"))
from prepare import load_data

SEED = 2026112906


def attributes(d, match_year):
    _, first = np.unique(d["gi"], return_index=True)
    assert len(first) == len(d["sources"])
    blocks = [tuple(d["block_keys"][int(i)]) for i in d["gb"]]
    keys = [(p, int(s), int(t)) + ((int(y),) if match_year else ())
            for p,s,t,y in zip(d["sources"],d["sa"][first],d["sb"][first],d["years"])]
    return keys,blocks


def components(edges,n):
    array=np.asarray(edges,dtype=int)
    graph=csr_matrix((np.ones(len(array)), (array[:,0],array[:,1])),shape=(n,n))
    return connected_components(graph,directed=False)[1]


def construct(a,b,roster,match_year):
    source=[a,b]
    attrs=[attributes(d,match_year) for d in source]
    common=sorted(set(attrs[0][0]) & set(attrs[1][0]))
    if not common:
        return None
    c=components([key[1:3] for key in common],len(roster))
    largest=max(sorted(set(c)),key=lambda x:int(np.sum(c==x)))
    ids=np.flatnonzero(c==largest).tolist()
    keys=[key for key in common if key[1] in ids]
    pair_idx={key:i for i,key in enumerate(keys)}
    providers={p:i for i,p in enumerate(sorted({k[0] for k in keys}))}
    pair_provider=np.array([providers[k[0]] for k in keys])
    masks=[]; retained_groups=[]; region_blocks=[]
    for d,(ss,bb) in zip(source,attrs):
        selected=np.array([k in pair_idx for k in ss])
        gs=np.flatnonzero(selected)
        masks.append(selected[d["gi"]])
        retained_groups.append(gs)
        region_blocks.append({bb[g] for g in gs})
    union=sorted(set.union(*region_blocks)); bi={v:i for i,v in enumerate(union)}
    endpoints=np.unique(np.r_[a['ca'][masks[0]],a['cb'][masks[0]]])
    sd=a['raw'][endpoints].std(0)
    ar=roster.iloc[ids].AR.to_numpy()
    az=(ar-ar.mean())/ar.std() if ar.std()>0 else np.zeros(len(ar))
    models=[Model(d,ids,mask,az,sd) for d,mask in zip(source,masks)]
    maps=[]
    for d,m,(ss,bb),gs in zip(source,models,attrs,retained_groups):
        group_pair=np.array([pair_idx[ss[g]] for g in gs])
        group_block=np.array([bi[bb[g]] for g in gs])
        pq=np.column_stack((group_pair,group_block))
        unique,pq_index,pq_group_n=np.unique(pq,axis=0,return_inverse=True,return_counts=True)
        maps.append(dict(group_pair=group_pair,group_block=group_block,group_pb=pq_index,
                         pb_number_groups=pq_group_n,pb_block=unique[:,1],pb_pair=unique[:,0]))
        assert len(group_pair)==len(m.count)
    cluster_sets=[sorted(region_blocks[0]-region_blocks[1]),sorted(region_blocks[1]-region_blocks[0]),
                  sorted(region_blocks[0]&region_blocks[1])]
    clusters=[np.array([bi[v] for v in part],dtype=int) for part in cluster_sets]
    return dict(models=models,maps=maps,pairs=keys,provider=pair_provider,ids=ids,
                n_providers=len(providers),n_blocks=len(union),clusters=clusters,sd=sd,
                n_all_strata=len(common),input=source,masks=masks,roster=roster)


def get_weights(ctx,provider_m,block_m):
    denom=[]
    K=len(ctx["pairs"])
    for gm in ctx["maps"]:
        denom.append(np.bincount(gm["pb_pair"],weights=block_m[gm["pb_block"]],minlength=K))
    live=(denom[0]>0)&(denom[1]>0)
    pid=ctx["provider"]
    provider_strata=np.bincount(pid[live],minlength=ctx["n_providers"])
    norm=provider_m[provider_strata>0].sum()
    if norm==0:
        return None
    wk=np.divide(live*provider_m[pid],norm*provider_strata[pid],where=provider_strata[pid]>0,out=np.zeros(K))
    weights=[]
    for model,gm,total in zip(ctx["models"],ctx["maps"],denom):
        gp,gb,pb=gm['group_pair'],gm['group_block'],gm['group_pb']
        gden=total[gp]*gm["pb_number_groups"][pb]
        gw=np.divide(wk[gp]*block_m[gb],gden,where=gden>0,out=np.zeros(len(gp)))
        assert np.allclose(np.bincount(gp,weights=gw,minlength=K),wk,atol=1e-10)
        weights.append(gw[model.group]/model.count[model.group])
    return weights


def fitted(ctx,p,b):
    weights=get_weights(ctx,p,b)
    if weights is None:
        return None
    for m,w in zip(ctx['models'],weights):
        if m.counts(w[m.group_first]>0)[1] != 1:
            return None
    return np.array([m.fit(w)[0] for m,w in zip(ctx["models"],weights)])


def mults(ctx,mode,it):
    npv,nb=ctx['n_providers'],ctx['n_blocks']
    pm=np.ones(npv,dtype=int); bm=np.ones(nb,dtype=int)
    rng=np.random.default_rng(np.random.SeedSequence([SEED,int(mode=='provider'),it]))
    if mode=='provider':
        pm=np.bincount(rng.integers(npv,size=npv),minlength=npv)
    else:
        bm*=0
        for cc in ctx['clusters']:
            if len(cc):
                bm+=np.bincount(rng.choice(cc,len(cc)),minlength=nb)
    return pm,bm


def replicate(task):
    mode,it=task
    ctx=CONTEXT
    p,b=mults(ctx,mode,it)
    ans=fitted(ctx,p,b)
    if ans is None:
        return [it,False]+[float('nan')]*(len(ctx['ids'])+1)
    return [it,True,*((ans[1]-ans[0]).tolist()),float(np.corrcoef(*ans)[0,1])]


def test(draws,point):
    complete=draws.dropna()
    ok=complete.iloc[:,2:-1].to_numpy()
    if len(ok)<2:
        return {"complete":len(ok)}
    statistic=float(point@point)
    out={"complete":len(ok),"observed_squared_distance":statistic,
         "pearson_percentiles_025_50_975":complete.pearson.quantile([.025,.5,.975]).tolist()}
    for label,cent in [("fit",point),("mean",ok.mean(0))]:
        sim=((ok-cent)**2).sum(1)
        out[label]={"null_q95":float(np.quantile(sim,.95)), "tail_fraction":float(np.mean(sim>=statistic))}
    return out


def run(a,b,roster,year,workers,draws):
    global CONTEXT
    tag='provider_pair_year' if year else 'provider_pair'
    folder=HERE/tag
    folder.mkdir(exist_ok=True)
    ctx=construct(a,b,roster,year)
    if ctx is None:
        (folder/'summary.json').write_text(json.dumps({"strata":0}))
        return
    CONTEXT=ctx
    p=np.ones(ctx['n_providers'],dtype=int); bmult=np.ones(ctx['n_blocks'],dtype=int)
    weights=get_weights(ctx,p,bmult)
    pts=[]
    for m,w in zip(ctx['models'],weights):
        sl,m.full,_=m.fit(w)
        pts.append(sl)
    N=ctx['roster'].iloc[ctx['ids']].species.tolist()
    diff=pts[1]-pts[0]
    S=float(diff@diff)
    summary={"match":tag,"design_sha256":hashlib.sha256((HERE/'DESIGN.md').read_bytes()).hexdigest(),
             "strata_before_component":ctx["n_all_strata"],"strata":len(ctx['pairs']),
             "species":N,"providers":len(p),"pairs":len({k[1:3] for k in ctx['pairs']}),
             "regional_support":[],"blocks_south_only_north_only_shared":list(map(len,ctx['clusters'])),
             "squared_distance":S,"rms_difference":float(np.sqrt(S/len(N))),
             "pearson":float(np.corrcoef(*pts)[0,1]), "requested_replicates":draws}
    for m,w in zip(ctx["models"],weights):
        summary["regional_support"].append(dict(rows=len(m.group),blocks=len(m.block_ids),groups=len(m.count),
                     cells=len(np.unique(np.r_[m.ca,m.cb])),groups_kish=1/float(np.sum(np.bincount(m.group,weights=w)**2))))
    pd.DataFrame({'species':N,'south':pts[0],'north':pts[1],'difference':diff}).to_csv(folder/'slopes.csv',index=False)
    l=[]
    for i in range(len(p)):
        pm=p.copy();pm[i]=0
        result=fitted(ctx,pm,bmult)
        own=p*0;own[i]=1
        own_result=fitted(ctx,own,bmult)
        pp=[k for j,k in enumerate(ctx["pairs"]) if ctx['provider'][j]==i]
        stats={'anonymous_index':i+1,'strata':len(pp),'pairs':len({k[1:3] for k in pp}),
               'species':len({s for k in pp for s in k[1:3]}),'omit_connected':result is not None,
               'sole_provider_connected':own_result is not None}
        for which,y in [('omit',result),('sole_provider',own_result)]:
            if y is not None:
                delta=y[1]-y[0]
                stats[which+'_rms']=float(np.sqrt(np.mean(delta**2)))
                stats[which+'_alignment_with_full']=float(delta@diff/(np.linalg.norm(delta)*np.linalg.norm(diff)))
        l.append(stats)
    pd.DataFrame(l).to_csv(folder/'provider_influence.csv',index=False)
    print(tag,'initial',summary,flush=True)
    with ProcessPoolExecutor(max_workers=workers,mp_context=get_context('fork')) as pool:
        for mode in ('block','provider'):
            if mode=='provider' and len(p)<2:
                summary[mode]={'complete':0,'reason':'only one provider'}
                continue
            out=list(pool.map(replicate,[(mode,it) for it in range(draws)],chunksize=10))
            df=pd.DataFrame(out,columns=['draw','connected',*N,'pearson'])
            df.to_csv(folder/f'{mode}_difference_draws.csv',index=False)
            summary[mode]=test(df,diff)
    (folder/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(tag,summary['block'],summary['provider'],flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--draws',type=int,default=999)
    parser.add_argument('--workers',type=int,default=5)
    args=parser.parse_args()
    a,b,roster,_=load_data()
    for year in [True,False]:
        run(a,b,roster,year,args.workers,args.draws)
