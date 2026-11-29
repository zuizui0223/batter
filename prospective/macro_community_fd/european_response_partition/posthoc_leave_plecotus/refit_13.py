"""Drop all pair comparisons involving Plecotus auritus and refit the European ridge model.

Run from a checkout that contains the original European first-stage inputs.
The historical pair sample is held fixed for all remaining species. Recompute
the nuisance AR basis, ecological covariate scaling, group/block weights and
ridge model. Sample the remaining geographic blocks/providers, 999 draws each.
"""
import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import pandas as pd


def drop_species(model):
    keep = np.array([model.names[s]!="Plecotus auritus" for s in model.species])
    assert len(keep)==14 and keep.sum()==13
    rows = keep[model.sa] & keep[model.sb]
    group = model.group[rows]
    _, model.group = np.unique(group, return_inverse=True)
    model.G = 1+model.group.max()
    cols = np.repeat(keep, model.k)
    model.X = model.X[rows][:,cols].tocsr()
    model.tX = model.X.T.tocsr()
    # Original species-pair sampling capped at 128 before measured-profile filtering.
    # Keep the realized sample identically for every retained species pair.
    reindex = np.cumsum(keep)-1
    model.sa = reindex[model.sa[rows]]
    model.sb = reindex[model.sb[rows]]
    for attr in ["ca","cb","block","provider","spacefold","sourcefold"]:
        setattr(model, attr, getattr(model, attr)[rows])
    model.group_block = np.zeros(model.G, dtype=int)
    model.group_block[model.group] = model.block
    model.count_group = np.bincount(model.group, minlength=model.G)
    model.live_blocks = np.unique(model.block)
    model.live_providers = np.unique(model.provider)
    model.n = int(sum(keep))
    model.species = [s for s, valid in zip(model.species,keep) if valid]
    model.labels = [f"{axis}:{s}" for axis in ["r50","pavd"] for s in model.species]
    model.az = model.az[keep]
    model.az = (model.az-model.az.mean())/model.az.std()
    model.P = np.eye(model.n) - (1+np.outer(model.az,model.az))/model.n
    model.dimension = (model.k-2)*(model.n+1)+2*model.n
    assert np.max(abs(model.P@model.az))<1e-10
    return int((~rows).sum())


def run(root,out,workers):
    sys.path.insert(0,str(root/"eu"))
    import bootstrap as first
    model = first.EuropeanModel()
    removed = drop_species(model)
    out.mkdir(parents=True,exist_ok=True)
    first.OUT = out
    first.MODEL = model
    weights = model.weights(("mask", None, np.ones(len(model.group),dtype=bool)))
    point, first.FULL, info, _ = model.fit(weights)
    pd.DataFrame([dict(axis=axis, species_key=s, species=model.names[s], estimate=point[j*model.n+i])
                    for j,axis in enumerate(first.AXES) for i,s in enumerate(model.species)]).to_csv(out/"point.csv",index=False)
    summary=dict(excluded="Plecotus auritus", n_dropped=removed, n_pairs=len(weights), first_stage=info, draws={})
    print(summary, flush=True)
    with ProcessPoolExecutor(max_workers=workers,mp_context=get_context("fork")) as pool:
        for mode in ["spatial","provider"]:
            res=[]
            for record in pool.map(first.one, [(mode,i) for i in range(999)],chunksize=4):
                res.append(record)
                if len(res)%250==0:
                    print(mode,len(res),flush=True)
            diagnostic=first.save_mode(mode,res)
            diagnostic["min_eigenvalue_24d"]=diagnostic.pop("min_eigenvalue_26d")
            summary["draws"][mode]=diagnostic
    (out/"run.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(summary,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--workers",type=int,default=4)
    a=parser.parse_args()
    run(a.root.resolve(),a.out.resolve(),a.workers)
