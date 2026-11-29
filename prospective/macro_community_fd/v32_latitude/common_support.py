"""Exploratory same-cell sensitivity, selected after observing the two full-cohort results.

python common_support.py primary_cells.npz broad_cells.npz common_support.json
"""
import argparse
import json
from pathlib import Path

import numpy as np

from latitude_control import calibrated_loss, compare, native_block_folds, source_analog


def evaluate(primary, broad):
    pair = [np.load(f, allow_pickle=False) for f in (primary, broad)]
    keys = [{tuple(v):i for i,v in enumerate(a["rc"])} for a in pair]
    shared = sorted(set(keys[0]) & set(keys[1]))
    positions = [[d[k] for k in shared] for d in keys]
    for key in ["reg", "rc", "lat", "lon", "X"]:
        np.testing.assert_array_equal(pair[0][key][positions[0]], pair[1][key][positions[1]])
    rc=np.array(shared); r=pair[0]["reg"][positions[0]]
    lat=np.abs(pair[0]["lat"][positions[0]]).reshape(-1,1)
    x=pair[0]["X"][positions[0]]
    # Concatenating the outcomes for one neighbor search gives the same two
    # predictions. Each input vector is halved to keep each row on a simplex.
    y=np.hstack([a["Y_raw"][i] for a,i in zip(pair,positions)])/2
    cohorts=("primary","broad")
    results={}
    for grain in (5,10):
        rows={k:{} for k in cohorts}
        _,blocks=np.unique(rc//grain,axis=0,return_inverse=True)
        for region in sorted(set(r)):
            tar=r==region
            train=~tar&~np.isin(blocks,blocks[tar])
            f=native_block_folds(rc[tar],grain)
            assert all(np.sum(f==k)>=30 and len(set(blocks[tar][f==k]))>=2 for k in range(5))
            predictions=[source_analog(a,y,r,blocks,train,tar,t) for a,t in [(lat,True),(np.c_[x,lat],False)]]
            for j,k in enumerate(cohorts):
                cols=slice(12*j,12*j+12)
                yt=2*y[tar,cols]
                rows[k][region]=dict(zip(["L","CL"],[calibrated_loss(2*p[:,cols],yt,blocks[tar],f,float(pair[j]["scale"].item())) for p in predictions]))
        results[str(grain)]={}
        for k in cohorts:
            v=list(rows[k].values())
            summary=compare(np.array([t["L"] for t in v]), np.array([t["CL"] for t in v]))
            results[str(grain)][k]={"region_mse":rows[k],"CL_versus_L":summary}
    return {"shared_cells":len(shared),"region_cells":dict(zip(*[a.tolist() for a in np.unique(r,return_counts=True)])),"scores":results}

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    for k in ("primary","broad","output"):
        parser.add_argument(k,type=Path)
    args=parser.parse_args()
    args.output.write_text(json.dumps(evaluate(args.primary,args.broad),indent=2)+"\n")
