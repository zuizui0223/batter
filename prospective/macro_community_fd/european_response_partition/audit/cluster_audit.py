"""Check cluster-copy weights independently by constructing the duplicated groups."""
from pathlib import Path
import sys
import json
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"eu"))
from bootstrap import EuropeanModel


def audit(model, mode):
    labels = model.block if mode == "spatial" else model.provider
    unique = np.unique(labels)
    chosen = np.random.default_rng(99).choice(unique,len(unique),replace=True)
    mult = np.bincount(chosen,minlength=len(unique)+max(unique)+1)
    native = model.weights((mode,unique,mult))
    frame = pd.DataFrame({"original":np.arange(len(labels)),"cluster":labels,
                          "block":model.block,"group":model.group})
    joined = pd.DataFrame({"copy":np.arange(len(chosen)),"cluster":chosen}).merge(frame,on="cluster")
    block_key = ["copy","block"] if mode=="spatial" else ["block"]
    group_key = ["copy","block","group"]
    counts = joined.groupby(group_key,sort=False).size().rename("n").reset_index()
    counts["groups"] = counts.groupby(block_key,sort=False)["n"].transform("size")
    blocks = len(counts[block_key].drop_duplicates())
    totals = joined.merge(counts,on=group_key)
    simple = np.bincount(totals.original,weights=1/(blocks*totals.groups*totals.n),
                         minlength=len(native))
    diff = float(np.max(abs(simple-native)))
    assert diff < 1e-13
    return {"sampled_clusters":len(chosen),"distinct_clusters":len(set(chosen)),
            "max_abs_weight_error":diff,"weight_total":float(simple.sum())}


if __name__=="__main__":
    model=EuropeanModel()
    results={mode:audit(model,mode) for mode in ["spatial","provider"]}
    print(json.dumps(results,indent=2))
