"""Robustness of the 35-species mechanistic variance contrast.
No new ecological data; post-result sensitivity, not independent replication.
"""
from pathlib import Path
import importlib.util
import json
import numpy as np
import pandas as pd
from scipy.special import xlogy,xlog1py
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location("mechanism",HERE.parent/"phylogenetic_layer_mechanism/analysis.py")
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
OUT=HERE/"results"
MODELS={x:m.MODELS["joint11"][x] for x in ("phylogeny","environment","diet","traits","joint","joint_context")}
def summary(train,test,K,cols,ridge):
    p,support,t,coefs,se,starts=m.fit(train,test,K,cols,ridge=ridge)
    return p,t,coefs,se,starts
def main():
    OUT.mkdir(exist_ok=True)
    d,K=m.inputs();d=d["joint11"]
    with np.load(m.INPUT/"node_ages.npz",allow_pickle=False) as z:
        ages=z["ages_ma"]
    kernels=1-ages/ages.max(axis=(1,2),keepdims=True)
    assert np.allclose(kernels.mean(axis=0),K)
    out=[];co=[];scores=[]
    # For the sensitivity, no model is promoted based on a selected ridge/tree.
    for label,k,ridge in [("mean",K,x) for x in (.25,1.,4.)]+[(f"tree{i+1:02d}",k,1.) for i,k in enumerate(kernels)]:
        for model,cols in MODELS.items():
            p,t,coef,se,starts=summary(d,d,k,cols,ridge)
            out.append(dict(kernel=label,ridge=ridge,model=model,phylogeny=t[0],species=t[1],forest=t[2],species_forest=t[3],share=t[0]/t.sum(),starts=starts))
            for term,c,s in zip(cols,coef,se):co.append(dict(kernel=label,ridge=ridge,model=model,term=term,estimate=c,sd=s))
        if label!="mean":continue
        # Matched predictions for three prior widths. Preserve the existing
        # held-forest design and do not optimize ridge on these scores.
        folds=[("one_forest",{f}) for f in sorted(d.forest.unique())]+[("five_together",m.EXT)]
        for hold,held in folds:
            train=d[~d.forest.isin(held)]
            test=d[d.forest.isin(held)]
            for model in ("phylogeny","joint","joint_context"):
                p,t,_,_,starts=summary(train,test,k,MODELS[model],ridge)
                obs=test.high.to_numpy()/test.records.to_numpy()
                q=test[["forest","condition","species"]].copy()
                q["loss"]=-xlogy(obs,p)-xlog1py(1-obs,-p)
                q["model"]=model;q["ridge"]=ridge;q["holdout"]=hold
                scores.append(q)
    a=pd.DataFrame(out);b=pd.DataFrame(co);c=pd.concat(scores,ignore_index=True)
    a.to_csv(OUT/"full_variance.csv",index=False);b.to_csv(OUT/"full_coefficients.csv",index=False);c.to_csv(OUT/"held_rows.csv",index=False)
    w=a.pivot(index=["kernel","ridge"],columns="model",values="phylogeny")
    red=(1-w.div(w.phylogeny,axis=0))*100
    red.to_csv(OUT/"phylogenetic_reduction_pct.csv")
    s=c.groupby(["ridge","holdout","model","forest","species"]).loss.mean().groupby(["ridge","holdout","model","forest"]).mean().unstack("model")
    z=s.groupby(level=[0,1]).mean()
    z["joint_context_wins"]=(s.joint_context<s.phylogeny).groupby(level=[0,1]).sum()
    z.to_csv(OUT/"held_summary.csv")
    print("MEAN KERNEL REDUCTION PCT");print(red.loc["mean"].to_string())
    print("INDIVIDUAL TREE REDUCTION RANGE");print(red.loc[red.index.get_level_values(0)!="mean"].agg(["min","median","max"]).to_string())
    print("MEAN KERNEL COEFFICIENTS");print(b.query("kernel=='mean' and model=='joint_context'").to_string(index=False))
    t=b.query("kernel!='mean' and model=='joint_context'").groupby("term").estimate.agg(["min","median","max"])
    print("INDIVIDUAL TREE COEFFICIENT RANGE");print(t.to_string())
    print("HELD PRIOR SENSITIVITY");print(z.to_string())
    print("SINGLE START FITS",int((a.starts==1).sum()),"of",len(a))
if __name__=="__main__":
    with threadpool_limits(limits=1):main()
