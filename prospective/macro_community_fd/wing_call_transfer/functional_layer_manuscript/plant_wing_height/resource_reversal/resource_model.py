"""Fit the prespecified resource addition only on matched community panels; report support otherwise."""
import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from threadpoolctl import threadpool_limits

from reversals import HERE, covariance, opposite
from analysis import kernel, supported


def changing_pair_supply(training):
    matrix = training.pivot(index="forest",columns="species",values="log_resource_ratio")
    for a,b in combinations(matrix.columns,2):
        contrast = (matrix[a]-matrix[b]).dropna()
        if len(contrast)>=2 and contrast.max()-contrast.min()>1e-9:
            return True
    return False


def evaluate(frame, tree, diet=50, minimum=5):
    """Each row is a paired species/forest observation, with one independent diet source ID."""
    assert not frame.duplicated(["forest","species"]).any()
    assert frame[["low","high"]].ge(0).all().all() and frame.effort_ratio.gt(0).all()
    n = frame.low + frame.high
    valid = (frame.plant.eq(100) if diet==100 else frame.plant.gt(50)) & (n>=minimum) & frame.AR.gt(0)
    s = frame.loc[valid & frame.species.isin(tree.index)].copy()
    s["n"] = s.low+s.high
    cap = s.n.clip(upper=30)
    s["y"] = np.log((s.high*cap/s.n+.5)/(s.low*cap/s.n+.5)/s.effort_ratio)
    s["noise"] = .5+4/(cap+1)
    s["x"] = np.log(s.AR/6)/.2
    s["z"] = (s.height-20)/10
    s["has_resource"] = (np.isfinite(s.log_resource_ratio) & s.diet_source.notna() & s.diet_source.ne(s.forest))
    counts = s.groupby("forest").agg(eligible_species=("species","size"),independent_resource_species=("has_resource","sum"),
                                     validated_canopy_species=("height","count")).to_dict("index")
    scores = []
    for f,g in combinations(sorted(counts),2):
        both = [f,g]
        p = s[s.has_resource & s.z.notna() & ~s.diet_source.isin(both)]
        tr = p[~p.forest.isin(both)]
        if not supported(tr) or not changing_pair_supply(tr):
            continue
        sites = [p[p.forest.eq(site)].set_index("species",drop=False) for site in both]
        common = sorted(set(sites[0].index)&set(sites[1].index))
        for a,b in combinations(common,2):
            te = pd.concat([site.loc[[a,b]] for site in sites])
            d = np.array([[1,-1,0,0],[0,0,1,-1]])
            gap = d@te.y
            if min(abs(gap))<1e-10:
                continue
            rev = int(np.prod(gap)<0)
            row = dict(f=f,g=g,a=a,b=b,reversal=rev,train_forests=tr.forest.nunique())
            for model in ["BM","wing","interaction","resource"]:
                basis = "interaction" if model=="resource" else model
                def cov(u,v,shared):
                    k = kernel(u,v,tree,basis,shared_forest=shared)
                    if model=="resource":
                        k += .25*np.outer(u.log_resource_ratio,v.log_resource_ratio)
                    return k
                factor = cho_factor(cov(tr,tr,True)+np.diag(tr.noise),lower=True)
                cross = cov(te,tr,False)
                mu = cross@cho_solve(factor,tr.y)
                value = cov(te,te,True)+np.diag(te.noise)-cross@cho_solve(factor,cross.T)
                prob = opposite(d@mu,d@value@d.T)
                row[model+"_p"] = prob
                row[model+"_brier"] = (prob-rev)**2
            scores.append(row)
    scores = pd.DataFrame(scores)
    means = {} if scores.empty else scores.groupby(["f","g"])[
        [c for c in scores if c.endswith("_brier")]].mean().mean().to_dict()
    return dict(coverage=counts,scored_rows=len(scores),forest_pair_equal_brier=means,
                status="evaluated" if len(scores) else "insufficient_matched_forests"), scores


def current_panel():
    from matched_forests import tables
    from reversals import panel
    s,_ = tables()
    donors = pd.read_csv(HERE/"amana_diet_prediction.csv")[["species","log_resource_ratio"]]
    donors = donors.assign(forest="Amana_TF",diet_source="SaltoMorato")
    s = s.merge(donors,on=["forest","species"],how="left",validate="one_to_one")
    # Never replace missing atlas height with the centre of the field range.
    previous = panel(50,5).groupby("forest").height.first()
    s["height"] = s.forest.replace({"Amana_TF":"Amana"}).map(previous)
    return s


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--panel", help="Optional field panel with the columns in RESULTS_JA.md")
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    data = pd.read_csv(args.panel) if args.panel else current_panel()
    with threadpool_limits(limits=1):
        status, predictions = evaluate(data,covariance())
    (args.out/"resource_model_status.json").write_text(json.dumps(status,indent=2)+"\n",encoding="utf-8")
    cols = ["f","g","a","b","reversal","train_forests"]
    cols += [m+"_"+stat for m in ["BM","wing","interaction","resource"] for stat in ["p","brier"]]
    predictions.reindex(columns=cols).to_csv(args.out/"resource_model_predictions.csv",index=False,float_format="%.9g")
