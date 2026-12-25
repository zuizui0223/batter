"""Taxon-disjoint sister contrasts conditional on age, mass and family."""
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent


def compare(g, cols, metric):
    required = ["age_ma","mass_a","mass_b",metric]+[v+"_"+s for v in cols for s in ["a","b"]]
    h = g.dropna(subset=required)
    h = h[(h[[c for c in required if c!=metric]]>0).all(axis=1)].copy()
    a = np.log(h[[c+"_a" for c in cols]].to_numpy())
    b = np.log(h[[c+"_b" for c in cols]].to_numpy())
    divisor = np.sqrt(2*h.age_ma.to_numpy())[:,None]
    diff = (a-b)/divisor
    mass = np.log(h.mass_a.to_numpy()/h.mass_b.to_numpy())[:,None]/divisor
    residual = diff-mass@np.linalg.lstsq(mass,diff,rcond=None)[0]
    scale = np.sqrt(np.mean(residual**2,axis=0))
    distance = np.sqrt(np.mean((residual/scale)**2,axis=1))
    groups = [np.array(ix) for ix in h.groupby("family").indices.values()]
    x,y = rankdata(h[metric]), rankdata(distance)
    for ix in groups:
        x[ix] -= x[ix].mean()
        y[ix] -= y[ix].mean()
    result = dict(pairs=len(h),families=len(groups),informative_pairs=sum(len(ix) for ix in groups
                  if np.any(x[ix]) and np.any(y[ix])),r=np.nan,p=np.nan,permutations=0)
    if not np.linalg.norm(x)*np.linalg.norm(y):
        return result
    denom=np.linalg.norm(x)*np.linalg.norm(y)
    r=x@y/denom
    count=prod(factorial(len(ix)) for ix in groups)
    rng=np.random.default_rng(20261202)
    if count <= 100000:
        values = [sum(x[ix]@y[list(order)] for ix,order in zip(groups,orders))/denom
                  for orders in product(*(permutations(ix) for ix in groups))]
        p=np.mean(np.array(values)>=r-1e-12)
    else:
        values = [sum(x[ix]@y[rng.permutation(ix)] for ix in groups)/denom for _ in range(9999)]
        p=(1+np.sum(np.array(values)>=r-1e-12))/(len(values)+1)
    return dict(**{**result,"r":r,"p":p,"permutations":len(values)})


def main():
    table=pd.read_csv(HERE/"sisters.csv")
    output=[]
    for markers in [True,False]:
        for minimum in [800,950]:
            cohort=table[table.sister_trees.ge(minimum)]
            if markers:
                cohort=cohort[cohort[["markers_a","markers_b"]].min(axis=1)>0]
            for metric in ["overlap","jaccard"]:
                block=[]
                for axis,features in [("wing",["AR","WL_N_m2"]),("voice",["PF","duration","Band"])]:
                    block.append(dict(markers=markers,min_trees=minimum,metric=metric,axis=axis,
                                      **compare(cohort,features,metric)))
                order=np.argsort([row["p"] for row in block])
                lower=0
                for rank, ix in enumerate(order):
                    row=block[ix]
                    if np.isfinite(row["p"]):
                        lower=max(lower,min(1.,row["p"]*(2-rank)))
                        row["p_holm"]=lower
                output.extend(block)
    pd.DataFrame(output).to_csv(HERE/"geographic_contrasts.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    main()
