"""Refit evolutionary models with all exact count data; census sister pairs in the same forests."""
from argparse import ArgumentParser
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

HERE=Path(__file__).resolve().parent
OLD=HERE.parent.parent/"sister_species_layers"
sys.path.insert(0,str(OLD))
from dated_layers import extract
from vertical_evolution import fit,kernels


def inputs():
    f=pd.read_csv(HERE.parent/"field.csv")[["forest","species","method","low","high","effort_ratio","source"]]
    italy=pd.read_csv(HERE/"italy_passes.csv").query("exact_species").copy()
    italy["species"]=italy.taxon.str.lower().str.replace(" ","_")
    g=italy.groupby(["species","layer"]).passes.sum().unstack().rename(columns={"ground":"low","canopy":"high"}).reset_index()
    g=g.assign(forest="Apennines",method="acoustic",effort_ratio=1.,source="extension")
    counts=pd.concat([f,g],ignore_index=True)
    assert not counts.duplicated(["forest","method","species"]).any()
    return counts


def sister_rows(f):
    pairs=pd.read_csv(OLD/"sisters.csv")
    candidates=[]
    for (forest,method),g in f.groupby(["forest","method"]):
        idx=g.set_index("species")
        joint=pairs[pairs.a.isin(idx.index)&pairs.b.isin(idx.index)]
        for r in joint.itertuples():
            a,b=idx.loc[[r.a,r.b]].itertuples()
            minimum=min(a.low+a.high,b.low+b.high)
            if minimum<=0:
                continue
            def q(sp):
                return (sp.high+.5)/(sp.high+.5+sp.effort_ratio*(sp.low+.5))
            candidates.append(dict(forest=forest,method=method,a=r.a,b=r.b,sister_trees=r.sister_trees,
               age_median_ma=r.age_ma,both_have_markers=min(r.markers_a,r.markers_b)>0,
               minimum_records=minimum,low_a=a.low,high_a=a.high,low_b=b.low,high_b=b.high,
               signed_gap_b_minus_a=q(b)-q(a)))
    pd.DataFrame(candidates).to_csv(HERE/"expanded_sister_coverage.csv",index=False,float_format="%.10g")


def run(work):
    f=inputs()
    archive=HERE/"expanded_node_ages.npz"
    if work:
        extract(work,f.species,archive)
    with np.load(archive) as a:
        names=list(a["names"]); ages=a["ages_ma"]
    f["tip"]=f.species.map(dict(zip(names,range(len(names)))))
    sister_rows(f)
    results=[];profiles=[];tree_checks=[]
    for method,group in f.groupby("method"):
        mats=kernels(ages)
        for source,cutoff,excluded,ratio in [("core",5,"",.25),("expanded",5,"",.25),
                      ("expanded",10,"",.25),("expanded",5,"Apennines" if method=="acoustic" else "Catuaba",.25),
                      *(([("expanded",5,"",.625)]) if method=="capture" else [])]:
            pool=group if source=="expanded" else group[group.source=="core"]
            pool=pool[(pool.low+pool.high>=cutoff)&(pool.forest!=excluded)]
            active_mats=mats
            if source=="core":
                with np.load(OLD/"field_node_ages.npz") as original:
                    old_names=original["names"].tolist()
                    pool=pool.assign(tip=pool.species.map(dict(zip(old_names,range(len(old_names))))))
                    active_mats=kernels(original["ages_ma"])
            sub=pool.dropna(subset=["tip"]).copy()
            sub["tip"]=sub.tip.astype(int)
            sub.loc[sub.forest=="Catuaba","effort_ratio"]=ratio
            key=dict(method=method,roster=source,cutoff=cutoff,omitted=excluded,catuaba_ratio=ratio if method=="capture" else np.nan)
            seed=(812 if method=="acoustic" else 813) if cutoff==5 and not excluded and ratio==.25 else None
            values,curve=fit(sub,30,active_mats,seed=seed)
            repeated=(sub.groupby("species").forest.nunique()>1).sum()
            results.append(dict(**key,eligible_before_tree=len(pool),missing_tree="|".join(sorted(set(pool.species)-set(sub.species))),
                repeated_species=repeated,**values))
            if source=="expanded" and seed is not None:
                profiles.extend(dict(**key,**record) for record in curve)
                for j,draw in enumerate(range(25,1000,50)):
                    stats,_=fit(sub,30,kernels(ages[j:j+1]))
                    tree_checks.append(dict(method=method,tree_index=draw,**stats))
    pd.DataFrame(results).to_csv(HERE/"expanded_evolution.csv",index=False,float_format="%.10g")
    pd.DataFrame(profiles).to_csv(HERE/"expanded_half_life.csv",index=False,float_format="%.10g")
    pd.DataFrame(tree_checks).to_csv(HERE/"evolution_by_tree.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--tree-work",type=Path)
    with threadpool_limits(limits=1):
        run(ap.parse_args().tree_work)
