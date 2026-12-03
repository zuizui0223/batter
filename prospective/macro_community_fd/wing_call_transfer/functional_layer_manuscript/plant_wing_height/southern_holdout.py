"""Apply the frozen fits to the southern validation surveys without their two focal taxa."""
from itertools import combinations

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from analysis import HERE, SEEDS, MODELS, concordance, fit_predict, phylogeny, roster, supported


def main():
    inventory=pd.read_csv(HERE/"southern_inventory.csv")
    inventory["n"]=inventory.low+inventory.high
    canopy=pd.read_csv(HERE/"southern_canopy_cells.csv").groupby("forest").canopy_m.agg(["mean","count"])
    inventory["height"]=inventory.forest.map(canopy.loc[canopy["count"]>=20,"mean"])
    inventory["x"]=np.log(inventory.AR/6)/.2
    inventory["z"]=(inventory.height-20)/10
    cap=inventory.n.clip(upper=30)
    inventory["y"]=np.log((.5+cap*inventory.high/inventory.n)/(.5+cap*inventory.low/inventory.n))-np.log(inventory.effort_ratio)
    t=np.load(HERE/"external_node_ages.npz")
    a=t["ages_ma"]
    K=pd.DataFrame((1-a/a.max(axis=(1,2),keepdims=True)).mean(axis=0),index=t["names"],columns=t["names"])
    core=phylogeny()
    assert np.allclose(K.loc[core.index,core.columns],core)
    out=[]
    for diet in [100,50]:
        for cutoff in [5,10]:
            tr=roster(diet,cutoff).dropna(subset=["height"])
            v=inventory.query("AR>0 and n>=@cutoff")
            v=v[v.plant.eq(100) if diet==100 else v.plant.gt(50)]
            for f,g in v.groupby("forest"):
                for i,j in combinations(g.sort_values("species").index,2):
                    te=v.loc[[i,j]]
                    observed=te.y.iloc[0]-te.y.iloc[1]
                    row=dict(diet=diet,min_n=cutoff,forest=f,a=te.species.iloc[0],b=te.species.iloc[1],
                             new_taxa=not set(te.species)&SEEDS,observed=observed,ar_rank=concordance(te.x.iloc[0]-te.x.iloc[1],observed))
                    train=tr[~tr.species.isin(te.species)]
                    if supported(train) and te.species.isin(K.index).all() and te.height.between(train.height.min(),train.height.max()).all():
                        for model in MODELS:
                            p=fit_predict(train,te,K,model)
                            row[model]=p[0]-p[1]
                    out.append(row)
    pred=pd.DataFrame(out)
    pred.to_csv(HERE/"southern_predictions.csv",index=False,float_format="%.10g")
    summaries=[]
    for (diet,n,f),g in pred.groupby(["diet","min_n","forest"]):
        for subset,sel in [("all",g),("novel",g[g.new_taxa])]:
            sc=sel.dropna(subset=["interaction"])
            row=dict(diet=diet,min_n=n,forest=f,subset=subset,pairs=len(sel),ar_agreement=sel.ar_rank.mean(),scored=len(sc))
            for model in MODELS:
                row[model+"_mse"]=((sc[model]-sc.observed)**2).mean()
            summaries.append(row)
    pd.DataFrame(summaries).to_csv(HERE/"southern_summary.csv",index=False,float_format="%.9g")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
