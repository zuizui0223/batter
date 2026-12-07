"""Diagnose existing held forecasts without refitting. See PROTOCOL.md."""
from pathlib import Path
import argparse,json
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.special import expit, logit, xlogy, xlog1py
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent
INPUT=HERE.parent/"macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer"
MODELS=["phylogeny","environment","diet","traits","joint","joint_context"]
KEY=["holdout","forest","condition","species"]
def loss(obs,p):
    p=np.clip(p,1e-12,1-1e-12)
    return -xlogy(obs,p)-xlog1py(1-obs,-p)
def weights(g):
    w=1/g.groupby("species").species.transform("size").to_numpy()/g.species.nunique()
    assert np.isclose(w.sum(),1)
    return w
def rank(g,prob):
    vals=[]
    for _,s in g.groupby("condition"):
        ranks=[]
        for i,j in combinations(range(len(s)),2):
            a,b=s.obs.iloc[i]-s.obs.iloc[j],s[prob].iloc[i]-s[prob].iloc[j]
            if abs(a)<1e-12:continue
            ranks.append(.5 if abs(b)<1e-12 else float(a*b>0))
        if ranks: vals.append(np.mean(ranks))
    return np.mean(vals) if vals else np.nan
def main(path,out):
    out.mkdir(parents=True,exist_ok=True)
    a=pd.read_csv(path).query("roster=='joint11' and model in @MODELS").copy()
    assert not a.duplicated(KEY+["model"]).any()
    x=a.pivot(index=KEY,columns="model",values="p")
    assert x.notna().all().all()
    assert set(x.columns)==set(MODELS)
    d=a[a.model=="phylogeny"][KEY+["high","low","records","known_species"]].set_index(KEY).join(x).reset_index()
    d=d.merge(a[a.model=="joint_context"][KEY+["within_feature_ranges"]],on=KEY,validate="one_to_one")
    raw=pd.read_csv(INPUT/"field_inventory.csv").query("method=='capture'")
    d=d.merge(raw[["forest","condition","species","effort_ratio","source","source_species"]],on=["forest","condition","species"],validate="many_to_one")
    e=pd.read_csv(INPUT/"pair_rank/vegetation/sites.csv")[["forest","profile","alternative","neighborhood","complete_in_3x3"]].merge(pd.read_csv(INPUT/"sdm_forest_inputs.csv")[["forest","canopy","wood_fraction"]],on="forest",validate="one_to_one")
    d=d.merge(e,on="forest",validate="many_to_one")
    d["obs"]=d.high/d.records
    meta=[];srows=[];rrows=[]
    for (h,f),g in d.groupby(["holdout","forest"],sort=True):
        g=g.copy();w=weights(g);obs=g.obs.to_numpy()
        g["weight"]=w
        row=dict(holdout=h,forest=f,rows=len(g),species=g.species.nunique(),obs_mean=w@obs,unknown_share=w@(~g.known_species).to_numpy(),outside_share=w@(~g.within_feature_ranges).to_numpy(),records_median=g.records.median(),effort_min=g.effort_ratio.min(),effort_max=g.effort_ratio.max(),profile=g.profile.iloc[0],canopy=g.canopy.iloc[0],wood_fraction=g.wood_fraction.iloc[0],source="|".join(sorted(set(g.source))))
        for model in MODELS:
            p=g[model].to_numpy()
            l=loss(obs,p);eta=logit(np.clip(p,1e-12,1-1e-12));target=w@obs
            if target<=1e-12: shift=-40
            elif target>=1-1e-12:shift=40
            else:shift=brentq(lambda x:w@expit(eta+x)-target,-50,50)
            adj=expit(eta+shift);oracle=loss(obs,adj)
            row["loss_"+model]=w@l
            row["oracle_"+model]=w@oracle
            row["calibration_"+model]=w@(l-oracle)
            row["mean_"+model]=w@p
            row["shift_"+model]=shift
            row["rank_"+model]=rank(g,model)
            assert row["calibration_"+model]>=-1e-9
            g["loss_"+model]=l
            g["oracle_"+model]=oracle
        row["delta"]=row["loss_joint_context"]-row["loss_phylogeny"]
        row["delta_oracle"]=row["oracle_joint_context"]-row["oracle_phylogeny"]
        row["delta_calibration"]=row["calibration_joint_context"]-row["calibration_phylogeny"]
        assert np.isclose(row["delta"],row["delta_oracle"]+row["delta_calibration"])
        meta.append(row)
        g["delta"]=g.loss_joint_context-g.loss_phylogeny
        g["delta_oracle"]=g.oracle_joint_context-g.oracle_phylogeny
        g["weighted_delta"]=g.delta*g.weight
        srows.append(g)
    f=pd.DataFrame(meta);s=pd.concat(srows,ignore_index=True)
    f.to_csv(out/"forest_diagnostic.csv",index=False);s.to_csv(out/"row_diagnostic.csv",index=False)
    primary=f.query("holdout=='one_forest'").copy()
    assert len(primary)==11 and np.isclose(primary.loss_phylogeny.mean(),.613688,atol=1e-6) and np.isclose(primary.loss_joint_context.mean(),.657916,atol=1e-6)
    primary["mean_delta_excluding_this_forest"]=(primary.delta.sum()-primary.delta)/(len(primary)-1)
    primary.to_csv(out/"one_forest_influence.csv",index=False)
    columns=["forest","rows","species","effort_min","effort_max","profile","canopy","obs_mean","mean_phylogeny","mean_joint_context","loss_phylogeny","loss_joint_context","delta","delta_oracle","delta_calibration","rank_phylogeny","rank_joint_context","unknown_share","outside_share","mean_delta_excluding_this_forest"]
    print("PRIMARY FOREST DIAGNOSTIC");print(primary.sort_values("delta",ascending=False)[columns].to_string(index=False))
    print("BLOCK FOREST DIAGNOSTIC");print(f.query("holdout=='five_together'")[columns[:-1]].sort_values("delta",ascending=False).to_string(index=False))
    summaries=[]
    for h,g in f.groupby("holdout"):
        for model in MODELS:
            summaries.append(dict(holdout=h,model=model,loss=g["loss_"+model].mean(),oracle=g["oracle_"+model].mean(),calibration=g["calibration_"+model].mean(),rank=g["rank_"+model].mean()))
    m=pd.DataFrame(summaries);m.to_csv(out/"calibration_summary.csv",index=False)
    print("DECOMPOSITION");print(m.to_string(index=False))
    rr=s.query("holdout=='one_forest'").copy()
    top=rr.groupby(["forest","species"],as_index=False).agg(contribution=("weighted_delta","sum"),obs=("obs","mean"),phylogeny=("phylogeny","mean"),joint_context=("joint_context","mean"),known=("known_species","all"),in_range=("within_feature_ranges","all"),n=("records","sum"))
    top.to_csv(out/"species_influence.csv",index=False)
    print("WORST SPECIES CONTRIBUTIONS");print(top.nlargest(12,"contribution").to_string(index=False))
    print("BEST SPECIES CONTRIBUTIONS");print(top.nsmallest(8,"contribution").to_string(index=False))
    for col in ("known_species","within_feature_ranges"):
        g=rr.groupby(["forest",col]).apply(lambda q:np.average(q.delta,weights=q.weight),include_groups=False).rename("delta").reset_index()
        print("SUPPORT",col);print(g.groupby(col).delta.agg(["size","mean"]).to_string())
    corr=primary[["delta","delta_oracle","delta_calibration","unknown_share","outside_share","effort_min","profile","canopy","wood_fraction","records_median"]].corr(method="spearman")["delta"]
    print("DESCRIPTIVE SPEARMAN");print(corr.to_string())
    print("CONTEXT",primary[["forest","source"]].to_json(orient="records"))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("held_rows",type=Path);p.add_argument("--out",type=Path,default=HERE/"results");a=p.parse_args();main(a.held_rows,a.out)
