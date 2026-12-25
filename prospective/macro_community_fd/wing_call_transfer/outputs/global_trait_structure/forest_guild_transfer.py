"""Predict a guild for an untrained genus in an untrained region."""
from pathlib import Path
import argparse

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit

out=Path(__file__).resolve().parent
source=out.parents[1]/"work/v55b_global"
env=pd.read_csv(source/"macro_fd_v55b_predictions.csv").query("design=='primary24' and cohort=='full'").reset_index(drop=True)
lab=pd.read_csv(out/"adaptation_rosters.csv").set_index("species")
phy=np.load(source/"macro_fd_v55b_phylo.npz")
tips=pd.Index(phy["names"])
embedding=np.linalg.cholesky(phy["cov"])
base=["log_BM","delta_abs_lat","log_global_range_area_km2","in_range_fraction"]+[c for c in env if c.startswith("delta_bio")]
forest=["delta_cover","delta_log1p_PAI","log1p_RH98","bottom_half_PAVD"]
wing=["log_AR","log_WL"]
call=["log_PF","log_duration","log_band"]
models={"B":base,"forest":base+forest,"wing":base+wing,"call":base+call,"wing_call":base+wing+call}
parser=argparse.ArgumentParser()
parser.add_argument("--holdout",choices=["genus","family"],default="genus")
holdout=parser.parse_args().holdout
suffix="" if holdout=="genus" else "_family"
models.update({"AR":base+["log_AR"],"WL":base+["log_WL"]})
outputs=[]
unsupported=[]
for roster in ["original","common_external"]:
    obs=env.assign(label=env.species.map(lab[roster])).query("label in ['open','narrow']")
    for (region,group),test in obs.groupby(["region",holdout]):
        train=obs[obs.region.ne(region)&obs[holdout].ne(group)]
        assert set(train.species).isdisjoint(test.species)
        if train.label.nunique()<2:
            unsupported.append([roster,region,group,len(test)])
            continue
        y=train.label.eq("open").to_numpy(dtype=float)
        weights=1/train.groupby("species").species.transform("size").to_numpy()
        i,j=tips.get_indexer(train.species),tips.get_indexer(test.species)
        assert min(i.min(),j.min())>=0
        for model,columns in models.items():
            a=train[columns].to_numpy()
            mu=np.average(a,weights=weights,axis=0)
            sd=np.sqrt(np.average((a-mu)**2,weights=weights,axis=0))
            sd[sd<1e-10]=1
            x=np.column_stack([np.ones(len(i)),(a-mu)/sd,embedding[i]])
            v=np.column_stack([np.ones(len(j)),(test[columns].to_numpy()-mu)/sd,embedding[j]])
            for penalty in [.3,1,3]:
                def loss(coef):
                    z=x@coef
                    value=weights@(np.logaddexp(0,z)-y*z)+.5*penalty*(coef[1:]@coef[1:])
                    gradient=x.T@(weights*(expit(z)-y))
                    gradient[1:]+=penalty*coef[1:]
                    return value,gradient
                fit=minimize(loss,np.zeros(x.shape[1]),jac=True,method="L-BFGS-B",options={"maxiter":500,"ftol":1e-12})
                assert fit.success,fit.message
                eta=v@fit.x
                losses=np.logaddexp(0,eta)-test.label.eq("open").to_numpy()*eta
                for genus,s,l,p,e in zip(test.genus,test.species,test.label,expit(eta),losses):
                    outputs.append([roster,region,genus,s,l,model,penalty,p,e])
scores=pd.DataFrame(outputs,columns=["roster","region","genus","species","label","model","penalty","p_open","loss"])
scores.to_csv(out/f"forest_guild_predictions{suffix}.csv",index=False)
print("Unsupported groups:",unsupported)
regs=scores.groupby(["roster","penalty","model","region","genus"]).loss.mean().groupby(level=[0,1,2,3]).mean().unstack("model")
outrows=[]
for (roster,penalty),g in regs.groupby(level=[0,1]):
    reg=g.droplevel([0,1])
    both=scores[scores.roster.eq(roster)].groupby("region").label.nunique().eq(2)
    for selection,table in [("all",reg),("two_classes",reg.loc[both[both].index])]:
        m=table.mean()
        for model in models:
            outrows.append([roster,penalty,selection,len(table),model,m[model],m.B-m[model],int((table[model]<table.B).sum())])
summary=pd.DataFrame(outrows,columns=["roster","penalty","selection","regions","model","loss","gain_nats","regions_improved"])
summary.to_csv(out/f"forest_guild_scores{suffix}.csv",index=False)
print(summary.query("penalty==1 and selection=='all'").round(4).to_string(index=False))
