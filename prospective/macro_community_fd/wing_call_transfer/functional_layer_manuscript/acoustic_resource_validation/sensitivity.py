"""Instrument scenario, perturbations of resource sampling and leave-one-plot influence."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import logit
from resources import compute

HERE=Path(__file__).resolve().parent


def run():
    prey=pd.read_csv(HERE/"italy_structure_prey.csv")
    plots=sorted(prey["plot"].unique())
    env=[prey[prey.layer==s].set_index("plot").loc[plots] for s in ["ground","canopy"]]
    row=pd.read_csv(HERE/"species_predictions.csv").query("forest=='Apennines' and split=='forest' and model=='all'")
    obs=pd.read_csv(HERE/"italy_passes.csv").query("exact_species")
    obs["species"]=obs.taxon.str.lower().str.replace(" ","_")
    scores=[]
    for cutoff,g in row.groupby("cutoff"):
        g=g[g.rank_moth+g.rank_fly>0].sort_values("species")
        w=g[["rank_moth","rank_fly"]].to_numpy()
        w/=w.sum(1)[:,None]
        freq=g.peak_khz.values
        # Published open and forest ranges in metres at 30 and 50 kHz.
        assert (freq>=30).all() and (freq<=50).all()
        log_range=np.interp(freq,[30,50],np.log([25/17,12.7/8.3]))
        low,high=[obs[obs.layer==s].pivot(index="plot",columns="species",values="passes").loc[plots,g.species].to_numpy() for s in ["ground","canopy"]]
        stand=env[0].Mean_tree_height_m.to_numpy()
        openness=(env[1].open_sky_pct-env[0].open_sky_pct).to_numpy()
        strata={"all":np.ones(len(plots),dtype=bool),"shorter_stands":stand<=np.median(stand),
                "taller_stands":stand>np.median(stand),"upper_more_open":openness>0,
                "upper_same_or_less_open":openness<=0}
        for pseudocount in [.25,.5,1.]:
            lr=np.log((env[1][["moths","flies"]]+pseudocount)/(env[0][["moths","flies"]]+pseudocount)).to_numpy()
            base=np.broadcast_to(logit(g.pred_upper),low.shape)
            for exponent in [-2,-1,0,1,2]:
                if exponent and pseudocount!=.5:
                    continue
                offset=exponent*log_range
                for beta in [.5,1.]:
                    for scenario,pred in [("frozen",base),("forest_prey",base+beta*(lr.mean(0)@w.T)),
                                           ("plot_prey",base+beta*lr@w.T)]:
                        ll,gap=compute(pred+offset,low,high)
                        for group,mask in strata.items():
                            if group!="all" and (exponent!=0 or pseudocount!=.5):
                                continue
                            scores.append(dict(cutoff=cutoff,beta=beta,scenario=scenario,
                                detection_exponent=exponent,pseudocount=pseudocount,group=group,
                                plots=np.isfinite(ll[mask]).sum(),pair_plots=np.isfinite(gap[mask]).sum(),
                                logloss=np.nanmean(ll[mask]),gap_mae=np.nanmean(gap[mask])))
    pd.DataFrame(scores).to_csv(HERE/"resource_sensitivity.csv",index=False,float_format="%.10g")
    data=pd.read_csv(HERE/"resource_by_plot.csv")
    loo=[]
    for (cutoff,beta),g in data.groupby(["cutoff","beta"]):
        for metric in ["gap_mae","logloss"]:
            v=g.pivot(index="plot",columns="scenario",values=metric)
            for ref in ["frozen","forest_prey","plot_common_diet"]:
                delta=(v[ref]-v["plot_prey"]).dropna()
                reduced=(delta.sum()-delta)/(len(delta)-1)
                loo.append(dict(cutoff=cutoff,beta=beta,metric=metric,baseline=ref,plots=len(delta),
                                gain=delta.mean(),minimum_drop_one=reduced.min(),maximum_drop_one=reduced.max()))
    pd.DataFrame(loo).to_csv(HERE/"plot_influence.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    run()
