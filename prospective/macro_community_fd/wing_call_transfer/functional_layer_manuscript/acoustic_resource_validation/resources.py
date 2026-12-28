"""External food predictions. The Italian bat counts never determine coefficients."""
from itertools import permutations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import expit,logit

HERE=Path(__file__).resolve().parent
N_PERM=9999
SEED=20261202


def compute(eta,low,high):
    # Each record is a plot x species cell. The species composition can differ by plot.
    total=low+high
    valid=total>0
    y=np.divide(high,total,out=np.zeros_like(total,dtype=float),where=valid)
    observed=(high+.5)/(total+1)
    prob=expit(eta)
    loss=np.logaddexp(0,eta)-y*eta
    perplot=np.divide(np.where(valid,loss,0).sum(-1),valid.sum(-1),
                      out=np.full(loss.shape[:-1],np.nan),where=valid.sum(-1)>0)
    pair_losses=[]
    for i,j in zip(*np.triu_indices(high.shape[1],1)):
        pair_losses.append(np.where(valid[:,i]&valid[:,j],
            np.abs((prob[...,i]-prob[...,j])-(observed[:,i]-observed[:,j])),np.nan))
    arr=np.stack(pair_losses,axis=-1)
    cnt=np.isfinite(arr).sum(-1)
    gaps=np.divide(np.nansum(arr,axis=-1),cnt,out=np.full(cnt.shape,np.nan),where=cnt>0)
    return perplot,gaps


def run():
    prey=pd.read_csv(HERE/"italy_structure_prey.csv")
    names=["moths","flies"]
    layers={s:prey[prey.layer==s].set_index("plot").sort_index() for s in ["ground","canopy"]}
    plots=layers["ground"].index.tolist()
    logratio=np.log((layers["canopy"][names]+.5)/(layers["ground"][names]+.5)).to_numpy()
    obs=pd.read_csv(HERE/"italy_passes.csv").query("exact_species").copy()
    obs["species"]=obs.taxon.str.lower().str.replace(" ","_")
    transfer=pd.read_csv(HERE/"species_predictions.csv")
    transfer=transfer[(transfer.forest=="Apennines")&(transfer.split=="forest")].copy()
    results=[];byplot=[];nulls=[];rosters=[];species_results=[];pair_results=[]
    for cutoff,g in transfer.groupby("cutoff"):
        starts=g.pivot(index="species",columns="model",values="pred_upper")
        g=g[g.model=="all"]
        g=g[(g.rank_moth+g.rank_fly)>0].sort_values("species")
        weight=g[["rank_moth","rank_fly"]].to_numpy()
        weight/=weight.sum(1)[:,None]
        species=g.species.tolist()
        base=np.broadcast_to(logit(g.pred_upper.to_numpy()),(len(plots),len(g)))
        pooled=np.broadcast_to(logratio.mean(0),logratio.shape)
        low,high=[obs[obs.layer==s].pivot(index="plot",columns="species",values="passes").loc[plots,species].to_numpy()
                  for s in ["ground","canopy"]]
        valid=low+high>0
        for col,sp in enumerate(species):
            rosters.append(dict(cutoff=cutoff,species=sp,moth_weight=weight[col,0],fly_weight=weight[col,1],
                                plots_observed=valid[:,col].sum(),ground=low[:,col].sum(),canopy=high[:,col].sum()))
        for beta in [.5,1.]:
            setting={"frozen":base,"forest_prey":base+beta*pooled@weight.T,"plot_prey":base+beta*logratio@weight.T,
                     "plot_common_diet":base+beta*logratio@np.tile(weight.mean(0),(len(species),1)).T,
                     "forest_common_diet":base+beta*pooled@np.tile(weight.mean(0),(len(species),1)).T}
            for column,label in [("training_mean","constant"),("wing","wing")]:
                start=np.broadcast_to(logit(starts.loc[species,column].to_numpy()),base.shape)
                setting[label]=start
                setting[label+"_plot_prey"]=start+beta*logratio@weight.T
            for scenario,eta in setting.items():
                perplot,pair=compute(eta,low,high)
                raw=high/np.where(valid,low+high,1)
                ls=np.logaddexp(0,eta)-raw*eta
                for j,sp in enumerate(species):
                    species_results.append(dict(cutoff=cutoff,beta=beta,scenario=scenario,species=sp,
                        plots=int(valid[:,j].sum()),mean_logloss=ls[valid[:,j],j].mean(),
                        mean_pred_upper=expit(eta[valid[:,j],j]).mean(),mean_obs_upper=raw[valid[:,j],j].mean()))
                q=(high+.5)/(low+high+1.)
                for i,j in zip(*np.triu_indices(len(species),1)):
                    for pi in np.flatnonzero(valid[:,i]&valid[:,j]):
                        pair_results.append(dict(cutoff=cutoff,beta=beta,scenario=scenario,plot=plots[pi],
                            species_a=species[i],species_b=species[j],obs_gap=q[pi,i]-q[pi,j],
                            raw_gap=raw[pi,i]-raw[pi,j],min_records=min((low+high)[pi,i],(low+high)[pi,j]),
                            pred_gap=expit(eta[pi,i])-expit(eta[pi,j])))
                results.append(dict(cutoff=cutoff,beta=beta,scenario=scenario,plots=np.isfinite(perplot).sum(),
                    pair_plots=np.isfinite(pair).sum(),species=len(species),positive_cells=valid.sum(),
                    logloss=np.nanmean(perplot),gap_mae=np.nanmean(pair)))
                byplot.extend(dict(cutoff=cutoff,beta=beta,scenario=scenario,plot=place,logloss=l,gap_mae=v,
                    positive_species=n) for place,l,v,n in zip(plots,perplot,pair,valid.sum(1)))
            rng=np.random.default_rng(SEED)
            for blocking in ["all_plots","height_halves"]:
                # Preserve the paired insect orders and both layers in each plot.
                heights=layers["ground"].Mean_tree_height_m.to_numpy()
                blocks=[np.arange(len(plots))] if blocking=="all_plots" else [np.flatnonzero(heights<=np.median(heights)),np.flatnonzero(heights>np.median(heights))]
                orders=np.tile(np.arange(len(plots)),(N_PERM,1))
                for idx in blocks:
                    orders[:,idx]=idx[np.argsort(rng.random((N_PERM,len(idx))),axis=1)]
                sims=base+beta*(logratio[orders]@weight.T)
                ll,err=compute(sims,low,high)
                for metric,sim,actual in zip(["logloss","gap_mae"],[ll,err],compute(setting["plot_prey"],low,high)):
                    values=np.nanmean(sim,axis=-1);observed=np.nanmean(actual)
                    nulls.append(dict(cutoff=cutoff,beta=beta,shuffle=blocking,metric=metric,observed=observed,
                        permutations=len(values),null_mean=values.mean(),percent_as_good_or_better=100*(1+sum(values<=observed+1e-12))/(1+len(values))))
            # Enumerate all diet assignments for these same species; no evolutionary significance assumed.
            diet=list(permutations(range(len(species))))
            ds=[compute(base+beta*logratio@weight[list(order)].T,low,high) for order in diet]
            for j,metric in enumerate(["logloss","gap_mae"]):
                values=np.array([np.nanmean(d[j]) for d in ds])
                nulls.append(dict(cutoff=cutoff,beta=beta,shuffle="species_diet_labels",metric=metric,observed=values[0],
                    permutations=len(values),null_mean=values.mean(),percent_as_good_or_better=100*np.mean(values<=values[0]+1e-12)))
    for name,rows in [("resource_scores",results),("resource_by_plot",byplot),("resource_shuffles",nulls),
                      ("resource_roster",rosters),("resource_by_species",species_results),("resource_pairs",pair_results)]:
        pd.DataFrame(rows).to_csv(HERE/(name+".csv"),index=False,float_format="%.10g")


if __name__=="__main__":
    run()
