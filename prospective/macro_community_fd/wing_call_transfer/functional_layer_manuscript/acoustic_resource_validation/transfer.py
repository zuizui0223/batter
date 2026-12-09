"""Frozen species/forest holdouts; matched call ablations and exact error decomposition."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import expit

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from forest_validation import data,layers

METADATA=["tip","log_adult_mass_g",*layers.FLIGHT,*layers.VOICE,*layers.CLIMATE,*layers.PREY]
MODEL_NAMES=dict(zip(layers.VOICE,["frequency","duration","bandwidth"]))


def target_rows(core):
    meta=core.drop_duplicates("species").set_index("species")[METADATA]
    italy=pd.read_csv(HERE/"italy_passes.csv").query("exact_species").copy()
    italy["species"]=italy.taxon.str.lower().str.replace(" ","_")
    italy=italy.groupby(["species","layer"]).passes.sum().unstack().rename(columns={"ground":"low","canopy":"high"})
    carolina=pd.read_csv(HERE.parent.parent/"multicontinent_observed_strata/records.csv").query("study=='Menzel'").set_index("species")
    carolina=carolina[["lower","upper"]].rename(columns={"lower":"low","upper":"high"})
    region=pd.read_csv(HERE.parent.parent/"multicontinent_observed_strata/regional_calls.csv").set_index("species")
    local=carolina.join(meta)
    for label,values in [("log_PF",region.PF),("log_duration",region.duration),("log_Band",region.high_khz-region.low_khz)]:
        local[label]=np.log(values)
    for name,f,continent,unit in [("Apennines",italy.join(meta),"Europe","count"),
                                   ("South_Carolina",carolina.join(meta),"North_America","rate"),
                                   ("South_Carolina_regional_calls",local,"North_America","rate")]:
        yield f.reset_index().assign(forest=name,continent=continent,source="extension",effort_ratio=1.,unit=unit)


def evaluate(test,eta):
    rate=test.unit.iat[0]=="rate"
    obs=test.high/(test.high+test.low) if rate else layers.equal_effort_obs(test)
    obs=np.asarray(obs)
    prob=expit(eta)
    err=prob-obs
    mean_error=err.mean()**2
    centered=((err-err.mean())**2).mean()
    assert np.isclose((err**2).mean(),mean_error+centered)
    ij=np.triu_indices(len(obs),1)
    gap=np.abs(err[ij[0]]-err[ij[1]]).mean()
    e=eta+np.log(test.effort_ratio.to_numpy())
    unadjusted=(test.high/(test.high+test.low)).to_numpy()
    return dict(brier_allocation=(err**2).mean(),mean_bias_sq=mean_error,centered_mse=centered,
                gap_mae=gap,logloss=np.mean(np.logaddexp(0,e)-unadjusted*e),pred_mean=prob.mean(),
                obs_mean=obs.mean())


def run():
    rows,cov=data()
    rows=rows[rows.method.eq("acoustic")].copy().assign(unit="count")
    targets=[g for _,g in rows.groupby("forest")]+list(target_rows(rows))
    specs={"wing":[],"all":layers.VOICE}
    for col,short in MODEL_NAMES.items():
        specs[short]=[col]
        specs["without_"+short]=[c for c in layers.VOICE if c!=col]
    known=["tip","log_adult_mass_g",*layers.FLIGHT,*layers.VOICE]
    summaries=[];pred=[];coverage=[]
    for target in targets:
        name=target.forest.iat[0]
        rate=target.unit.iat[0]=="rate"
        for cutoff in [5,10]:
            pool=target if rate else target[target.high+target.low>=cutoff]
            test=pool.dropna(subset=known).sort_values("species").copy()
            for split in ["forest","continent"]:
                train=rows[(rows.source=="core")&(rows.forest!=name)&(~rows.species.isin(test.species))&
                           (rows.high+rows.low>=cutoff)].dropna(subset=known)
                if split=="continent":
                    train=train[train.continent.ne(target.continent.iat[0])]
                train=train.sort_values(["forest","species"])
                assert not set(test.species)&set(train.species) and name not in set(train.forest)
                key=dict(forest=name,source=target.source.iat[0],split=split,cutoff=cutoff)
                eligible=len(test)>=2 and train.species.nunique()>=3 and train.forest.nunique()>=2
                coverage.append(dict(**key,available=len(pool),test=len(test),train_species=train.species.nunique(),
                    train_forests=train.forest.nunique(),eligible=eligible,excluded="|".join(sorted(set(pool.species)-set(test.species))),
                    train_forest_names="|".join(sorted(train.forest.unique())),test_names="|".join(test.species)))
                if not eligible:
                    continue
                physical=["log_adult_mass_g",*layers.FLIGHT,*layers.VOICE]
                lo,hi=train[physical].min(),train[physical].max()
                outside=(test[physical].lt(lo)|test[physical].gt(hi)).any(axis=1)
                ctr=train.assign(q=layers.equal_effort_obs(train)).groupby("forest").q.mean().mean()
                for domain in ["original","bounded"]:
                    scored=test.copy()
                    if domain=="bounded":
                        scored[physical]=test[physical].clip(lo,hi,axis=1)
                    models={"training_mean":np.full(len(test),np.log(ctr/(1-ctr)))}
                    for model,cols in specs.items():
                        models[model]=layers.fitted(train,"ecology",layers.FLIGHT+cols,cov)(scored)
                    for model,eta in models.items():
                        result=evaluate(test,eta)
                        summaries.append(dict(**key,domain=domain,model=model,n_species=len(test),out_of_range=int(outside.sum()),**result))
                        if domain=="original" and model in ("all","wing","training_mean"):
                            for (_,sp),q in zip(test.iterrows(),expit(eta)):
                                pred.append(dict(**key,model=model,species=sp.species,low=sp.low,high=sp.high,
                                        effort_ratio=sp.effort_ratio,unit=sp.unit,pred_upper=q,peak_khz=np.exp(sp.log_PF),
                                        rank_moth=sp.rank_lepidoptera,rank_fly=sp.rank_diptera))
    score=pd.DataFrame(summaries)
    for name,f in [("component_scores",score),("holdout_coverage",pd.DataFrame(coverage)),("species_predictions",pd.DataFrame(pred))]:
        f.to_csv(HERE/(name+".csv"),index=False,float_format="%.12g")
    old=pd.read_csv(HERE.parent/"scores.csv").query("method=='acoustic' and baseline=='wing' and trait=='calls' and endpoint=='activity'")
    orig=score[(score.domain=="original")&(score.model=="all")&(score.source!="extension")]
    matched=orig.merge(old,on=["forest","cutoff","split","source"],validate="one_to_one")
    assert len(matched)==len(old)==len(orig)
    assert np.allclose(matched.gap_mae,matched.model_signed_gap_mae,atol=5e-8)
    assert np.allclose(matched.logloss,matched.model_logloss,atol=5e-8)
    print(f"{len(matched)} previous comparisons reproduced; {len(score)} forest-model specifications.")


if __name__=="__main__":
    run()
