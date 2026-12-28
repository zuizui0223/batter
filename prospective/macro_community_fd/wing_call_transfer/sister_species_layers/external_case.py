"""A separately sourced capture landscape for the Phyllostomus sister contrast."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import expit

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"resource_climate_layers"))
import layers

SPECIES=["phyllostomus_elongatus","phyllostomus_hastatus"]


def main():
    data=pd.read_csv(HERE/"amana_capture_sisters.csv")
    assert data.loc[~data.upper_sampled,["elongatus_high","hastatus_high"]].isna().all().all()
    paired=data.loc[data.upper_sampled]
    f,t,cov=layers.inputs()
    focal=f[f.method.eq("capture") & f.forest.eq("BDFFP") & f.species.isin(SPECIES)]
    focal=focal.set_index("species").loc[SPECIES].reset_index()
    assert len(focal)==2
    # Use the same climate representative as the forest acoustic study in this reserve.
    source=f.loc[f.forest.eq("Amana"),["temp","rain"]].drop_duplicates()
    assert len(source)==1
    bdffp=layers.equal_effort_obs(focal).to_numpy()
    rows=[]
    for habitat,sub in [("all_paired",paired),("terra_firme",paired[paired.habitat.eq("terra_firme")])]:
        held=focal.copy()
        held["low"]=[sub.elongatus_low.sum(),sub.hastatus_low.sum()]
        held["high"]=[sub.elongatus_high.sum(),sub.hastatus_high.sum()]
        held["effort_ratio"]=3/10
        held["forest"]="Amana"
        held["temp"],held["rain"]=source.iloc[0]
        held=layers.climate_deviation(held)
        observed=layers.equal_effort_obs(held).to_numpy()
        target=observed[1]-observed[0]
        for exclude in [False,True]:
            train=layers.eligible(f,"capture",layers.FOOD,5)
            train=train[~train.forest.eq("Amana")]
            if exclude:
                train=train[~train.species.isin(SPECIES)]
            for model in ["planar","BDFFP_observed","phylogeny_mass","ecology","interaction"]:
                if exclude and model=="BDFFP_observed":
                    continue
                if model=="planar":
                    pred=0.
                elif model=="BDFFP_observed":
                    pred=bdffp[1]-bdffp[0]
                else:
                    p=expit(layers.fitted(train,model,layers.FOOD,cov)(held))
                    pred=p[1]-p[0]
                rows.append(dict(habitat=habitat,exclude_test_species=exclude,model=model,
                                 lower_elongatus=int(held.low.iloc[0]),upper_elongatus=int(held.high.iloc[0]),
                                 lower_hastatus=int(held.low.iloc[1]),upper_hastatus=int(held.high.iloc[1]),
                                 upper_lower_effort=3/10,upper_elongatus_equal=observed[0],
                                 upper_hastatus_equal=observed[1],observed_signed_gap=target,
                                 predicted_signed_gap=pred,signed_gap_error=abs(pred-target),
                                 separation_error=abs(abs(pred)-abs(target))))
    pd.DataFrame(rows).to_csv(HERE/"external_forecasts.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    main()
