"""Independent forest forecasts of observed layer separation between supported sister species."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import expit

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "resource_climate_layers"
sys.path.insert(0,str(BASE))
import layers


def main():
    pairs = pd.read_csv(HERE/"sisters.csv")
    f,t,cov = layers.inputs()
    obs, scores = [], []
    for pair in pairs.itertuples():
        sps = [pair.a,pair.b]
        candidate = f[f.species.isin(sps)]
        for (method, forest), g in candidate.groupby(["method","forest"]):
            if len(g) != 2:
                continue
            g = g.set_index("species").loc[sps].reset_index()
            n = g.high + g.low
            if n.min() < 1:
                continue
            rates = g.high / (g.high + g.low*g.effort_ratio)
            smoothed = layers.equal_effort_obs(g)
            gap = abs(smoothed.iloc[1] - smoothed.iloc[0])
            key = dict(method=method,forest=forest,a=pair.a,b=pair.b)
            obs.append(dict(**key, min_count=n.min(),sister_trees=pair.sister_trees,
                            both_markers=min(pair.markers_a,pair.markers_b)>0,
                            age_ma=pair.age_ma,overlap=pair.overlap,jaccard=pair.jaccard,
                            low_a=g.low.iloc[0],high_a=g.high.iloc[0],low_b=g.low.iloc[1],
                            high_b=g.high.iloc[1],effort_ratio=g.effort_ratio.iloc[0],
                            raw_upper_a=rates.iloc[0],raw_upper_b=rates.iloc[1], observed_gap=gap))
            for cutoff in [5,10]:
                if n.min() < cutoff:
                    continue
                for suite,eco in [("diet",layers.FOOD),("full",layers.SUITES[method]["joint"])]:
                    cohort = layers.eligible(f,method,eco,cutoff)
                    held = cohort[cohort.forest.eq(forest) & cohort.species.isin(sps)]
                    for exclude in [False,True]:
                        train = cohort[~cohort.forest.eq(forest)]
                        if exclude:
                            train = train[~train.species.isin(sps)]
                        record = dict(**key,suite=suite,cutoff=cutoff,exclude_test_species=exclude,
                                      held_species=len(held), train_species=train.species.nunique(),
                                      train_forests=train.forest.nunique(), observed_gap=gap)
                        if len(held)!=2 or train.species.nunique()<3 or train.forest.nunique()<2:
                            scores.append(dict(**record,model="unscorable",predicted_gap=np.nan,absolute_error=np.nan))
                            continue
                        assert set(train.forest).isdisjoint(held.forest)
                        assert not exclude or set(train.species).isdisjoint(held.species)
                        for model in ["planar","phylogeny_mass","ecology","interaction"]:
                            pred = 0.
                            if model != "planar":
                                p = expit(layers.fitted(train,model,eco,cov)(held))
                                pred = abs(p[0]-p[1])
                            scores.append(dict(**record,model=model,predicted_gap=pred,absolute_error=abs(gap-pred)))
    pd.DataFrame(obs).to_csv(HERE/"observed_sisters.csv",index=False,float_format="%.10g")
    pd.DataFrame(scores).to_csv(HERE/"sister_forecasts.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    main()
