"""Check archived rank probabilities using GLS with explicit forest-by-strategy intercepts.

This calculation operates on the panel covariance directly. It does not call the contrast
construction, covariance update, or prediction functions in analyze.py.
"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import ndtr
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
sys.path.insert(0, str(PAPER / "niche_complementarity"))
from complementarity import field_roster, measurements


def main():
    obs, ages = field_roster()
    bm = (1 - ages / ages.max(axis=(1, 2), keepdims=True)).mean(axis=0)
    cols = ["foraging_stratum", "dphy_plant", "dphy_vertebrate", "dphy_invertebrate"]
    labels = pd.read_csv(PAPER / "global_strategy_layers/field_match.csv")[["species", *cols]].dropna().drop_duplicates()
    labels["strategy_key"] = list(labels[cols].itertuples(index=False, name=None))
    wings = ["AR", "WL_N_m2"]
    calls = ["PF", "duration", "Band"]
    panels = obs.merge(labels[["species", "strategy_key"]], on="species",validate="many_to_one").merge(
        pd.read_csv(PAPER / "traits.csv")[["species", *wings, *calls]],on="species",validate="many_to_one")
    saved = pd.read_csv(HERE / "predictions.csv").query("admitted")
    errors = []
    for r in saved.itertuples():
        full = panels[panels.method.eq(r.method) & ((panels.low + panels.high) >= r.cutoff)]
        active = {"complete": wings+calls, "wing_available":wings, "call_available":calls}[r.roster]
        full = full[full[active].gt(0).all(axis=1)]
        train = full[full.forest.ne(r.forest)]
        if r.holdout == "forest_and_pair_species":
            train = train[~train.species.isin([r.a,r.b])]
        train = train[train.groupby(["forest","strategy_key"]).species.transform("size").ge(2)].copy()
        test = full[full.forest.eq(r.forest)].set_index("species",drop=False).loc[[r.a,r.b]]
        assert len(train.forest.unique()) == r.training_forests and train.species.nunique()==r.training_species
        all_ = pd.concat([train,test],ignore_index=True)
        ntrain = len(train)
        tip = all_.tip.to_numpy()
        n = np.minimum(30,(all_.high+all_.low).to_numpy())
        cov = 1.5 * bm[np.ix_(tip,tip)] + np.diag(.5+4/(n+1))
        intercepts = pd.get_dummies(train.groupby(["forest","strategy_key"]).ngroup(),dtype=float).to_numpy()
        y = measurements(all_,30)[0]
        label = .5 if abs(y[-2]-y[-1])<1e-12 else float(y[-2]>y[-1])
        assert label == r.observed_a_above_b and ntrain-intercepts.shape[1]==r.training_contrasts
        for model, families in [("BM",[]),("BM_wing",[wings]),("BM_call",[calls]),("BM_wing_call",[wings,calls])]:
            wanted = getattr(r,model)
            if not np.isfinite(wanted):
                continue
            v = cov.copy()
            for fam in families:
                z = np.log(train.drop_duplicates("species")[fam])
                scale = z.std(ddof=0)
                used = list(scale[scale>1e-10].index)
                x = ((np.log(all_[used])-z[used].mean())/scale[used]).to_numpy()
                v += .25/len(fam) * (x @ x.T)
            # P removes the nuisance intercepts in the inverse covariance metric.
            inv = np.linalg.inv(v[:ntrain,:ntrain])
            ix = inv @ intercepts
            proj = inv - ix @ np.linalg.solve(intercepts.T @ ix, ix.T)
            diff = v[-2,:ntrain]-v[-1,:ntrain]
            var = v[-2,-2]+v[-1,-1]-2*v[-2,-1] - diff @ proj @ diff
            pred = ndtr((diff @ proj @ y[:ntrain])/np.sqrt(var))
            errors.append(abs(pred-wanted))
    assert errors and max(errors)<1e-9
    score_error=[]
    tables = pd.read_csv(HERE / "scores.csv")
    for row in tables.itertuples():
        data = saved[(saved.method==row.method)&(saved.cutoff==row.cutoff)&
                     (saved.roster==row.roster)&(saved.holdout==row.holdout)].copy()
        data["loss"] = (data[row.model] - data.observed_a_above_b)**2
        result = data.groupby("forest").loss.mean().mean()
        score_error.append(abs(result-row.brier))
    assert max(score_error)<1e-9
    print(f"{len(errors)} probabilities checked, max absolute error {max(errors):.3g}")
    print(f"{len(score_error)} forest-balanced scores checked, max absolute error {max(score_error):.3g}")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
