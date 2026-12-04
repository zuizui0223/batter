"""Local learning curves on fixed dyads and the decomposition of proper scores."""
from math import comb

import numpy as np
import pandas as pd

from common import KEY, OUT, site_scores, weights, write


def evaluate(draws):
    d = pd.read_csv(OUT/f"held_{draws}.csv.gz")
    assert not d.duplicated(KEY+["donors"]).any()
    keys = KEY+["known_atlantic"]
    fields = ["control","call","call_absolute","call_spread","call_squared","call_brier","control_brier","mean_tip_distance"]
    out, sites = [], []
    by_number = d.groupby(["number",*keys])[fields].mean()
    baseline = by_number.loc[0]
    for number,raw in d.groupby("number"):
        assert raw.groupby(keys).size().eq(comb(6,number)).all()
        g = by_number.loc[number].copy()
        assert baseline.index.equals(g.index)
        g["call_gain"] = baseline.call-g.call
        g["control_gain"] = baseline.control-g.control
        g["interaction_gain"] = g.control-g.call
        g["accuracy_gain"] = baseline.call_absolute-g.call_absolute
        g["spread_change"] = g.call_spread-baseline.call_spread
        g["squared_gain"] = baseline.call_squared-g.call_squared
        g["brier_gain"] = baseline.call_brier-g.call_brier
        assert np.allclose(g.call_gain,g.accuracy_gain+g.spread_change,atol=1e-10)
        g = g.reset_index()
        for scope, subset in [("all",g)]+[(str(i),s) for i,s in g.groupby("known_atlantic")]:
            vals = site_scores(subset,[*fields,"call_gain","control_gain","interaction_gain","accuracy_gain",
                                       "spread_change","squared_gain","brier_gain"])
            out.append(dict(draws=draws,number=number,atlantic_species=scope,forests=len(vals),
                            tables=len(subset),dyads=len(subset[["a","b"]].drop_duplicates()),
                            improved=(vals.call_gain>1e-12).sum(),interaction_wins=(vals.interaction_gain>1e-12).sum(),
                            **vals.mean().to_dict()))
            sites.append(vals.reset_index().assign(draws=draws,number=number,atlantic_species=scope))
    return pd.DataFrame(out),pd.concat(sites,ignore_index=True)


def matching_diagnostics():
    runs = pd.read_csv(OUT/"matched_runs.csv.gz")
    # Per-edge scores already average conditions within dyads, with equal dyad weights.
    by_edge = runs.groupby(["case","origin","repeat","model","s1","s2"]).crps.mean().unstack("model").reset_index()
    by_edge["gain"] = by_edge.control-by_edge.call
    unit = ["case","origin","repeat"]
    forest = pd.concat([by_edge.rename(columns={col:"forest"})[[*unit,"forest","call","control","gain"]]
                        for col in ["s1","s2"]]).groupby([*unit,"forest"]).mean().reset_index()
    merged = forest.groupby(["case","origin","forest"])[["gain","call","control"]].mean().reset_index()
    write(merged,"match_forests.csv")
    write(forest.groupby(unit)[["gain","call","control"]].mean().reset_index(),"match_repeats.csv")
    inventory = pd.read_csv(OUT/"matched_training.csv.gz")
    by_sp = inventory.groupby(["triple","species","origin"]).quota.sum().unstack()
    assert by_sp.local.equals(by_sp.atlantic)
    counts = by_sp.reset_index().groupby("triple").agg(species=("species","size"),captures=("local","sum"))
    write(counts.reset_index(),"matched_budgets.csv")


def main():
    out = [evaluate(n) for n in [1024,2048]]
    write(pd.concat([v[0] for v in out],ignore_index=True),"curve.csv")
    write(pd.concat([v[1] for v in out],ignore_index=True),"curve_forests.csv.gz")
    matching_diagnostics()


if __name__=="__main__":
    main()
