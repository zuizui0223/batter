"""Test selection by sampling threshold and transfer without held layer margins."""
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from observed import association, permutation, rotation
from separation import HERE, KEY, VEGETATION, inputs, weights, write

MODELS = {"call_interaction":"call","wing_interaction":"wing","traits_canopy_profile":"control","BM":"BM"}


def threshold():
    data = pd.read_csv(HERE/"observations.csv.gz")
    panel, kernel = inputs()
    traits = panel.drop_duplicates("species").set_index("species")
    sites = panel.drop_duplicates("forest").set_index("forest")
    five = data[data.cutoff.eq(5)].dropna(subset=["plant"])
    ten = data[data.cutoff.eq(10)].dropna(subset=["plant"])
    shared = five.merge(ten, on=KEY, validate="one_to_one")
    assert len(shared)==len(ten)
    for c in ["observed","null","residual","z","pf","wing","plant","profile"]:
        assert np.allclose(shared[c+"_x"],shared[c+"_y"],atol=1e-11)
    names = set(ten.a)|set(ten.b)
    pairs = five.merge(ten[["a","b"]].drop_duplicates(),on=["a","b"],validate="many_to_one")
    rows = []
    for name,g in [("five",five),("five_ten_species",five[five.a.isin(names)&five.b.isin(names)]),
                   ("five_ten_dyads",pairs),("ten",ten)]:
        phy = rotation(g,traits,kernel)
        rows.append(dict(scope=name, **association(g,"profile"),p_forest=permutation(g,sites,"profile")["p_forest"],
                         p_bm=phy["p_bm"],bm_mean=phy["expected_bm"],df=phy["residual_df"]))
    write(pd.DataFrame(rows),"threshold_composition.csv")


def unconditional():
    s = pd.read_csv(HERE/"forecast_support.csv.gz")
    s = s[(s.roster=="full") & s.split.isin(["two","five"]) & (s.donor_rank!=0)]
    merge = ["cutoff","split",*KEY]
    rows = []
    for source in ["predictions","precision_predictions"]:
        d = pd.read_csv(VEGETATION/"layer_overlap"/(source+".csv.gz"))
        d = d[(d.target=="change") & d.model.isin(MODELS)].copy()
        d["model"] = d.model.map(MODELS)
        d["split"] = d.holdout.map({"individual":"two","five_together":"five"})
        d = s.merge(d, on=merge, validate="one_to_many")
        check = s[s.cutoff.isin(d.cutoff.unique())]
        assert len(d)==len(check)*d.model.nunique()
        for (cutoff,split), block in d.groupby(["cutoff","split"]):
            for label, g in [("all_training_ranks",block),("same_as_conditional",block[block.donor_scorable])]:
                for metric in ["crps","direction_brier"]:
                    v = g.pivot(index=KEY,columns="model",values=metric).reset_index()
                    assert not v.isna().any().any()
                    w = weights(v)
                    for ref in ["control","BM","wing"]:
                        if ref not in v:
                            continue
                        dyads = v.assign(gain=v[ref]-v["call"]).groupby(["s1","s2","a","b"]).gain.mean()
                        edges = dyads.groupby(["s1","s2"]).mean().reset_index()
                        site = pd.concat([edges.groupby(k).gain.agg(list).explode().rename_axis("forest")
                                          for k in ("s1","s2")]).astype(float).groupby("forest").mean()
                        assert np.isclose(site.mean(),w@(v[ref]-v["call"]))
                        rows.append(dict(draws=4096 if source=="precision_predictions" else 2048,
                                         cutoff=cutoff,split=split,scope=label,metric=metric,baseline=ref,
                                         forests=len(site),improved=(site>1e-12).sum(),dyads=len(v[["a","b"]].drop_duplicates()),
                                         tables=len(v),baseline_loss=w@v[ref],call_loss=w@v["call"],gain=site.mean()))
    write(pd.DataFrame(rows),"unknown_layer_totals.csv")


if __name__ == "__main__":
    with threadpool_limits(1):
        threshold()
        unconditional()
