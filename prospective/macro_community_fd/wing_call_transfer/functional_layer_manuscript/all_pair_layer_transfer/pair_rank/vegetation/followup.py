"""Prespecified post-primary subgroup, trait decomposition, and species influence."""
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from profiles import BASE, OUT, write
from validate_profiles import aggregate, evaluate, matched, prepared

BOTH = "traits_canopy_profile_interaction"
NEITHER = "traits_canopy_profile"
PARTIAL = ["wing_interaction","call_interaction"]
DIET = ["foraging_stratum","dphy_plant","dphy_vertebrate","dphy_invertebrate"]


def same_strategy(primary):
    strategy = pd.read_csv(BASE.parent/"global_strategy_layers/observed_species_strategy.csv").set_index("species")
    assert strategy.index.is_unique
    a = strategy[DIET].reindex(primary.a).reset_index(drop=True)
    b = strategy[DIET].reindex(primary.b).reset_index(drop=True)
    known = (a.notna() & b.notna()).all(axis=1)
    keep = known & (a == b).all(axis=1)
    scoped = primary.loc[keep.to_numpy()].assign(scenario="same_strategy")
    return scoped


def coverage(d):
    rows = []
    for (label,split),g in d.groupby(["scenario","holdout"]):
        pairs = g[["forest","a","b"]].drop_duplicates()
        ref = g[g.donor_sign!=0].drop_duplicates(["forest","a","b"])
        rows.append((label,split,len(set(g.a)|set(g.b)),g.forest.nunique(),len(pairs[["a","b"]].drop_duplicates()),
                     len(pairs),len(ref),ref.forest.nunique()))
    return pd.DataFrame(rows, columns=("scenario holdout species forests distinct_pairs pair_forests "
                                       "reference_pair_forests reference_forests").split())


def main():
    pred = pd.read_csv(OUT/"held_predictions.csv.gz")
    primary = pred[pred.scenario=="primary"].reset_index(drop=True)
    same = same_strategy(primary)
    same_sites,same_scores = aggregate(same)
    write(same_sites,"same_strategy_forests.csv")
    write(same_scores,"same_strategy_contrasts.csv")
    write(coverage(pd.concat([same,pred],ignore_index=True)),"coverage.csv")
    field,kernel = prepared()
    extra = evaluate(matched(field,5,"profile",True),kernel,"measured_traits",True,models=PARTIAL)
    extra = extra[extra.model.isin(PARTIAL)]
    original = pred[pred.scenario=="measured_traits"]
    full = pd.concat([original,extra],ignore_index=True)
    write(extra,"single_trait_predictions.csv.gz")
    comparisons = [(m,NEITHER) for m in PARTIAL+[BOTH]] + [(BOTH,m) for m in PARTIAL]
    sites,scores = aggregate(full, comparisons)
    write(sites[sites.model.isin(PARTIAL+[BOTH,NEITHER])],"single_trait_forests.csv")
    write(scores,"single_trait_contrasts.csv")
    two = original[original.model.isin([BOTH,NEITHER])]
    rows = []
    for split,g in two.groupby("holdout"):
        for name in sorted(set(g.a)|set(g.b)):
            subset = g[(g.a != name) & (g.b != name)]
            _,s = aggregate(subset,[(BOTH,NEITHER)])
            rows.append(s[s.scope=="all"].assign(omitted_species=name))
    write(pd.concat(rows,ignore_index=True),"species_influence.csv")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
