"""Cross-forest rank/reversal tests with fold-specific profile scaling."""
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from profiles import OUT, BASE, write
sys.path.insert(0, str(OUT.parent))
from rank_forecast import ConditionalTable, contrast, inputs, normal_grid, reference_orders, sample
from layer_sdm import EXTERNAL, TRAITS, make_predictor

SCENARIOS = [
    ("primary",5,"profile"), ("ten_captures",10,"profile"),
    ("alternate_heights",5,"alternative"), ("neighborhood",5,"neighborhood"),
    ("measured_traits",5,"profile"),
]
MODELS = {
    "BM": ("BM", False, ()),
    "profile_BM": ("BM", True, ()),
    "canopy_BM": ("canopy_BM", False, ()),
    "canopy_profile_BM": ("canopy_BM", True, ()),
    "traits_canopy": ("canopy_traits", False, ()),
    "traits_canopy_profile": ("canopy_traits", True, ()),
    "traits_canopy_profile_interaction": ("canopy_traits", True, TRAITS),
    "wing_interaction": ("canopy_traits", True, ["log_AR"]),
    "call_interaction": ("canopy_traits", True, ["log_PF"]),
}
COMPARISONS = [("profile_BM","BM"),("canopy_profile_BM","canopy_BM"),
               ("traits_canopy_profile","traits_canopy"),
               ("traits_canopy_profile_interaction","traits_canopy_profile"),
               ("traits_canopy_profile_interaction","BM")]


def matched(field, cutoff, column, trait_roster):
    panel = field.dropna(subset=[column] + (TRAITS if trait_roster else []))
    return sample(panel, cutoff).assign(vegetation=lambda f: f[column])


def evaluate(panel, kernel, scenario, trait_roster, models=None, trait_columns=None, excluded_genus=None):
    if models is None:
        models = ["BM","profile_BM","canopy_BM","canopy_profile_BM"]
        if trait_roster:
            models += ["traits_canopy","traits_canopy_profile","traits_canopy_profile_interaction"]
    rows = []
    nodes, weights = normal_grid()
    for split in ["one_forest","five_together"]:
        forests = sorted(set(panel.forest) if split == "one_forest" else set(panel.forest)&EXTERNAL)
        for forest in forests:
            excluded = {forest} if split == "one_forest" else EXTERNAL
            train = panel[~panel.forest.isin(excluded)]
            test = panel[panel.forest == forest]
            if excluded_genus is not None:
                test = test[test.species.str.split("_").str[0] == excluded_genus]
                test = test[test.groupby("condition").species.transform("size")>=2]
                if test.empty:
                    continue
            ref = reference_orders(train)
            if excluded_genus is not None:
                train = train[train.species.str.split("_").str[0] != excluded_genus]
                train = train[train.groupby(["forest","condition"]).species.transform("size")>=2]
                assert train.forest.nunique()>=2 and set(train.species).isdisjoint(test.species)
            in_range = train.vegetation.min() <= test.vegetation.iat[0] <= train.vegetation.max()
            fits = {}
            for model in models:
                base, use_profile, interact = MODELS[model]
                fits[model] = make_predictor(train, kernel, base, trait_columns=trait_columns,
                                             profile_column="vegetation" if use_profile else None,
                                             profile_traits=interact)
            for condition,g in test.groupby("condition"):
                assert g.effort_ratio.nunique() == 1 and g.species.is_monotonic_increasing
                moments = {m: fit(g, joint=True) for m,fit in fits.items()}
                for i,j in combinations(range(len(g)),2):
                    a,b = g.iloc[i],g.iloc[j]
                    table = ConditionalTable(int(a.records),int(b.records),int(a.high+b.high),int(b.high))
                    if len(table.x) < 2:
                        continue
                    dyad = (a.species,b.species)
                    nref, direction = 0, 0
                    if dyad in ref.index:
                        nref, gap = ref.loc[dyad]
                        direction = int(np.sign(gap)) if abs(gap)>1e-12 else 0
                    effects = {m:contrast(mu,cov,i,j) for m,(mu,cov) in moments.items()}
                    effects["flat"] = (0.,0.)
                    for model,(delta, sd) in effects.items():
                        prob, loss, _ = table.predict(delta, sd, nodes, weights)
                        reverse = prob[1-direction] if direction else np.nan
                        reversed_obs = int(table.observed_sign == -direction) if direction else np.nan
                        rows.append((scenario,split,forest,condition,*dyad,model,train.forest.nunique(),
                                     in_range,nref,direction,table.observed_sign,delta,sd,*prob,
                                     loss,reverse,reversed_obs,(reverse-reversed_obs)**2))
    return pd.DataFrame(rows,columns=("scenario holdout forest condition a b model training_forests "
                                      "in_range donor_forests donor_sign observed_sign log_odds sd "
                                      "p_a p_tie p_b rank_brier p_reverse reversed reverse_brier").split())


def aggregate(d, comparisons=COMPARISONS):
    keys = ["scenario","holdout","model","forest","in_range"]
    metrics = ["rank_brier","reverse_brier","p_reverse","reversed"]
    pairs = d.groupby(keys+["a","b"])[metrics].mean().reset_index()
    sites = pairs.groupby(keys).agg(pairs=("a","size"), eligible=("reverse_brier","count"),
                                    **{m:(m,"mean") for m in metrics}).reset_index()
    contrasts = []
    for (scenario,split),g in sites.groupby(["scenario","holdout"]):
        for this,base in comparisons:
            if this not in set(g.model):
                continue
            left = g[g.model==this].set_index("forest")
            right = g[g.model==base].set_index("forest").loc[left.index]
            assert (left[["eligible","pairs","in_range"]] == right[["eligible","pairs","in_range"]]).all().all()
            for scope, keep in [("all",np.ones(len(left),dtype=bool)),("inside_training_range",left.in_range)]:
                l,r = left.loc[keep],right.loc[keep]
                if l.empty:
                    continue
                rg = r.rank_brier-l.rank_brier
                vg = (r.reverse_brier-l.reverse_brier).dropna()
                contrasts.append((scenario,split,scope,this,base,len(l),len(vg),l.pairs.sum(),l.eligible.sum(),
                                  rg.mean(),(rg>1e-12).sum(),vg.mean(),(vg>1e-12).sum(),
                                  r.reverse_brier.mean(),l.reverse_brier.mean(),r.rank_brier.mean(),l.rank_brier.mean()))
    cols = ("scenario holdout scope model baseline forests reference_forests pair_forests reference_pair_forests "
            "rank_gain rank_improved reverse_gain reverse_improved reverse_baseline reverse_model rank_baseline rank_model").split()
    return sites,pd.DataFrame(contrasts,columns=cols)


def prepared():
    field, kernel = inputs()
    profiles = pd.read_csv(OUT/"sites.csv")[["forest","profile","alternative","neighborhood"]]
    field = field.merge(profiles,on="forest",validate="many_to_one")
    traits = pd.read_csv(BASE.parent.parent/"sister_vertical_contact/macro_traits/conenna_species.csv").set_index("species")
    for col,t in zip(TRAITS,["aspect.ratio","peak.f"]):
        field[col] = np.log(field.species.map(traits[t].where(traits[t]>0)))
    return field, kernel


def main():
    field, kernel = prepared()
    results = []
    for name,n,col in SCENARIOS:
        trait_roster = name=="measured_traits"
        frame = matched(field,n,col,trait_roster)
        results.append(evaluate(frame,kernel,name,trait_roster))
        print(name, "done", flush=True)
    predictions = pd.concat(results,ignore_index=True)
    forests, scores = aggregate(predictions)
    write(predictions,"held_predictions.csv.gz")
    write(forests,"held_forests.csv")
    write(scores,"contrasts.csv")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
