"""Compare forecasts for the size and direction of separation in geographically held-out forests."""
from itertools import combinations, product

import numpy as np
import pandas as pd
from scipy.special import softmax
from threadpoolctl import threadpool_limits

from separation import (ATLANTIC, EXTERNAL, KEY, contrasts, inputs, make_predictor, normal_grid,
                        probability, reference_orders, sample, scores, table, weights, write)

FULL = {"BM": (), "control": (), "call": ("log_PF",), "wing": ("log_AR",)}
MATCHED = {**FULL, "diet": ("plant",), "wing_diet": ("log_AR","plant"), "joint": ("log_AR","plant","log_PF")}


def forest_designs(forests):
    for pair in combinations(sorted(forests), 2):
        yield "two", pair, [pair]
    for name, region in [("five", EXTERNAL), ("atlantic", ATLANTIC), ("other_eight", forests-ATLANTIC)]:
        held = sorted(forests & region)
        yield name, held, list(combinations(held, 2))


def forecast(panel, kernel, roster, cutoff):
    nodes, quadrature = normal_grid()
    frame = sample(panel.dropna(subset=["plant"]) if roster == "diet_matched" else panel, cutoff)
    frame = frame.assign(vegetation=frame.profile)
    cols, models = (["log_AR","log_PF","plant"], MATCHED) if roster=="diet_matched" else (["log_AR","log_PF"], FULL)
    groups = {s:{c:g.set_index("species", drop=False) for c,g in v.groupby("condition")} for s,v in frame.groupby("forest")}
    details, support = [], []
    for split, held, sitepairs in forest_designs(set(groups)):
        train = frame[~frame.forest.isin(held)]
        donors = reference_orders(train)
        fits = {m:make_predictor(train, kernel, "BM" if m=="BM" else "canopy_traits",
                                 cols, profile_column=None if m=="BM" else "vegetation", profile_traits=inter)
                for m, inter in models.items()}
        for s1,s2 in sitepairs:
            for (c1,g1),(c2,g2) in product(groups[s1].items(),groups[s2].items()):
                names = sorted(set(g1.index)&set(g2.index))
                if len(names)<2:
                    continue
                pairs = list(combinations(range(len(names)), 2))
                query = pd.concat([g1.loc[names], g2.loc[names]], ignore_index=True)
                moments = {m:contrasts(fit, query, pairs) for m,fit in fits.items()}
                assert np.allclose(moments["BM"], [0.,np.sqrt(2)], atol=1e-9)
                for pos,(i,j) in enumerate(pairs):
                    a,b = names[i], names[j]
                    t,delta,stable,sign = table([g1.loc[a],g1.loc[b],g2.loc[a],g2.loc[b]])
                    ref = donors.loc[(a,b)] if (a,b) in donors.index else None
                    donor = int(np.sign(ref["mean"])) if ref is not None and abs(ref["mean"])>1e-12 else 0
                    primary = stable.any() and np.ptp(delta[stable])>1e-12
                    unselected = donor!=0 and np.ptp(delta)>1e-12
                    key = dict(roster=roster,cutoff=cutoff,split=split,s1=s1,s2=s2,c1=c1,c2=c2,a=a,b=b)
                    support.append(dict(**key,training_forests=train.forest.nunique(),training_species=train.species.nunique(),
                                        donor_forests=0 if ref is None else int(ref["size"]),donor_rank=donor,
                                        both_match_donor=bool(stable.any() and sign==donor),
                                        observed_stable=stable.any(),stable_scorable=primary,donor_scorable=unselected,
                                        profiles_in_training_range=query.profile.between(train.profile.min(),train.profile.max()).all()))
                    if not (primary or unselected):
                        continue
                    orientation = -donor*(g1.loc[b,"log_PF"]-g1.loc[a,"log_PF"])*(g2.profile.iat[0]-g1.profile.iat[0])
                    neutral = softmax(t.log_coef)
                    for m, arr in moments.items():
                        prob = probability(t,*arr[pos],nodes,quadrature)
                        assert np.isclose(prob.sum(),1)
                        for endpoint, eligible, mask in [("stable",primary,stable),("donor",unselected,np.ones(len(delta),bool))]:
                            if eligible:
                                crps,brier = scores(delta,mask,t.observation,prob)
                                details.append(dict(**key,endpoint=endpoint,model=m,crps=crps,brier=brier,
                                                    donor_aligned_excess=np.sign(orientation)*(delta[t.observation]-neutral@delta)
                                                    if endpoint=="donor" else np.nan))
    return pd.DataFrame(details),pd.DataFrame(support)


def summarize(pred):
    summaries, locations = [], []
    for (roster,cutoff,split,endpoint), group in pred.groupby(["roster","cutoff","split","endpoint"]):
        key = dict(roster=roster,cutoff=cutoff,split=split,endpoint=endpoint)
        compare = [("call","control"),("call","wing"),("call","BM"),("control","BM"),("wing","control")]
        if roster=="diet_matched":
            compare += [("diet","control"),("wing_diet","control"),("joint","wing_diet"),("joint","BM")]
        for metric in ["crps","brier"]:
            values = group.pivot(index=KEY,columns="model",values=metric).dropna().reset_index()
            if values.empty:
                continue
            local = values.groupby(["s1","s2","a","b"])[group.model.unique()].mean().groupby(["s1","s2"]).mean().reset_index()
            by_site = pd.concat([local.set_index(col).drop(columns=[other]).rename_axis("forest")
                                 for col,other in [("s1","s2"),("s2","s1")]]).groupby("forest").mean()
            w = weights(values)
            for model, baseline in compare:
                gain = by_site[baseline] - by_site[model]
                assert np.isclose(gain.mean(), w @ (values[baseline]-values[model]))
                summaries.append(dict(**key,metric=metric,model=model,baseline=baseline,forests=len(gain),
                                      edges=len(local),dyads=len(values[["a","b"]].drop_duplicates()),tables=len(values),
                                      baseline_loss=by_site[baseline].mean(),model_loss=by_site[model].mean(),
                                      gain=gain.mean(),improved=(gain>1e-12).sum()))
                for s, val in gain.items():
                    locations.append(dict(**key,metric=metric,model=model,baseline=baseline,forest=s,gain=val))
    return pd.DataFrame(summaries),pd.DataFrame(locations)


def main():
    panel, kernel = inputs()
    pred, support = [], []
    for cutoff in [5,10]:
        for roster in ["full","diet_matched"]:
            values, coverage = forecast(panel,kernel,roster,cutoff)
            pred.append(values)
            support.append(coverage)
            print(cutoff,roster,len(coverage),len(values),flush=True)
    pred = pd.concat(pred,ignore_index=True)
    support = pd.concat(support,ignore_index=True)
    result,sites = summarize(pred)
    write(pred,"forecast_scores.csv.gz")
    write(support,"forecast_support.csv.gz")
    write(result,"transfer_summary.csv")
    write(sites,"transfer_forests.csv.gz")
    checks = []
    for keys, g in support.groupby(["roster","cutoff","split"]):
        ref = g[g.donor_scorable]
        if ref.empty:
            continue
        target = pred[(pred.roster==keys[0])&(pred.cutoff==keys[1])&(pred.split==keys[2])&
                      (pred.endpoint=="donor")&(pred.model=="BM")]
        checks.append(dict(roster=keys[0],cutoff=keys[1],split=keys[2],tables=len(ref),
                           dyads=len(ref[["a","b"]].drop_duplicates()),match_both=weights(ref)@ref.both_match_donor,
                           aligned_excess=weights(target)@target.donor_aligned_excess,
                           profiles_in_range=weights(ref)@ref.profiles_in_training_range))
    write(pd.DataFrame(checks),"donor_checks.csv")


if __name__ == "__main__":
    with threadpool_limits(1):
        main()
