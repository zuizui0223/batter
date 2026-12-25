"""External forecasts from the legacy forests and a distribution of observed donor-forest contrasts."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from threadpoolctl import threadpool_limits

from analysis import HERE, counted, fit, save, table_gains

EXTERNAL = {"Pinkaiti","Madre_Selva","Rio_Itaya","Mocoa","Caparu"}


def external(p, fields, K):
    pairs = p[p.forest.isin(EXTERNAL)].copy()
    train = fields[~fields.forest.isin(EXTERNAL)]
    assert not EXTERNAL & set(train.forest)
    tips = dict(zip(fields.species,fields.tip))
    for model in ["BM","BM_tip"]:
        pred,_ = fit(train,K,model=="BM_tip")
        gaps = pred[pairs.b.map(tips)] - pred[pairs.a.map(tips)]
        pairs["external_"+model] = [table_gains(r,[d])[0]/(r.n_a+r.n_b)
                                    for r,d in zip(pairs.itertuples(), gaps)]
    pairs["both_species_seen"] = pairs.a.isin(train.species)&pairs.b.isin(train.species)
    pairs["train_sites"] = train.forest.nunique()
    return pairs[["forest","condition","a","b","informative","external_BM","external_BM_tip",
                  "both_species_seen","train_sites"]]


def mixture(p,method):
    rows = []
    site_gaps = p.groupby(["forest","a","b"],as_index=False).observed_gap.mean()
    # Matched two-scenario control. The control dispersion comes only from other
    # pairs, sharing neither focal species, observed in at least two training forests.
    background = {}
    for forest in p.forest.unique():
        others = site_gaps[site_gaps.forest!=forest]
        background[forest] = others.groupby(["a","b"]).observed_gap.agg(
            n="size", variance=lambda s:s.var(ddof=0)).query("n>=2").reset_index()
    for (a,b),g in p.groupby(["a","b"]):
        obs = g.groupby("forest").observed_gap.mean()
        if len(obs)<3:
            continue
        for r in g[g.informative].itertuples():
            donor = obs.drop(r.forest)
            effects = donor.to_numpy()
            mean = effects.mean()
            scores = np.array(table_gains(r, [mean,*effects]))
            assert np.isclose(scores[0],r.gain_donor,atol=3e-6,rtol=3e-7)
            mixture_score = logsumexp(scores[1:]) - np.log(len(effects))
            ref = background[r.forest]
            ref = ref[~ref.a.isin([a,b]) & ~ref.b.isin([a,b])]
            within = effects.std()
            generic = np.sqrt(ref.variance.mean()) if len(ref)>=3 else np.nan
            w = table_gains(r, [mean-within,mean+within,mean-generic,mean+generic])
            two_pair = logsumexp(w[:2])-np.log(2)
            two_background = logsumexp(w[2:])-np.log(2)
            rows.append(dict(method=method,forest=r.forest,condition=r.condition,a=a,b=b,
                             donor_sites=len(effects),donor_sites_used="|".join(donor.index),
                             sd_log_odds=effects.std(ddof=1),point_gain=scores[0]/(r.n_a+r.n_b),
                             mixture_gain=mixture_score/(r.n_a+r.n_b),
                             pair_two_gain=two_pair/(r.n_a+r.n_b),
                             background_two_gain=two_background/(r.n_a+r.n_b),background_pairs=len(ref)))
    return pd.DataFrame(rows)


def main():
    data = pd.read_csv(HERE/"field_inventory.csv")
    p = pd.read_csv(HERE/"predictions.csv.gz").query("scenario=='primary'")
    with np.load(HERE/"node_ages.npz") as phy:
        names = list(phy["names"])
        ages = phy["ages_ma"]
    K = (1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0)
    subset = data[data.records.ge(5)&data.tree_match&data.forest.ne("PedrasGrandes")].copy()
    subset["tip"] = subset.species.map({s:i for i,s in enumerate(names)})
    local = subset[subset.method=="capture"]
    local = counted(local[local.groupby(["forest","condition"]).forest.transform("size")>=2])
    ext = external(p[p.method=="capture"],local,K)
    save(ext,"external_predictions.csv.gz")
    e = ext[ext.informative].groupby(["forest","a","b"],as_index=False)[["external_BM","external_BM_tip"]].mean()
    save(e.groupby("forest").agg(pairs=("a","size"),BM=("external_BM","mean"),BM_tip=("external_BM_tip","mean")).reset_index(),
         "external_forests.csv")
    mix = pd.concat([mixture(g,m) for m,g in p.groupby("method")],ignore_index=True)
    save(mix,"forest_variation_predictions.csv.gz")
    means = mix.groupby(["method","forest","a","b"],as_index=False)[["point_gain","mixture_gain"]].mean()
    info = means.groupby(["method","forest"]).agg(pairs=("a","size"),point=("point_gain","mean"),
                                                  mixture=("mixture_gain","mean")).reset_index()
    info["benefit"] = info.mixture-info.point
    save(info,"forest_variation_scores.csv")
    controls = mix.dropna(subset=["background_two_gain"]).groupby(["method","forest","a","b"])[
        ["pair_two_gain","background_two_gain"]].mean()
    save(controls.groupby(["method","forest"]).mean().reset_index(),"variation_control.csv")
    # Descriptive support sensitivity only. Greedy choose species-disjoint dyads solely
    # on their observable number of repeat forests, with lexical ties and no outcome scores.
    results = []
    for method,g in p.groupby("method"):
        ranked = g.groupby(["a","b"]).forest.nunique().rename("sites").reset_index()
        used = set()
        for a,b,sites in ranked.sort_values(["sites","a","b"],ascending=[False,True,True]).itertuples(index=False,name=None):
            if sites<2 or {a,b} & used:
                continue
            used.update([a,b])
            sel = g[(g.a==a)&(g.b==b)&g.informative]
            scores = sel.groupby("forest")[["per_record_BM","per_record_BM_tip","per_record_donor"]].mean()
            results.append(dict(method=method,a=a,b=b,sites=sites,informative_sites=len(scores),
                                **{k:scores[k].mean() for k in scores}))
    save(pd.DataFrame(results),"species_disjoint.csv")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
