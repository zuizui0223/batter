"""Choose whether to add local data using only nested, geographically disjoint validation."""
import numpy as np
import pandas as pd

from common import KEY, OUT, site_scores, weights, write


def support(g):
    return dict(inner_tables=len(g),inner_forests=len(set(g.s1)|set(g.s2)),
                inner_gain=weights(g)@g.gain if len(g) else np.nan)


def run(draws):
    raw = pd.read_csv(OUT/f"held_{draws}.csv.gz")
    zero = raw[raw.number==0][KEY+["call","known_atlantic"]].rename(columns={"call":"base"})
    def joined(n):
        return raw[raw.number==n][KEY+["donors","call"]].merge(zero,on=KEY,validate="many_to_one").assign(gain=lambda g:g.base-g.call)
    four,six = joined(4),joined(6)
    routes, audits = [], []
    regions = set(six.s1)|set(six.s2)
    tokens = {s:set(s.split("|")) for s in four.donors.unique()}
    for (s1,s2),test in six.groupby(["s1","s2"]):
        outer = {s1,s2}
        inner = four[four.donors.isin([s for s,t in tokens.items() if outer.isdisjoint(t)]) &
                     ~four.s1.isin(outer) & ~four.s2.isin(outer)]
        assert not inner.duplicated(KEY).any()
        for i,j,t in inner[["s1","s2","donors"]].drop_duplicates().itertuples(index=False,name=None):
            assert {i,j}.isdisjoint(outer) and tokens[t]==regions-outer-{i,j}
        all_gain = support(inner)["inner_gain"]
        for known,g in test.groupby("known_atlantic"):
            data = inner[inner.known_atlantic==known]
            info = support(data)
            use = info["inner_gain"]>0
            audits.append(dict(draws=draws,s1=s1,s2=s2,known_atlantic=known,**info,choose_local=use))
            for (a,b),d in g.groupby(["a","b"]):
                keep = data[~data.a.isin([a,b]) & ~data.b.isin([a,b])]
                novel = support(keep)
                strict = novel["inner_gain"]>0
                sub = d[KEY+["known_atlantic","base","call"]].copy()
                sub["pooled"] = d.call if all_gain>0 else d.base
                sub["by_roster"] = d.call if use else d.base
                sub["no_pair_species"] = d.call if strict else d.base
                sub["choose_local"] = use
                sub["strict_choose_local"] = strict
                sub["strict_inner_tables"] = len(keep)
                routes.append(sub)
    r = pd.concat(routes,ignore_index=True)
    assert len(r)==len(six) and not r.duplicated(KEY).any()
    summary,sites = [],[]
    for name,g in [("all",r)]+[(str(i),s) for i,s in r.groupby("known_atlantic")]:
        methods = ["base","call","pooled","by_roster","no_pair_species"]
        v = site_scores(g,methods)
        for model in methods:
            summary.append(dict(draws=draws,scope=name,model=model,tables=len(g),dyads=len(g[["a","b"]].drop_duplicates()),
                                forests=len(v),crps=v[model].mean(),gain_base=(v.base-v[model]).mean(),
                                gain_always_local=(v.call-v[model]).mean(),wins_base=(v.base-v[model]>1e-12).sum(),
                                wins_always_local=(v.call-v[model]>1e-12).sum()))
        sites.append(v.reset_index().assign(draws=draws,scope=name))
    edge = six[six.known_atlantic.isin([0,2])]
    edge = edge.groupby(["s1","s2","a","b","known_atlantic"]).gain.mean().groupby(["s1","s2","known_atlantic"]).mean()
    shared = edge.unstack().dropna().reset_index().rename(columns={0:"unknown",2:"known"})
    shared["draws"] = draws
    return pd.DataFrame(summary),pd.DataFrame(audits),r.assign(draws=draws),pd.concat(sites,ignore_index=True),shared


if __name__=="__main__":
    results = [run(n) for n in [1024,2048]]
    names = ["selection_scores.csv","inner_choices.csv","routed_targets.csv.gz","routed_forests.csv","common_edges.csv"]
    for data,name in zip(zip(*results),names):
        write(pd.concat(data,ignore_index=True),name)
