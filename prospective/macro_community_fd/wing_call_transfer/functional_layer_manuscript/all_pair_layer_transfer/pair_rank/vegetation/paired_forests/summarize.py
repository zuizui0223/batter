"""Score at forest and dyad scales, and permute whole-forest vegetation profiles."""
from itertools import permutations, product
import math

import numpy as np
import pandas as pd

from paired_change import CALL, CONTROL, OUT, WING, write
from followup import DIET
from profiles import BASE

PAIR = ["s1","s2","a","b"]
MODELS = [("BM","zero_point"),(CALL,"BM"),(CONTROL,"BM"),(CALL,CONTROL),(WING,CONTROL),
          (CALL+"_point",CONTROL+"_point")]
ATLANTIC = {"Paranapiacaba","RioDoce","SaltoMorato"}


def local_scores(tables):
    dyads = tables.groupby(PAIR+["model"])[["log_loss","reversal_brier"]].mean().reset_index()
    fp = dyads.groupby(["s1","s2","model"])[["log_loss","reversal_brier"]].mean().reset_index()
    ends = pd.concat([fp.rename(columns={col:"forest"})[["forest","model","log_loss","reversal_brier"]]
                      for col in ["s1","s2"]],ignore_index=True)
    sites = ends.groupby(["forest","model"])[["log_loss","reversal_brier"]].mean().reset_index()
    return dyads,fp,sites


def contrasts(tables, keys):
    dyads,fp,sites = local_scores(tables)
    coverage = dyads[dyads.model==CALL]
    n = coverage[PAIR].drop_duplicates()
    observations = tables[tables.model==CALL]
    out = dict(**keys,forests=sites.forest.nunique(),forest_pairs=len(n[["s1","s2"]].drop_duplicates()),
               species=len(set(n.a)|set(n.b)),dyads=len(n[["a","b"]].drop_duplicates()),dyad_forests=len(n),
               raw_tables=len(observations),scorable_reversal_tables=int(observations.can_reverse.sum()),
               strict_reversals=int((observations.reversal_direction!=0).sum()))
    scores = []
    for metric in ["log_loss","reversal_brier"]:
        for unit,values in [("forest",sites),("dyad",dyads.groupby(["a","b","model"])[[metric]].mean().reset_index())]:
            idx = ["forest"] if unit=="forest" else ["a","b"]
            matrix = values.pivot(index=idx,columns="model",values=metric)
            for model,ref in MODELS:
                comparable = matrix[[model,ref]].dropna()
                delta = comparable[ref]-comparable[model]
                scores.append(dict(**keys,metric=metric,weight=unit,model=model,baseline=ref,
                                   baseline_loss=comparable[ref].mean(),model_loss=comparable[model].mean(),
                                   improvement=delta.mean(),improved=int((delta>1e-12).sum()),units=len(delta)))
    return out,pd.DataFrame(scores),sites.assign(**keys),fp.assign(**keys)


def strata(p):
    lookup = pd.read_csv(BASE.parent/"global_strategy_layers/observed_species_strategy.csv").set_index("species")
    a,b = [lookup[DIET].reindex(p[k]).reset_index(drop=True) for k in ["a","b"]]
    same = (a.notna() & b.notna() & a.eq(b)).all(axis=1).to_numpy()
    return [("all",p),("same_strategy",p[same]),("same_genus",p[p.a.str.split("_").str[0]==p.b.str.split("_").str[0]])]


def permute(tables, split):
    one = tables[tables.model==CALL].copy()
    one["coef"] = -one.delta_log_frequency*one.null_standardized_change
    fp = one.groupby(PAIR).coef.mean().groupby(["s1","s2"]).mean().reset_index()
    forest = sorted(set(fp.s1)|set(fp.s2))
    idx = {s:i for i,s in enumerate(forest)}
    i,j = fp.s1.map(idx).to_numpy(),fp.s2.map(idx).to_numpy()
    deg = np.bincount(i,minlength=len(forest))+np.bincount(j,minlength=len(forest))
    weighted = fp.coef.to_numpy()*(1/deg[i]+1/deg[j])/len(forest)
    weights = np.zeros(len(forest))
    np.add.at(weights,i,-weighted)
    np.add.at(weights,j,weighted)
    u = pd.read_csv(OUT.parent/"sites.csv").set_index("forest").loc[forest,"profile"].to_numpy()
    obs = np.dot(weights,u)
    assert np.isclose(obs,weighted@(u[j]-u[i]))
    rows = []
    for label,groups in [("biome",[[n for n,s in enumerate(forest) if (s in ATLANTIC)==member] for member in [False,True]]),
                         ("all",[list(range(len(forest)))])]:
        rng = np.random.default_rng(104)
        groups = [g for g in groups if g]
        total = math.prod(math.factorial(len(g)) for g in groups)
        exact = total<=10000
        if exact:
            patterns = product(*(permutations(g) for g in groups))
        else:
            patterns = ([rng.permutation(g) for g in groups] for _ in range(9999))
        trials = []
        for perm in patterns:
            values = u.copy()
            for g,order in zip(groups,perm):
                values[g] = u[list(order)]
            trials.append(np.dot(weights,values))
        vals = np.asarray(trials)
        p = ((vals>=obs-1e-12).sum()+(not exact))/(len(vals)+(not exact))
        rows.append((split,label,len(forest),len(vals),exact,obs,np.mean(vals),p))
    return rows


def main():
    d = pd.read_csv(OUT/"predictions.csv.gz")
    coverage,scores,sites,fp,perms = [],[],[],[],[]
    for (setting,split),g in d.groupby(["setting","holdout"]):
        for group,sub in strata(g) if setting=="primary" else [("all",g)]:
            if sub.empty:
                continue
            out,score,site,pair = contrasts(sub,dict(setting=setting,holdout=split,group=group))
            coverage.append(out)
            scores.append(score)
            sites.append(site)
            fp.append(pair)
        if setting=="primary":
            perms += permute(g,split)
    write(pd.DataFrame(coverage),"coverage.csv")
    write(pd.concat(scores,ignore_index=True),"scores.csv")
    write(pd.concat(sites,ignore_index=True),"forest_scores.csv")
    write(pd.concat(fp,ignore_index=True),"forest_pair_scores.csv")
    write(pd.DataFrame(perms,columns="holdout permutation forests permutations exhaustive statistic null_mean p_one_sided".split()),
          "profile_permutation.csv")


if __name__=="__main__":
    main()
