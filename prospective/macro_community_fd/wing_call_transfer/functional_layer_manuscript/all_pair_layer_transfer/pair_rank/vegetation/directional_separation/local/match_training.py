"""Fit both origins with identical species rosters and matched capture counts per species."""
from itertools import combinations
import zlib

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from common import ATLANTIC, HERE, KEY, counted, fits, inputs, site_scores, write
from separation import contrasts, normal_grid, table

N_REPEATS = 8


def quotas(counts, total):
    counts = np.asarray(counts, dtype=int)
    cap = counts-5
    if total==counts.sum():
        return counts.copy()
    ideal = (total-5*len(counts))*cap/cap.sum()
    add = np.floor(ideal).astype(int)
    missing = int(total-5*len(counts)-add.sum())
    add[np.argsort(-(ideal-add),kind="stable")[:missing]] += 1
    result = add+5
    assert result.sum()==total and (result<=counts).all() and (result>=5).all()
    return result


def matching(a,b):
    def inventory(df):
        return df.groupby("species").records.agg(["sum","size"])
    totals = inventory(a).join(inventory(b),how="inner",lsuffix="_a",rsuffix="_b")
    cap = totals[["sum_a","sum_b"]].min(axis=1).astype(int)
    budget = cap[cap>=5*totals[["size_a","size_b"]].max(axis=1)]
    result = []
    for source in [a,b]:
        rows = source[source.species.isin(budget.index)].sort_values(["species","forest","condition"]).copy()
        rows["quota"] = np.concatenate([quotas(g.records,budget[sp]) for sp,g in rows.groupby("species",sort=True)])
        assert rows.groupby("species").quota.sum().equals(budget.rename("quota"))
        assert rows.forest.nunique()==3
        result.append(rows)
    return result


def thin(rows,seed):
    rng = np.random.default_rng(seed)
    sample = rows.copy()
    sample["high"] = rng.hypergeometric(rows.high.to_numpy(int),rows.low.to_numpy(int),rows.quota.to_numpy(int))
    sample["low"] = rows.quota-sample.high
    sample["records"] = rows.quota
    return counted(sample)


def crps_batch(tab, changes, keep, means, sds, nodes, quad):
    order = np.argsort(changes[keep])
    y = changes[keep][order]
    steps = np.diff(y)
    truth = y[:-1]>=changes[tab.observation]
    # Compute many model integrals for the same small discrete table.
    block = max(1,750000//(len(tab.x)*len(nodes)))
    out = []
    x = (tab.x-tab.x.min())[None,:,None]
    for start in range(0,len(means),block):
        slopes = means[start:start+block,None]+sds[start:start+block,None]*nodes
        logp = tab.log_coef[None,:,None]+x*slopes[:,None,:]
        np.subtract(logp,logp.max(axis=1,keepdims=True),out=logp)
        np.exp(logp,out=logp)
        logp /= logp.sum(axis=1,keepdims=True)
        p = (logp@quad)[:,keep][:,order]
        p /= p.sum(axis=1,keepdims=True)
        out.extend(((np.cumsum(p,axis=1)[:,:-1]-truth)**2)@steps)
    return np.asarray(out)


def main():
    panel,kernel = inputs()
    atl = panel[panel.forest.isin(ATLANTIC)]
    other = sorted(set(panel.forest)-ATLANTIC)
    groups = {}
    meta = []
    original_a = fits(atl,kernel)
    for triple in combinations(other,3):
        local = panel[panel.forest.isin(triple)]
        train = matching(atl,local)
        seed = zlib.crc32("|".join(triple).encode())
        runs = {}
        for origin,raw,shared in zip(["atlantic","local"],[atl,local],train):
            runs["full",origin,0] = original_a if origin=="atlantic" else fits(raw,kernel)
            runs["shared",origin,0] = fits(shared,kernel)
            for rep in range(N_REPEATS):
                data = thin(shared,np.random.SeedSequence([104,seed,rep,int(origin=="local")]))
                runs["balanced",origin,rep] = fits(data,kernel)
            for row in shared.itertuples():
                meta.append(dict(triple="|".join(triple),origin=origin,forest=row.forest,condition=row.condition,
                                 species=row.species,available=row.records,quota=row.quota))
        groups[triple] = runs
    write(pd.DataFrame(meta),"matched_training.csv.gz")
    obs = pd.read_csv(HERE/"observations.csv.gz").query("cutoff==5")
    obs = obs[obs.s1.isin(other)&obs.s2.isin(other)]
    field = panel.set_index(["forest","condition","species"])
    units = panel.drop_duplicates(["forest","species"]).set_index(["forest","species"],drop=False)
    nodes,quad = normal_grid()
    raw_scores, cells = [], []
    for (s1,s2),g in obs.groupby(["s1","s2"]):
        names = sorted(set(g.a)|set(g.b))
        q = units.loc[[(s,sp) for s in [s1,s2] for sp in names]].reset_index(drop=True)
        pairs = [(names.index(a),names.index(b)) for a,b in zip(g.a,g.b)]
        keys, params = [], []
        for triple in combinations(sorted(set(other)-{s1,s2}),3):
            for (case,source,rep),models in groups[triple].items():
                for model,fit in zip(["control","call"],models):
                    keys.append((case,source,rep,"|".join(triple),model))
                    params.append(contrasts(fit,q,pairs))
        params = np.array(params)
        labs = pd.DataFrame(keys,columns=["case","origin","repeat","triple","model"])
        losses = np.zeros((len(labs),len(g)))
        for i,r in enumerate(g.itertuples()):
            counts = [field.loc[s,c,sp] for s,c in [(s1,r.c1),(s2,r.c2)] for sp in [r.a,r.b]]
            tab,delta,mask,_ = table(counts)
            losses[:,i] = crps_batch(tab,delta,mask,params[:,i,0],params[:,i,1],nodes,quad)
        within = 1/g.groupby(["a","b"]).a.transform("size")/len(g[["a","b"]].drop_duplicates())
        raw_scores.append(labs.assign(s1=s1,s2=s2,crps=losses@within))
        for (case,origin,model),ids in labs.groupby(["case","origin","model"]).groups.items():
            cells.append(g[KEY].assign(case=case,origin=origin,model=model,crps=losses[ids].mean(axis=0)))
    write(pd.concat(raw_scores,ignore_index=True),"matched_runs.csv.gz")
    long = pd.concat(cells,ignore_index=True)
    wide = long.pivot(index=KEY+["case","origin"],columns="model",values="crps").reset_index()
    wide["gain"] = wide.control-wide.call
    write(wide,"matched_targets.csv.gz")
    out = []
    for (case,origin),g in wide.groupby(["case","origin"]):
        site = site_scores(g,["call","control","gain"])
        out.append(dict(case=case,origin=origin,tables=len(g),dyads=len(g[["a","b"]].drop_duplicates()),
                        forests=len(site),improved=(site.gain>0).sum(),**site.mean().to_dict()))
    write(pd.DataFrame(out),"matched_summary.csv")


if __name__=="__main__":
    with threadpool_limits(1):
        main()
