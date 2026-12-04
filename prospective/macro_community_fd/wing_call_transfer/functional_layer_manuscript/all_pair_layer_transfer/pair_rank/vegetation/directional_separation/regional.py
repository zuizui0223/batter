"""Fix both evaluation data and the number of training forests in geographic transfers."""
from itertools import combinations

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from separation import (ATLANTIC, HERE, KEY, contrasts, inputs, make_predictor, normal_grid,
                        probability, scores, table, weights, write)


def main():
    panel, kernel = inputs()
    panel = panel.assign(vegetation=panel.profile)
    field = panel.set_index(["forest","condition","species"])
    data = pd.read_csv(HERE/"observations.csv.gz").query("cutoff==5")
    other = sorted(set(panel.forest)-ATLANTIC)
    nodes,quad = normal_grid()
    fits = {}
    rows = []
    for (s1,s2), group in data.groupby(["s1","s2"]):
        if (s1 in ATLANTIC)!=(s2 in ATLANTIC):
            continue
        target = "atlantic" if s1 in ATLANTIC else "other_eight"
        reference = tuple(other if s1 in ATLANTIC else sorted(ATLANTIC))
        regional = [("regional_reference",reference)]
        available = sorted(set(other)-{s1,s2})
        regional.extend(("other_three",x) for x in combinations(available,3))
        names = sorted(set(group.a)|set(group.b))
        unique = panel.drop_duplicates(["forest","species"]).set_index(["forest","species"],drop=False)
        query = unique.loc[[(s,sp) for s in [s1,s2] for sp in names]].reset_index(drop=True)
        pairs = [(names.index(a),names.index(b)) for a,b in zip(group.a,group.b)]
        cached = []
        for r in group.itertuples():
            counts = [field.loc[s,c,sp] for s,c in [(s1,r.c1),(s2,r.c2)] for sp in [r.a,r.b]]
            tab,delta,mask,_ = table(counts)
            cached.append((tab,delta,mask))
        for category, held_in in regional:
            assert not {s1,s2}.intersection(held_in)
            if held_in not in fits:
                train = panel[panel.forest.isin(held_in)]
                models = [make_predictor(train,kernel,"canopy_traits",profile_column="vegetation",profile_traits=t)
                          for t in [(),("log_PF",)]]
                fits[held_in] = (train,models)
            train,models = fits[held_in]
            predictions = [contrasts(fit,query,pairs) for fit in models]
            losses = np.zeros((len(group),2))
            for i,(tab,delta,mask) in enumerate(cached):
                for j,params in enumerate(predictions):
                    pr = probability(tab,*params[i],nodes,quad)
                    losses[i,j] = scores(delta,mask,tab.observation,pr)[0]
            seen = set(train.species)
            part = group[KEY].copy()
            part["control"] = losses[:,0]
            part["call"] = losses[:,1]
            part["gain"] = losses[:,0]-losses[:,1]
            part["both_species_trained"] = group.a.isin(seen)&group.b.isin(seen)
            part["profile_in_range"] = query.vegetation.between(train.vegetation.min(),train.vegetation.max()).all()
            part["train_records"] = train.records.sum()
            part["train_species"] = train.species.nunique()
            part["train_forests"] = len(held_in)
            rows.append(part.assign(target=target,training=category,train_group="|".join(held_in)))
    details = pd.concat(rows,ignore_index=True)
    fields = ["control","call","gain","both_species_trained","profile_in_range","train_records","train_species","train_forests"]
    audit = details.groupby(["target","training","train_group","s1","s2"])[fields].mean().reset_index()
    write(audit,"training_triples.csv.gz")
    # Use identical target rows for both training origins in every stratum.
    target_rows = details[details.target=="other_eight"]
    audit_fields = ["both_species_trained","profile_in_range"]
    atl = target_rows[target_rows.training=="regional_reference"][KEY+audit_fields]
    compared = target_rows.groupby(KEY+["training"]).gain.mean().unstack().reset_index()
    compared = compared.merge(atl,on=KEY,validate="one_to_one")
    strata = []
    for col in audit_fields:
        for value, sub in compared.groupby(col):
            w = weights(sub)
            strata.append(dict(criterion=col,covered=value,tables=len(sub),forests=len(set(sub.s1)|set(sub.s2)),
                               dyads=len(sub[["a","b"]].drop_duplicates()),
                               atlantic_gain=w@sub.regional_reference,other_three_gain=w@sub.other_three))
    write(pd.DataFrame(strata),"regional_support_strata.csv")
    out,sites = [], []
    predictions = pd.read_csv(HERE/"forecast_scores.csv.gz").query("roster=='full' and cutoff==5 and endpoint=='stable'")
    for (target,training), group in details.groupby(["target","training"]):
        counts = group.groupby(KEY).size()
        n = 1 if training=="regional_reference" else (56 if target=="atlantic" else 20)
        assert counts.eq(n).all()
        if training=="regional_reference":
            check = predictions[(predictions.split==target)&(predictions.model=="call")]
            both = group.merge(check,on=KEY,validate="one_to_one")
            assert len(both)==len(group)==len(check) and np.allclose(both.call,both.crps,atol=1e-10)
        d = group.groupby(KEY)[fields].mean().reset_index()
        w = weights(d)
        edge = d.groupby(["s1","s2","a","b"]).gain.mean().groupby(["s1","s2"]).mean().reset_index()
        site = pd.concat([edge[[c,"gain"]].rename(columns={c:"forest"}) for c in ["s1","s2"]]).groupby("forest").gain.mean()
        assert np.isclose(site.mean(),w@d.gain)
        sites.extend(dict(target=target,training=training,forest=s,gain=v) for s,v in site.items())
        out.append(dict(target=target,training=training,combinations_per_target=n,tables=len(d),forests=len(site),
                        dyads=len(d[["a","b"]].drop_duplicates()),improved=(site>1e-12).sum(),**{k:w@d[k] for k in fields}))
    write(pd.DataFrame(out),"regional_summary.csv")
    write(pd.DataFrame(sites),"regional_forests.csv")


if __name__=="__main__":
    with threadpool_limits(1):
        main()
