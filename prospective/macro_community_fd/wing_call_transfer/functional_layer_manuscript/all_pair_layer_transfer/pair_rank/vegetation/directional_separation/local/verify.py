"""Rebuild frozen forecasts, quotas and selected matched scores through separate paths."""
from itertools import combinations
import sys
import zlib

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from common import ATLANTIC, HERE, KEY, OUT, VEGETATION, fits, inputs
from match_training import matching, thin
from separation import contrasts, normal_grid, probability, scores, table

sys.path.insert(0,str(VEGETATION/"layer_overlap"))
from overlap import evaluate


def main():
    panel,kernel = inputs()
    archived = pd.read_csv(HERE/"regional_summary.csv").query("target=='other_eight'").set_index("training")
    matched = pd.read_csv(OUT/"matched_summary.csv").query("case=='full'").set_index("origin")
    assert np.allclose(archived.loc[["other_three","regional_reference"],["call","control"]],
                       matched.loc[["local","atlantic"],["call","control"]],atol=1e-10)
    budget = pd.read_csv(OUT/"matched_training.csv.gz")
    assert (budget.quota>=5).all() and (budget.quota<=budget.available).all()
    fixed = budget.groupby(["triple","origin","species"]).quota.sum().unstack("origin")
    assert len(budget.triple.unique())==56 and fixed.notna().all().all() and fixed.atlantic.equals(fixed.local)
    assert budget.groupby(["triple","origin"]).forest.nunique().eq(3).all()
    runs = pd.read_csv(OUT/"matched_runs.csv.gz")
    group = pd.read_csv(HERE/"observations.csv.gz").query("cutoff==5")
    all_species = panel.set_index(["forest","condition","species"])
    check_cases = runs.query("case=='balanced' and model=='call'").sample(6,random_state=104)
    biggest = 0.
    for r in check_cases.itertuples():
        sites = (r.s1,r.s2)
        triples = r.triple.split("|")
        assert set(sites).isdisjoint(triples)
        donors = panel[panel.forest.isin(triples)]
        atl = panel[panel.forest.isin(ATLANTIC)]
        local = int(r.origin=="local")
        train = thin(matching(atl,donors)[local],
                     np.random.SeedSequence([104,zlib.crc32(r.triple.encode()),r.repeat,local]))
        fit = fits(train,kernel)[1]
        data = group[(group.s1==r.s1)&(group.s2==r.s2)]
        loss = []
        for t in data.itertuples():
            counts = [all_species.loc[s,c,sp] for s,c in [(t.s1,t.c1),(t.s2,t.c2)] for sp in (t.a,t.b)]
            query = pd.DataFrame(counts).reset_index(drop=True).assign(forest=[t.s1,t.s1,t.s2,t.s2])
            tab,delta,mask,_ = table(counts)
            mu,sd = contrasts(fit,query,[(0,1)])[0]
            prob = probability(tab,mu,sd,*normal_grid())
            loss.append((t.a,t.b,scores(delta,mask,tab.observation,prob)[0]))
        v = pd.DataFrame(loss,columns=["a","b","crps"]).groupby(["a","b"]).crps.mean().mean()
        biggest = max(biggest,abs(r.crps-v))
    assert biggest<1e-9
    original = pd.read_csv(HERE/"forecast_support.csv.gz").query("roster=='full' and cutoff==5 and split=='other_eight'")
    for draws,seed in [(1024,104),(2048,9301)]:
        results = pd.read_csv(OUT/f"held_{draws}.csv.gz")
        zero = results[results.number==0]
        assert not results.duplicated(KEY+["donors"]).any()
        assert set(zero[KEY].itertuples(index=False,name=None))==set(original[KEY].itertuples(index=False,name=None))
        parts = pd.read_csv(OUT/f"parts_{draws}.csv.gz")
        both = parts.merge(results[KEY+["donors","call"]],on=KEY+["donors"],validate="one_to_one")
        assert len(both)==len(parts) and np.allclose(both.complete,both.call,atol=1e-10)
        b = parts.merge(zero[KEY+["call"]],on=KEY,validate="many_to_one")
        assert np.allclose(b.baseline,b.call,atol=1e-10)
        for s1,s2,donors in [("BDFFP","Pinkaiti",["Paracou"]),("Madre_Selva","Rio_Itaya",[])]:
            train = panel[panel.forest.isin(ATLANTIC|set(donors))]
            other = [panel[panel.forest==s] for s in [s1,s2]]
            old = evaluate(train,(s1,s2),other,"change",5,"calibration",int(np.log2(draws)),seed,{"call":fits(train,kernel)[1]})
            ref = results[(results.s1==s1)&(results.s2==s2)&(results.donors==("|".join(donors) or "none"))].set_index(KEY)
            assert len(ref)==len(old)>0
            for x in old:
                target = ref.loc[tuple(x[3:9])]
                assert np.isclose(target.call,x[13],atol=1e-10) and np.isclose(target.call_brier,x[21],atol=1e-10)
    print(f"56 matched training triples, 6 independently scored matched folds (max difference {biggest:.3g}), 891 target tables, component endpoints, and original SDM scores at both integration settings verified.")


if __name__=="__main__":
    with threadpool_limits(1):
        main()
