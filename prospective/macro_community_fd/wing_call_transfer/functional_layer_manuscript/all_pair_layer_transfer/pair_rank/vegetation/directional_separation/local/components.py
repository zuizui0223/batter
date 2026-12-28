"""Transplant the forest-wide or species-specific component of a local update."""
from argparse import ArgumentParser
from itertools import combinations

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

from common import ATLANTIC, KEY, OUT, fits, inputs, site_scores, write
from local_transfer import HeldPair


def run(power):
    panel,k = inputs()
    other = sorted(set(panel.forest)-ATLANTIC)
    cache = {}
    rows = []
    for sites in combinations(other,2):
        target = HeldPair(panel,sites,power,{10:104,11:9301}[power])
        if target.keys.empty:
            continue
        train = panel[panel.forest.isin(ATLANTIC)]
        reference = train.drop_duplicates("species")[["species","tip","log_PF","log_AR"]]
        reference_query = pd.concat([reference.assign(forest=r.forest,canopy=r.canopy,profile=r.profile)
                                     for r in target.query.drop_duplicates("forest").itertuples()],ignore_index=True)
        if not cache:
            cache[()] = fits(train,k)[1]
        mu0,cov0 = cache[()](target.query,joint_forests=True)
        reference_base = cache[()](reference_query)
        base_loss = target.score(target.simulate(mu0,cov0))[0]
        donors = sorted(set(other)-set(sites))
        for subset in [(s,) for s in donors]+[tuple(donors)]:
            if subset not in cache:
                cache[subset] = fits(panel[panel.forest.isin(ATLANTIC|set(subset))],k)[1]
            mu,cov = cache[subset](target.query,joint_forests=True)
            delta = mu-mu0
            level = pd.Series(delta).groupby(target.query.forest).transform("mean").to_numpy()
            relative = delta-level
            reference_delta = cache[subset](reference_query)-reference_base
            fixed_level = pd.Series(reference_delta).groupby(reference_query.forest).mean()
            fixed = target.query.forest.map(fixed_level).to_numpy()
            assert np.allclose(pd.Series(relative).groupby(target.query.forest).mean(),0,atol=1e-12)
            # Reference and complete updates use the same random numbers as held_*.csv.gz.
            comp = dict(baseline=base_loss)
            for label,mean,c in [("level_only",mu0+level,cov0),("species_only",mu0+relative,cov0),
                                 ("fixed_level",mu0+fixed,cov0),
                                 ("mean_only",mu,cov0),("covariance_only",mu0,cov),("complete",mu,cov)]:
                comp[label] = target.score(target.simulate(mean,c))[0]
            rows.append(target.keys.assign(number=len(subset),donors="|".join(subset),**comp))
    data = pd.concat(rows,ignore_index=True)
    data["draws"] = 2**power
    write(data,f"parts_{2**power}.csv.gz")
    summary, forests = [],[]
    labels = ["baseline","level_only","fixed_level","species_only","mean_only","covariance_only","complete"]
    for n,g in data.groupby("number"):
        by_table = g.groupby(KEY)[labels].mean().reset_index()
        scores = site_scores(by_table,labels)
        for method in labels:
            dg = scores.baseline-scores[method]
            df = scores.complete-scores[method]
            summary.append(dict(draws=2**power,number=n,method=method,crps=scores[method].mean(),gain_baseline=dg.mean(),
                                wins_baseline=(dg>1e-12).sum(),gain_complete=df.mean(),wins_complete=(df>1e-12).sum()))
            forests.extend(dict(draws=2**power,number=n,method=method,forest=s,crps=score) for s,score in scores[method].items())
    write(pd.DataFrame(summary),f"parts_summary_{2**power}.csv")
    write(pd.DataFrame(forests),f"parts_sites_{2**power}.csv")


if __name__=="__main__":
    p = ArgumentParser()
    p.add_argument("--power",type=int,choices=[10,11],default=10)
    with threadpool_limits(1):
        run(p.parse_args().power)
