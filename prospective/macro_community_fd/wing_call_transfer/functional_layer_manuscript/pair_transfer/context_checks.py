"""Exploratory checks against label exchangeability, global strategies and supported sister taxa."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit
from threadpoolctl import threadpool_limits

from transfer import N_SIM, comparisons, donor_matrix, field_roster, holm, measurements, rank_score, summarize

HERE = Path(__file__).resolve().parent


def check_labels():
    field, _ = field_roster()
    rows = []
    for method, original in field.groupby("method"):
        panel = original.reset_index(drop=True)
        pairs, targets, donors = comparisons(panel, False)
        held = pairs.iloc[targets]
        weights = 1 / held.groupby("forest").forest.transform("size").to_numpy() / held.forest.nunique()
        train = donor_matrix(donors, len(pairs))
        q = expit(measurements(panel, 30)[0])
        left, right = pairs.i.to_numpy(), pairs.j.to_numpy()
        target_score = 100 * (weights @ rank_score((q[left] - q[right])[targets], train @ (q[left] - q[right])))
        rng = np.random.default_rng(38402 if method == "capture" else 38401)
        null = []
        for batch in np.array_split(np.arange(N_SIM), 25):
            sample = np.empty((len(panel), len(batch)))
            for idx in panel.groupby("forest").indices.values():
                # Uniform permutations of complete local shares, independent across forests and draws.
                order = np.argsort(rng.random((len(idx), len(batch))), axis=0)
                sample[idx] = q[idx][order]
            gap = sample[left] - sample[right]
            null.extend(100 * (weights @ rank_score(gap[targets], train @ gap)))
        null = np.asarray(null)
        lo, hi = np.quantile(null, [.025, .975])
        rows.append(dict(method=method, observed=target_score, null_mean=null.mean(), null_lower=lo,
                         null_upper=hi, p_upper=(1 + (null >= target_score - 1e-12).sum()) / (1 + N_SIM)))
    results = pd.DataFrame(rows)
    results["p_holm"] = holm(results.p_upper)
    results.to_csv(HERE / "label_check.csv", index=False, float_format="%.12g")


def match_strategies_and_sisters():
    predictions = pd.read_csv(HERE / "predictions.csv")
    traits = ["foraging_stratum", "dphy_plant", "dphy_vertebrate", "dphy_invertebrate"]
    profiles = pd.read_csv(HERE.parent / "global_strategy_layers/field_match.csv")
    profiles = profiles[["species", *traits]].dropna().drop_duplicates()
    assert profiles.species.is_unique
    lookup = {r[0]: r[1:] for r in profiles.itertuples(index=False, name=None)}
    sisters = pd.read_csv(HERE.parents[1] / "sister_species_layers/sisters.csv")
    sisters = sisters.query("sister_trees >= 800 and markers_a > 0 and markers_b > 0")
    support = dict(zip(zip(sisters.a, sisters.b), sisters.sister_trees))
    pairs = predictions[["method", "a", "b"]].drop_duplicates().copy()
    pairs["profile"] = [("missing" if a not in lookup or b not in lookup else
                         ("identical" if lookup[a] == lookup[b] else "different"))
                        for a, b in zip(pairs.a, pairs.b)]
    pairs["supported_sister_trees"] = [support.get(key, np.nan) for key in zip(pairs.a, pairs.b)]
    pairs.to_csv(HERE / "pair_context.csv", index=False, float_format="%g")
    scored = predictions.merge(pairs, on=["method", "a", "b"], validate="many_to_one")
    results = [dict(method=method, profile=profile, **summarize(group))
               for (method, profile), group in scored.groupby(["method", "profile"])]
    pd.DataFrame(results).to_csv(HERE / "strategy_scores.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        check_labels()
        match_strategies_and_sisters()
