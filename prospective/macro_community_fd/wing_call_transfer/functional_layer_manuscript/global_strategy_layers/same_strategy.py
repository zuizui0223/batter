"""Test whether co-recorded species with identical global strategy differ consistently across forests."""
from itertools import combinations

import numpy as np
import pandas as pd

from strategy_layers import FOOD, HERE, PAPER, equal_effort_obs


def forecasts(field, cutoff):
    eligible = field[(field.low + field.high >= cutoff) & field.foraging_stratum.notna()].copy()
    eligible["q"] = equal_effort_obs(eligible)
    rows = []
    for (method, forest), plot in eligible.groupby(["method", "forest"]):
        if len(plot) < 3:
            continue
        for _, group in plot.groupby(["foraging_stratum", *FOOD]):
            for a, b in combinations(group.sort_values("species").itertuples(), 2):
                rows.append(dict(cutoff=cutoff, method=method, forest=forest, a=a.species, b=b.species,
                                 same_family=a.family == b.family, observed=a.q - b.q))
    pairs = pd.DataFrame(rows)
    out = []
    for _, group in pairs.groupby(["method", "a", "b"]):
        if len(group) < 2:
            continue
        assert not group.forest.duplicated().any()
        for index, row in group.iterrows():
            other = group.drop(index)
            estimate = other.observed.mean()
            sign = np.sign(estimate * row.observed) if abs(estimate) > 1e-12 and abs(row.observed) > 1e-12 else 0
            out.append(dict(**row.to_dict(), predicted=estimate, donors="|".join(other.forest),
                            zero_error=abs(row.observed), transferred_error=abs(row.observed - estimate),
                            rank_score=(1 + sign) / 2))
    return pd.DataFrame(out)


def iwokrama(cases):
    source = PAPER / "guianas_layer_forecast"
    rates = pd.read_csv(source / "iwokrama_appendix.csv").merge(
        pd.read_csv(source / "iwokrama_denominators.csv"), on="species", validate="one_to_one"
    ).set_index("species")
    rates["q"] = (100 - rates.percent_understorey_subset) / (
        100 - rates.percent_understorey_subset + (46 / 54) * rates.percent_understorey_subset
    )
    results = []
    donors = cases[cases.method == "capture"].groupby(["cutoff", "a", "b"])
    for (cutoff, a, b), group in donors:
        if a not in rates.index or b not in rates.index:
            continue
        x, y = rates.loc[a], rates.loc[b]
        if min(x.minimum, y.minimum) < cutoff:
            continue
        assert len(group) >= 2 and "Iwokrama" not in set(group.forest)
        pred = group.observed.mean()
        obs = x.q - y.q
        results.append(dict(cutoff=cutoff, a=a, b=b, same_family=group.same_family.iloc[0],
                            donors="|".join(sorted(group.forest)), predicted=pred, observed=obs,
                            observed_min=x.corrected_q_min - y.corrected_q_max,
                            observed_max=x.corrected_q_max - y.corrected_q_min,
                            zero_error=abs(obs), transferred_error=abs(obs - pred),
                            rank_score=(1 + np.sign(obs * pred)) / 2))
    return pd.DataFrame(results)


if __name__ == "__main__":
    field = pd.read_csv(HERE / "field_match.csv")
    cases = pd.concat([forecasts(field, cutoff) for cutoff in (5, 10)], ignore_index=True)
    cases.to_csv(HERE / "same_strategy_pairs.csv", index=False, float_format="%.10g")
    iwokrama(cases).to_csv(HERE / "iwokrama_pairs.csv", index=False, float_format="%.10g")
