"""Regenerate CSV results from DB v2 and the existing two-layer SDM."""

import numpy as np
import pandas as pd

from data import KEY, PREVIOUS, contrasts, patterns, read, recurring, write
from map_layers import compare_map, native_comparison
from models import predictions, scores, within_association
from site_diagnostics import map_ranges
from slopes import slopes

SETTINGS = [
    ("primary", 5, False, "structure", 1),
    ("min10", 10, False, "structure", 1),
    ("quality", 5, True, "structure", 1),
    ("alternative", 5, False, "alternative", 1),
    ("penalty03", 5, False, "structure", 0.3),
    ("penalty3", 5, False, "structure", 3),
]


def run():
    field, traits, cov, sites, bands = read()
    available = traits.index.intersection(cov.index)
    all_fits, misses, support, association, pattern_tables = [], [], [], [], []
    for label, cut, clean, index, penalty in SETTINGS:
        data, panels = contrasts(field, cut, clean)
        subset = data[data.a.isin(available) & data.b.isin(available)].dropna(subset=[index])
        eligible = recurring(subset)
        if label == "primary":
            all_pairs = recurring(data)
            old = pd.read_csv(PREVIOUS / "forest_differences.csv")
            join = old.merge(all_pairs, on=KEY, validate="one_to_one", suffixes=("_old", ""))
            assert (
                len(join) == len(all_pairs) == len(old) == 160
                and np.max(abs(join.delta_old - join.delta)) < 1e-7
            )
            pattern_tables.append(patterns(all_pairs).assign(setting="inventory"))
            mapped, held = compare_map(eligible, panels, sites)
            write(mapped, "map_at_sites")
            write(map_ranges(mapped, field, available), "map_ranges")
            write(held, "map_held_scores")
            write(native_comparison(bands, field), "native_layers")
            write(eligible, "joint_observations")
            write(slopes(eligible, traits, cov), "coefficient_omissions")
        if label in ["primary", "min10", "quality"]:
            pattern_tables.append(patterns(eligible).assign(setting=label))
        for method in ["capture", "acoustic"]:
            g = eligible[eligible.method == method]
            support.append(
                {
                    "setting": label,
                    "method": method,
                    "forests": g.forest.nunique(),
                    "pairs": len(g[["a", "b"]].drop_duplicates()),
                    "species": len(set(g.a) | set(g.b)),
                    "cells": len(g),
                }
            )
            if g.empty:
                continue
            if label == "primary":
                association.extend(within_association(method, g, traits, cov))
            fits, miss = predictions(
                label, method, subset[subset.method == method], traits, cov, index, penalty
            )
            all_fits.extend(fits)
            misses.extend(miss)
    pred = pd.DataFrame(all_fits)
    summary, by_forest = scores(pred)
    write(pd.DataFrame(support), "support")
    write(pd.DataFrame(association), "within_pair_association")
    write(pd.concat(pattern_tables), "pair_patterns")
    write(pred, "predictions")
    write(summary, "model_scores")
    write(by_forest, "forest_scores")
    write(
        pd.DataFrame(misses, columns=["setting", "task", *KEY[:1], "forest", "a", "b", "reason"]),
        "unscorable",
    )
    print(summary[summary.setting.eq("primary")].round(3).to_string(index=False))
    print(pd.DataFrame(association).round(4).to_string(index=False))


if __name__ == "__main__":
    run()
