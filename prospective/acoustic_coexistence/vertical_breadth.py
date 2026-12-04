"""Compare species call traits with effort-adjusted evenness across sampled height layers."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests

from analyze import BASE, OUT, bm_bandwidth, two_tails

PROJECT = OUT.parents[1]
PROFILES = PROJECT / BASE.parent / "multicontinent_strata_profiles"
sys.path.insert(0, str(PROFILES))
from belarus import CODES, LEVELS
from score import EFFORT, LAYERS


def source_panels():
    root = PROJECT / BASE
    fields = pd.read_csv(root / "all_pair_layer_transfer/field_inventory.csv")
    panels = []
    for keys, group in fields.query("tree_match and forest != 'PedrasGrandes'").groupby(
        ["method", "forest", "condition"]
    ):
        assert group.effort_ratio.nunique() == 1
        counts = group.set_index("species", verify_integrity=True)[["low", "high"]]
        panels.append((*keys, counts, [1, group.effort_ratio.iloc[0]]))
    profiles = pd.read_csv(PROFILES / "profiles.csv")
    for forest, group in profiles.groupby("forest"):
        counts = group.set_index("species", verify_integrity=True)[LAYERS]
        panels.append(("three_layer_acoustic", forest, "forest", counts, EFFORT[forest]))
    nights = pd.read_csv(PROFILES / "belarus_matched_nights.csv")
    assert not nights.duplicated(["date", "structure", "height"]).any()
    assert nights.date.nunique() == 7 and nights.plot_def.nunique() == 1
    for structure, group in nights.groupby("structure"):
        assert group.groupby("height").size().reindex(LEVELS).eq(7).all()
        counts = group.groupby("height")[list(CODES)].sum().loc[LEVELS].rename(columns=CODES).T
        panels.append(("three_layer_acoustic", "Belarus_E1", structure, counts, [1, 1, 1]))
    return panels


def main():
    root = PROJECT / BASE
    traits = pd.read_csv(root / "traits.csv").set_index("species", verify_integrity=True)
    with np.load(root / "all_pair_layer_transfer/node_ages.npz") as tree:
        names, ages = tree["names"].tolist(), tree["ages_ma"]
    root_ages = ages.max(axis=(1, 2))
    eligible = traits.query("analysis_mass_g > 0 and Band > 0 and duration > 0").index.intersection(names)
    panels = source_panels()
    scores, local = [], []
    for cutoff, added in [(5, 0), (10, 0), (5, 0.5), (10, 0.5)]:
        for method in ("capture", "acoustic", "three_layer_acoustic"):
            selected = []
            for label, forest, condition, counts, effort in panels:
                if label != method:
                    continue
                counts = counts.loc[counts.index.intersection(eligible)].dropna()
                counts = counts[counts.sum(axis=1) >= cutoff]
                rates = (counts + added).div(effort, axis=1)
                allocation = rates.div(rates.sum(axis=1), axis=0)
                width = 1 / allocation.pow(2).sum(axis=1)
                if (len(width) >= 3 and width.round(12).nunique() > 1 and
                    traits.loc[width.index, ["Band", "duration"]].nunique().min() > 1):
                    selected.append((forest, condition, width))
            roster = sorted({sp for _, _, width in selected for sp in width.index})
            t = traits.loc[roster]
            ids = [names.index(sp) for sp in roster]
            for trait in ["Band", "duration"]:
                acoustic_trait = np.log2(t[trait].to_numpy())
                simulated = bm_bandwidth(ages[:, ids][:, :, ids], root_ages,
                                         np.log2(t.analysis_mass_g.to_numpy()), acoustic_trait,
                                         np.random.default_rng(20261204))
                draws = np.column_stack([acoustic_trait, simulated])
                by_forest = {}
                for forest, condition, width in selected:
                    idx = t.index.get_indexer(width.index)
                    ranked = rankdata(draws[idx], axis=0)
                    ranked -= ranked.mean(axis=0)
                    y = rankdata(width.round(12))
                    y -= y.mean()
                    rho = (y @ ranked) / (np.linalg.norm(y) * np.linalg.norm(ranked, axis=0))
                    by_forest.setdefault(forest, []).append(rho)
                    local.append([method, cutoff, added, trait, forest, condition, len(idx), rho[0]])
                forest_means = np.stack([np.mean(values, axis=0) for values in by_forest.values()])
                average = forest_means.mean(axis=0)
                observed, reference = average[0], average[1:]
                scores.append([method, cutoff, added, trait, len(by_forest), len(selected),
                               len(roster), sum(len(width) for _, _, width in selected),
                               observed, *np.quantile(reference, [.025, .975]),
                               two_tails(observed, reference)])
    summary = pd.DataFrame(scores, columns="method min_count pseudocount trait forests panels species rows rho null_low null_high p".split())
    # The first diagnostic was two-layer. The three-layer comparison was added afterwards.
    for subset in [summary.method != "three_layer_acoustic", summary.method == "three_layer_acoustic"]:
        main_setting = subset & summary.min_count.eq(5) & summary.pseudocount.eq(0)
        summary.loc[main_setting, "holm_within_comparison"] = multipletests(summary.loc[main_setting, "p"], method="holm")[1]
    summary.to_csv(OUT / "vertical_breadth_summary.csv", index=False, float_format="%.8g")
    columns = "method min_count pseudocount trait forest condition species rho".split()
    pd.DataFrame(local, columns=columns).to_csv(OUT / "vertical_breadth_panels.csv", index=False, float_format="%.8g")

    # Published full-study aggregates reuse the Belarus source; they are not an extra forest.
    appendix = pd.read_csv(PROFILES.parent / "structure_height_transfer/belarus_full_two_species.csv")
    nights = appendix.nights_period_1 + appendix.nights_period_2
    assert nights.gt(0).all()
    rates = appendix.assign(rate=appendix.minutes_active / nights).pivot(
        index=["habitat", "taxon", "structure"], columns="height", values="rate")
    assert rates.notna().all().all() and rates.sum(axis=1).gt(0).all()
    width = 1 / rates.div(rates.sum(axis=1), axis=0).pow(2).sum(axis=1)
    print(width.unstack("structure").round(3).to_string())


if __name__ == "__main__":
    main()
