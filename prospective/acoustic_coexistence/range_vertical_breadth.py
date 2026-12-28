"""Test global mapped range size against local vertical evenness within forests."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import product
from math import comb, prod
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
from statsmodels.stats.multitest import multipletests
from threadpoolctl import threadpool_limits

from analyze import OUT, bm_bandwidth, two_tails
from vertical_breadth import BASE, PROJECT, source_panels

ROOT = PROJECT / BASE
SUPPORT = OUT / "range_vertical_species.csv"
ARCHIVE_HASH = "6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01"
TREES = {"capture": "all_pair_layer_transfer/node_ages.npz",
         "acoustic": "all_pair_layer_transfer/node_ages.npz",
         "three_layer_acoustic": "acoustic_resource_validation/expanded_node_ages.npz"}


def extract_support(archive, roster):
    from rasterio.io import MemoryFile

    assert sha256(archive.read_bytes()).hexdigest() == ARCHIVE_HASH
    rows = []
    with ZipFile(archive) as z:
        mass = pd.read_csv(z.open("Data/Traits/Trait_data.csv"), encoding="latin1")
        mass.index = mass["Binomial.1.2"].str.lower()
        maps = {Path(path).stem.lower(): path for path in z.namelist()
                if path.startswith("Data/Ranges/Current/") and path.endswith(".tif")}
        for species in sorted(roster):
            key = "pipistrellus_subflavus" if species == "perimyotis_subflavus" else species
            with MemoryFile(z.read(maps[key])) as mem, mem.open() as ds:
                assert ds.crs.to_epsg() == 6933 and ds.shape == (142, 360)
                cells = (ds.read(1, masked=True).filled(0) == 1).sum()
                area = cells * abs(ds.transform.determinant) / 1e6
            rows.append((species, key, cells, area, mass.at[key, "Mass.g"], mass.at[key, "Mass.Method"]))
    columns = "species range_name cells area_km2 mass_g mass_method".split()
    support = pd.DataFrame(rows, columns=columns).set_index("species", verify_integrity=True)
    assert support[["cells", "area_km2", "mass_g"]].gt(0).all().all()
    prior = pd.read_csv(ROOT / "niche_complementarity/horizontal_support.csv").set_index("species")
    shared = prior.index.intersection(support.index)
    assert len(shared) > 0 and prior.loc[shared, "range_cells"].eq(support.loc[shared, "cells"]).all()
    support.to_csv(SUPPORT, float_format="%.12g")


def effective_layers(counts, effort):
    rates = np.asarray(counts) / effort
    return rates.sum() ** 2 / np.sum(rates**2)


def rarefied_width(counts, effort, n):
    # Conditional mean width over all subsets of n counted units, without replacement.
    counts = tuple(map(int, counts))
    denominator = comb(sum(counts), n)
    weight_sum, weighted_width = 0, 0.
    for first in product(*(range(min(c, n) + 1) for c in counts[:-1])):
        last = n - sum(first)
        if 0 <= last <= counts[-1]:
            sample = (*first, last)
            weight = prod(comb(c, k) for c, k in zip(counts, sample))
            weighted_width += (weight / denominator) * effective_layers(sample, effort)
            weight_sum += weight
    assert weight_sum == denominator
    return weighted_width


def evaluate(method, selected, support, cutoff, rarefy):
    roster = sorted(set().union(*(set(width.index) for _, _, width in selected)))
    data = support.loc[roster]
    with np.load(ROOT / TREES[method]) as tree:
        ids = [tree["names"].tolist().index(sp) for sp in roster]
        ages = tree["ages_ma"]
    trait = np.log2(data.area_km2.to_numpy())
    sims = bm_bandwidth(ages[:, ids][:, :, ids], ages.max(axis=(1, 2)),
                        np.log2(data.mass_g.to_numpy()), trait, np.random.default_rng(20261204))
    draws = np.column_stack((trait, sims))
    per_forest, panels = {}, []
    for forest, condition, width in selected:
        positions = data.index.get_indexer(width.index)
        ranks = rankdata(draws[positions], axis=0)
        ranks -= ranks.mean(axis=0)
        y = rankdata(width.round(12))
        y -= y.mean()
        rho = (y @ ranks) / (np.linalg.norm(y) * np.linalg.norm(ranks, axis=0))
        assert np.isclose(rho[0], spearmanr(trait[positions], width.round(12)).statistic)
        per_forest.setdefault(forest, []).append(rho)
        panels.append((method, cutoff, rarefy, forest, condition, len(width), rho[0]))
    forest_means = np.stack([np.mean(r, axis=0) for r in per_forest.values()])
    observed, *simulated = forest_means.mean(axis=0)
    ref = np.asarray(simulated)
    deleted = (forest_means[:, 0].sum() - forest_means[:, 0]) / (len(per_forest) - 1)
    result = (method, cutoff, rarefy, len(per_forest), len(panels), len(roster),
              sum(p[5] for p in panels), sum(forest_means[:, 0] < -1e-12), observed,
              *np.quantile(ref, [.025, .975]), two_tails(observed, ref), deleted.min(), deleted.max())
    return result, panels


def compare_call_duration(panels, support):
    # Same sites and trait-complete roster as the preceding three-layer duration analysis.
    traits = pd.read_csv(ROOT / "traits.csv").set_index("species")
    with np.load(ROOT / TREES["acoustic"]) as tree:
        eligible = traits.query("Band > 0 and duration > 0 and analysis_mass_g > 0").index.intersection(tree["names"])
    previous = pd.read_csv(OUT / "vertical_breadth_panels.csv").query(
        "method == 'three_layer_acoustic' and min_count == 5 and pseudocount == 0 and trait == 'duration'"
    ).set_index(["forest", "condition"])
    rows = []
    for method, forest, condition, counts, effort in panels:
        if method != "three_layer_acoustic" or (forest, condition) not in previous.index:
            continue
        counts = counts.loc[counts.index.intersection(eligible)].dropna().loc[lambda d: d.sum(axis=1) >= 5]
        width = np.round([effective_layers(row, effort) for row in counts.to_numpy()], 12)
        ranks = rankdata(np.column_stack([width, traits.loc[counts.index, "duration"],
                                         support.loc[counts.index, "cells"]]), axis=0)
        y, duration, area = ranks.T
        rho_duration = np.corrcoef(y, duration)[0, 1]
        old = previous.loc[(forest, condition)]
        assert old.species == len(counts) and np.isclose(rho_duration, old.rho)
        x = np.column_stack([np.ones(len(area)), area])
        residual = ranks[:, :2] - x @ np.linalg.lstsq(x, ranks[:, :2], rcond=None)[0]
        rows.append((forest, condition, len(counts), np.corrcoef(y, area)[0, 1], rho_duration,
                     np.corrcoef(residual.T)[0, 1]))
    assert len(rows) == len(previous)
    cols = "forest condition species rho_area rho_duration partial_duration_given_area".split()
    pd.DataFrame(rows, columns=cols).to_csv(OUT / "range_vertical_duration.csv", index=False, float_format="%.9g")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="rebuild species range/mass inputs from PHYLACINE 1.2.1")
    args = parser.parse_args()
    panels = source_panels()
    roster = {sp for _, _, _, counts, _ in panels
              for sp in counts.dropna().loc[lambda d: d.sum(axis=1) >= 5].index}
    if args.archive:
        extract_support(args.archive, roster)
    support = pd.read_csv(SUPPORT).set_index("species", verify_integrity=True)
    assert set(support.index) == roster
    scores, locals_ = [], []
    for cutoff, rarefy in [(5, 0), (5, 5), (10, 0), (10, 10)]:
        for method in TREES:
            selected = []
            for label, forest, condition, counts, effort in panels:
                if method != label:
                    continue
                counts = counts.dropna().loc[lambda d: d.sum(axis=1) >= cutoff]
                if len(counts) < 3 or support.loc[counts.index, "cells"].nunique() < 2:
                    continue
                assert np.all(counts >= 0) and np.all(counts == counts.astype(int)) and np.all(np.array(effort) > 0)
                width = pd.Series([rarefied_width(row, effort, rarefy) if rarefy else effective_layers(row, effort)
                                   for row in counts.to_numpy()], index=counts.index)
                if width.round(12).nunique() > 1:
                    selected.append((forest, condition, width))
            score, local = evaluate(method, selected, support, cutoff, rarefy)
            scores.append(score)
            locals_.extend(local)
    cols = ("method min_records rarefy_n forests panels species species_panel_rows negative_forests "
            "mean_rho bm_q025 bm_q975 p_two_sided omit_min omit_max").split()
    summary = pd.DataFrame(scores, columns=cols)
    primary = summary.min_records.eq(5) & summary.rarefy_n.eq(0)
    summary.loc[primary, "holm_primary"] = multipletests(summary.loc[primary, "p_two_sided"], method="holm")[1]
    summary.to_csv(OUT / "range_vertical_results.csv", index=False, float_format="%.9g")
    cols = "method min_records rarefy_n forest condition species rho".split()
    pd.DataFrame(locals_, columns=cols).to_csv(OUT / "range_vertical_forests.csv", index=False, float_format="%.9g")
    compare_call_duration(panels, support)


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
