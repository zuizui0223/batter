"""Fit the prespecified transfer comparison on pinned bat maps and field summaries.

python check_transfer.py --repository PATH_TO_BATTER --v78 PATH_TO_full_cell_climate.csv --output DIRECTORY
Retrieve the V78 input with gh run download 46879411271 -R zuizui0223/batter -n v78-fine-climate-breadth.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

REV = "1f63065620980fd6a52a6a9673cc465fcfc9fc2c"
HOME_PATH = "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/"
CONTROLS = ["row", "mean10", "sd10", "bio1", "bio12", "local_bio1", "local_bio12",
            "log1p_RH98", "log1p_PAI", "lower_PAVD_fraction", "cover", "richness"]


def groups(labels):
    return pd.get_dummies(pd.Series(labels), dtype=float).to_numpy()


def partition_weights(frame):
    sizes = frame.groupby(["region", "block"]).row.transform("size")
    blocks = frame.groupby("region").block.transform("nunique")
    return 1 / (frame.region.nunique() * blocks.to_numpy() * sizes.to_numpy())


def predictions(x, y, train, test, w):
    # Factor the weighted ridge fit once, then solve all simulated responses together.
    mu = w @ x[train]
    sd = np.sqrt(w @ ((x[train] - mu) ** 2))
    keep = sd > 1e-10
    xt = (x[train][:, keep] - mu[keep]) / sd[keep]
    xv = (x[test][:, keep] - mu[keep]) / sd[keep]
    weighted = xt.T * w
    beta = np.linalg.solve(weighted @ xt + 0.1 * np.eye(xt.shape[1]), weighted @ y[train])
    return w @ y[train] + xv @ beta


def load_tables(repo):
    digests = {}

    def read(name):
        b = subprocess.check_output(["git", "-C", str(repo), "show", REV + ":" + HOME_PATH + name])
        digests[name] = hashlib.sha256(b).hexdigest()
        return b

    def csv(name):
        return pd.read_csv(io.BytesIO(read(name)))

    grid = csv("macro_vertical_geography/cell_geography.csv")
    profiles = csv("macro_vertical_geography/species_profiles.csv")
    field = csv("field.csv")
    italy = csv("acoustic_resource_validation/italy_passes.csv")
    italy = italy[italy.exact_species].groupby(["taxon", "layer"]).passes.sum().unstack(fill_value=0)
    italy = italy.rename(columns={"ground": "low", "canopy": "high"}).reset_index()
    italy["species"] = italy.taxon.str.lower().str.replace(" ", "_")
    field = pd.concat([field, italy.assign(method="acoustic", forest="Apennines", effort_ratio=1.)])
    support = csv("niche_complementarity/horizontal_support.csv").set_index("species")
    field = field[field.species.isin(support.index) & (field.low + field.high >= 5)].copy()
    field.loc[field.forest.eq("Catuaba"), "effort_ratio"] = .25
    assert len(field) == 159 and not field.duplicated(["method", "forest", "species"]).any()
    ranges = {}
    for i in range(1, 7):
        data = json.loads(read(f"macro_vertical_geography/range_runs_{i:02d}.json"))
        assert data["shape"] == [142, 360]
        for sp in data["rows"]:
            mask = np.zeros(51120, dtype=bool)
            for start, length in zip(sp["runs"][::2], sp["runs"][1::2]):
                mask[start:start + length] = True
            assert sp["species"] not in ranges and mask.sum() == sp["cells"] == support.at[sp["species"], "range_cells"]
            ranges[sp["species"]] = mask
    assert len(ranges) == 89
    with np.load(io.BytesIO(read("acoustic_resource_validation/expanded_node_ages.npz"))) as trees:
        ages = trees["ages_ma"]
        names = list(trees["names"])
        kin = (1 - ages / ages.max(axis=(1, 2), keepdims=True)).mean(axis=0)
    return grid, profiles, field, ranges, names, kin, digests


def profile_draws(f, species, names, kin, capture):
    n = (f.low + f.high).to_numpy()
    hi = np.minimum(n, 30) * f.high.to_numpy() / n + .5
    lo = np.minimum(n, 30) * f.low.to_numpy() / n + .5
    idx = [names.index(s) for s in f.species]
    tau, fraction = (3.080216849, .9) if capture else (2.117000017, .7)
    cov = tau * fraction * kin[np.ix_(idx, idx)] + np.diag(tau * (1 - fraction) + 1 / hi + 1 / lo)
    forest = groups(f.forest)
    center = np.eye(len(f)) - (forest / forest.sum(axis=0)) @ forest.T
    member = (np.array(species)[:, None] == f.species.to_numpy()).astype(float)
    transform = (member / member.sum(axis=1, keepdims=True)) @ center
    rng = np.random.default_rng(20261203 + int(capture))
    sim = np.linalg.cholesky(cov) @ rng.standard_normal((len(f), 999))
    obs = np.log(hi / lo) - np.log(f.effort_ratio.to_numpy())
    return transform @ np.column_stack([obs, sim])


def run(repo, v78, output):
    grid, profiles, field, ranges, names, kin, digests = load_tables(repo)
    env = pd.read_csv(v78)
    digests["V78/full_cell_climate.csv"] = hashlib.sha256(v78.read_bytes()).hexdigest()
    assert digests["V78/full_cell_climate.csv"] == "b9fc2b6e64e0af884bb3e49a0c7e0c26111baaa0c59dddbde5e474b635189d95"
    assert len(env) == 2487 and not env.duplicated(["row", "col"]).any()
    assert not grid.duplicated(["method", "row", "col"]).any()
    assert np.array_equal(grid.cell, grid.row * 360 + grid.col)
    overlap = grid.merge(env, on=["row", "col"], validate="many_to_one")
    assert sorted(overlap.region.unique()) == ["East_Asia", "North_America", "South_America"]
    counts, rows, tests, diagnostics = [], [], [], {}
    for method in ["acoustic", "capture"]:
        d = overlap[overlap.method == method].reset_index(drop=True)
        f = field[field.method == method].sort_values(["forest", "species"])
        ref = profiles[profiles.method == method].set_index("species").sort_index()
        species = list(ref.index)
        z = profile_draws(f, species, names, kin, method == "capture")
        incidence = np.column_stack([ranges[s][d.cell] for s in species])
        assert np.array_equal(incidence.sum(axis=1), d.richness)
        wspecies = incidence / d.richness.to_numpy()[:, None]
        y = wspecies @ (z ** 2) - (wspecies @ z) ** 2
        e1 = np.max(abs(z[:, 0] - ref.relative_upper_logodds.to_numpy()))
        e2 = np.max(abs(y[:, 0] - d.within_variance.to_numpy()))
        assert max(e1, e2) < 1e-10
        diagnostics[method] = {"profile_max_error": e1, "mapped_variance_max_error": e2}
        genus = wspecies @ groups([s.split("_")[0] for s in species])
        baseline = np.column_stack([d[CONTROLS].to_numpy(), genus])
        added = np.column_stack([baseline, d.eta])
        assert np.isfinite(added).all() and np.isfinite(y).all()
        folds = np.full(len(d), -1)
        for region, cells in d.groupby("region"):
            keys = sorted(cells.block.unique(), key=lambda b: hashlib.sha256(b.encode()).hexdigest())
            folds[cells.index] = cells.block.map({key: i % 5 for i, key in enumerate(keys)})
            counts.append(dict(method=method, region=region, cells=len(cells), blocks=len(keys),
                               min_richness=cells.richness.min(), max_richness=cells.richness.max()))
        assert min(folds) == 0 and max(folds) == 4
        for scheme, labels in [("region", d.region.to_numpy()), ("block", folds)]:
            residuals = [np.empty_like(y), np.empty_like(y)]
            for held in np.unique(labels):
                test = labels == held
                train = ~test
                w = partition_weights(d.loc[train])
                assert abs(w.sum() - 1) < 1e-12
                for errors, x in zip(residuals, [baseline, added]):
                    errors[test] = (y[test] - predictions(x, y, train, test, w)) ** 2
            scores = []
            for region, frame in d.groupby("region"):
                w = partition_weights(frame)
                pair = np.array([w @ e[frame.index] for e in residuals])
                scores.append(pair)
                rows.append(dict(method=method, scheme=scheme, region=region, baseline=pair[0, 0],
                                 with_structure=pair[1, 0], gain=pair[0, 0]-pair[1, 0]))
            mean = np.mean(scores, axis=0)
            gain = mean[0] - mean[1]
            p = (1 + (gain[1:] >= gain[0]).sum()) / len(gain)
            tests.append(dict(method=method, scheme=scheme, baseline=mean[0, 0], with_structure=mean[1, 0],
                              gain=gain[0], positive_regions=int(sum(s[0, 0] > s[1, 0] for s in scores)),
                              null_lower=np.quantile(gain[1:], .025), null_upper=np.quantile(gain[1:], .975),
                              p_upper=p))
    tests = pd.DataFrame(tests)
    ix = tests[tests.scheme.eq("region")].sort_values("p_upper").index
    tests.loc[ix, "p_holm_primary"] = np.maximum.accumulate(np.minimum(1., tests.loc[ix, "p_upper"] * [2, 1]))
    output.mkdir(parents=True, exist_ok=True)
    tests.to_csv(output / "scores.csv", index=False)
    pd.DataFrame(rows).to_csv(output / "region_scores.csv", index=False)
    pd.DataFrame(counts).to_csv(output / "coverage.csv", index=False)
    receipt = {"revision": REV, "source_sha256": digests, "distinct_overlap_cells": len(overlap.drop_duplicates(["row","col"])),
               "map_rows_by_method": grid.method.value_counts().to_dict(), "replay": diagnostics}
    (output / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(tests.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--v78", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run(args.repository, args.v78, args.output)
