"""Independent EXT12 source/linear-algebra/export replay.

Does not import either production module, optimize covariance parameters, draw
random samples, or refit any previously completed ecological analysis. Rebuilds
GLS and universal conditional moments at the exported selected parameters, then
reconstructs every cell's Rao Q by explicit distinct-pair sums.

Usage: python independent_replay.py --inputs INPUT_ZIP_DIR --results RESULTS_DIR
       --review-json REVIEW_JSON
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path
import traceback
import zipfile

import numpy as np
import pandas as pd

PINS = {
    "15911971675": "8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",
    "15909063358": "1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",
    "15738118665": "a5d1f6621547da3ed843b1b01dab0493c3da717913f39e06867a26688cafea6b",
    "15977111477": "61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1",
}
REGIONS = ("Africa", "Australasia", "East_Asia", "Europe", "North_America", "South_America")
MODELS = ("IID", "TAX", "PHY")
SUPPORT = ((2257, 59, 80, 184), (611, 27, 43, 221), (911, 33, 76, 188),
           (937, 27, 28, 236), (1421, 42, 64, 200), (1839, 43, 53, 211))
PROTOCOL_COMMIT = "bd6b04995ce8d777ce2d2b7bd54b182cb413e7d0"
PROTOCOL_SHA = "a3590cb87a0a12ca1f9a2303bde964f0d49e339a03c3e9407fcbab6795bcb880"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def jsonload(data):
    def reject(value):
        raise ValueError("Nonfinite JSON token: " + value)
    return json.loads(data, parse_constant=reject)


class Audit:
    def __init__(self):
        self.report = {
            "status": "RUNNING", "implementation": "Independent NumPy dense linear solves and explicit distinct-pair sums",
            "production_imported": False, "optimizer_rerun": False, "new_random_draws": False,
            "absolute_tolerance": 2e-9, "relative_tolerance": 5e-9,
            "checks": 0, "numerical_errors": {}, "consumed_files": {}, "source_members": {},
        }

    def require(self, condition, label):
        self.report["checks"] += 1
        if not bool(condition):
            raise AssertionError(label)

    def numeric(self, label, actual, expected, atol=2e-9, rtol=5e-9):
        a, b = np.asarray(actual, dtype=float), np.asarray(expected, dtype=float)
        self.require(a.shape == b.shape, label + " shape")
        self.require(np.isfinite(a).all() and np.isfinite(b).all(), label + " finite")
        error = float(np.max(np.abs(a - b), initial=0))
        self.report["numerical_errors"][label] = max(error, self.report["numerical_errors"].get(label, 0.))
        self.require(np.allclose(a, b, atol=atol, rtol=rtol), label + f" discrepancy {error}")

    def read(self, path):
        data = path.read_bytes()
        self.report["consumed_files"][str(path)] = {"sha256": sha(data), "bytes": len(data)}
        return data


def read_csv(data, gzip=False):
    return pd.read_csv(io.BytesIO(data), compression="gzip" if gzip else None, float_precision="round_trip")


def load_sources(inputs, audit):
    archives = {}
    for artifact, expected in PINS.items():
        data = audit.read(inputs / (artifact + ".zip"))
        audit.require(sha(data) == expected, artifact + " archive hash")
        z = zipfile.ZipFile(io.BytesIO(data))
        audit.require(z.testzip() is None, artifact + " ZIP CRC")
        archives[artifact] = z

    def member(artifact, basename):
        z = archives[artifact]
        hits = [p for p in z.namelist() if p.rstrip("/").split("/")[-1] == basename]
        audit.require(len(hits) == 1, artifact + "/" + basename + " unique")
        data = z.read(hits[0])
        audit.report["source_members"][artifact + "/" + basename] = sha(data)
        return data

    rb = member("15909063358", "all_bat_range_cache.npz")
    kb = member("15738118665", "phylogeny.npz")
    audit.require(sha(rb) == "dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8", "range member hash")
    audit.require(sha(kb) == "cb237a6d4d097b4b47c4ec376feb342ee519228f3b3821311952899f010a1753", "tree member hash")
    ranges = np.load(io.BytesIO(rb), allow_pickle=False)
    tree = np.load(io.BytesIO(kb), allow_pickle=False)
    # Preserve the frozen consumer's exact source float parser for byte-level
    # training-response fingerprints. Exported %.17g CSVs use round_trip above.
    traits = pd.read_csv(io.BytesIO(member("15911971675", "fine_trait_mapping.csv")))
    audit.report["source_trait_parser"] = "pandas default, matching frozen raw-input consumer; exported CSVs use round_trip"
    metadata = jsonload(member("15911971675", "result.json"))
    atlas = read_csv(member("15977111477", "global_native_parent_atlas.csv.gz"), gzip=True)
    release = jsonload(member("15977111477", "release_verification.json"))
    audit.require(release["status"] == "PASS", "source release verified")
    audit.require(tuple(ranges["shape"]) == (142, 360) and int(ranges["epsg"]) == 6933, "native grid")
    audit.require(len(traits) == len(ranges["names"]) == 1141, "source species count")
    for field, key in (("species", "names"), ("family", "family"), ("genus", "genus")):
        audit.require(np.array_equal(traits[field], ranges[key]), "taxonomy order " + field)
    incidence_all = np.unpackbits(ranges["packed"], axis=1, count=51120).astype(bool)
    audit.require(int(incidence_all.sum()) == 335117 and int(incidence_all.any(0).sum()) == 15206, "range census")
    ids = atlas.parent_id.to_numpy(int)
    audit.require(len(atlas) == 15213 and atlas.parent_id.is_unique, "atlas census")
    audit.require(np.array_equal(ids, atlas.row.to_numpy(int) * 360 + atlas.col.to_numpy(int)), "atlas IDs")
    audit.require(np.array_equal(incidence_all[:, ids].sum(0), atlas.mapped_richness), "full mapped richness")
    known = np.isfinite(traits[["AR", "WL_N_m2"]]).all(1) & (traits[["AR", "WL_N_m2"]] > 0).all(1)
    species = traits.loc[known, ["species", "family", "genus", "AR", "WL_N_m2"]].reset_index(drop=True)
    audit.require(len(species) == 264 and species.species.is_unique, "wing count")
    tree_lookup = {name: i for i, name in enumerate(tree["names"])}
    audit.require(len(tree_lookup) == 285 and all(n in tree_lookup for n in species.species), "exact phylogeny join")
    ti = [tree_lookup[n] for n in species.species]
    K = tree["cov"][np.ix_(ti, ti)]
    audit.numeric("K symmetry", K, K.T, atol=1e-12, rtol=0)
    audit.numeric("K diagonal", K.diagonal(), np.ones(264), atol=1e-12, rtol=0)
    audit.require(np.linalg.eigvalsh(K).min() > 0, "K positive definite")
    audit.require(np.array_equal(tree["draw_indices"], np.arange(25, 1000, 50)), "tree draws")
    L = incidence_all[known.to_numpy()][:, ids].T
    k = L.sum(1)
    audit.require(np.array_equal(k, atlas.physical_known_richness), "wing-known counts")
    coverage = np.divide(k, atlas.mapped_richness, out=np.zeros(len(k), float), where=atlas.mapped_richness.to_numpy() > 0)
    primary = (k >= 5) & (coverage >= .25) & atlas.range_window.isin(REGIONS).to_numpy()
    audit.require(int(primary.sum()) == 7976 and int(L[primary].any(0).sum()) == 243, "fixed primary census")
    raw = np.log(species[["AR", "WL_N_m2"]].to_numpy(float))
    scales = metadata["source"]["scales"]["physical"]
    mean, sd = np.asarray(scales["mean_log"]), np.asarray(scales["sd_log"])
    audit.numeric("frozen mean", raw.mean(0), mean, atol=1e-12, rtol=0)
    audit.numeric("frozen SD", raw.std(0), sd, atol=1e-12, rtol=0)
    Z = (raw - mean) / sd
    atlas = atlas.assign(known_n=k, wing_coverage=coverage,
                         block8=(atlas.row // 8).astype(str) + ":" + (atlas.col // 8).astype(str))
    return dict(species=species, atlas=atlas, K=K, L=L, primary=primary, raw=raw,
                standardized=Z, mean=mean, sd=sd, transform=ranges["transform"])


def row_kernel(model, parameters, K, families, genera):
    n = len(families)
    if model == "IID":
        return np.eye(n)
    if model == "PHY":
        lam = parameters["lambda"]
        return (1 - lam) * np.eye(n) + lam * K
    p = parameters
    F = np.asarray(families)[:, None] == np.asarray(families)[None, :]
    G = np.asarray(genera)[:, None] == np.asarray(genera)[None, :]
    return p["w0"] * np.eye(n) + p["wF"] * F + p["wG"] * G


def pair_sum(weights, distances):
    """Upper triangle only: each unordered species pair has mass 2 p_i p_j."""
    result = np.zeros(weights.shape[0])
    for i in range(weights.shape[1]):
        for j in range(i + 1, weights.shape[1]):
            result += 2 * weights[:, i] * weights[:, j] * distances[i, j]
    return result


def replay(args, audit):
    d = load_sources(args.inputs, audit)
    root = args.results
    result = jsonload(audit.read(root / "result.json"))
    fits = jsonload(audit.read(root / "fitted_models.json"))
    support = jsonload(audit.read(root / "support_plan.json"))
    cells = read_csv(audit.read(root / "primary_cell_predictions.csv.gz"), gzip=True)
    exported_species = read_csv(audit.read(root / "measured_species.csv"))
    exported_blocks = read_csv(audit.read(root / "block_scores.csv"))
    exported_regions = read_csv(audit.read(root / "region_scores.csv"))
    species_forecasts = read_csv(audit.read(root / "held_species_predictions.csv"))
    protocol = audit.read(root / "PROTOCOL.md")
    audit.require(sha(protocol) == result["protocol_sha256"] == PROTOCOL_SHA, "frozen protocol hash")
    audit.require(result["protocol_commit"] == PROTOCOL_COMMIT and result["status"] == "COMPLETE", "protocol/complete status")
    sp, atlas, L, K = d["species"], d["atlas"], d["L"], d["K"]
    audit.require(np.array_equal(sp.species, exported_species.species), "exported species order")
    for col in ("AR", "WL_N_m2"):
        audit.numeric("exported " + col, exported_species[col], sp[col], atol=1e-12, rtol=0)
    for col in ("family", "genus"):
        audit.require(np.array_equal(exported_species[col], sp[col]), "exported taxonomy " + col)
    audit.require(np.array_equal(exported_species.primary_active, L[d["primary"]].any(0)), "exported activity")
    expected_ids = np.sort(atlas.loc[d["primary"], "parent_id"].to_numpy(int))
    audit.require(np.array_equal(cells.parent_id, expected_ids), "exact sorted primary cells")
    audit.require(support["primary_cells"] == 7976 and support["primary_active_taxa"] == 243, "support receipt")
    independent = cells[["parent_id"]].copy().set_index("parent_id")
    indexed_atlas = atlas.set_index("parent_id")
    for col in ("row", "col", "range_window", "block8", "mapped_richness", "known_n", "forest_H1_quality"):
        audit.require(np.array_equal(cells[col], indexed_atlas.loc[cells.parent_id, col]), "cell metadata " + col)
        independent[col] = indexed_atlas.loc[independent.index, col]
    independent["wing_coverage"] = indexed_atlas.loc[independent.index, "wing_coverage"]
    audit.numeric("cell coverage", cells.wing_coverage, independent.wing_coverage)
    fold_diagnostics = []
    species_diagnostics = []
    for region, expected_support in zip(REGIONS, SUPPORT):
        inside = atlas.range_window.to_numpy() == region
        held = L[inside].any(0)
        train = ~held
        scored = inside & d["primary"]
        subset = atlas.loc[scored]
        expected = (int(scored.sum()), int(subset.block8.nunique()), int(held.sum()), int(train.sum()))
        audit.require(expected == expected_support, region + " frozen support")
        audit.require(not L[scored][:, train].any(), region + " zero train/held overlap")
        audit.require(fits[region]["training_species"] == sp.loc[train, "species"].tolist(), region + " training roster")
        audit.require(fits[region]["excluded_species"] == sp.loc[held, "species"].tolist(), region + " excluded roster")
        fold = next(x for x in support["folds"] if x["region"] == region)
        audit.require(fold["training_taxa"] == fits[region]["training_species"] and fold["excluded_taxa"] == fits[region]["excluded_species"], region + " support/fits roster agreement")
        audit.require(fold["parent_ids"] == subset.parent_id.tolist(), region + " support cells")
        moments = np.load(io.BytesIO(audit.read(root / ("held_moments_" + region + ".npz"))), allow_pickle=False)
        audit.require(np.array_equal(moments["names"], sp.loc[held, "species"]), region + " moment species order")
        audit.numeric("moment frozen mean", moments["mean_log_scale"], d["mean"], atol=1e-12, rtol=0)
        audit.numeric("moment frozen sd", moments["sd_log_scale"], d["sd"], atol=1e-12, rtol=0)
        P = L[scored][:, held] / subset.known_n.to_numpy(float)[:, None]
        y = d["raw"][train]
        true = d["standardized"][held]
        observed_dist = np.sum((true[:, None, :] - true[None, :, :]) ** 2, axis=2)
        qobs = pair_sum(P, observed_dist)
        independent.loc[subset.parent_id, "observed_Q"] = qobs
        audit.numeric(region + " observed Q source", qobs, subset.physical_rao_Q)
        audit.numeric(region + " observed Q exported", qobs, cells.set_index("parent_id").loc[subset.parent_id, "observed_Q"])
        hashes = hashlib.sha256(json.dumps(y.shape).encode() + np.ascontiguousarray(y, dtype="<f8").tobytes()).hexdigest()
        one = np.ones(len(y))
        for model in MODELS:
            tag = region + "/" + model
            f = fits[region]["fits"][model]
            pars = f["parameters"]
            audit.require(f["train_traits_sha256"] == hashes and f["n_train"] == len(y), tag + " raw training data hash")
            audit.require(f["optimization"]["converged"] is True, tag + " optimizer convergence")
            if model == "PHY":
                audit.require(0 <= pars["lambda"] <= 1, tag + " lambda bounds")
            if model == "TAX":
                audit.require(pars["w0"] >= 1e-6 - 1e-14 and min(pars.values()) >= 0 and abs(sum(pars.values()) - 1) < 1e-12, tag + " simplex")
            candidates = f["optimization"].get("candidates", [])
            if candidates:
                valid = [c for c in candidates if c["valid"] and c["optimizer_success"]]
                best = min(c["objective"] for c in valid)
                tol = f["optimization"]["tie_tolerance"]
                audit.require(f["objective"] <= best + tol + 1e-10, tag + " selected candidate optimum")
                audit.require(not any(c["valid"] and not c["optimizer_success"] and c["objective"] < best - tol for c in candidates), tag + " no superior unconverged candidate")
            V = row_kernel(model, pars, K, sp.family.to_numpy(), sp.genus.to_numpy())
            A, B, H = V[np.ix_(train, train)], V[np.ix_(held, train)], V[np.ix_(held, held)]
            # Independent dense inverse/normal equations; production uses Cholesky solves.
            inverse = np.linalg.solve(A, np.eye(len(y)))
            v = inverse @ one
            precision = float(one @ v)
            b = (v @ y) / precision
            residual = y - b
            S = residual.T @ inverse @ residual / (len(y) - 1)
            S = (S + S.T) * .5
            signA, ldA = np.linalg.slogdet(A)
            signS, ldS = np.linalg.slogdet(S)
            audit.require(signA > 0 and signS > 0 and np.linalg.eigvalsh(S).min() > 0, tag + " covariance positivity")
            objective = 2 * ldA + 2 * np.log(precision) + (len(y) - 1) * ldS
            mean = b + B @ inverse @ residual
            gap = np.ones(int(held.sum())) - B @ v
            schur = H - B @ inverse @ B.T
            C = schur + np.outer(gap, gap) / precision
            C = .5 * (C + C.T)
            audit.require(np.linalg.eigvalsh(.5 * (schur + schur.T)).min() > -1e-9 and np.linalg.eigvalsh(C).min() > -1e-9, tag + " predictive PSD")
            audit.numeric(tag + " intercept", b, f["intercept"])
            audit.numeric(tag + " REML objective", objective, f["objective"])
            audit.numeric(tag + " training axis covariance", S, f["axis_covariance"])
            audit.numeric(tag + " mean moment", mean, moments[model + "_mean_log"])
            audit.numeric(tag + " row moment", C, moments[model + "_row_covariance"])
            audit.numeric(tag + " axis moment", S, moments[model + "_axis_covariance_log"])
            m = (mean - d["mean"]) / d["sd"]
            Sstd = S / np.outer(d["sd"], d["sd"])
            location_distance = np.sum((m[:, None, :] - m[None, :, :]) ** 2, axis=2)
            uncertainty_distance = np.trace(Sstd) * (C.diagonal()[:, None] + C.diagonal()[None, :] - 2 * C)
            qmean, qcov = pair_sum(P, location_distance), pair_sum(P, uncertainty_distance)
            for suffix, values in (("Q", qmean + qcov), ("plugin", qmean), ("uncertainty", qcov)):
                independent.loc[subset.parent_id, model + "_" + suffix] = values
                audit.numeric(tag + " cell " + suffix, values, cells.set_index("parent_id").loc[subset.parent_id, model + "_" + suffix])
            predictions = species_forecasts.loc[(species_forecasts.region == region) & (species_forecasts.model == model)].set_index("species").loc[sp.loc[held, "species"]]
            audit.numeric(tag + " species observed traits", predictions[["observed_z_AR", "observed_z_WL"]], true)
            audit.numeric(tag + " species means", predictions[["predicted_z_AR", "predicted_z_WL"]], m)
            audit.numeric(tag + " species variances", predictions[["variance_z_AR", "variance_z_WL"]], C.diagonal()[:, None] * Sstd.diagonal())
            active = L[scored][:, held].any(0)
            audit.require(np.array_equal(predictions.active_scored.to_numpy(bool), active), tag + " species active flags")
            active_error = np.mean((m[active] - true[active]) ** 2, axis=1)
            exported_active_error = np.mean((predictions.loc[active, ["predicted_z_AR", "predicted_z_WL"]].to_numpy() - predictions.loc[active, ["observed_z_AR", "observed_z_WL"]].to_numpy()) ** 2, axis=1)
            audit.numeric(tag + " species mean squared errors", active_error, exported_active_error)
            species_diagnostics.append({"region": region, "model": model, "active_species": int(active.sum()),
                                        "mean_two_axis_squared_error": float(active_error.mean())})
            fold_diagnostics.append({"region": region, "model": model, "training_taxa": len(y), "held_taxa": int(held.sum()),
                                     "objective": float(objective), "selected_parameters": pars,
                                     "minimum_conditional_row_eigenvalue": float(np.linalg.eigvalsh(C).min())})

    # Rebuild all primary and fixed-secondary summaries from independently reconstructed cells.
    masks = {"primary": np.ones(len(independent), bool), "coverage50": independent.wing_coverage.to_numpy() >= .5,
             "forest_intersection": independent.forest_H1_quality.to_numpy() == 1}
    recomputed = {}
    total_block_rows, total_region_rows = 0, 0
    for arm, mask in masks.items():
        window_rows = []
        for region in REGIONS:
            selected = independent.loc[mask & (independent.range_window.to_numpy() == region)]
            if len(selected) == 0:
                continue
            block_rows = []
            for block, group in selected.groupby("block8", sort=True):
                row = {"observed_Q_mean": float(group.observed_Q.mean()), "coverage_mean": float(group.wing_coverage.mean())}
                for model in MODELS:
                    errors = group[model + "_Q"].to_numpy() - group.observed_Q.to_numpy()
                    row[model + "_MSE"] = float(np.dot(errors, errors) / len(errors))
                    row[model + "_bias"] = float(np.sum(errors) / len(errors))
                    for suffix, source in (("Q_mean", "Q"), ("plugin_mean", "plugin"), ("uncertainty_mean", "uncertainty")):
                        row[model + "_" + suffix] = float(group[model + "_" + source].mean())
                old = exported_blocks.loc[(exported_blocks.arm == arm) & (exported_blocks.region == region) & (exported_blocks.block8 == block)]
                audit.require(len(old) == 1 and int(old.iloc[0].cells) == len(group), arm + "/" + region + "/" + block + " block identity")
                audit.numeric("all block summaries", [row[k] for k in row], old.iloc[0][list(row)].to_numpy(float))
                block_rows.append(row); total_block_rows += 1
            averages = {key: float(np.mean([row[key] for row in block_rows])) for key in block_rows[0]}
            old = exported_regions.loc[(exported_regions.arm == arm) & (exported_regions.region == region)]
            audit.require(len(old) == 1 and int(old.iloc[0].cells) == len(selected) and int(old.iloc[0].blocks8) == len(block_rows), arm + "/" + region + " region identity")
            audit.numeric("all region summaries", [averages[k] for k in averages], old.iloc[0][list(averages)].to_numpy(float))
            audit.numeric("complete prediction coverage", float(old.iloc[0].prediction_coverage), 1., atol=0, rtol=0)
            window_rows.append({"region": region, "cells": len(selected), "blocks": len(block_rows), **averages,
                                **{base + "_improving_blocks": sum(b["PHY_MSE"] < b[base + "_MSE"] for b in block_rows) for base in ("IID", "TAX")}})
            total_region_rows += 1
        oldagg = result["aggregate_scores"][arm]
        audit.require(oldagg["regions"] == [r["region"] for r in window_rows], arm + " aggregate regions")
        audit.require(oldagg["cells"] == sum(r["cells"] for r in window_rows) and oldagg["blocks8"] == sum(r["blocks"] for r in window_rows), arm + " aggregate counts")
        audit.numeric("all aggregate coverage", oldagg["weighted_coverage"], np.mean([r["coverage_mean"] for r in window_rows]))
        mses = {}
        for model in MODELS:
            summaries = {suffix: float(np.mean([r[model + "_" + suffix] for r in window_rows])) for suffix in ("MSE", "bias", "Q_mean", "plugin_mean", "uncertainty_mean")}
            for key, value in summaries.items():
                audit.numeric("all aggregate " + key, value, oldagg[model][key])
            mses[model] = summaries["MSE"]
        improvements = {}
        for baseline in ("IID", "TAX"):
            delta = np.array([r[baseline + "_MSE"] - r["PHY_MSE"] for r in window_rows])
            old = oldagg["PHY_vs_" + baseline]
            audit.numeric("all aggregate absolute gains", delta.mean(), old["absolute_MSE_gain"])
            audit.numeric("all aggregate relative gains", 1 - mses["PHY"] / mses[baseline], old["relative_MSE_gain"])
            audit.require(int((delta > 0).sum()) == old["improving_regions"], arm + "/" + baseline + " positive regions")
            audit.require(sum(r[baseline + "_improving_blocks"] for r in window_rows) == old["improving_blocks"], arm + "/" + baseline + " positive blocks")
            for i, r in enumerate(window_rows):
                audit.numeric("all omitted-region gains", np.delete(delta, i).mean(), old["leave_one_region_out_gains"][r["region"]])
            improvements[baseline] = int((delta > 0).sum())
        recomputed[arm] = {"MSE": mses, "improving_regions": improvements, "windows": window_rows}
    audit.require(total_block_rows == len(exported_blocks) and total_region_rows == len(exported_regions), "no duplicate or unexplained score rows")
    primary = recomputed["primary"]
    adoption = len(primary["windows"]) == 6 and all(primary["improving_regions"][b] == 6 and primary["MSE"]["PHY"] < primary["MSE"][b] for b in ("IID", "TAX"))
    audit.require(result["broad_transfer_adoption_screen"] is adoption, "adoption decision")
    decision = "COLD_REGION_PHYLOGENETIC_FD_TRANSFER_SCREEN_PASSED" if adoption else "PHYLOGENETIC_FD_TRANSFER_NOT_CONSISTENT_ACROSS_REGIONS"
    audit.require(result["decision"] == decision and result["paired_prediction_coverage"] == 1., "decision and complete coverage")
    raster = np.load(io.BytesIO(audit.read(root / "native_grid_predictions.npz")), allow_pickle=False)
    expected_bands = ["observed_Q", "IID_Q", "TAX_Q", "PHY_Q", "PHY_plugin", "PHY_uncertainty", "wing_coverage", "known_n"]
    audit.require(raster["bands"].tolist() == expected_bands and raster["values"].shape == (8, 142, 360) and int(raster["epsg"]) == 6933, "map bands/geometry")
    audit.numeric("map transform", raster["transform"], d["transform"], atol=0, rtol=0)
    rows, cols = independent.row.to_numpy(int), independent.col.to_numpy(int)
    for band, label in enumerate(expected_bands):
        layer = raster["values"][band]
        audit.require(int(np.isfinite(layer).sum()) == 7976, "map valid-pixel count " + label)
        audit.numeric("map values " + label, layer[rows, cols], independent[label])
    species_table = pd.DataFrame(species_diagnostics).pivot(index="region", columns="model", values="mean_two_axis_squared_error").loc[list(REGIONS)]
    weighted_observed = float(np.mean([r["observed_Q_mean"] for r in primary["windows"]]))
    weighted_phy = {suffix: float(np.mean([r["PHY_" + suffix] for r in primary["windows"]])) for suffix in ("Q_mean", "plugin_mean", "uncertainty_mean")}
    audit.report.update(status="PASS", source_wing_taxa=264, source_tree_taxa=285, scored_cells=7976,
                        models_reconstructed=18, folds=fold_diagnostics, aggregate_replay=recomputed,
                        broad_transfer_adoption_screen=adoption, decision=decision,
                        paired_prediction_coverage=1.0, maximum_absolute_disagreement=max(audit.report["numerical_errors"].values()),
                        species_mean_prediction_diagnostic={
                            "scope": "Predeclared secondary diagnostic, active scored taxa only; equal species within window, mean squared error across two fixed axes; no new test",
                            "region_rows": species_diagnostics,
                            "equal_region_MSE": {model: float(species_table[model].mean()) for model in MODELS},
                            "PHY_better_than_TAX_windows": int((species_table.PHY < species_table.TAX).sum()),
                            "TAX_better_than_PHY_windows": int((species_table.TAX < species_table.PHY).sum())},
                        fixed_output_readouts={
                            "scope": "Arithmetic of already exported primary forecasts, geographic equal-window/block/cell weights; ratios are ratios of weighted means",
                            "observed_Q_mean": weighted_observed, "PHY_Q_mean": weighted_phy["Q_mean"],
                            "PHY_plugin_mean": weighted_phy["plugin_mean"], "PHY_uncertainty_mean": weighted_phy["uncertainty_mean"],
                            "PHY_covariance_share_of_expected_mean_Q": weighted_phy["uncertainty_mean"] / weighted_phy["Q_mean"],
                            "PHY_plugin_relative_bias_vs_observed_mean_Q": weighted_phy["plugin_mean"] / weighted_observed - 1},
                        limitations=["Selected parameters checked by linear algebra; optimizer search was not rerun",
                                     "Original ecological source extraction and phylogenetic posterior draws were not repeated",
                                     "PNG/GeoTIFF presentation, if generated separately, is not covered; exported native-grid NPZ is covered"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", type=Path, required=True)
    ap.add_argument("--results", type=Path, required=True)
    ap.add_argument("--review-json", type=Path, required=True)
    args = ap.parse_args()
    audit = Audit()
    try:
        replay(args, audit)
    except Exception as exc:
        audit.report.update(status="FAIL", error_type=type(exc).__name__, error=str(exc), traceback=traceback.format_exc())
        raise
    finally:
        args.review_json.parent.mkdir(parents=True, exist_ok=True)
        audit.report["review_script_sha256"] = sha(Path(__file__).read_bytes())
        args.review_json.write_text(json.dumps(audit.report, indent=2, allow_nan=False) + "\n")
    print(json.dumps({k: audit.report[k] for k in ("status", "checks", "models_reconstructed", "scored_cells", "maximum_absolute_disagreement", "decision")}))


if __name__ == "__main__":
    main()
