"""Frozen EXT12: whole-window species exclusion and expected wing Rao Q.

Usage: python run_ext12.py --inputs INPUT_ZIP_DIR --out OUTPUT_DIR --protocol PROTOCOL.md [--prepare-only]
Input ZIPs are named by their immutable GitHub Actions artifact IDs.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import pathlib
import platform
import shutil
import zipfile

import numpy as np
import pandas as pd
import scipy

PROTOCOL_COMMIT = "bd6b04995ce8d777ce2d2b7bd54b182cb413e7d0"
PROTOCOL_SHA256 = "a3590cb87a0a12ca1f9a2303bde964f0d49e339a03c3e9407fcbab6795bcb880"
PINS = {
    "15911971675": "8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213",
    "15909063358": "1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",
    "15738118665": "a5d1f6621547da3ed843b1b01dab0493c3da717913f39e06867a26688cafea6b",
    "15977111477": "61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1",
}
REGIONS = ("Africa", "Australasia", "East_Asia", "Europe", "North_America", "South_America")
MODELS = ("IID", "TAX", "PHY")
EXPECTED_SUPPORT = {
    "Africa": (2257, 59, 80, 184), "Australasia": (611, 27, 43, 221),
    "East_Asia": (911, 33, 76, 188), "Europe": (937, 27, 28, 236),
    "North_America": (1421, 42, 64, 200), "South_America": (1839, 43, 53, 211),
}


def digest(b):
    return hashlib.sha256(b).hexdigest()


def encode_json(v):
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, np.generic):
        return v.item()
    if isinstance(v, pathlib.Path):
        return str(v)
    raise TypeError(type(v).__name__)


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False, default=encode_json) + "\n")


def save_csv(frame, path):
    compression = {"method": "gzip", "mtime": 0} if str(path).endswith(".gz") else None
    frame.to_csv(path, index=False, compression=compression, float_format="%.17g")


def load_inputs(root):
    receipts = {}
    archives = {}
    for artifact, expected in PINS.items():
        path = root / (artifact + ".zip")
        b = path.read_bytes()
        assert digest(b) == expected, (artifact, "archive SHA256")
        archive = zipfile.ZipFile(io.BytesIO(b))
        assert archive.testzip() is None, (artifact, "ZIP CRC")
        archives[artifact] = archive
        receipts[artifact] = {"archive_sha256": expected, "bytes": len(b), "zip_crc": "PASS", "members": {}}

    def member(artifact, suffix, expected=None):
        z = archives[artifact]
        paths = [x for x in z.namelist() if x == suffix or x.endswith("/" + suffix)]
        assert len(paths) == 1, (artifact, suffix, paths)
        b = z.read(paths[0]); h = digest(b)
        if expected is not None:
            assert h == expected
        receipts[artifact]["members"][suffix] = {"archive_path": paths[0], "bytes": len(b), "sha256": h}
        return b

    rb = member("15909063358", "all_bat_range_cache.npz", "dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8")
    tb = member("15738118665", "phylogeny.npz", "cb237a6d4d097b4b47c4ec376feb342ee519228f3b3821311952899f010a1753")
    ranges = np.load(io.BytesIO(rb), allow_pickle=False)
    tree = np.load(io.BytesIO(tb), allow_pickle=False)
    tree_receipt = json.loads(member("15738118665", "receipt.json"))
    mapping = pd.read_csv(io.BytesIO(member("15911971675", "fine_trait_mapping.csv")))
    wing_result = json.loads(member("15911971675", "result.json"))
    atlas = pd.read_csv(io.BytesIO(member("15977111477", "global_native_parent_atlas.csv.gz")), compression="gzip")
    release = json.loads(member("15977111477", "release_verification.json"))
    assert release["status"] == "PASS"
    assert len(atlas) == 15213 and len(mapping) == 1141
    assert np.array_equal(ranges["shape"], [142, 360]) and int(ranges["epsg"]) == 6933
    assert np.array_equal(mapping.species, ranges["names"])
    assert np.array_equal(mapping.family, ranges["family"])
    assert np.array_equal(mapping.genus, ranges["genus"])
    assert atlas.parent_id.is_unique
    flat_index = (atlas.row * 360 + atlas.col).to_numpy(int)
    assert np.array_equal(flat_index, atlas.parent_id)
    full = np.unpackbits(ranges["packed"], axis=1, count=142 * 360)
    assert full.sum() == 335117 and (full.sum(0) > 0).sum() == 15206
    incidence = full[:, flat_index].T
    assert np.array_equal(incidence.sum(1), atlas.mapped_richness)
    known = np.isfinite(mapping[["AR", "WL_N_m2"]]).all(1).to_numpy()
    known &= (mapping[["AR", "WL_N_m2"]].to_numpy() > 0).all(1)
    assert known.sum() == 264
    species = mapping.loc[known, ["species", "family", "genus", "AR", "WL_N_m2"]].reset_index(drop=True)
    assert species.species.is_unique and set(species.species) <= set(tree["names"])
    ti = [list(tree["names"]).index(s) for s in species.species]
    K = tree["cov"][np.ix_(ti, ti)]
    assert np.allclose(K, K.T, rtol=0, atol=1e-12)
    assert np.allclose(K.diagonal(), 1, rtol=0, atol=1e-12)
    assert np.array_equal(tree["draw_indices"], np.arange(25, 1000, 50))
    eigen_min = float(np.linalg.eigvalsh(K).min()); assert eigen_min > 0
    L = incidence[:, known]
    k = L.sum(1)
    assert np.array_equal(k, atlas.physical_known_richness)
    coverage = np.divide(k, atlas.mapped_richness, out=np.zeros(len(k), dtype=float), where=atlas.mapped_richness.to_numpy() > 0)
    primary = (k >= 5) & (coverage >= .25) & np.isin(atlas.range_window, REGIONS)
    assert primary.sum() == 7976 and L[primary].any(0).sum() == 243
    atlas["known_n"] = k
    atlas["wing_coverage"] = coverage
    atlas["block8"] = (atlas.row // 8).astype(str) + ":" + (atlas.col // 8).astype(str)
    species["primary_active"] = L[primary].any(0)
    raw_log = np.log(species[["AR", "WL_N_m2"]].to_numpy())
    scales = wing_result["source"]["scales"]["physical"]
    mu = np.asarray(scales["mean_log"]); sd = np.asarray(scales["sd_log"])
    assert np.max(abs(mu - raw_log.mean(0))) < 1e-12
    assert np.max(abs(sd - raw_log.std(0))) < 1e-12
    standardized = (raw_log - mu) / sd
    p = L / np.maximum(k, 1)[:, None]
    observed_q = 2 * (p @ np.sum(standardized ** 2, axis=1) - np.sum((p @ standardized) ** 2, axis=1))
    replay_error = float(np.max(abs(observed_q[k > 0] - atlas.physical_rao_Q.to_numpy()[k > 0])))
    assert replay_error < 1e-10
    atlas["observed_Q"] = observed_q
    return dict(receipts=receipts, tree_receipt=tree_receipt, atlas=atlas, species=species,
                raw_log=raw_log, mean_log=mu, sd_log=sd, standardized=standardized,
                incidence=L, K=K, primary=primary, shape=ranges["shape"],
                transform=ranges["transform"], epsg=int(ranges["epsg"]),
                source_audit={"range_taxa": 1141, "range_incidences": 335117, "positive_range_cells": 15206,
                              "native_atlas_rows": 15213, "wing_taxa": 264, "tree_source_tips": 285,
                              "matched_tree_wing_taxa": 264, "primary_active_taxa": 243,
                              "tree_min_eigenvalue": eigen_min, "B58V_Q_max_abs_error": replay_error})


def support(d):
    a, s, L = d["atlas"], d["species"], d["incidence"]
    folds = []
    for region in REGIONS:
        anywhere = a.range_window.to_numpy() == region
        score = anywhere & d["primary"]
        held = L[anywhere].any(0)
        train = ~held
        active = L[score].any(0)
        b = int(a.loc[score, "block8"].nunique())
        assert (int(score.sum()), b, int(held.sum()), int(train.sum())) == EXPECTED_SUPPORT[region]
        assert train.sum() >= 50 and s.loc[train, "genus"].nunique() >= 10 and s.loc[train, "family"].nunique() >= 3
        assert not np.any(L[score][:, train])
        nearest = d["K"][np.ix_(held, train)].max(1)
        row = {"region": region, "cells": int(score.sum()), "blocks8": b,
               "training_taxa": s.loc[train, "species"].tolist(), "excluded_taxa": s.loc[held, "species"].tolist(),
               "active_scored_taxa": s.loc[active, "species"].tolist(), "parent_ids": a.loc[score, "parent_id"].tolist(),
               "train_families": int(s.loc[train, "family"].nunique()), "train_genera": int(s.loc[train, "genus"].nunique()),
               "train_held_intersection": [], "held_new_family_taxa": s.loc[held & ~s.family.isin(s.loc[train, "family"]), "species"].tolist(),
               "held_new_genus_taxa": s.loc[held & ~s.genus.isin(s.loc[train, "genus"]), "species"].tolist(),
               "nearest_training_K_min": float(nearest.min()), "nearest_training_K_median": float(np.median(nearest)),
               "nearest_training_K_max": float(nearest.max())}
        folds.append(row)
    return {"status": "SUPPORT_READY", "primary_cells": 7976, "primary_active_taxa": 243,
            "source_taxa": 264, "regions": list(REGIONS), "folds": folds,
            "exclusion_rule": "Every measured species mapped to any native atlas cell in held range window",
            "weights": "equal region, equal aligned 8x8 block, equal cell within block"}


def block_scores(cells):
    rows, windows = [], []
    arms = {"primary": np.ones(len(cells), bool), "coverage50": cells.wing_coverage.to_numpy() >= .5,
            "forest_intersection": cells.forest_H1_quality.to_numpy() == 1}
    for arm, keep in arms.items():
        armcells = cells.loc[keep]
        for region in REGIONS:
            q = armcells.loc[armcells.range_window == region]
            if len(q) == 0:
                continue
            local = []
            for block, frame in q.groupby("block8", sort=True):
                row = {"arm": arm, "region": region, "block8": block, "cells": len(frame),
                       "observed_Q_mean": float(frame.observed_Q.mean()), "coverage_mean": float(frame.wing_coverage.mean())}
                for model in MODELS:
                    error = frame[model + "_Q"].to_numpy() - frame.observed_Q.to_numpy()
                    row[model + "_MSE"] = float(np.mean(error ** 2))
                    row[model + "_bias"] = float(error.mean())
                    row[model + "_Q_mean"] = float(frame[model + "_Q"].mean())
                    row[model + "_plugin_mean"] = float(frame[model + "_plugin"].mean())
                    row[model + "_uncertainty_mean"] = float(frame[model + "_uncertainty"].mean())
                local.append(row); rows.append(row)
            bf = pd.DataFrame(local)
            w = {"arm": arm, "region": region, "cells": len(q), "blocks8": len(bf), "prediction_coverage": 1.0}
            for col in ["observed_Q_mean", "coverage_mean"] + [m + suffix for m in MODELS for suffix in ("_MSE", "_bias", "_Q_mean", "_plugin_mean", "_uncertainty_mean")]:
                w[col] = float(bf[col].mean())
            for base in ("IID", "TAX"):
                w["PHY_vs_" + base + "_relative_MSE_gain"] = 1 - w["PHY_MSE"] / w[base + "_MSE"]
                w["PHY_vs_" + base + "_improving_blocks"] = int((bf.PHY_MSE < bf[base + "_MSE"]).sum())
            windows.append(w)
    bdf, wdf = pd.DataFrame(rows), pd.DataFrame(windows)
    aggregates = {}
    for arm in arms:
        w = wdf.loc[wdf.arm == arm]
        agg = {"regions": w.region.tolist(), "cells": int(w.cells.sum()), "blocks8": int(w.blocks8.sum()),
               "weighted_coverage": float(w.coverage_mean.mean())}
        for model in MODELS:
            agg[model] = {suffix: float(w[model + "_" + suffix].mean()) for suffix in ("MSE", "bias", "Q_mean", "plugin_mean", "uncertainty_mean")}
        for base in ("IID", "TAX"):
            gains = w[base + "_MSE"].to_numpy() - w.PHY_MSE.to_numpy()
            agg["PHY_vs_" + base] = {"absolute_MSE_gain": float(gains.mean()),
                                    "relative_MSE_gain": 1 - agg["PHY"]["MSE"] / agg[base]["MSE"],
                                    "improving_regions": int((gains > 0).sum()),
                                    "improving_blocks": int(w["PHY_vs_" + base + "_improving_blocks"].sum()),
                                    "leave_one_region_out_gains": {r: float(np.delete(gains, i).mean()) for i, r in enumerate(w.region)}}
        aggregates[arm] = agg
    return bdf, wdf, aggregates


def save_map(cells, d, out):
    fields = ["observed_Q", "IID_Q", "TAX_Q", "PHY_Q", "PHY_plugin", "PHY_uncertainty", "wing_coverage", "known_n"]
    grid = np.full((len(fields), 142, 360), np.nan)
    for j, field in enumerate(fields):
        grid[j, cells.row.to_numpy(int), cells.col.to_numpy(int)] = cells[field]
    np.savez_compressed(out / "native_grid_predictions.npz", values=grid, bands=np.asarray(fields),
                        transform=d["transform"], epsg=d["epsg"], nodata=np.nan)
    check = np.load(out / "native_grid_predictions.npz", allow_pickle=False)
    assert np.array_equal(grid, check["values"], equal_nan=True)
    assert np.isfinite(grid).sum(axis=(1, 2)).tolist() == [7976] * len(fields)


def run(d, out, protocol):
    from phylo_engine import (fit_iid, fit_taxonomy, fit_phylogeny, predict_iid, predict_taxonomy,
                              predict_phylogeny, standardize_prediction, expected_rao_q)
    plan = support(d)
    out.mkdir(parents=True, exist_ok=True)
    write_json(out / "source_receipts.json", {"sources": d["receipts"], "audit": d["source_audit"], "tree_receipt": d["tree_receipt"]})
    write_json(out / "support_plan.json", plan)
    save_csv(d["species"], out / "measured_species.csv")
    shutil.copyfile(protocol, out / "PROTOCOL.md")
    fits, forecasts, species_predictions, audit_errors = {}, [], [], []
    for fold in plan["folds"]:
        region = fold["region"]
        species, atlas, L = d["species"], d["atlas"], d["incidence"]
        held = species.species.isin(fold["excluded_taxa"]).to_numpy()
        train = ~held
        score = (atlas.range_window == region).to_numpy() & d["primary"]
        scorecells = atlas.loc[score, ["parent_id", "row", "col", "lon", "lat", "range_window", "block8", "mapped_richness",
                                     "known_n", "wing_coverage", "forest_H1_quality", "observed_Q"]].copy()
        P = L[score][:, held] / scorecells.known_n.to_numpy()[:, None]
        Y = d["raw_log"][train]
        tf, tg = species.loc[train, "family"].tolist(), species.loc[train, "genus"].tolist()
        hf, hg = species.loc[held, "family"].tolist(), species.loc[held, "genus"].tolist()
        Ktt = d["K"][np.ix_(train, train)]
        Kht = d["K"][np.ix_(held, train)]
        Khh = d["K"][np.ix_(held, held)]
        model_fits = {"IID": fit_iid(Y), "TAX": fit_taxonomy(Y, tf, tg), "PHY": fit_phylogeny(Y, Ktt)}
        model_predictions = {"IID": predict_iid(model_fits["IID"], int(held.sum())),
                             "TAX": predict_taxonomy(model_fits["TAX"], hf, hg),
                             "PHY": predict_phylogeny(model_fits["PHY"], Kht, Khh)}
        fits[region] = {"training_species": fold["training_taxa"], "excluded_species": fold["excluded_taxa"],
                        "fits": {}, "predictions": {}}
        moments = {"names": species.loc[held, "species"].to_numpy(str), "mean_log_scale": d["mean_log"],
                   "sd_log_scale": d["sd_log"]}
        target_traits = d["standardized"][held]
        observed_distances = np.sum((target_traits[:, None] - target_traits[None, :]) ** 2, axis=2)
        for model in MODELS:
            fit = model_fits[model]; predraw = model_predictions[model]
            assert fit.optimization["converged"]
            pred = standardize_prediction(predraw, d["mean_log"], d["sd_log"])
            q = expected_rao_q(pred, P)
            for key, suffix in (("expected", "Q"), ("plugin", "plugin"), ("uncertainty", "uncertainty")):
                scorecells[model + "_" + suffix] = q[key]
                assert np.isfinite(q[key]).all() and q[key].min() >= -1e-10
            audit_errors.append(float(np.max(abs(q["expected"] - q["plugin"] - q["uncertainty"]))))
            C, m, S = pred.row_covariance, pred.mean, pred.axis_covariance
            assert np.linalg.eigvalsh(C).min() >= -1e-10
            distance = np.sum((m[:, None] - m[None, :]) ** 2, axis=2)
            distance += np.trace(S) * (C.diagonal()[:, None] + C.diagonal()[None, :] - 2 * C)
            # Every cell, not just a few favorable examples: pair and moment forms agree.
            direct = np.einsum("ci,ij,cj->c", P, distance, P, optimize=True)
            direct_obs = np.einsum("ci,ij,cj->c", P, observed_distances, P, optimize=True)
            audit_errors.extend([float(np.max(abs(direct - q["expected"]))),
                                 float(np.max(abs(direct_obs - scorecells.observed_Q.to_numpy())))])
            fits[region]["fits"][model] = fit.summary()
            fits[region]["predictions"][model] = pred.diagnostics
            moments[model + "_mean_log"] = predraw.mean
            moments[model + "_row_covariance"] = predraw.row_covariance
            moments[model + "_axis_covariance_log"] = predraw.axis_covariance
            for j, (_, sp) in enumerate(species.loc[held].iterrows()):
                species_predictions.append({"region": region, "model": model, "species": sp.species,
                                            "family": sp.family, "genus": sp.genus,
                                            "active_scored": sp.species in fold["active_scored_taxa"],
                                            "new_family": sp.family not in tf, "new_genus": sp.genus not in tg,
                                            "nearest_training_K": float(Kht[j].max()),
                                            "observed_z_AR": float(target_traits[j, 0]), "observed_z_WL": float(target_traits[j, 1]),
                                            "predicted_z_AR": float(m[j, 0]), "predicted_z_WL": float(m[j, 1]),
                                            "variance_z_AR": float(C[j, j] * S[0, 0]), "variance_z_WL": float(C[j, j] * S[1, 1])})
        np.savez_compressed(out / ("held_moments_" + region + ".npz"), **moments)
        forecasts.append(scorecells)
        # Persist each finished fold before moving on. No errors or endpoints select a new fit.
        write_json(out / "fitted_models.json", fits)
        print(json.dumps({"completed_window": region, "cells": len(scorecells), "held_species": int(held.sum()),
                          "training_species": int(train.sum())}), flush=True)
    cells = pd.concat(forecasts, ignore_index=True).sort_values("parent_id").reset_index(drop=True)
    assert len(cells) == 7976 and cells.parent_id.is_unique
    assert max(audit_errors) < 1e-9
    blocks, windows, aggregates = block_scores(cells)
    primary = aggregates["primary"]
    adopted = all(primary["PHY_vs_" + baseline]["improving_regions"] == 6 and primary["PHY_vs_" + baseline]["absolute_MSE_gain"] > 0 for baseline in ("IID", "TAX"))
    result = {"status": "COMPLETE", "protocol_commit": PROTOCOL_COMMIT,
              "protocol_sha256": digest(protocol.read_bytes()),
              "decision": "COLD_REGION_PHYLOGENETIC_FD_TRANSFER_SCREEN_PASSED" if adopted else "PHYLOGENETIC_FD_TRANSFER_NOT_CONSISTENT_ACROSS_REGIONS",
              "broad_transfer_adoption_screen": bool(adopted), "paired_prediction_coverage": 1.0,
              "source_audit": d["source_audit"], "scales": {"mean_log": d["mean_log"], "sd_log": d["sd_log"]},
              "aggregate_scores": aggregates,
              "numerical_audit": {"status": "PASS", "max_pair_moment_or_component_error": max(audit_errors),
                                  "checks": len(audit_errors), "native_map_readback": "PASS"},
              "software": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__},
              "limitations": ["Existing compiled wing measurements; not independent measurement-source validation",
                              "Six geographic windows share taxa across test folds; cells are not independent trait replicates",
                              "Range overlap defines potential assemblages; no local abundance, occupancy or height inference",
                              "Measured subset only; missing traits are not assumed representative",
                              "Mean of 20 normalized source covariance matrices; no between-tree uncertainty integration",
                              "Separable Gaussian predictor with plug-in covariance parameters and axis covariance"]}
    save_csv(cells, out / "primary_cell_predictions.csv.gz")
    save_csv(pd.DataFrame(species_predictions), out / "held_species_predictions.csv")
    save_csv(blocks, out / "block_scores.csv")
    save_csv(windows, out / "region_scores.csv")
    save_map(cells, d, out)
    write_json(out / "result.json", result)
    print(json.dumps({"status": result["status"], "decision": result["decision"], "primary": primary}, default=encode_json), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", type=pathlib.Path, required=True)
    ap.add_argument("--out", type=pathlib.Path, required=True)
    ap.add_argument("--protocol", type=pathlib.Path, required=True)
    ap.add_argument("--prepare-only", action="store_true")
    args = ap.parse_args()
    assert digest(args.protocol.read_bytes()) == PROTOCOL_SHA256, "Frozen protocol bytes differ"
    args.out.mkdir(parents=True, exist_ok=True)
    d = load_inputs(args.inputs)
    if args.prepare_only:
        write_json(args.out / "support_plan.json", support(d))
        write_json(args.out / "source_receipts.json", {"sources": d["receipts"], "audit": d["source_audit"]})
        print(json.dumps({"status": "SUPPORT_READY", **d["source_audit"]}))
    else:
        try:
            run(d, args.out, args.protocol)
        except Exception as e:
            write_json(args.out / "failure.json", {"status": "FAILURE", "type": type(e).__name__, "error": str(e)})
            raise


if __name__ == "__main__":
    main()
