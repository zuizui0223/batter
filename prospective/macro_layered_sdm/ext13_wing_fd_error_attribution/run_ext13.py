"""EXT13: exact accounting of frozen TAX-to-PHY forecast-error differences.

No model fitting, optimization, permutations, new inferential tests, or changes
to the EXT12 scoring cohort occur here. --prepare-only reads and verifies source
schemas, hashes and identities without calculating any new decomposition.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path
import platform
import shutil
import zipfile

import numpy as np
import pandas as pd

MANIFEST_SHA256 = "4b31ec843c6f0cb0b547aec8d89b1b9b8a7abbb621b0fca0b574753597b1c2cd"
RANGE_ZIP_SHA256 = "1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f"
RANGE_MEMBER_SHA256 = "dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8"
REGIONS = ("Africa", "Australasia", "East_Asia", "Europe", "North_America", "South_America")
MODELS = ("TAX", "PHY")
CLASSES = ("BF", "BG", "WG")
PARTS = ("mean", "covariance")
EXPECTED_COUNTS = (2257, 611, 911, 937, 1421, 1839)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def json_default(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, Path):
        return str(value)
    raise TypeError(type(value).__name__)


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False, default=json_default) + "\n")


def save_csv(frame, path):
    compression = {"method": "gzip", "mtime": 0} if str(path).endswith(".gz") else None
    frame.to_csv(path, index=False, compression=compression, float_format="%.17g")


def require(value, message):
    if not bool(value):
        raise ValueError(message)


class Audit:
    def __init__(self):
        self.count = 0
        self.errors = {}

    def close(self, label, a, b, atol=1e-9, rtol=1e-9):
        a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
        require(a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all(), label + " shape/finite")
        error = float(np.max(np.abs(a - b), initial=0.))
        self.count += 1
        self.errors[label] = max(error, self.errors.get(label, 0.))
        bound = np.maximum(atol, rtol * np.maximum(np.abs(a), np.abs(b)))
        require(np.all(np.abs(a - b) <= bound), label + " discrepancy " + str(error))

    def summary(self):
        return {"status": "PASS", "checks": self.count, "absolute_tolerance": 1e-9,
                "relative_tolerance": 1e-9, "tolerance_rule": "max(absolute, relative*max(abs(a),abs(b)))",
                "max_abs_error": max(self.errors.values(), default=0.),
                "max_errors_by_check": self.errors}


def load_sources(source, range_zip):
    manifest_bytes = (source / "release_manifest.json").read_bytes()
    require(digest(manifest_bytes) == MANIFEST_SHA256, "EXT12 release manifest hash")
    manifest = json.loads(manifest_bytes)
    pins = {item["path"]: item for item in manifest["files"]}
    receipt = {"release_manifest_sha256": MANIFEST_SHA256, "files": {}}

    def read(name):
        require(name in pins, "unlisted EXT12 member " + name)
        data = (source / name).read_bytes()
        pin = pins[name]
        require(len(data) == pin["bytes"] and digest(data) == pin["sha256"], "EXT12 member hash " + name)
        receipt["files"][name] = {"bytes": len(data), "sha256": digest(data)}
        return data

    def csv(name):
        return pd.read_csv(io.BytesIO(read(name)), compression="gzip" if name.endswith(".gz") else None,
                           float_precision="round_trip")

    cells = csv("primary_cell_predictions.csv.gz")
    species = csv("measured_species.csv")
    blocks, regions = csv("block_scores.csv"), csv("region_scores.csv")
    species_forecasts = csv("held_species_predictions.csv")
    support = json.loads(read("support_plan.json"))
    fitted = json.loads(read("fitted_models.json"))
    previous = json.loads(read("result.json"))
    independent = json.loads(read("independent_review.json"))
    ext12_receipts = json.loads(read("source_receipts.json"))
    require(previous["status"] == "COMPLETE" and independent["status"] == "PASS", "completed verified EXT12")
    require(ext12_receipts["sources"]["15909063358"]["archive_sha256"] == RANGE_ZIP_SHA256, "EXT12 original range receipt")
    moments = {r: dict(np.load(io.BytesIO(read("held_moments_" + r + ".npz")), allow_pickle=False)) for r in REGIONS}
    raw_range = range_zip.read_bytes()
    require(digest(raw_range) == RANGE_ZIP_SHA256, "range ZIP hash")
    with zipfile.ZipFile(io.BytesIO(raw_range)) as z:
        require(z.testzip() is None, "range ZIP CRC")
        hits = [n for n in z.namelist() if n.rsplit("/", 1)[-1] == "all_bat_range_cache.npz"]
        require(len(hits) == 1, "unique range member")
        range_bytes = z.read(hits[0])
    require(digest(range_bytes) == RANGE_MEMBER_SHA256, "range member hash")
    receipt["range"] = {"artifact_id": "15909063358", "zip_sha256": RANGE_ZIP_SHA256,
                        "member_sha256": RANGE_MEMBER_SHA256, "zip_crc": "PASS"}
    ranges = np.load(io.BytesIO(range_bytes), allow_pickle=False)
    require(tuple(ranges["shape"]) == (142, 360) and int(ranges["epsg"]) == 6933, "native range geometry")
    full = np.unpackbits(ranges["packed"], axis=1, count=51120).astype(bool)
    require(len(ranges["names"]) == 1141 and int(full.sum()) == 335117 and int(full.any(0).sum()) == 15206, "range census")
    require(len(species) == 264 and species.species.is_unique, "exact measured roster")
    lookup = {s: i for i, s in enumerate(ranges["names"])}
    indices = [lookup[s] for s in species.species]
    require(np.array_equal(species.family, ranges["family"][indices]), "family identities")
    require(np.array_equal(species.genus, ranges["genus"][indices]), "genus identities")
    require(all(species.groupby("genus").family.nunique() == 1), "genus-family nesting")
    require(len(cells) == 7976 and cells.parent_id.is_unique and np.array_equal(cells.parent_id, cells.row * 360 + cells.col), "fixed cell roster")
    require(set(cells.range_window) == set(REGIONS), "fixed six windows")
    L = full[indices][:, cells.parent_id.to_numpy(int)].T
    require(np.array_equal(L.sum(1), cells.known_n) and int(L.any(0).sum()) == 243, "fixed measured incidence")
    require(np.array_equal(full[:, cells.parent_id.to_numpy(int)].sum(0), cells.mapped_richness), "fixed total incidence")
    require(np.all(cells.known_n >= 5) and np.all(cells.wing_coverage >= .25), "frozen support gates")
    audit = Audit()
    audit.close("frozen measured coverage", L.sum(1) / cells.mapped_richness.to_numpy(), cells.wing_coverage, atol=1e-14, rtol=0)
    require(np.array_equal(cells.block8, (cells.row // 8).astype(str) + ":" + (cells.col // 8).astype(str)), "aligned block labels")
    for r, n in zip(REGIONS, EXPECTED_COUNTS):
        subset = cells.loc[cells.range_window == r]
        fold = next(f for f in support["folds"] if f["region"] == r)
        require(len(subset) == n and set(subset.parent_id) == set(fold["parent_ids"]), r + " source cells")
        names = moments[r]["names"].tolist()
        require(names == fold["excluded_taxa"] == fitted[r]["excluded_species"], r + " held order")
        require(set(names).isdisjoint(fold["training_taxa"]) and fold["training_taxa"] == fitted[r]["training_species"], r + " train/held identities")
        held = species.species.isin(names).to_numpy()
        require(np.array_equal(species.loc[held, "species"], moments[r]["names"]), r + " catalogue/moment order")
        require(not L[cells.range_window.to_numpy() == r][:, ~held].any(), r + " no training taxon in scored cells")
        for model in MODELS:
            require(fitted[r]["fits"][model]["optimization"]["converged"], r + "/" + model + " original converged fit")
            require(moments[r][model + "_mean_log"].shape == (len(names), 2), r + "/" + model + " moment shape")
            require(moments[r][model + "_row_covariance"].shape == (len(names), len(names)), r + "/" + model + " covariance shape")
    return dict(cells=cells, species=species, blocks=blocks, regions=regions, L=L, moments=moments,
                support=support, fitted=fitted, previous=previous, independent=independent,
                species_forecasts=species_forecasts, receipt=receipt, audit=audit,
                transform=ranges["transform"], epsg=int(ranges["epsg"]))


def geographic_weights(frame):
    sizes = frame.groupby("block8").parent_id.transform("size").to_numpy(float)
    w = 1. / (frame.block8.nunique() * sizes)
    require(abs(w.sum() - 1.) < 1e-12, "region geographic weights")
    return w


def cell_quadratic(P, distance):
    return np.einsum("ci,ij,cj->c", P, distance, P, optimize=True)


def top_five(frame, scope):
    columns = ["species_a", "species_b", "family_a", "family_b", "genus_a", "genus_b", "pair_class",
               "co_mapped_cells", "pair_opportunity", "observed_Q_contribution", "mean_gain", "covariance_gain", "total_gain"]
    q = frame[columns].copy()
    q["absolute_total_gain"] = np.abs(q.total_gain)
    q = q.sort_values(["absolute_total_gain", "species_a", "species_b"], ascending=[False, True, True]).head(5)
    q.insert(0, "scope", scope)
    q.insert(1, "rank", np.arange(1, len(q) + 1))
    return q


def top_species(frame, scope):
    columns = ["species", "family", "genus", "mean_gain", "covariance_gain", "total_gain", "cell_induced_weight"]
    q = frame[columns].copy()
    q["absolute_total_gain"] = np.abs(q.total_gain)
    q = q.sort_values(["absolute_total_gain", "species"], ascending=[False, True]).head(5)
    q.insert(0, "scope", scope)
    q.insert(1, "rank", np.arange(1, len(q) + 1))
    return q


def save_native_grid(cells, d, out):
    columns = [g + "_" + part + "_gain" for g in CLASSES for part in PARTS]
    columns += ["total_gain", "TAX_squared_error", "PHY_squared_error"]
    columns += [model + "_trait_" + suffix for model in MODELS for suffix in ("point_MSE", "centroid_MSE", "centered_MSE")]
    array = np.full((len(columns), 142, 360), np.nan, dtype=float)
    rows, cols = cells.row.to_numpy(int), cells.col.to_numpy(int)
    for j, col in enumerate(columns):
        array[j, rows, cols] = cells[col]
    target = out / "native_error_attribution.npz"
    np.savez_compressed(target, values=array, bands=np.asarray(columns), transform=d["transform"],
                        epsg=d["epsg"], nodata=np.nan, scope="EXT12 fixed primary cells; signed descriptive accounting")
    readback = np.load(target, allow_pickle=False)
    require(np.array_equal(array, readback["values"], equal_nan=True), "native-grid exact pixel readback")
    require(readback["bands"].tolist() == columns and int(readback["epsg"]) == 6933, "native-grid band/CRS readback")
    require(np.array_equal(readback["transform"], d["transform"]), "native-grid transform readback")
    require(np.isfinite(readback["values"]).sum(axis=(1, 2)).tolist() == [7976] * len(columns), "native-grid 7976 pixels per band")
    return {"file": target.name, "bands": columns, "shape": [142, 360], "epsg": 6933,
            "valid_pixels_each_band": 7976, "readback": "EXACT_PASS", "sha256": digest(target.read_bytes())}


def plot_attribution(summaries, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labels = [r.replace("_", " ") for r in REGIONS] + ["Equal-window mean"]
    values = summaries.set_index("scope").loc[list(REGIONS) + ["global"]]
    colors = ["#1f5f8b", "#77a9c7", "#b97426", "#e7b86a", "#5b6b46", "#a6b48b"]
    fig, ax = plt.subplots(figsize=(10.8, 5.7), layout="constrained")
    positive = np.zeros(len(values)); negative = np.zeros(len(values))
    y = np.arange(len(values))
    for (group, part), color in zip([(g, p) for g in CLASSES for p in PARTS], colors):
        v = values[group + "_" + part + "_gain"].to_numpy(float)
        left = np.where(v >= 0, positive, negative)
        ax.barh(y, v, left=left, height=.65, color=color, label=group + (" mean" if part == "mean" else " covariance"))
        positive += np.maximum(v, 0); negative += np.minimum(v, 0)
    ax.scatter(values.total_gain, y, marker="D", s=29, color="#202020", zorder=5, label="Net gain")
    ax.axvline(0, color="#555555", linewidth=.9)
    ax.set_yticks(y, labels); ax.invert_yaxis()
    ax.set_xlabel("Signed Q squared-error gain: TAX minus PHY (positive favors PHY)")
    ax.set_title("Where the fixed wing-diversity forecast gains arise", loc="left", fontweight="bold")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.grid(axis="x", color="#dddddd", linewidth=.6); ax.set_axisbelow(True)
    ax.legend(ncols=4, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.02), fontsize=8)
    fig.savefig(out / "regional_signed_gain.png", dpi=180)
    fig.savefig(out / "regional_signed_gain.svg")
    plt.close(fig)
    return matplotlib.__version__


def run(d, out, protocol, protocol_commit, protocol_sha):
    require(len(protocol_commit) == 40 and all(x in "0123456789abcdef" for x in protocol_commit), "frozen protocol commit required")
    require(protocol_sha and digest(protocol.read_bytes()) == protocol_sha, "frozen protocol SHA256")
    a, sp, audit = d["cells"], d["species"], d["audit"]
    all_cells, pair_rows, secondary_rows = [], [], []
    weight_records = []
    for region in REGIONS:
        sel = a.range_window.to_numpy() == region
        cell = a.loc[sel, ["parent_id", "row", "col", "range_window", "block8", "mapped_richness", "known_n", "wing_coverage"]].copy()
        cell.rename(columns={"range_window": "region"}, inplace=True)
        src = a.loc[sel]
        w = geographic_weights(src)
        cell["region_cell_weight"] = w
        mo = d["moments"][region]
        held = sp.species.isin(mo["names"]).to_numpy()
        tax = sp.loc[held].reset_index(drop=True)
        I = d["L"][sel][:, held].astype(float)
        P = I / cell.known_n.to_numpy()[:, None]
        scale_mean, scale_sd = mo["mean_log_scale"], mo["sd_log_scale"]
        audit.close("frozen log means", scale_mean, d["previous"]["scales"]["mean_log"], atol=0, rtol=0)
        audit.close("frozen log SDs", scale_sd, d["previous"]["scales"]["sd_log"], atol=0, rtol=0)
        z = (np.log(tax[["AR", "WL_N_m2"]].to_numpy()) - scale_mean) / scale_sd
        observed_distance = np.sum((z[:, None] - z[None, :]) ** 2, axis=2)
        fam, gen = tax.family.to_numpy(), tax.genus.to_numpy()
        family_same, genus_same = fam[:, None] == fam[None, :], gen[:, None] == gen[None, :]
        diagonal = np.eye(len(tax), dtype=bool)
        masks = {"BF": ~family_same, "BG": family_same & ~genus_same, "WG": genus_same & ~diagonal}
        require(np.array_equal(sum(mask.astype(int) for mask in masks.values()), (~diagonal).astype(int)), "exclusive exhaustive pair classes")
        distances, moments_std = {}, {}
        observed = cell_quadratic(P, observed_distance)
        audit.close("observed full Q replay", observed, src.observed_Q)
        cell["observed_Q"] = observed
        for group, mask in masks.items():
            cell[group + "_opportunity"] = cell_quadratic(P, mask.astype(float))
            cell[group + "_observed_Q"] = cell_quadratic(P, observed_distance * mask)
        audit.close("observed class closure", cell[[g + "_observed_Q" for g in CLASSES]].sum(1), observed)
        audit.close("class opportunity closure", cell[[g + "_opportunity" for g in CLASSES]].sum(1), 1 - 1 / cell.known_n)
        u = w @ P
        audit.close("cell-induced species weight total", u.sum(), 1., atol=1e-12, rtol=0)
        active = I.any(0)
        for model in MODELS:
            m = (mo[model + "_mean_log"] - scale_mean) / scale_sd
            S = mo[model + "_axis_covariance_log"] / np.outer(scale_sd, scale_sd)
            C = mo[model + "_row_covariance"]
            audit.close("row covariance symmetry", C, C.T)
            require(np.linalg.eigvalsh(C).min() > -1e-9, "saved conditional covariance PSD")
            mean_distance = np.sum((m[:, None] - m[None, :]) ** 2, axis=2)
            covariance_distance = np.trace(S) * (C.diagonal()[:, None] + C.diagonal()[None, :] - 2 * C)
            require(covariance_distance.min() > -1e-9, "nonnegative conditional pair variance")
            for matrix in (observed_distance, mean_distance, covariance_distance):
                require(np.max(np.abs(matrix.diagonal())) == 0, "zero self-pair distance")
            distances[model] = {"mean": mean_distance, "covariance": covariance_distance}
            moments_std[model] = m
            for part, distance in distances[model].items():
                cell[model + "_" + part + "_Q"] = cell_quadratic(P, distance)
                old_column = model + ("_plugin" if part == "mean" else "_uncertainty")
                audit.close("saved " + model + " " + part + " Q replay", cell[model + "_" + part + "_Q"], src[old_column])
                for group, mask in masks.items():
                    cell[model + "_" + group + "_" + part + "_Q"] = cell_quadratic(P, distance * mask)
                audit.close("class " + model + " " + part + " Q closure", cell[[model + "_" + g + "_" + part + "_Q" for g in CLASSES]].sum(1), cell[model + "_" + part + "_Q"])
            cell[model + "_Q"] = cell[model + "_mean_Q"] + cell[model + "_covariance_Q"]
            audit.close("saved " + model + " Q replay", cell[model + "_Q"], src[model + "_Q"])
            error = cell[model + "_Q"].to_numpy() - observed
            cell[model + "_error"] = error
            cell[model + "_squared_error"] = error ** 2
            for group in CLASSES:
                cell[model + "_" + group + "_Q"] = cell[model + "_" + group + "_mean_Q"] + cell[model + "_" + group + "_covariance_Q"]
                cell[model + "_" + group + "_bias"] = cell[model + "_" + group + "_Q"] - cell[group + "_observed_Q"]
                cell[model + "_" + group + "_signed_loss"] = cell[model + "_" + group + "_bias"] * error
            audit.close("model class bias closure", cell[[model + "_" + g + "_bias" for g in CLASSES]].sum(1), error)
            audit.close("model class loss closure", cell[[model + "_" + g + "_signed_loss" for g in CLASSES]].sum(1), error ** 2)
            # Fixed secondary: point-error weights and common translation of trait errors.
            delta = m - z
            per_species_mse = np.sum(delta ** 2, axis=1) / 2
            point = P @ per_species_mse
            centroid = np.sum((P @ delta) ** 2, axis=1) / 2
            centered = point - centroid
            require(centered.min() > -1e-10, "nonnegative centered trait error")
            centered_direct = np.sum(P[:, :, None] * (delta[None, :, :] - (P @ delta)[:, None, :]) ** 2, axis=(1, 2)) / 2
            audit.close("point/centroid/centered identity", point, centroid + centered_direct)
            for label, values in (("point_MSE", point), ("centroid_MSE", centroid), ("centered_MSE", centered)):
                cell[model + "_trait_" + label] = values
            audit.close("species/cell identical induced weights", u @ per_species_mse, w @ point)
            old_equal = next(r["mean_two_axis_squared_error"] for r in d["independent"]["species_mean_prediction_diagnostic"]["region_rows"] if r["region"] == region and r["model"] == model)
            audit.close("EXT12 equal-active-species diagnostic replay", per_species_mse[active].mean(), old_equal)
            old_forecasts = d["species_forecasts"].query("region == @region and model == @model").set_index("species").loc[tax.species]
            audit.close("source species predictions replay", old_forecasts[["predicted_z_AR", "predicted_z_WL"]], m)
            audit.close("source species observations replay", old_forecasts[["observed_z_AR", "observed_z_WL"]], z)
            secondary_rows.append({"scope": region, "model": model, "active_species": int(active.sum()),
                                   "equal_active_species_MSE": float(per_species_mse[active].mean()),
                                   "cell_induced_species_MSE": float(u @ per_species_mse),
                                   "cell_point_MSE": float(w @ point), "cell_centroid_MSE": float(w @ centroid),
                                   "cell_centered_MSE": float(w @ centered)})
        for j in np.flatnonzero(active):
            row = {"region": region, "species": str(tax.species.iloc[j]), "family": str(fam[j]), "genus": str(gen[j]),
                   "cell_induced_weight": float(u[j])}
            for model in MODELS:
                mse = float(np.sum((moments_std[model][j] - z[j]) ** 2) / 2)
                row[model + "_point_MSE"] = mse
                row[model + "_induced_point_loss"] = float(u[j] * mse)
            weight_records.append(row)
        F = cell.TAX_Q.to_numpy() + cell.PHY_Q.to_numpy() - 2 * observed
        cell["error_sum_factor"] = F
        cell["total_gain"] = cell.TAX_squared_error - cell.PHY_squared_error
        for group in CLASSES:
            for part in PARTS:
                diff = cell["TAX_" + group + "_" + part + "_Q"] - cell["PHY_" + group + "_" + part + "_Q"]
                cell[group + "_" + part + "_gain"] = diff * F
            cell[group + "_total_gain"] = cell[group + "_mean_gain"] + cell[group + "_covariance_gain"]
        audit.close("six component cell gain closure", cell[[g + "_" + p + "_gain" for g in CLASSES for p in PARTS]].sum(1), cell.total_gain)
        # Pair coefficients are region-specific: forecasts differ between held-region folds.
        opportunity = 2 * P.T @ (P * w[:, None])
        coefficient = 2 * P.T @ (P * (w * F)[:, None])
        co_cells = I.astype(np.int64).T @ I.astype(np.int64)
        loss_coefficients = {model: 2 * P.T @ (P * (w * cell[model + "_error"].to_numpy())[:, None]) for model in MODELS}
        local_pairs = []
        for i in range(len(tax)):
            for j in range(i + 1, len(tax)):
                if co_cells[i, j] == 0:
                    continue
                require(opportunity[i, j] > 0, "positive mapped pair opportunity")
                group = "BF" if fam[i] != fam[j] else ("BG" if gen[i] != gen[j] else "WG")
                ia, ib = sorted((i, j), key=lambda k: str(tax.species.iloc[k]))
                row = {"region": region, "species_a": str(tax.species.iloc[ia]), "species_b": str(tax.species.iloc[ib]),
                       "family_a": str(fam[ia]), "family_b": str(fam[ib]), "genus_a": str(gen[ia]), "genus_b": str(gen[ib]),
                       "pair_class": group, "co_mapped_cells": int(co_cells[i, j]), "pair_opportunity": float(opportunity[i, j]),
                       "gain_coefficient": float(coefficient[i, j]), "observed_distance": float(observed_distance[i, j]),
                       "observed_Q_contribution": float(opportunity[i, j] * observed_distance[i, j])}
                for model in MODELS:
                    for part in PARTS:
                        distance = float(distances[model][part][i, j])
                        row[model + "_" + part + "_distance"] = distance
                        row[model + "_" + part + "_Q_contribution"] = float(opportunity[i, j] * distance)
                    error_distance = sum(distances[model][part][i, j] for part in PARTS) - observed_distance[i, j]
                    row[model + "_signed_loss"] = float(loss_coefficients[model][i, j] * error_distance)
                for part in PARTS:
                    dd = float(distances["TAX"][part][i, j] - distances["PHY"][part][i, j])
                    row["delta_" + part + "_distance"] = dd
                    row[part + "_gain"] = float(coefficient[i, j] * dd)
                row["total_gain"] = row["mean_gain"] + row["covariance_gain"]
                local_pairs.append(row)
        pairs = pd.DataFrame(local_pairs)
        for group in CLASSES:
            gp = pairs.loc[pairs.pair_class == group]
            for part in PARTS:
                audit.close("pair to cell " + group + " " + part + " gain", gp[part + "_gain"].sum(), w @ cell[group + "_" + part + "_gain"])
            audit.close("pair to cell class observed Q", gp.observed_Q_contribution.sum(), w @ cell[group + "_observed_Q"])
            for model in MODELS:
                audit.close("pair to cell signed class loss", gp[model + "_signed_loss"].sum(), w @ cell[model + "_" + group + "_signed_loss"])
        audit.close("all pair gain closure", pairs.total_gain.sum(), w @ cell.total_gain)
        pair_rows.extend(local_pairs)
        all_cells.append(cell)
        print(json.dumps({"stage": "EXT13_DECOMPOSED", "region": region, "cells": len(cell), "mapped_pairs": len(pairs)}), flush=True)
    cells = pd.concat(all_cells, ignore_index=True).sort_values("parent_id").reset_index(drop=True)
    pairs = pd.DataFrame(pair_rows)
    secondary = pd.DataFrame(secondary_rows)
    species_weights = pd.DataFrame(weight_records)
    summarize_and_save(d, cells, pairs, secondary, species_weights, out, protocol, protocol_commit, protocol_sha)


def summarize_and_save(d, cells, pairs, secondary, species_weights, out, protocol, protocol_commit, protocol_sha):
    audit = d["audit"]
    keys = {"parent_id", "row", "col", "region", "block8", "mapped_richness", "known_n", "wing_coverage", "region_cell_weight"}
    numerical_columns = [c for c in cells.columns if c not in keys]
    block_rows, region_rows = [], []
    for region in REGIONS:
        local = cells.loc[cells.region == region]
        regional_blocks = []
        for block, frame in local.groupby("block8", sort=True):
            row = {"region": region, "block8": block, "cells": len(frame), "wing_coverage": float(frame.wing_coverage.mean())}
            row.update({name: float(frame[name].mean()) for name in numerical_columns})
            previous = d["blocks"].query("arm == 'primary' and region == @region and block8 == @block")
            require(len(previous) == 1 and int(previous.iloc[0].cells) == len(frame), "original primary block identity")
            for model in MODELS:
                audit.close("original block MSE replay", row[model + "_squared_error"], previous.iloc[0][model + "_MSE"])
            audit.close("block gain closure", sum(row[g + "_" + p + "_gain"] for g in CLASSES for p in PARTS), row["total_gain"])
            regional_blocks.append(row); block_rows.append(row)
        row = {"scope": region, "cells": len(local), "blocks8": len(regional_blocks), "mapped_pairs": int((pairs.region == region).sum())}
        row.update({name: float(np.mean([b[name] for b in regional_blocks])) for name in ["wing_coverage"] + numerical_columns})
        old = d["regions"].query("arm == 'primary' and region == @region").iloc[0]
        for model in MODELS:
            audit.close("original region MSE replay", row[model + "_squared_error"], old[model + "_MSE"])
        audit.close("original region gain replay", row["total_gain"], old.TAX_MSE - old.PHY_MSE)
        region_rows.append(row)
    global_row = {"scope": "global", "cells": len(cells), "blocks8": sum(r["blocks8"] for r in region_rows),
                  "mapped_pairs": int(pairs[["species_a", "species_b"]].drop_duplicates().shape[0])}
    global_row.update({name: float(np.mean([r[name] for r in region_rows])) for name in ["wing_coverage"] + numerical_columns})
    oldagg = d["previous"]["aggregate_scores"]["primary"]
    for model in MODELS:
        audit.close("original global MSE replay", global_row[model + "_squared_error"], oldagg[model]["MSE"])
    audit.close("original global gain replay", global_row["total_gain"], oldagg["PHY_vs_TAX"]["absolute_MSE_gain"])
    require(sum(r["total_gain"] > 0 for r in region_rows) == oldagg["PHY_vs_TAX"]["improving_regions"], "frozen improvement signs")
    summaries = pd.DataFrame(region_rows + [global_row])
    # Aggregate already multiplied region-specific pair contributions, never pooled coefficients times one distance.
    additive = ["pair_opportunity", "observed_Q_contribution", "mean_gain", "covariance_gain", "total_gain"]
    additive += [m + "_" + p + "_Q_contribution" for m in MODELS for p in PARTS]
    additive += [m + "_signed_loss" for m in MODELS]
    pair_keys = ["species_a", "species_b", "family_a", "family_b", "genus_a", "genus_b", "pair_class"]
    global_pairs = pairs.groupby(pair_keys, sort=True)[additive].sum().div(len(REGIONS)).reset_index()
    support = pairs.groupby(pair_keys, sort=True).agg(regions=("region", "nunique"), co_mapped_cells=("co_mapped_cells", "sum")).reset_index()
    global_pairs = global_pairs.merge(support, on=pair_keys, validate="one_to_one")
    audit.close("global pair gain closure", global_pairs.total_gain.sum(), global_row["total_gain"])
    for model in MODELS:
        audit.close("global pair signed loss closure", global_pairs[model + "_signed_loss"].sum(), global_row[model + "_squared_error"])
    # Each pair contributes half its signed quantities to each endpoint. This is an accounting convention.
    endpoint_rows = []
    for endpoint, other in (("a", "b"), ("b", "a")):
        part = pairs[["region", "pair_class", "species_" + endpoint, "family_" + endpoint, "genus_" + endpoint, "species_" + other] + additive].copy()
        part.rename(columns={"species_" + endpoint: "species", "family_" + endpoint: "family", "genus_" + endpoint: "genus", "species_" + other: "partner"}, inplace=True)
        part[additive] *= .5
        endpoint_rows.append(part)
    endpoint = pd.concat(endpoint_rows, ignore_index=True)
    species_keys = ["region", "species", "family", "genus"]
    regional_species = endpoint.groupby(species_keys, sort=True)[additive].sum().reset_index()
    partners = endpoint.groupby(species_keys, sort=True).partner.nunique().reset_index(name="mapped_partners")
    regional_species = regional_species.merge(partners, on=species_keys, validate="one_to_one")
    regional_species = regional_species.merge(species_weights, on=species_keys, validate="one_to_one")
    regional_species_class = endpoint.groupby(species_keys + ["pair_class"], sort=True)[additive].sum().reset_index()
    global_species_class = regional_species_class.groupby(["species", "family", "genus", "pair_class"], sort=True)[additive].sum().div(len(REGIONS)).reset_index()
    global_species = regional_species.groupby(["species", "family", "genus"], sort=True)[additive + ["cell_induced_weight"] + [m + "_induced_point_loss" for m in MODELS]].sum().div(len(REGIONS)).reset_index()
    for region, expected in [(r["scope"], r["total_gain"]) for r in region_rows]:
        audit.close("regional species half-endpoint gain closure", regional_species.loc[regional_species.region == region, "total_gain"].sum(), expected)
    audit.close("global species half-endpoint gain closure", global_species.total_gain.sum(), global_row["total_gain"])
    for model in MODELS:
        sub = secondary.loc[secondary.model == model]
        row = {"scope": "global", "model": model, "active_species": 243}
        row.update({c: float(sub[c].mean()) for c in sub.columns if c not in ("scope", "model", "active_species")})
        secondary = pd.concat([secondary, pd.DataFrame([row])], ignore_index=True)
        audit.close("global induced species loss closure", global_species[model + "_induced_point_loss"].sum(), row["cell_induced_species_MSE"])
        old_equal = d["independent"]["species_mean_prediction_diagnostic"]["equal_region_MSE"][model]
        audit.close("global old species mean diagnostic", row["equal_active_species_MSE"], old_equal)
    class_rows = []
    for record in region_rows + [global_row]:
        scope = record["scope"]
        p = global_pairs if scope == "global" else pairs.loc[pairs.region == scope]
        for group in CLASSES:
            gp = p.loc[p.pair_class == group]
            row = {"scope": scope, "pair_class": group, "mapped_pairs": len(gp),
                   "opportunity": record[group + "_opportunity"], "observed_Q": record[group + "_observed_Q"],
                   "mean_gain": record[group + "_mean_gain"], "covariance_gain": record[group + "_covariance_gain"],
                   "total_gain": record[group + "_total_gain"]}
            for model in MODELS:
                for term in ("mean_Q", "covariance_Q", "Q", "bias", "signed_loss"):
                    row[model + "_" + term] = record[model + "_" + group + "_" + term]
                audit.close("pair/class loss summary closure", gp[model + "_signed_loss"].sum(), row[model + "_signed_loss"])
            audit.close("pair/class gain summary closure", gp.total_gain.sum(), row["total_gain"])
            class_rows.append(row)
    tops = pd.concat([top_five(pairs.loc[pairs.region == r].drop(columns="region"), r) for r in REGIONS] + [top_five(global_pairs, "global")], ignore_index=True)
    top_species_rows = pd.concat([top_species(regional_species.loc[regional_species.region == r], r) for r in REGIONS] + [top_species(global_species, "global")], ignore_index=True)
    out.mkdir(parents=True, exist_ok=True)
    native_grid = save_native_grid(cells, d, out)
    matplotlib_version = plot_attribution(summaries, out)
    result = {"stage": "B59-EXT13", "status": "COMPLETE", "scope": "Fixed-forecast descriptive accounting only; no new fit, null, p value, or adoption test",
              "protocol_commit": protocol_commit, "protocol_sha256": protocol_sha,
              "script_sha256": digest(Path(__file__).read_bytes()),
              "comparison": "TAX to PHY", "primary_cells": 7976, "active_species": 243,
              "regions": list(REGIONS), "paired_prediction_coverage": 1.,
              "original_EXT12_decision": d["previous"]["decision"],
              "original_EXT12_adoption_screen": d["previous"]["broad_transfer_adoption_screen"],
              "global": global_row, "regional": region_rows, "class_decomposition": class_rows,
              "matched_weight_species_diagnostic": secondary.to_dict(orient="records"),
              "pair_rows": len(pairs), "global_unique_pairs": len(global_pairs), "regional_species_rows": len(regional_species),
              "global_species": len(global_species), "top_pair_rule": "Five largest absolute signed total gains per region and globally; ties species_a/species_b lexicographic",
              "top_species_rule": "Five largest absolute signed half-endpoint total gains per region and globally; ties species lexicographic",
              "native_grid": native_grid,
              "software": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__, "matplotlib": matplotlib_version},
              "numerical_audit": audit.summary(),
              "definitions": {"BF": "different families", "BG": "same family different genera", "WG": "same genus distinct species",
                              "gain": "TAX squared Q error minus PHY squared Q error; positive favors PHY",
                              "class_loss": "(Q_model_class-Q_observed_class)*total_model_error",
                              "gain_component": "(Q_TAX_class_component-Q_PHY_class_component)*(total_TAX_error+total_PHY_error)",
                              "species": "Half of each mapped pair contribution to each endpoint",
                              "matched_species_weights": "u_ri=sum_cell region_weight*I_ci/k_c; global contributions average already calculated fold-specific losses",
                              "point_error": "Mean squared standardized error over two axes; point=centroid+centered",
                              "cross_term_warning": "Model class-loss difference and gain class allocation use different cross-term allocations; only their full sums must agree"},
              "limitations": ["Signed accounting contributions, not causal effects or explained evolutionary variance",
                              "Pair predictions differ by held-region fold; global contributions sum region-specific products",
                              "Measured subset of expert range overlap, not local communities or observed height use",
                              "Six windows share species and source measurements; no new inferential replication",
                              "Prediction covariance terms are model uncertainty, not a measured partition of functional variation",
                              "Point prediction and Q rankings have different losses and weighting; fixed secondary readouts separate those differences"]}
    save_csv(cells, out / "cell_decomposition.csv.gz")
    save_csv(pd.DataFrame(block_rows), out / "block_decomposition.csv")
    save_csv(summaries, out / "region_global_decomposition.csv")
    save_csv(pd.DataFrame(class_rows), out / "class_decomposition.csv")
    save_csv(pairs, out / "regional_pair_contributions.csv.gz")
    save_csv(global_pairs, out / "global_pair_contributions.csv.gz")
    save_csv(regional_species, out / "regional_species_contributions.csv.gz")
    save_csv(global_species, out / "global_species_contributions.csv.gz")
    save_csv(regional_species_class, out / "regional_species_class_contributions.csv.gz")
    save_csv(global_species_class, out / "global_species_class_contributions.csv.gz")
    save_csv(secondary, out / "species_prediction_diagnostics.csv")
    save_csv(tops, out / "top5_pairs.csv")
    save_csv(top_species_rows, out / "top5_species.csv")
    write_json(out / "source_receipts.json", d["receipt"])
    write_json(out / "support_plan.json", d["support"])
    shutil.copyfile(protocol, out / "PROTOCOL.md")
    write_json(out / "result.json", result)
    manifest = {p.name: {"bytes": p.stat().st_size, "sha256": digest(p.read_bytes())} for p in sorted(out.iterdir()) if p.is_file() and p.name not in ("output_manifest.json", "failure.json")}
    write_json(out / "output_manifest.json", {"stage": "B59-EXT13", "files": manifest})
    print(json.dumps({"status": "COMPLETE", "cells": len(cells), "regional_pairs": len(pairs), "global_pairs": len(global_pairs),
                      "TAX_to_PHY_gain": global_row["total_gain"], "audit_max_error": audit.summary()["max_abs_error"]}), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ext12-source", type=Path, required=True)
    ap.add_argument("--range-zip", type=Path, required=True)
    ap.add_argument("--protocol", type=Path, required=True)
    ap.add_argument("--protocol-commit", default="")
    ap.add_argument("--protocol-sha256", default="")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--prepare-only", action="store_true")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    try:
        d = load_sources(args.ext12_source, args.range_zip)
        if args.prepare_only:
            write_json(args.out / "source_receipts.json", d["receipt"])
            write_json(args.out / "support_plan.json", d["support"])
            print(json.dumps({"status": "SOURCE_SUPPORT_READY", "cells": len(d["cells"]), "measured_source_taxa": len(d["species"]), "new_effects_calculated": False}))
        else:
            run(d, args.out, args.protocol, args.protocol_commit, args.protocol_sha256)
    except Exception as exc:
        write_json(args.out / "failure.json", {"status": "FAILURE", "type": type(exc).__name__, "message": str(exc)})
        raise


if __name__ == "__main__":
    main()
