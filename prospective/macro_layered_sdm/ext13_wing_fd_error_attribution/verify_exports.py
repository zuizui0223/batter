#!/usr/bin/env python3
"""Independent EXT13 export audit; imports no production module and fits nothing.

Checks native raster/CSV correspondence, source support/georeferencing,
file integrity and deterministic top-five projection from the complete tables.
Scientific reconstruction of the accounting formulas is outside this audit.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
import zipfile

import numpy as np

HERE = Path(__file__).resolve().parent
WORKSPACE = HERE.parent
RELEASE_MANIFEST_SHA = "4b31ec843c6f0cb0b547aec8d89b1b9b8a7abbb621b0fca0b574753597b1c2cd"
RANGE_ZIP_SHA = "1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f"
RANGE_MEMBER_SHA = "dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8"
BANDS = [
    "BF_mean_gain", "BF_covariance_gain", "BG_mean_gain", "BG_covariance_gain",
    "WG_mean_gain", "WG_covariance_gain", "total_gain", "TAX_squared_error", "PHY_squared_error",
    "TAX_trait_point_MSE", "TAX_trait_centroid_MSE", "TAX_trait_centered_MSE",
    "PHY_trait_point_MSE", "PHY_trait_centroid_MSE", "PHY_trait_centered_MSE",
]
REGIONS = ["Africa", "Australasia", "East_Asia", "Europe", "North_America", "South_America"]
CHECKS = 0


def sha(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def require(test: bool, reason: str) -> None:
    global CHECKS
    CHECKS += 1
    if not bool(test):
        raise AssertionError(reason)


def file_record(path: Path) -> dict:
    raw = path.read_bytes()
    return {"path": str(path.resolve()), "bytes": len(raw), "sha256": sha(raw)}


def csv_rows(path: Path) -> list[dict[str, str]]:
    raw = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)  # Validates the complete gzip stream and CRC.
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8"))))


def npz_read(path: Path) -> dict:
    with zipfile.ZipFile(path) as z:
        require(z.testzip() is None, f"NPZ ZIP CRC: {path.name}")
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k].copy() for k in z.files}


def check_rankings(results: Path, entity: str) -> dict:
    pair = entity == "pairs"
    fields = ["species_a", "species_b"] if pair else ["species"]
    full_reg = csv_rows(results / ("regional_pair_contributions.csv.gz" if pair else "regional_species_contributions.csv.gz"))
    full_global = csv_rows(results / ("global_pair_contributions.csv.gz" if pair else "global_species_contributions.csv.gz"))
    saved = csv_rows(results / f"top5_{entity}.csv")
    require(len(full_reg) == (7002 if pair else 336), f"{entity}: full regional row count")
    require(len(full_global) == (5937 if pair else 243), f"{entity}: full global row count")
    require(len(saved) == 35, f"{entity}: seven scopes by five saved ranks")
    grouped = defaultdict(list)
    for r in full_reg:
        grouped[r["region"]].append(r)
    grouped["global"] = full_global
    require(set(grouped) == set(REGIONS + ["global"]), f"{entity}: full scope roster")
    actual = defaultdict(list)
    for r in saved:
        actual[r["scope"]].append(r)
    require(set(actual) == set(grouped), f"{entity}: saved scope roster")
    summaries = []
    compared_values = 0
    for scope in REGIONS + ["global"]:
        rows = grouped[scope]
        keys = [tuple(r[f] for f in fields) for r in rows]
        require(len(keys) == len(set(keys)), f"{entity}: duplicate full-table identity {scope}")
        if pair:
            require(all(r["species_a"] < r["species_b"] for r in rows), f"unordered lexical pairs: {scope}")
        # Decimal uses serialized values directly, independently of the production sorting code.
        ordered = sorted(rows, key=lambda r: (-abs(Decimal(r["total_gain"])), *(r[f] for f in fields)))
        seen = sorted(actual[scope], key=lambda r: int(r["rank"]))
        require([int(r["rank"]) for r in seen] == [1, 2, 3, 4, 5], f"{entity}: ranks 1..5 {scope}")
        for rank, (expected, got) in enumerate(zip(ordered[:5], seen), 1):
            require(all(got[f] == expected[f] for f in fields), f"{entity}: identity/tie-break {scope}/{rank}")
            for field, value in got.items():
                if field in ("scope", "rank"):
                    continue
                if field == "absolute_total_gain":
                    require(Decimal(value) == abs(Decimal(expected["total_gain"])), f"{entity}: abs gain {scope}/{rank}")
                elif field in fields or field.startswith("family") or field.startswith("genus") or field == "pair_class":
                    require(value == expected[field], f"{entity}: metadata {scope}/{rank}/{field}")
                else:
                    require(Decimal(value) == Decimal(expected[field]), f"{entity}: numeric projection {scope}/{rank}/{field}")
                compared_values += 1
        tied = Counter(abs(Decimal(r["total_gain"])) for r in rows)
        cutoff = abs(Decimal(ordered[4]["total_gain"]))
        summaries.append({"scope": scope, "full_rows": len(rows), "saved_top_rows": len(seen),
            "exact_absolute_gain_tie_groups": sum(n > 1 for n in tied.values()),
            "rows_at_fifth_absolute_gain": tied[cutoff],
            "fifth_absolute_gain": str(cutoff), "top5_identities": [[r[f] for f in fields] for r in ordered[:5]]})
    return {"status": "PASS", "rule": "descending absolute signed total_gain, then lexicographic taxon identity",
            "full_regional_rows": len(full_reg), "full_global_rows": len(full_global),
            "saved_rows": len(saved), "compared_saved_values": compared_values, "scopes": summaries}


def run(results: Path, old_release: Path, range_zip: Path, bundle: Path | None) -> dict:
    global CHECKS
    CHECKS = 0
    manifest_path = results / "output_manifest.json"
    manifest_raw = manifest_path.read_bytes()
    manifest = json.loads(manifest_raw)
    result = json.loads((results / "result.json").read_text())
    require(result["status"] == "COMPLETE", "production result must be COMPLETE")
    require(result["primary_cells"] == 7976 and result["active_species"] == 243, "frozen primary census")
    require(result["regions"] == REGIONS, "frozen six regions")
    files = manifest["files"]
    require(len(files) == 20, "production output manifest has 20 declared files")
    integrity = []
    gzip_files = []
    npz_files = []
    for name, expected in sorted(files.items()):
        require(Path(name).name == name, "unsafe/unexpected output manifest path")
        path = results / name
        rec = file_record(path)
        require(rec["bytes"] == expected["bytes"] and rec["sha256"] == expected["sha256"], f"manifest mismatch: {name}")
        integrity.append({"file": name, "bytes": rec["bytes"], "sha256": rec["sha256"]})
        if name.endswith(".gz"):
            gzip.decompress(path.read_bytes())
            gzip_files.append(name)
        if name.endswith(".npz"):
            with zipfile.ZipFile(path) as z:
                require(z.testzip() is None, f"output NPZ CRC: {name}")
            npz_files.append(name)
    require(result["native_grid"]["sha256"] == files["native_error_attribution.npz"]["sha256"], "native hash in result and manifest")

    old_manifest_path = old_release / "release_manifest.json"
    old_manifest_raw = old_manifest_path.read_bytes()
    require(sha(old_manifest_raw) == RELEASE_MANIFEST_SHA, "frozen EXT12 release manifest hash")
    old_files = {r["path"]: r for r in json.loads(old_manifest_raw)["files"]}
    source_paths = ["primary_cell_predictions.csv.gz", "native_grid_predictions.npz"]
    source_receipts = {}
    for name in source_paths:
        rec = file_record(old_release / name)
        require(rec["sha256"] == old_files[name]["sha256"] and rec["bytes"] == old_files[name]["bytes"], f"EXT12 source member {name}")
        source_receipts[name] = rec
    primary = csv_rows(old_release / "primary_cell_predictions.csv.gz")
    old_grid = npz_read(old_release / "native_grid_predictions.npz")

    range_raw = range_zip.read_bytes()
    require(sha(range_raw) == RANGE_ZIP_SHA, "B54 original archive hash")
    with zipfile.ZipFile(io.BytesIO(range_raw)) as z:
        require(z.testzip() is None, "B54 original archive CRC")
        names = [n for n in z.namelist() if n == "all_bat_range_cache.npz" or n.endswith("/all_bat_range_cache.npz")]
        require(len(names) == 1, "unique B54 source member")
        raw = z.read(names[0])
        require(sha(raw) == RANGE_MEMBER_SHA, "B54 range member hash")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None, "B54 source NPZ CRC")
    with np.load(io.BytesIO(raw), allow_pickle=False) as z:
        source_shape = tuple(int(x) for x in z["shape"])
        source_transform = z["transform"].copy()
        source_epsg = int(z["epsg"])

    cells = csv_rows(results / "cell_decomposition.csv.gz")
    require(len(cells) == len(primary) == 7976, "exact primary row count")
    primary_by_id = {int(r["parent_id"]): r for r in primary}
    require(len(primary_by_id) == 7976, "unique source parent IDs")
    mask = np.zeros(source_shape, dtype=bool)
    rows, cols = [], []
    seen_ids = set()
    for r in cells:
        parent, row, col = (int(r[k]) for k in ("parent_id", "row", "col"))
        require(parent not in seen_ids and parent in primary_by_id, "output parent census")
        seen_ids.add(parent)
        source = primary_by_id[parent]
        require(row == int(source["row"]) and col == int(source["col"]), "output row/col match source")
        require(parent == row * source_shape[1] + col, "row-major native parent identity")
        require(r["region"] == source["range_window"], "output region matches source")
        require(not mask[row, col], "no duplicate native raster cell")
        mask[row, col] = True
        rows.append(row)
        cols.append(col)
    require(seen_ids == set(primary_by_id), "exact original 7976-cell support")
    native = npz_read(results / "native_error_attribution.npz")
    require(native["values"].shape == (15, 142, 360) and source_shape == (142, 360), "native grid dimensions")
    require(native["values"].dtype == np.float64, "native values are float64")
    require(native["bands"].tolist() == BANDS == result["native_grid"]["bands"], "exact 15-band order")
    require(int(native["epsg"]) == source_epsg == int(old_grid["epsg"]) == 6933, "native source CRS")
    require(np.array_equal(native["transform"], source_transform) and np.array_equal(native["transform"], old_grid["transform"]), "exact source transform")
    require(np.isnan(native["nodata"]).item(), "NaN native nodata")
    old_mask = np.isfinite(old_grid["values"][old_grid["bands"].tolist().index("observed_Q")])
    require(np.array_equal(mask, old_mask), "mask equals original EXT12 native raster")
    band_checks = []
    for i, name in enumerate(BANDS):
        values = native["values"][i]
        require(np.array_equal(np.isfinite(values), mask), f"finite 7976-cell mask {name}")
        require(np.isnan(values[~mask]).all(), f"all unsupported pixels NaN {name}")
        expected = np.array([float(r[name]) for r in cells], dtype=np.float64)
        got = values[np.asarray(rows), np.asarray(cols)]
        require(np.array_equal(got, expected), f"exact native versus CSV values {name}")
        band_checks.append({"band": name, "valid_cells": int(np.isfinite(values).sum()),
            "unsupported_cells_all_NaN": True, "exact_CSV_value_match": True,
            "maximum_absolute_difference": float(np.max(np.abs(got - expected)))})

    ranking_checks = {entity: check_rankings(results, entity) for entity in ("pairs", "species")}
    bundle_check = {"status": "NOT_PROVIDED", "note": "Production outputs verified individually; no release bundle existed at initial export review."}
    if bundle is not None:
        raw = bundle.read_bytes()
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            require(z.testzip() is None, "final bundle ZIP CRC")
            hits = [n for n in z.namelist() if n == "output_manifest.json" or n.endswith("/output_manifest.json")]
            require(len(hits) == 1, "unique output manifest in bundle")
            prefix = hits[0][:-len("output_manifest.json")]
            require(z.read(hits[0]) == manifest_raw, "bundled production manifest byte identity")
            for name, expected in files.items():
                member = z.read(prefix + name)
                require(len(member) == expected["bytes"] and sha(member) == expected["sha256"], f"bundled output identity {name}")
            bundle_check = {"status": "PASS", "path": str(bundle.resolve()), "bytes": len(raw),
                "sha256": sha(raw), "zip_crc": "PASS", "production_members_verified": len(files)}
    require(manifest_path.read_bytes() == manifest_raw, "output manifest changed during export verification")
    return {"stage": "B59-EXT13 independent export review", "status": "PASS",
        "checks": CHECKS, "max_abs_error": 0.0,
        "max_abs_error_scope": "native CSV/raster values; top-table numeric projections also match exactly in serialized decimal values",
        "script_sha256": sha(Path(__file__).read_bytes()),
        "scope": "Export fidelity and deterministic ranking only; no production import, fit, new ecological test or scientific formula reconstruction",
        "production_result_sha256": files["result.json"]["sha256"],
        "output_manifest_sha256": sha(manifest_raw), "manifest_declared_files": len(files),
        "verified_output_files": integrity,
        "compression_integrity": {"output_npz_zip_crc": "PASS", "npz_files": npz_files,
            "complete_gzip_stream_crc": "PASS", "gzip_files": gzip_files,
            "source_range_archive_crc": "PASS", "source_range_npz_crc": "PASS",
            "source_EXT12_native_npz_crc": "PASS"},
        "source_inputs": {"EXT12_release_manifest": file_record(old_manifest_path),
            "EXT12_used_members": source_receipts, "range_archive": file_record(range_zip),
            "range_member_sha256": RANGE_MEMBER_SHA},
        "native_export": {"shape": [15, 142, 360], "epsg": 6933,
            "transform": native["transform"].tolist(), "source_exact_support_cells": 7976,
            "source_coordinate_and_region_match": True, "band_checks": band_checks,
            "compared_native_CSV_values": 15 * 7976, "max_abs_error": 0.0},
        "deterministic_top5": ranking_checks, "release_bundle": bundle_check,
        "limitations": ["This audit does not independently reconstruct the scientific pair/mean/covariance formulas; that review is separate.",
            "Ranking is a fixed readout of all exported rows and is not a new taxon-selection test.",
            "A later presentation-only figure is not covered by the original output manifest unless separately recorded."],
        "review_script": {"path": str(Path(__file__).resolve()), "sha256": sha(Path(__file__).read_bytes())}}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, default=HERE / "results")
    ap.add_argument("--source-release", type=Path, default=WORKSPACE / "prospective/macro_layered_sdm/ext12_phylogenetic_fd_transfer")
    ap.add_argument("--range-zip", type=Path, default=WORKSPACE / "ext12_work/inputs/15909063358.zip")
    ap.add_argument("--bundle", type=Path)
    ap.add_argument("--output", type=Path, default=HERE / "export_review.json")
    args = ap.parse_args()
    try:
        review = run(args.results, args.source_release, args.range_zip, args.bundle)
    except Exception as exc:
        review = {"stage": "B59-EXT13 independent export review", "status": "FAIL",
                  "checks": CHECKS, "error_type": type(exc).__name__, "error": str(exc)}
    args.output.write_text(json.dumps(review, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"status": review["status"], "output": str(args.output),
        "error": review.get("error"), "native_values": review.get("native_export", {}).get("compared_native_CSV_values"),
        "manifest_files": review.get("manifest_declared_files")}, indent=2))
    sys.exit(0 if review["status"] == "PASS" else 1)
