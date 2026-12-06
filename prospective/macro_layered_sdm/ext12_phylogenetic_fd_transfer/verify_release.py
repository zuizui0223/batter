"""Verify immutable EXT12 release bytes and principal reported invariants.

This is an archive/readout check, not a new model fit or substitute for the
independent source-and-linear-algebra replay.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("release", type=Path)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    base = args.release.resolve()
    manifest = json.loads((base / "release_manifest.json").read_text())
    checked = []
    for item in manifest["files"]:
        path = (base / item["path"]).resolve()
        assert path.is_relative_to(base.parent), path
        assert path.stat().st_size == item["bytes"], item["path"]
        assert sha(path) == item["sha256"], item["path"]
        checked.append(item["path"])
    result = json.loads((base / "result.json").read_text())
    independent = json.loads((base / "independent_review.json").read_text())
    pre = json.loads((base / "pre_score_review.json").read_text())
    synthetic = json.loads((base / "phylo_engine_synthetic_checks.json").read_text())
    fits = json.loads((base / "fitted_models.json").read_text())
    assert result["status"] == "COMPLETE"
    assert result["decision"] == manifest["decision"] == independent["decision"]
    assert not result["broad_transfer_adoption_screen"] and not independent["broad_transfer_adoption_screen"]
    assert independent["status"] == synthetic["status"] == pre["status"] == "PASS"
    assert independent["scored_cells"] == 7976 and independent["models_reconstructed"] == 18
    assert sha(base / "phylo_engine.py") == pre["engine_sha256"]
    assert sha(base / "PROTOCOL.md") == result["protocol_sha256"]
    assert sha(base / "independent_replay.py") == independent["review_script_sha256"]
    assert len(fits) == 6
    assert all(v["fits"][model]["optimization"]["converged"] for v in fits.values() for model in ("IID", "TAX", "PHY"))
    cells = pd.read_csv(base / "primary_cell_predictions.csv.gz", float_precision="round_trip")
    assert len(cells) == 7976 and cells.parent_id.is_unique
    assert cells.range_window.nunique() == 6
    assert np.isfinite(cells[["observed_Q", "IID_Q", "TAX_Q", "PHY_Q"]]).all().all()
    assert (cells.known_n >= 5).all() and (cells.wing_coverage >= .25).all()
    regions = pd.read_csv(base / "region_scores.csv", float_precision="round_trip")
    primary = regions[regions.arm == "primary"]
    assert len(primary) == 6 and primary.cells.sum() == 7976 and primary.blocks8.sum() == 231
    for model in ("IID", "TAX", "PHY"):
        assert abs(primary[model + "_MSE"].mean() - result["aggregate_scores"]["primary"][model]["MSE"]) < 1e-10
        assert np.max(abs(cells[model + "_Q"] - cells[model + "_plugin"] - cells[model + "_uncertainty"])) < 1e-10
    maps = np.load(base / "native_grid_predictions.npz", allow_pickle=False)
    assert maps["values"].shape == (8, 142, 360) and int(maps["epsg"]) == 6933
    assert np.isfinite(maps["values"]).sum(axis=(1, 2)).tolist() == [7976] * 8
    summary = {"status": "PASS", "files_checked": len(checked),
               "release_manifest_sha256": sha(base / "release_manifest.json"),
               "primary_cells": 7976, "primary_blocks": 231, "windows": 6,
               "converged_model_fits": 18, "paired_prediction_coverage": 1.0,
               "independent_replay": independent["status"],
               "independent_checks": independent["checks"],
               "independent_max_absolute_disagreement": independent["maximum_absolute_disagreement"],
               "decision": result["decision"], "new_model_fits_in_this_verifier": 0}
    if args.output:
        args.output.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print(json.dumps(summary, allow_nan=False))


if __name__ == "__main__":
    main()
