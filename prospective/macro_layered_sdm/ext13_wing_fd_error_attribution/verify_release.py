"""Verify EXT13 delivered bytes and receipts without refitting or rescoring.

The independent source reconstruction and export review remain separate.
This checks that the delivered files are exactly the files they reviewed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(base):
    base = base.resolve()
    manifest = json.loads((base / "release_manifest.json").read_text())
    checked = []
    for item in manifest["files"]:
        path = (base / item["path"]).resolve()
        require(path.is_relative_to(base.parent), "manifest path outside release parent")
        require(path.is_file(), "missing " + item["path"])
        require(path.stat().st_size == item["bytes"], "size " + item["path"])
        require(digest(path) == item["sha256"], "SHA256 " + item["path"])
        checked.append(item["path"])
    require(len(checked) == len(set(checked)), "duplicate manifest entry")
    allowed_unlisted = {"release_manifest.json", "verification.json"}
    actual = {str(p.relative_to(base)) for p in base.rglob("*") if p.is_file() and "__pycache__" not in p.parts}
    require(actual - allowed_unlisted == {p for p in checked if not p.startswith("../")}, "complete release file inventory")

    def read(name):
        return json.loads((base / name).read_text())

    result = read("result.json")
    output = read("output_manifest.json")
    independent = read("independent_review.json")
    exports = read("export_review.json")
    before = read("pre_score_independent_review.json")
    synthetic = read("review_synthetic_attribution.json")
    frozen = read("freeze_receipt.json")
    execution = read("execution_receipt.json")
    plot = read("plot_metadata.json")
    decision_review = read("decision_review.json")

    for name, item in output["files"].items():
        require((base / name).stat().st_size == item["bytes"], "production output size " + name)
        require(digest(base / name) == item["sha256"], "production output hash " + name)
    require(result["status"] == "COMPLETE", "completed result")
    require(independent["status"] == exports["status"] == synthetic["status"] == decision_review["status"] == "PASS", "review gates")
    require(before["status"] == "PRE_SCORE_REVIEW_PASS", "before-calculation review")
    require(all(before["checks"].values()), "pre-score check details")
    require(not result["original_EXT12_adoption_screen"], "original non-adoption retained")
    require(result["original_EXT12_decision"] == manifest["original_EXT12_decision"] == "PHYLOGENETIC_FD_TRANSFER_NOT_CONSISTENT_ACROSS_REGIONS", "unchanged decision")
    require(result["primary_cells"] == independent["primary_cells"] == 7976, "fixed cells")
    require(result["active_species"] == independent["active_species"] == 243, "fixed active taxa")
    require(result["global"]["blocks8"] == 231 and len(result["regions"]) == 6, "fixed geographic support")
    require(result["pair_rows"] == independent["regional_pairs"] == 7002, "regional pairs")
    require(result["global_unique_pairs"] == independent["global_pairs"] == 5937, "unique pairs")
    require(result["paired_prediction_coverage"] == 1.0, "paired prediction coverage")
    require(result["numerical_audit"]["status"] == "PASS", "production closure")
    require(result["numerical_audit"]["max_abs_error"] < 1e-9 and independent["max_absolute_discrepancy"] < 1e-9, "numerical errors")
    require(abs(result["global"]["total_gain"] - independent["global_signed_gain"]) < 1e-12, "independent total gain")

    require(digest(base / "PROTOCOL.md") == result["protocol_sha256"] == before["protocol_sha256"] == frozen["protocol_sha256"], "frozen protocol")
    require(digest(base / "run_ext13.py") == result["script_sha256"] == before["production_code_sha256"] == frozen["production_script_sha256"], "frozen production code")
    require(digest(base / "independent_replay.py") == independent["independent_script_sha256"], "independent code")
    require(digest(base / "verify_exports.py") == exports["script_sha256"], "export verification code")
    require(digest(base / "review_synthetic_attribution.json") == before["synthetic_receipt_sha256"], "synthetic receipt")
    require(digest(base.parent / "STAGE_B59_EXT13_WING_FD_ERROR_ATTRIBUTION_PROTOCOL.md") == result["protocol_sha256"], "top-level protocol")
    require(digest(base.parent / "STAGE_B59_EXT13_WING_FD_ERROR_ATTRIBUTION_DECISION.md") == decision_review["decision_sha256"], "reviewed decision")

    require(execution["exit_code"] == 0 and execution["production_attempts"] == 1, "one successful production execution")
    require(all(execution[k] == 0 for k in ("new_model_fits", "optimizer_invocations", "new_null_tests", "new_adoption_tests")), "no new fit or test")
    require(execution["protocol_commit"] == frozen["protocol_commit"] == result["protocol_commit"], "protocol commit receipt")
    require(execution["code_commit"] == frozen["code_commit"], "code commit receipt")
    require(digest(base / "execution.log") == execution["stdout_and_stderr_sha256"], "execution log")
    require(digest(base / "result.json") == execution["result_sha256"] == exports["production_result_sha256"], "reviewed original result")
    require(digest(base / "output_manifest.json") == execution["output_manifest_sha256"] == exports["output_manifest_sha256"], "reviewed production manifest")

    native = exports["native_export"]
    require(native["shape"] == [15, 142, 360] and native["epsg"] == 6933, "native grid geometry")
    require(native["compared_native_CSV_values"] == 119640 and native["max_abs_error"] == 0, "exact native-grid export")
    require(all(b["valid_cells"] == 7976 and b["exact_CSV_value_match"] and b["unsupported_cells_all_NaN"] for b in native["band_checks"]), "native masks")
    for item in exports["verified_output_files"]:
        require(digest(base / item["file"]) == item["sha256"], "separately reviewed export " + item["file"])
    for kind in ("pairs", "species"):
        require(exports["deterministic_top5"][kind]["status"] == "PASS", "fixed top-five " + kind)

    require(digest(base / "plot_ext13_summary.py") == plot["script"]["sha256"], "plot code")
    for name, receipt in plot["source_csvs"].items():
        require(digest(base / name) == receipt["sha256"], "plotted input " + name)
    for receipt in plot["outputs"]:
        require(digest(base / Path(receipt["path"]).name) == receipt["sha256"], "plot export")
    require(plot["new_fits"] == plot["new_tests"] == plot["new_endpoints"] == 0, "presentation-only figure")

    return {
        "stage": "B59-EXT13", "status": "PASS", "files_checked": len(checked),
        "release_manifest_sha256": digest(base / "release_manifest.json"),
        "production_manifest_files": len(output["files"]), "primary_cells": 7976,
        "active_species": 243, "blocks": 231, "windows": 6,
        "regional_pairs": 7002, "global_pairs": 5937,
        "original_EXT12_decision": result["original_EXT12_decision"],
        "original_EXT12_adoption_screen": False,
        "production_numerical_checks": result["numerical_audit"]["checks"],
        "production_max_absolute_discrepancy": result["numerical_audit"]["max_abs_error"],
        "independent_checks": independent["checks"],
        "independent_max_absolute_discrepancy": independent["max_absolute_discrepancy"],
        "export_checks": exports["checks"], "native_CSV_values_exact": 119640,
        "decision_review": decision_review["status"], "new_model_fits_in_this_verifier": 0,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    receipt = verify(args.release)
    if args.output:
        args.output.write_text(json.dumps(receipt, indent=2, allow_nan=False) + "\n")
    print(json.dumps(receipt, allow_nan=False))


if __name__ == "__main__":
    main()
