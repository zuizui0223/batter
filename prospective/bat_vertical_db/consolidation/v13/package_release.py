#!/usr/bin/env python3
"""Package verified v13 inputs, code, all fits and readback without refitting.

The default refuses incomplete scientific output. An explicitly requested
incomplete checkpoint is prominently labelled and preserves every failed gate.
No upload, Git operation, network access or model execution is performed.
"""
from __future__ import annotations

import argparse
import base64
import csv
import datetime as dt
import gzip
import hashlib
import io
import json
import math
from pathlib import Path, PurePosixPath
import re
import shutil
import tempfile
import zipfile


HERE = Path(__file__).resolve().parent
V10 = HERE.parent / "v10"
V12 = HERE.parent / "v12"
MODELS = ("B", "T", "D", "TD")
MODES = ("leave_landscape", "leave_landscape_and_panel_species",
         "leave_landscape_and_panel_genera")
SCORER_SHA = "fdb0c3e5c364d03d3f9dd73a6a2ffcfd9ce4877a40760f463c90a43574d11c43"
SCORER_OUTPUTS = {
    "row_predictions.csv", "panel_scores.csv", "per_landscape_scores.csv",
    "per_landscape_comparisons.csv", "model_comparison.csv", "parameters.csv",
    "fold_status.csv", "diagnostics.csv", "posterior_predictive_checks.json",
    "execution_completeness.json", "summary.json",
}
EXPANSION_OUTPUTS = {
    "matched_row_predictions.csv", "matched_model_scores.csv", "matched_per_landscape_scores.csv",
    "matched_model_changes.csv", "matched_contrast_changes.csv", "matched_per_landscape_changes.csv",
    "target_group_model_scores.csv", "target_group_per_landscape_scores.csv",
    "target_group_comparisons.csv", "target_group_per_landscape_comparisons.csv", "paired_target_status.csv",
}
SCORER_OUTPUTS |= EXPANSION_OUTPUTS
INDEPENDENT_CHECKED = {
    "row_predictions.csv", "panel_scores.csv", "per_landscape_scores.csv",
    "per_landscape_comparisons.csv", "model_comparison.csv", "parameters.csv",
    "summary.json", "execution_completeness.json",
}
INDEPENDENT_CHECKED |= EXPANSION_OUTPUTS
V12_REFERENCE_FILES = {
    "row_predictions.csv", "summary.json", "model_comparison.csv", "per_landscape_scores.csv",
    "per_landscape_comparisons.csv", "execution_completeness.json", "scoring_receipt.json",
}
FIGURE_NAMES = {base + suffix for base in (
    "bat_vertical_v13_expanded_cohort", "bat_vertical_v13_matched_targets", "bat_vertical_v13_added_forests")
    for suffix in (".png", ".pdf")}
ARCHIVE_SUFFIXES = {".zip", ".tar", ".tgz", ".rar", ".7z", ".whl"}
IGNORED_PARTS = {"__pycache__", ".git", ".pytest_cache", ".venv", "node_modules"}
TEXT_SUFFIXES = {".json", ".csv", ".md", ".txt", ".log", ".yaml", ".yml", ".tsv"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def dump(path, value):
    Path(path).write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def safe_member(name):
    path = PurePosixPath(name)
    require(name and not path.is_absolute() and ".." not in path.parts and "." not in path.parts,
            "Unsafe archive path: " + name)
    require("\\" not in name and "\n" not in name and "\r" not in name,
            "Invalid archive path: " + name)
    require(path.as_posix() == name, "Noncanonical archive path: " + name)
    return name


def ignored(path):
    return (any(part in IGNORED_PARTS for part in path.parts) or path.suffix in {".pyc", ".pyo", ".tmp", ".lock"}
            or path.suffix.lower() in ARCHIVE_SUFFIXES or path.name.endswith(".tar.gz"))


def expected_fits(design):
    ids = design["numerical_universe"]["pair_ids"]
    require(len(ids) == len(set(ids)) == 109 and len(design["jobs"]) == 35
            and len(design["numerical_universe"]["taxon_keys"]) == 24
            and len(design["numerical_universe"]["landscapes"]) == 13
            and len(design["folds"]) == 45 and sum(f["support_eligible"] for f in design["folds"]) == 41,
            "Frozen v13 dimensions differ")
    expected = {}
    for model in MODELS:
        expected[f"full_{model}_all109"] = dict(kind="full", model=model, train_pair_ids=ids,
                                             test_pair_ids=ids, fold_ids=[], modes=[])
        for job in design["jobs"]:
            key = f"cv_{model}_{job['tag']}"
            require(key not in expected, "Duplicate canonical fit key")
            expected[key] = {"kind": "cv", "model": model,
                             **{name: job[name] for name in ("train_pair_ids", "test_pair_ids", "fold_ids", "modes")}}
    require(len(expected) == 144, "Expected 144 canonical fit keys")
    return expected


def final_diagnostics_pass(diag):
    if diag.get("passed") is not True:
        return False
    required = ["max_rhat", "predictive_max_rhat", "min_bulk_ess", "predictive_min_bulk_ess",
                "min_tail_ess", "predictive_min_tail_ess", "bfmi_by_chain", "divergences"]
    require(all(name in diag for name in required), "Passing diagnostics lack required fields")
    numeric = [diag[name] for name in required if name != "bfmi_by_chain"] + diag["bfmi_by_chain"]
    require(all(math.isfinite(float(value)) for value in numeric), "Passing diagnostics are nonfinite")
    require(len(diag["bfmi_by_chain"]) == 4, "Expected BFMI for four chains")
    require(max(diag["max_rhat"], diag["predictive_max_rhat"]) < 1.01
            and min(diag["min_bulk_ess"], diag["predictive_min_bulk_ess"]) >= 400
            and min(diag["min_tail_ess"], diag["predictive_min_tail_ess"]) >= 400
            and min(diag["bfmi_by_chain"]) >= .3 and diag["divergences"] == 0,
            "Passing diagnostic flag contradicts fixed thresholds")
    return True


def fit_inventory(result, expected, pins, design, contract, gate):
    fits = result / "fits"
    json_keys = {p.stem for p in fits.glob("*.json")}
    npz_keys = {p.stem for p in fits.glob("*.npz")}
    require(json_keys <= set(expected) and npz_keys <= set(expected), "Unexpected fit metadata or posterior files")
    gate("exact_metadata_roster", json_keys == set(expected), sorted(set(expected) - json_keys))
    gate("exact_posterior_roster", npz_keys == set(expected), sorted(set(expected) - npz_keys))
    records, attempt_names, attempt_sources, attempt_provenance = {}, set(), {}, {}
    available_attempts = {}
    for path in [*sorted((result / "attempts").glob("*.json")),
                 *sorted((result / "execution").rglob("*_attempt*.json"))]:
        available_attempts.setdefault(path.name, []).append(path)
    incomplete, failed, repaired, attempts_total = [], [], [], 0
    for key, spec in sorted(expected.items()):
        metadata_path, posterior = fits / (key + ".json"), fits / (key + ".npz")
        if not metadata_path.is_file():
            incomplete.append(key)
            continue
        meta = load(metadata_path)
        require(meta.get("fit_key") == key, key + ": metadata identity differs")
        for name, value in spec.items():
            require(meta.get(name) == value, key + ": expected " + name + " differs")
        for name, value in pins.items():
            require(meta.get(name) == value, key + ": producer pin differs: " + name)
        require(meta["taxon_keys"] == design["numerical_universe"]["taxon_keys"]
                and meta["landscapes"] == design["numerical_universe"]["landscapes"], key + ": latent indices differ")
        record = dict(metadata_sha256=sha(metadata_path), state=meta.get("state"),
                      kind=spec["kind"], model=spec["model"])
        if meta.get("state") != "completed" or not posterior.is_file():
            records[key] = record
            incomplete.append(key)
            continue
        require(meta["posterior_npz"] == key + ".npz", key + ": posterior path differs")
        digest = sha(posterior)
        require(digest == meta["posterior_npz_sha256"], key + ": posterior bytes changed")
        passed = final_diagnostics_pass(meta["diagnostics"])
        record.update(posterior_npz_sha256=digest, diagnostics_passed=passed,
                      attempt_count=len(meta["attempts"]))
        records[key] = record
        require(1 <= len(meta["attempts"]) <= 2, key + ": attempt count exceeds fixed schedule")
        require(meta["diagnostics"] == meta["attempts"][-1]["diagnostics"], key + ": final diagnostics differ")
        if len(meta["attempts"]) == 2:
            require(meta["attempts"][0]["diagnostics"]["passed"] is False, key + ": unnecessary retry")
            repaired.append(key)
        if not passed:
            failed.append(key)
        for index, attempt in enumerate(meta["attempts"]):
            require(attempt["attempt"] == index + 1 and attempt["config"] == contract["sampling_schedule"][index],
                    key + ": attempt schedule changed")
            label = "BatV13|" + key + "|attempt" + str(index)
            seed = int.from_bytes(hashlib.sha256(label.encode()).digest()[:4], "little") % 2147483647
            require(attempt["seed"] == seed, key + ": deterministic seed differs")
            name = key + f"_attempt{index + 1}.json"
            attempt_names.add(name)
            sources = available_attempts.get(name, [])
            gate("attempt_file:" + name, bool(sources), "Missing retained diagnostic attempt")
            for path in sources:
                require(load(path) == attempt, key + ": separate attempt record differs from final metadata")
            if sources:
                require(len({sha(path) for path in sources}) == 1, key + ": duplicate attempt copies differ")
                attempt_sources[name] = sources[0]
                attempt_provenance[name] = {
                    "sha256": sha(sources[0]),
                    "original_paths_in_merged_results": [p.relative_to(result).as_posix() for p in sources],
                    "archive_path": "results/attempts/" + name,
                }
            attempts_total += 1
    observed_attempts = set(available_attempts)
    if not incomplete:
        require(observed_attempts <= attempt_names, "Unexplained attempt files exceed frozen fit histories")
    gate("all_fits_completed", not incomplete, incomplete)
    gate("all_final_diagnostics_passed", not failed and not incomplete, failed)
    counts = {"expected_fits": 144, "expected_full_fits": 4, "expected_cv_fits": 140,
              "metadata_present": len(json_keys), "posteriors_present": len(npz_keys),
              "completed_fits": len(records) - len([k for k in incomplete if k in records]),
              "diagnostic_passed_fits": sum(r.get("diagnostics_passed") is True for r in records.values()),
              "diagnostic_failed_fits": len(failed), "missing_or_incomplete_fits": len(incomplete),
              "fixed_repair_fits": len(repaired), "completed_diagnostic_attempts": attempts_total,
              "retained_attempt_files": len(observed_attempts)}
    return records, counts, {"diagnostic_failed_fit_keys": failed, "missing_or_incomplete_fit_keys": incomplete,
                            "fixed_repair_fit_keys": repaired}, attempt_sources, attempt_provenance


def check_hash_map(root, hashes, required=None):
    if required is not None:
        require(set(hashes) == set(required), "Hash receipt member roster differs")
    for name, digest in hashes.items():
        safe_member(name)
        require(sha(root / name) == digest, "Receipt bytes changed: " + str(root / name))


def readcsv(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle))


def verify_v12_reference(root, design):
    reference = design["v12_reference"]
    check_hash_map(root, reference["readback_pins"], V12_REFERENCE_FILES)
    reference_audit = load(HERE / "VERIFIER_REFERENCE_PINS.json")
    require(reference_audit["status"] == "PINNED_PRIOR_INDEPENDENT_VERIFICATION_REFERENCE",
            "Prior independent verification reference was not pinned")
    prior_pins = reference_audit["reference_files"]
    require(sha(root / "numerical_readback.json") == prior_pins["readback/numerical_readback.json"]["sha256"]
            and all(record["source_commit"] == reference["final_readback_commit"]
                    and record["exact_bytes_equal_committed_reference"] is True for record in prior_pins.values()),
            "Prior independent receipt differs from its immutable committed reference")
    prior = load(root / "numerical_readback.json")
    require(prior["status"] == "PASSED_INDEPENDENT_NUMERICAL_READBACK"
            and prior["fits"] == 104 and prior["released_prediction_rows"] == 1128
            and prior["source_pins"]["design_manifest_sha256"] == reference["design_manifest_sha256"]
            and prior["verifier_sha256"] == prior_pins["numerical_readback.py"]["sha256"]
            and prior["diagnostics_recomputed_all_fits"] is True
            and prior["bootstrap_intervals_independently_recomputed"] is True,
            "Prior v12 independent evidence is incomplete or references another design")
    for name, digest in reference["readback_pins"].items():
        if name in prior["checked_output_hashes"]:
            require(digest == prior["checked_output_hashes"][name], "Old numerical receipt disagrees with " + name)
    canonical = gzip.decompress(base64.b64decode((V12 / "design_manifest.json.gz.b64").read_bytes()))
    require(hashlib.sha256(canonical).hexdigest() == reference["design_manifest_sha256"], "Old canonical design changed")
    return {"reference": reference, "numerical_readback_sha256": sha(root / "numerical_readback.json"),
            "reference_pins_sha256": sha(HERE / "VERIFIER_REFERENCE_PINS.json"),
            "canonical_design_bytes": canonical}


def verify_source_and_delivery(inp, prepared, result, design, contract, pins, gate):
    evidence_path, review_path = HERE / "SOURCE_PRIMARY_EVIDENCE.json", HERE / "SOURCE_REVIEW_ja.md"
    require(sha(evidence_path) == contract["primary_source_evidence_sha256"]
            and sha(review_path) == contract["source_review_sha256"], "Frozen source evidence or review changed")
    evidence = load(evidence_path)
    require(evidence["status"] == "PASS_WITH_DECLARED_SOURCE_LIMITATIONS"
            and evidence["total_count_cells_compared"] == 112 and evidence["total_cell_mismatches"] == 0
            and len(evidence["sources"]) == 4 and sum(r["v13_added_rows"] for r in evidence["sources"]) == 18,
            "Primary112-cell source audit did not pass")
    check_hash_map(inp, evidence["source_input_pins"])
    source_files = {}
    repository = HERE.parents[3]
    for name, digest in evidence["local_evidence_pins"].items():
        safe_member(name)
        path = repository / name
        if not path.is_file():
            path = HERE.parent.parent / "provenance" / "source_audit" / name
        require(path.is_file() and sha(path) == digest, "Referenced local source evidence missing/changed: " + name)
        source_files[name] = path
    prefit_path = HERE / "PREFIT_READBACK.json"
    gate("independent_prefit_readback_present", prefit_path.is_file(), "All45 folds and original rows independently verified")
    if prefit_path.is_file():
        prefit = load(prefit_path)
        gate("independent_prefit_readback_passed", prefit["status"] == "PASS" and prefit["passed"] is True,
             prefit["status"])
        require(prefit["design_manifest_sha256"] == pins["design_manifest_sha256"]
                and prefit["runner_sha256"] == pins["source_code_sha256"]
                and prefit["verifier_sha256"] == sha(HERE / "prefit_readback.py")
                and prefit["source_evidence_sha256"] == sha(evidence_path)
                and prefit["all45_folds_reconstructed"] is True and prefit["K24_bytes_equal_v12"] is True
                and prefit["old_source_field_mismatches"] == prefit["sources_with_primary_cell_mismatches"] == 0
                and prefit["expected_total_fits"] == 144 and prefit["expected_prediction_rows"] == 1456
                and prefit["matched_test_rows"] == dict(zip(MODES, (91, 55, 45))),
                "Independent pre-fit receipt identity/accounting differs")
    canonical = gzip.decompress(base64.b64decode((HERE / "design_manifest.json.gz.b64").read_bytes(), validate=True))
    require(hashlib.sha256(canonical).hexdigest() == pins["design_manifest_sha256"]
            and canonical == (prepared / "design_manifest.json").read_bytes(), "Exact frozen v13 delivery payload differs")
    delivery_paths = sorted((result / "execution").glob("ci_*/source_preparation/materialization_receipt.json"))
    gate("sixteen_exact_design_deliveries", len(delivery_paths) == 16, [str(p.relative_to(result)) for p in delivery_paths])
    for path in delivery_paths:
        delivery = load(path)
        require(delivery["status"] == "EXACT_CANONICAL_DESIGN_DELIVERED"
                and delivery["design_manifest_sha256"] == pins["design_manifest_sha256"]
                and delivery["contract_sha256"] == pins["contract_sha256"]
                and delivery["materializer_sha256"] == sha(HERE / "materialize_frozen_design.py")
                and delivery["scientific_design_amended"] is False
                and delivery["local_regeneration_performed"] is False
                and delivery["input_and_fold_semantics_checked_by_runner"] is True,
                "Worker did not receive the exact frozen scientific design: " + str(path))
        require(sha(path.with_name("design_manifest.json")) == pins["design_manifest_sha256"], "Delivered worker design bytes changed")
    input_payload = (HERE / "frozen_inputs.zip.b64").read_bytes()
    input_archive = base64.b64decode(input_payload, validate=True)
    input_delivery_pins = {
        "zip_sha256": hashlib.sha256(input_archive).hexdigest(),
        "payload_sha256": hashlib.sha256(input_payload).hexdigest(),
        "materializer_sha256": sha(HERE / "materialize_frozen_inputs.py"),
    }
    with zipfile.ZipFile(io.BytesIO(input_archive)) as archive:
        require(len(archive.namelist()) == len(design["input_pins"]) == 11
                and set(archive.namelist()) == set(design["input_pins"])
                and archive.testzip() is None, "Frozen input delivery container roster/CRC differs")
        for name, digest in design["input_pins"].items():
            require(hashlib.sha256(archive.read(name)).hexdigest() == digest == sha(inp / name),
                    "Frozen delivery input bytes differ: " + name)
    local_delivery = load(HERE / "INPUT_DELIVERY_LOCAL_CHECK.json")
    require(local_delivery["status"] == "EXACT_INPUT_DELIVERY_AND_IDENTICAL_PRIOR_CHECK_PASSED"
            and local_delivery["original_prior_receipt_identical"] is True
            and local_delivery["all11_frozen_input_hashes_passed"] is True
            and local_delivery["contract_model_design_or_numerical_data_changed"] is False
            and local_delivery["identical_prior_receipt_sha256"] == sha(HERE / "prefit/prior_predictive.json"),
            "Exact input delivery did not preserve the original pre-fit numerical check")
    input_deliveries = sorted((result / "execution").glob("ci_*/source_preparation/input_delivery_receipt.json"))
    gate("sixteen_exact_input_deliveries", len(input_deliveries) == 16,
         [str(p.relative_to(result)) for p in input_deliveries])
    require({p.parent for p in input_deliveries} == {p.parent for p in delivery_paths},
            "Worker input-delivery and design-delivery owners differ")
    for path in input_deliveries:
        delivery = load(path)
        require(delivery["status"] == "EXACT_FROZEN_INPUT_BYTES_DELIVERED"
                and delivery["input_file_count"] == 11 and delivery["input_sha256"] == design["input_pins"]
                and delivery["design_manifest_sha256"] == pins["design_manifest_sha256"]
                and delivery["contract_sha256"] == pins["contract_sha256"]
                and delivery["data_or_model_amended"] is False
                and all(delivery[name] == digest for name, digest in input_delivery_pins.items())
                and sha(path) == local_delivery["input_delivery_receipt_sha256"],
                "Worker did not receive the exact11 original frozen inputs: " + str(path))
    diagnosis = load(HERE / "INPUT_DELIVERY_DIAGNOSIS.json")
    require(diagnosis["status"] == "PASS_SAME_LOGICAL_DATABASE_DIFFERENT_SQLITE_STORAGE_BYTES"
            and diagnosis["logical_table_count"] == 29 and diagnosis["logical_total_rows"] == 24619
            and diagnosis["sqlite_allocated_content_differences"] == 0
            and diagnosis["source_files_modified"] is False and diagnosis["scientific_frozen_files_modified"] is False,
            "SQLite input-delivery diagnosis does not establish unchanged logical data")
    preflight = load(HERE / "PREFLIGHT_STOP_RECEIPT.json")
    require(preflight["status"] == "ALL16_STOPPED_BEFORE_ANY_CV_FIT"
            and preflight["posterior_fits_started"] == 0 and len(preflight["workers"]) == 16
            and all(worker["fit_started"] is False for worker in preflight["workers"])
            and preflight["model_data_contract_changed"] is False,
            "Initial input-delivery stop was not verified as pre-fit")
    return source_files, {"primary_source_evidence_sha256": sha(evidence_path), "source_review_sha256": sha(review_path),
                          "source_count_cells_checked": 112, "source_count_cell_mismatches": 0,
                          "worker_exact_design_delivery_receipts": len(delivery_paths),
                          "worker_exact_input_delivery_receipts": len(input_deliveries),
                          "input_delivery_pins": input_delivery_pins,
                          "sqlite_input_delivery_diagnosis_sha256": sha(HERE / "INPUT_DELIVERY_DIAGNOSIS.json"),
                          "initial_preflight_stop_receipt_sha256": sha(HERE / "PREFLIGHT_STOP_RECEIPT.json"),
                          "local_evidence_pins": evidence["local_evidence_pins"]}


def verify_expansion_tables(readback, summary, scoring, design):
    expansion = summary["expansion_evaluation"]
    require(expansion["status"] == "COMPLETE_MATCHED_AND_DESCRIPTIVE_EXPANSION_EVALUATION"
            and expansion["v12_readback_pins"] == design["v12_reference"]["readback_pins"]
            and scoring["v12_readback_pins"] == design["v12_reference"]["readback_pins"]
            and expansion["paired_target_map_sha256"] == scoring["paired_target_map_sha256"]
            == design["output_pins"]["v12_paired_target_map.json"], "Matched reference pins differ")
    require(scoring["row_predictions"] == 1456 and scoring["matched_row_predictions"] == 1528,
            "Native or matched prediction-row counts differ")
    for mode, old_rows, old_forests in zip(MODES, (91, 55, 45), (9, 7, 6)):
        matched, added, newly = [expansion[group][mode] for group in
                                ("matched_v12_targets", "added_forests", "newly_supported_old_targets")]
        require(matched["status"] == "COMPLETE_MATCHED_TARGETS" and matched["test_rows"] == old_rows
                and len(matched["landscapes"]) == old_forests
                and len(matched["model_changes"]) == len(matched["contrast_changes"]) == 4,
                "Incomplete matched old targets: " + mode)
        require(added["status"] == "COMPLETE_DESCRIPTIVE_TARGET_SUBSET" and added["test_rows"] == 18
                and len(added["landscapes"]) == 4 and len(added["comparisons"]) == 4,
                "Added-forest targets differ: " + mode)
        if mode.endswith("_genera"):
            require(newly["status"] == "COMPLETE_DESCRIPTIVE_TARGET_SUBSET" and newly["test_rows"] == 10
                    and newly["landscapes"] == ["BDFFP"] and len(newly["comparisons"]) == 4,
                    "Newly supported old genus targets differ")
        else:
            require(newly["status"] == "NO_TARGET_ROWS" and newly["test_rows"] == 0, "Unexpected new old targets")
    expected_rows = {"row_predictions.csv": 1456, "matched_row_predictions.csv": 1528,
                     "model_comparison.csv": 12, "matched_model_changes.csv": 12,
                     "matched_contrast_changes.csv": 12, "paired_target_status.csv": 45,
                     "matched_model_scores.csv": 24, "matched_per_landscape_scores.csv": 176,
                     "matched_per_landscape_changes.csv": 176,
                     "target_group_model_scores.csv": 16, "target_group_comparisons.csv": 16,
                     "target_group_per_landscape_scores.csv": 52, "target_group_per_landscape_comparisons.csv": 52}
    for name, count in expected_rows.items():
        require(len(readcsv(readback / name)) == count, "Expansion output row census differs: " + name)
    matched = readcsv(readback / "matched_row_predictions.csv")
    require(len({(r["training_version"], r["mode"], r["model"], r["pair_id"]) for r in matched}) == 1528,
            "Duplicate matched prediction keys")
    return {"matched_prediction_rows": 1528, "matched_target_rows_by_mode": dict(zip(MODES, (91, 55, 45))),
            "added_target_rows_per_mode": 18, "newly_supported_old_genus_rows": 10,
            "matched_model_changes": 12, "matched_contrast_changes": 12}


def verify_readback(readback, records, expected, pins, design, old_reference, gate):
    needed = ["summary.json", "execution_completeness.json", "scoring_receipt.json", "numerical_readback.json",
              "independent_row_predictions.csv", "independent_fit_diagnostics.csv", "figures/figure_receipt.json"]
    for name in needed:
        gate("readback_file:" + name, (readback / name).is_file(), "Required final readback artifact")
    if not all((readback / name).is_file() for name in needed):
        return {"summary_status": None, "independent_status": None, "modes": {mode: False for mode in MODES}}
    summary, execution, scoring, independent = [load(readback / name) for name in needed[:4]]
    require(summary["expected_fit_producer_pins"] == pins and execution["expected_producer_pins"] == pins
            and scoring["source_pins"] == pins and independent["source_pins"] == pins,
            "Scoring or independent readback references another producer/design")
    require(scoring["scorer_sha256"] == sha(HERE / "summarize_expansion.py")
            and scoring["numerical_scorer_sha256"] == sha(V10 / "summarize.py") == SCORER_SHA,
            "Current scorer bytes differ from the executed scorer")
    check_hash_map(readback, scoring["outputs"], SCORER_OUTPUTS)
    require(independent["verifier_sha256"] == sha(HERE / "numerical_readback.py"), "Independent verifier code changed")
    require(independent["v12_readback_pins"] == design["v12_reference"]["readback_pins"]
            and independent["v12_numerical_readback_sha256"] == old_reference["numerical_readback_sha256"],
            "Independent audit uses different prior score or numerical-reference bytes")
    require(INDEPENDENT_CHECKED <= set(independent["checked_output_hashes"]),
            "Independent readback did not check every required native/matched/target-group table")
    check_hash_map(readback, independent["checked_output_hashes"])
    gate("scoring_complete", summary["status"] == "COMPLETE_DEVELOPMENT_FIT_AND_RETROSPECTIVE_CV",
         summary["status"])
    gate("full_models_complete", summary["full_fit"]["complete"] is True, summary["full_fit"])
    modes = {}
    require(set(summary["retrospective_cv"]) == set(MODES), "Wrong retrospective mode roster")
    for mode in MODES:
        obj = summary["retrospective_cv"][mode]
        modes[mode] = obj["complete"] is True and obj["aggregate_scores_released"] is True
        gate("cv_mode:" + mode, modes[mode], "All planned models/folds required")
    gate("execution_complete", execution["status"] == "COMPLETE_ALL_DIAGNOSTICS_PASSED"
         and execution["expected_fits"] == execution["diagnostic_passed_fits"] == 144
         and execution["expected_full_fits"] == 4 and execution["expected_cv_fits"] == 140
         and execution["missing_fits"] == execution["failed_fits"] == execution["invalid_fits"] == 0
         and execution["global_integrity"] is True, execution["status"])
    require(set(execution["all_expected_fit_keys"]) == set(expected), "Scorer expected fit universe changed")
    statuses = {r["fit_key"]: r for r in execution["fit_status_records"]}
    require(len(statuses) == len(execution["fit_status_records"]) == 144 and set(statuses) == set(expected),
            "Scorer fit census differs")
    for key, record in records.items():
        for field in ("metadata_sha256", "posterior_npz_sha256"):
            if field in record:
                require(statuses[key][field] == record[field], key + ": scorer fit hash differs")
    expansion = verify_expansion_tables(readback, summary, scoring, design)
    matched_check = independent["matched_output_validation"]
    passed = (independent["status"] == "PASSED_INDEPENDENT_NUMERICAL_READBACK" and independent["passed"] is True
              and independent["fits"] == 144 and independent["full_fits"] == 4 and independent["cv_fits"] == 140
              and independent["released_prediction_rows"] == 1456 and independent["eligible_folds"] == 41
              and independent["canonical_folds"] == 45 and independent["unsupported_folds"] == 4
              and independent["comparisons"] == 12 and independent["diagnostics_recomputed_all_fits"] is True
              and independent["all_saved_and_reconstructed_scientific_diagnostic_gates_passed"] is True
              and independent["bootstrap_intervals_independently_recomputed"] is True
              and matched_check["passed"] is True and matched_check["matched_rows"] == 1528
              and matched_check["model_changes"] == matched_check["contrast_changes"] == 12
              and matched_check["new_target_subsets_verified"] is True
              and matched_check["single_forest_interval_suppression_verified"] is True)
    gate("independent_numerical_readback_complete", passed, independent["status"])
    independent_fits = {r["fit_key"]: r for r in independent["per_fit"]}
    require(len(independent_fits) == len(independent["per_fit"]) == 144
            and set(independent_fits) == set(expected), "Independent posterior census differs")
    for key, record in records.items():
        require(independent_fits[key]["metadata_sha256"] == record["metadata_sha256"],
                key + ": independent metadata reference changed")
        if "posterior_npz_sha256" in record:
            require(independent_fits[key]["posterior_sha256"] == record["posterior_npz_sha256"],
                    key + ": independent posterior reference changed")
    figure = load(readback / "figures/figure_receipt.json")
    gate("figure_complete", figure["status"] == "COMPLETE_FIGURE_FROM_RELEASED_SCORING_OUTPUTS", figure["status"])
    require(figure["plotter_sha256"] == sha(HERE / "plot_expansion.py"), "Figure producer changed")
    require({"summary.json", "scoring_receipt.json"} <= set(figure["source_hashes"]), "Figure lacks source-release pins")
    check_hash_map(readback, figure["source_hashes"])
    require({f["name"] for f in figure["figures"]} == FIGURE_NAMES and len(figure["figures"]) == 6,
            "Expected three scientific figures, each as PNG and PDF")
    for item in figure["figures"]:
        path = readback / "figures" / safe_member(item["name"])
        require(path.stat().st_size == item["bytes"] and sha(path) == item["sha256"], "Figure bytes changed")
    return {"summary_status": summary["status"], "independent_status": independent["status"], "modes": modes,
            "prediction_rows": scoring["row_predictions"], "comparisons": independent["comparisons"],
            "expansion_evaluation": expansion,
            "scoring_receipt_sha256": sha(readback / "scoring_receipt.json"),
            "numerical_readback_sha256": sha(readback / "numerical_readback.json")}


def reproduce_text(complete):
    banner = "Completed, verified retrospective analysis." if complete else (
        "INCOMPLETE CHECKPOINT. Some required fit, diagnostic, scoring or verification gates did not pass. "
        "This archive must not be described as a completed comparison.")
    return f"""# Reproduce BatVerticalDB v13

{banner}

The Japanese scientific interpretation is RESULTS_JA.md; the current task state is STATE_ja.md.
Exact inputs, preserved diagnostic attempts, final posteriors and independent readback are included.
No new independent ecological data were added.

## Layout

- inputs/v09/: exact original development inputs, including source admission and taxonomy metadata.
- inputs/v13/: prepared 109-row cohort, K24 principal covariance, all 45 candidate folds and 35 training jobs.
- code/v13/: current preparation, frozen producer/contract, scoring, plotting, verification and packaging code.
- code/v13/SOURCE_PRIMARY_EVIDENCE.json and SOURCE_REVIEW_ja.md:112-cell source audit with URLs, locators and limitations.
- code/v13/frozen_inputs.zip.b64: exact original11-file input bytes; the original pre-fit hashes remain unchanged.
- code/v10/: the four retained numerical dependencies imported by v13.
- references/v12/: frozen prior design, identical K24 and seven pinned score inputs plus the prior independent numerical receipt.
- provenance/source_audit/: the original small audit documents referenced by the source-evidence receipt.
- results/fits/: canonical posterior files and metadata; complete releases have 144 pairs (4 full, 140 CV).
- results/attempts/: every retained initial diagnostic attempt and the single fixed repair when used.
- results/execution/: retained execution/retrieval records and logs supplied with the merged results.
- readback/: row/panel/forest scores, all comparisons, parameters, diagnostics, figures and independent verification.

## Verify delivered bytes

SHA256SUMS.txt covers every archive member except itself. The external package receipt contains
the final ZIP SHA256 and reports CRC plus SHA256 readback of every member, including the checksum file.
release_manifest.json records the complete fit census, every gate and the payload size/hash inventory.
Temporary files and upstream ZIP containers are excluded; extracted scientific contents and retained
provenance are included. No repository history or unrelated project files are required.

## Replay without fitting

Use Python3.12.16 and the pinned dependencies. From the extracted archive root:

    python -m pip install -r code/v10/requirements.txt
    python code/v13/prepare_expansion.py --input-dir inputs/v09 --out-dir rebuilt_v13_inputs --v12-design-dir references/v12 --v12-readback-dir references/v12/readback
    python code/v13/materialize_frozen_design.py --out-dir delivered_frozen_design
    python code/v13/materialize_frozen_inputs.py --design-manifest delivered_frozen_design/design_manifest.json --out-dir delivered_original_inputs --receipt delivered_frozen_design/input_delivery_receipt.json
    python code/v13/summarize_expansion.py --design-dir inputs/v13 --result-dir results --out-dir replay_readback --v12-readback-dir references/v12/readback
    python code/v13/numerical_readback.py --input-dir inputs/v09 --design-manifest inputs/v13/design_manifest.json --result-dir results --readback-dir replay_readback --v12-readback-dir references/v12/readback
    python code/v13/plot_expansion.py --readback-dir replay_readback

The delivered canonical design matches the contract's SHA256. Regenerating numerical diagnostics
can change derived diagnostic file bytes across execution hosts. The materializer delivers the exact
pre-fit bytes to a separate directory and refuses to overwrite a different existing design. The runner
independently verifies source pins, indexed observations, support membership and training-only scaling.
Replay scoring uses the already delivered canonical inputs/v13 directory. Regenerated local diagnostic
bytes are not substituted for that frozen design. Historical workflows, ownership and delivery records
are retained without archive containers or duplicate posterior directories.

The initial sixteen workers stopped at the input hash gate before fitting because their upstream
SQLite file was physically different from the already pinned database. INPUT_DELIVERY_DIAGNOSIS.json
establishes equality of all29 logical tables and locates every differing byte outside active data.
The delivery repair distributes all eleven original pinned byte streams exactly, without normalizing
SQLite, relaxing hashes or changing models. The failed preflight records and sixteen successful input
delivery receipts are retained. The small encoded input payload is an intentional replay dependency.

The preparation receipt's absolute source path is provenance metadata only and can differ after
extraction. The numerical replay uses the delivered original prepared bytes in inputs/v13, compares
all 144 delivered posterior files and reconstructs all 1456 published full/CV prediction rows. The
matched comparison independently checks 1528 version/model/target rows on the exact old 91/55/45
supported mode targets. Added 18-row targets and the newly supported old BDFFP genus 10-row target
remain separate. Prior v12 posterior arrays are not required or included: the fixed prior score inputs
and their existing independent verification receipt supply the reference chain.
An incomplete checkpoint cannot complete this replay until its missing gates are resolved.

## Refit the frozen specification

    python code/v13/run_expansion_models.py --input-dir inputs/v09 --design-manifest inputs/v13/design_manifest.json --result-dir refit --stage all
    python code/v13/summarize_expansion.py --design-dir inputs/v13 --result-dir refit --out-dir refit_readback --v12-readback-dir references/v12/readback
    python code/v13/numerical_readback.py --input-dir inputs/v09 --design-manifest inputs/v13/design_manifest.json --result-dir refit --readback-dir refit_readback --v12-readback-dir references/v12/readback

This runs four full fits before 140 CV fits. Each model uses fresh warmup, the fixed seed and one
prespecified diagnostic repair at most. A reproduced posterior is not selected as a replacement
based on its predictive result. code/v13/ci_prerequisites/ contains authentic full-fit metadata/prior
gates used by the historical isolated CI jobs; these records were prerequisites, not initialization
posteriors. Complete posterior bytes occur once, under results/fits/.

All comparisons remain retrospective predictions of recorded two-stratum capture allocation.
They do not establish causal mediation, local resource mechanisms or detection-corrected 3D use.
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("input-dir", "design-dir", "result-dir", "readback-dir", "v12-readback-dir", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--final-readback-commit", required=True, help="Full commit SHA for the completed readback")
    parser.add_argument("--allow-incomplete", action="store_true",
                        help="Archive a visibly labelled incomplete checkpoint; integrity mismatches still fail")
    args = parser.parse_args()
    require(args.output.is_absolute() and args.output.suffix.lower() == ".zip", "--output must be an absolute .zip path")
    inp, prepared, result, readback, output = [getattr(args, name).resolve()
                                             for name in ("input_dir", "design_dir", "result_dir", "readback_dir", "output")]
    v12_readback = args.v12_readback_dir.resolve()
    for path in (inp, prepared, result, readback, v12_readback):
        require(path.is_dir(), "Missing source directory: " + str(path))
        require(path not in output.parents, "Keep the output archive outside its input trees")
    if args.final_readback_commit:
        require(re.fullmatch(r"[0-9a-f]{40}", args.final_readback_commit), "Final readback commit must be a full SHA")
    sidecars = {"manifest": output.with_name(output.stem + "_release_manifest.json"),
                "receipt": output.with_name(output.stem + "_package_receipt.json"),
                "checksum": output.with_suffix(output.suffix + ".sha256")}
    require(not output.exists() and not any(p.exists() for p in sidecars.values()), "Refusing to overwrite a previous release")
    contract = load(HERE / "CONTRACT.json")
    design = load(prepared / "design_manifest.json")
    pins = {"source_code_sha256": sha(HERE / "run_expansion_models.py"), "contract_sha256": sha(HERE / "CONTRACT.json"),
            "design_manifest_sha256": sha(prepared / "design_manifest.json")}
    require(pins["source_code_sha256"] == contract["source_code_sha256"]
            and pins["design_manifest_sha256"] == contract["design_manifest_sha256"], "Frozen producer/design changed")
    require(sha(HERE / "prepare_expansion.py") == contract["prepare_code_sha256"], "Frozen input builder changed")
    require(sha(V10 / "run_models.py") == contract["v10_source_code_sha256"]
            and sha(V10 / "CONTRACT.json") == contract["v10_contract_sha256"]
            and sha(V10 / "requirements.txt") == contract["requirements_sha256"]
            and sha(V10 / "summarize.py") == SCORER_SHA, "Frozen imported numerical dependency changed")
    check_hash_map(inp, design["input_pins"])
    check_hash_map(prepared, design["output_pins"])
    old_reference = verify_v12_reference(v12_readback, design)
    require(sha(HERE / "DESIGN_ja.md") == design["design_document_sha256"], "Pre-fit design document changed")
    preparation = load(prepared / "preparation_receipt.json")
    require(preparation["status"] == "PASSED_PRE_FIT_INPUT_PREPARATION"
            and preparation["model_fitted"] is False and preparation["all_source_pins_unchanged"] is True,
            "Input preparation did not pass")
    check_hash_map(prepared, preparation["output_sha256"])
    freeze = load(HERE / "PRE_FIT_RECEIPT.json")
    require(freeze["status"] == "PASS_BEFORE_FIRST_POSTERIOR_FIT"
            and freeze["runner_sha256"] == pins["source_code_sha256"]
            and freeze["contract_sha256"] == pins["contract_sha256"]
            and freeze["design_manifest_sha256"] == pins["design_manifest_sha256"]
            and freeze["posterior_fits_run"] == 0 and freeze["prior_amended"] is False
            and freeze["no_model_scores_opened"] is True,
            "Pre-fit freeze provenance differs")
    require(freeze["independent_prefit_receipt_sha256"] == sha(HERE / "PREFIT_READBACK.json")
            and freeze["independent_prefit_code_sha256"] == sha(HERE / "prefit_readback.py")
            and freeze["materializer_sha256"] == sha(HERE / "materialize_frozen_design.py")
            and freeze["canonical_delivery_payload_sha256"] == sha(HERE / "design_manifest.json.gz.b64"),
            "Pre-fit source/fold audit or canonical delivery bytes changed")
    prior_path = HERE / "prefit/prior_predictive.json"
    runtime_path = HERE / "prefit/runtime.json"
    require(sha(prior_path) == freeze["prior_predictive_receipt_sha256"]
            and sha(runtime_path) == freeze["runtime_receipt_sha256"],
            "Frozen prior or runtime record changed")
    prior = load(prior_path)
    require(prior["status"] == "PASSED_NUMERICAL_AND_BROAD_PRIOR_SUPPORT"
            and prior["implementation_checks"]["passed"] is True
            and all(prior[name] == digest for name, digest in pins.items()), "Prior/implementation gate did not pass")
    gates = []
    def gate(name, passed, detail):
        gates.append({"name": name, "passed": bool(passed), "detail": detail})
    expected = expected_fits(design)
    source_evidence_files, source_audit_verification = verify_source_and_delivery(
        inp, prepared, result, design, contract, pins, gate)
    records, counts, retained_failures, attempt_sources, attempt_provenance = fit_inventory(
        result, expected, pins, design, contract, gate)
    merge_path = result / "merge_receipt.json"
    gate("merged_execution_receipt", merge_path.is_file(), "Fixed local and CI ownership must be retained")
    if merge_path.is_file():
        merge = load(merge_path)
        gate("merged_execution_complete", merge.get("status") == "COMPLETE_ALL144_DIAGNOSTICS_PASSED"
             and merge.get("completed_fits") == merge.get("expected_fits") == 144
             and merge.get("local_full_fits") == 4 and merge.get("ci_cv_fits") == 140
             and merge.get("owner_count") == 20 and merge.get("failed_fit_keys") == [],
             merge.get("status"))
        require(merge["merger_sha256"] == sha(HERE / "merge_expansion_ci.py"), "Executed merger bytes differ")
        require(all(merge[name] == digest for name, digest in pins.items()), "Merged source pins differ")
        require(set(merge["owner_by_fit"]) == set(merge["source_posteriors"]) == set(expected),
                "Merged ownership census differs")
        for key, record in records.items():
            source = merge["source_posteriors"][key]
            require(source["owner"] == merge["owner_by_fit"][key]
                    and source["metadata_sha256"] == record["metadata_sha256"], key + ": merged owner metadata differs")
            if "posterior_npz_sha256" in record:
                require(source["posterior_sha256"] == record["posterior_npz_sha256"],
                        key + ": merged owner posterior differs")
    full_gate_path = HERE / "ci_prerequisites/FULL_GATE_RECEIPT.json"
    gate("full_before_CV_gate_present", full_gate_path.is_file(), "Historical prerequisite before any CV fit")
    if full_gate_path.is_file():
        full_gate = load(full_gate_path)
        gate("all_four_full_models_passed_before_CV",
             full_gate["status"] == "ALL4_FULL_FITS_PASSED_BEFORE_CV"
             and full_gate["no_model_scores_opened"] is True, full_gate["status"])
        require(all(full_gate[name] == digest for name, digest in pins.items())
                and re.fullmatch(r"[0-9a-f]{40}", full_gate["freeze_commit"])
                and set(full_gate["records"]) == set(MODELS), "Full prerequisite gate provenance differs")
        for model, evidence in full_gate["records"].items():
            key = f"full_{model}_all109"
            require(evidence["fit_key"] == key and evidence["diagnostics_passed"] is True,
                    "Full prerequisite record identity/diagnostic gate differs")
            if key in records and "posterior_npz_sha256" in records[key]:
                require(evidence["metadata_sha256"] == records[key]["metadata_sha256"]
                        and evidence["posterior_sha256"] == records[key]["posterior_npz_sha256"]
                        and evidence["attempts"] == records[key]["attempt_count"],
                        "Full prerequisite record does not match canonical full fit")
    for model in MODELS:
        key = f"full_{model}_all109"
        path = HERE / "ci_prerequisites" / (key + ".json")
        gate("full_prerequisite:" + model, path.is_file(), "Authentic pre-CV full-fit metadata required")
        if path.is_file() and key in records:
            require(sha(path) == records[key]["metadata_sha256"], "Full prerequisite differs from canonical metadata")
    verified = verify_readback(readback, records, expected, pins, design, old_reference, gate)
    report = next((p for p in (readback / "RESULTS_JA.md", HERE / "RESULTS_JA.md") if p.is_file()), None)
    state = next((p for p in (readback / "STATE_ja.md", HERE / "STATE_ja.md") if p.is_file()), None)
    gate("japanese_result_report", report is not None, "Final self-contained interpretation required")
    gate("current_state_document", state is not None, "Current completed/pending state required")
    scoring_fix = load(HERE / "CODE_FIX_RECEIPT.json")
    scoring_stop = result / "execution/scoring_schema_stop"
    stopped_files = scoring_fix["archived_initial_failure_files"]
    require(len(stopped_files) == 7 and scoring_fix["initial_failure"]["released_prediction_rows"] == 0,
            "Initial scorer-stop evidence roster changed")
    require(sha(HERE / "summarize_expansion.py") == scoring_fix["new_scorer_sha256"],
            "Corrected scorer differs from metadata-fix receipt")
    for name, digest in stopped_files.items():
        require(Path(name).name == name and sha(scoring_stop / name) == digest,
                "Scoring-stop evidence changed: " + name)
    gate("all_seven_initial_scoring_stop_files", True, "Retain the initial scorer source and six diagnostic outputs")
    complete = all(g["passed"] for g in gates)
    failed_gates = [g for g in gates if not g["passed"]]
    require(complete or args.allow_incomplete, "Release is incomplete: " + json.dumps(failed_gates, ensure_ascii=False))
    status = "COMPLETE_VERIFIED_RETROSPECTIVE_ANALYSIS" if complete else "INCOMPLETE_CHECKPOINT"
    files, omitted = {}, []
    def add(path, name):
        path = Path(path)
        require(path.is_file() and not path.is_symlink(), "Only regular files can be packaged: " + str(path))
        name = safe_member(name)
        require(name not in files, "Duplicate archive member: " + name)
        files[name] = path
    def walk(root, prefix, accept):
        for path in sorted(root.rglob("*")):
            if path.is_symlink():
                raise ValueError("Symbolic link in source tree: " + str(path))
            if not path.is_file():
                continue
            rel = path.relative_to(root)
            if ignored(rel) or not accept(rel):
                omitted.append(prefix + rel.as_posix())
                continue
            add(path, prefix + rel.as_posix())
    walk(inp, "inputs/v09/", lambda rel: True)
    walk(prepared, "inputs/v13/", lambda rel: True)
    for name in sorted(design["v12_reference"]["readback_pins"]):
        add(v12_readback / name, "references/v12/readback/" + name)
    add(v12_readback / "numerical_readback.json", "references/v12/readback/numerical_readback.json")
    add(prepared / "phylogeny_JDF24_verified.npz", "references/v12/phylogeny_JDF24_verified.npz")
    for name, path in sorted(source_evidence_files.items()):
        add(path, "provenance/source_audit/" + name)
    def result_accept(rel):
        if rel.as_posix() == "execution/scoring_schema_stop/summarize_expansion_before_metadata_annotation_fix.py":
            return True
        if rel.parts[0] == "fits":
            return len(rel.parts) == 2 and rel.suffix in {".json", ".npz"}
        if rel.parts[0] == "attempts":
            return False  # Canonical attempts are added once, after owner validation.
        return (rel.suffix.lower() in TEXT_SUFFIXES and "fits" not in rel.parts and "attempts" not in rel.parts
                and rel.name not in {"SHA256SUMS.txt", "release_manifest.json"})
    walk(result, "results/", result_accept)
    for name in stopped_files:
        require("results/execution/scoring_schema_stop/" + name in files,
                "Scoring-stop evidence missing from archive: " + name)
    for name, source in sorted(attempt_sources.items()):
        add(source, "results/attempts/" + name)
    walk(readback, "readback/", lambda rel: rel.suffix.lower() in TEXT_SUFFIXES | {".png", ".pdf", ".svg"})
    def code_accept(rel):
        if rel.parts[0] in {"readback", "fits", "attempts", "inputs", "results"}:
            return False
        if rel.name in {"STATE_ja.md", "RESULTS_JA.md"}:
            return False
        return rel.suffix.lower() in TEXT_SUFFIXES | {".py", ".b64"}
    walk(HERE, "code/v13/", code_accept)
    for name in ("run_models.py", "CONTRACT.json", "summarize.py", "requirements.txt"):
        add(V10 / name, "code/v10/" + name)
    add(V12 / "design_manifest.json.gz.b64", "code/v12/design_manifest.json.gz.b64")
    repository = HERE.parents[3]
    workflows = sorted((repository / ".github/workflows").glob("bat-vertical-expansion-v13*.yml"))
    for workflow in workflows:
        add(workflow, "code/workflows/" + workflow.name)
    require(bool(workflows), "Missing historical v13 execution workflow")
    require(len([name for name in files if name.startswith("results/fits/") and name.endswith(".json")]) == counts["metadata_present"],
            "Canonical metadata census changed during collection")
    require(len([name for name in files if name.startswith("results/fits/") and name.endswith(".npz")]) == counts["posteriors_present"],
            "Canonical posterior census changed during collection")
    require(not any(name.endswith(".npz") and "/fits/" in name and not name.startswith("results/fits/") for name in files),
            "Duplicate posterior directories entered the archive")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="batv13_release_", dir=output.parent) as temporary:
        stage = Path(temporary)
        generated = stage / "generated"
        generated.mkdir()
        reproduce = generated / "REPRODUCE.md"
        reproduce.write_text(reproduce_text(complete), encoding="utf-8")
        add(reproduce, "REPRODUCE.md")
        old_design = generated / "v12_design_manifest.json"
        old_design.write_bytes(old_reference["canonical_design_bytes"])
        add(old_design, "references/v12/design_manifest.json")
        status_file = generated / "PACKAGE_STATUS.json"
        dump(status_file, {"status": status, "analysis_complete": complete, "completion_gates": gates,
                           "fit_counts": counts, "failed_gates": failed_gates,
                           "independent_ecological_holdouts_added": 0})
        add(status_file, "PACKAGE_STATUS.json")
        if complete:
            add(report, "RESULTS_JA.md")
            add(state, "STATE_ja.md")
        else:
            checkpoint_report = generated / "RESULTS_JA.md"
            checkpoint_report.write_text("# BatVerticalDB v13：未完了チェックポイント\n\n"
                "**この出力は完了済みの検証結果ではありません。** 未完了・診断未通過・未照合の状態を保持した作業記録です。\n\n"
                "未通過条件は PACKAGE_STATUS.json と release_manifest.json に記録しています。\n", encoding="utf-8")
            add(checkpoint_report, "RESULTS_JA.md")
            if report is not None and report.parent != readback:
                add(report, "provenance/source_RESULTS_JA.md")
            if state is not None:
                add(state, "STATE_ja.md")
        payload = stage / "payload"
        payload.mkdir()
        payload_records = {}
        source_inventory = {}
        for name, source in sorted(files.items()):
            target = payload / name
            target.parent.mkdir(parents=True, exist_ok=True)
            source_digest = sha(source)
            shutil.copyfile(source, target)
            require(sha(target) == source_digest == sha(source), "Source changed during staging: " + name)
            payload_records[name] = {"sha256": source_digest, "bytes": target.stat().st_size}
            if not source.is_relative_to(stage):
                source_inventory[name] = {"source_path": str(source.resolve()), "sha256": source_digest,
                                          "bytes": target.stat().st_size}
        manifest = {
            "release": "BatVerticalDB v13 four-forest expansion of diet and trait validation", "status": status,
            "analysis_complete": complete, "date_jst": contract["date_jst"],
            "repository": "zuizui0223/batter", "source_head_before_v13": contract["source_head_before_v13"],
            "final_readback_commit": args.final_readback_commit,
            "producer_pins": pins, "packager_sha256": sha(Path(__file__)),
            "input_pins": design["input_pins"], "cohort_roster_sha256": design["cohort_roster_sha256"],
            "fit_counts": counts, "fit_file_readback": records, "retained_failures_and_repairs": retained_failures,
            "retained_attempt_provenance": attempt_provenance,
            "completion_gates": gates, "failed_gates": failed_gates, "readback_verification": verified,
            "source_audit_verification": source_audit_verification,
            "v12_reference": {k: v for k, v in old_reference.items() if k != "canonical_design_bytes"},
            "new_independent_ecological_holdouts": 0, "fitting_performed_by_packager": False,
            "payload": payload_records, "archive_member_count": len(payload_records) + 2,
            "payload_uncompressed_bytes": sum(x["bytes"] for x in payload_records.values()),
            "checksum_policy": "SHA256SUMS.txt covers all other members, including this manifest; external receipt verifies every member and final ZIP",
            "determinism": "Sorted canonical members, fixed timestamps/modes, fixed compression; same input bytes and explicit options produce the same ZIP",
            "layout": {"scientific_report": "RESULTS_JA.md", "current_state": "STATE_ja.md",
                       "original_inputs": "inputs/v09/", "prepared_inputs": "inputs/v13/",
                       "old_score_reference": "references/v12/readback/", "old_frozen_design": "references/v12/design_manifest.json",
                       "source_evidence_dependencies": "provenance/source_audit/",
                       "canonical_fits": "results/fits/", "all_attempts": "results/attempts/",
                       "final_readback": "readback/", "code": "code/v13/", "imported_dependencies": "code/v10/"},
            "duplicate_full_metadata_note": "Authentic ci_prerequisites metadata are retained; canonical 144 posterior files occur once",
            "omitted_temporary_duplicate_or_container_paths": sorted(omitted),
            "limitations": design["limits"],
        }
        manifest_path = payload / "release_manifest.json"
        dump(manifest_path, manifest)
        all_hashes = {name: record["sha256"] for name, record in payload_records.items()}
        all_hashes["release_manifest.json"] = sha(manifest_path)
        sums_path = payload / "SHA256SUMS.txt"
        sums_path.write_text("".join(digest + "  " + name + "\n" for name, digest in sorted(all_hashes.items())), encoding="utf-8")
        all_hashes["SHA256SUMS.txt"] = sha(sums_path)
        zip_path = stage / output.name
        day = dt.date.fromisoformat(contract["date_jst"])
        fixed_time = (day.year, day.month, day.day, 0, 0, 0)
        with zipfile.ZipFile(zip_path, "w", allowZip64=True, compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
            for name in sorted(all_hashes):
                path = payload / name
                info = zipfile.ZipInfo(name, date_time=fixed_time)
                info.create_system = 3
                info.external_attr = 0o600 << 16
                info.compress_type = zipfile.ZIP_STORED if path.suffix.lower() in {".npz", ".png", ".pdf"} else zipfile.ZIP_DEFLATED
                with path.open("rb") as source, archive.open(info, "w", force_zip64=True) as target:
                    shutil.copyfileobj(source, target, length=1024 * 1024)
        verified_members = {}
        with zipfile.ZipFile(zip_path) as archive:
            require(len(archive.namelist()) == len(set(archive.namelist())) == len(all_hashes)
                    and set(archive.namelist()) == set(all_hashes), "ZIP member identity/census differs")
            require(archive.testzip() is None, "ZIP CRC readback failed")
            for info in archive.infolist():
                h = hashlib.sha256()
                with archive.open(info) as stream:
                    for block in iter(lambda: stream.read(1024 * 1024), b""):
                        h.update(block)
                require(h.hexdigest() == all_hashes[info.filename], "ZIP member hash differs: " + info.filename)
                verified_members[info.filename] = {"sha256": h.hexdigest(), "crc32": f"{info.CRC:08x}",
                                                    "uncompressed_bytes": info.file_size, "compressed_bytes": info.compress_size}
        zip_digest = sha(zip_path)
        receipt = {
            "status": "PASSED_ARCHIVE_BYTE_VERIFICATION", "scientific_status": status,
            "analysis_complete": complete, "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
            "zip_name": output.name, "zip_bytes": zip_path.stat().st_size, "zip_sha256": zip_digest,
            "archive_members": len(all_hashes), "fit_counts": counts,
            "zip_crc_readback": "passed", "all_member_sha256_readback": "passed",
            "release_manifest_sha256": all_hashes["release_manifest.json"],
            "sha256sums_sha256": all_hashes["SHA256SUMS.txt"],
            "packager_sha256": sha(Path(__file__)), "source_pins": pins,
            "original_source_files": source_inventory,
            "verified_members": verified_members,
            "note": "Byte verification passing is distinct from scientific completion; inspect scientific_status and completion gates",
        }
        shutil.copyfile(manifest_path, sidecars["manifest"])
        dump(sidecars["receipt"], receipt)
        sidecars["checksum"].write_text(zip_digest + "  " + output.name + "\n", encoding="utf-8")
        zip_path.replace(output)
    print(json.dumps({"status": receipt["scientific_status"], "output": str(output),
                      "zip_bytes": receipt["zip_bytes"], "zip_sha256": receipt["zip_sha256"],
                      "archive_members": receipt["archive_members"], "fit_counts": counts,
                      "source_directories": {"original_v09": str(inp), "prepared_v13": str(prepared),
                                             "results_v13": str(result), "readback_v13": str(readback),
                                             "reference_v12": str(v12_readback)},
                      "zip_crc_readback": "passed", "all_member_sha256_readback": "passed",
                      "sidecars": {name: str(path) for name, path in sidecars.items()}}, indent=2))


if __name__ == "__main__":
    main()
