#!/usr/bin/env python3
"""Build the three verified v11 release parts without fitting or rescoring.

Run only after final scoring, reporting, figures, CI retrieval and readback commit.
All source files are read-only. Named release outputs are published exclusively;
an existing output is never replaced. This script uses only the Python standard
library and streams posterior files both into and back out of the ZIP archives.
"""
from __future__ import annotations

import argparse
import base64
import collections
import datetime as dt
import gzip
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import posixpath
import re
import shutil
import stat
import sys
import tempfile
import zipfile
import zlib


DATE = "20261214"
ROOT = "BatVerticalDB_v11_sensitivity_" + DATE
MODELS = ("M1", "M2")
MODES = ("leave_landscape", "leave_landscape_and_panel_species",
         "leave_landscape_and_panel_genera")
PRIMARY_MODE = MODES[2]
CI_RUN = "49197645481"
CI_COMMIT = "d4d988899f0de3880c950a208bb603c64a0efc55"
SOURCE_SHA = "8433726bee1ed4d4df641480243e8a381751636626c76c0d0815bba5e4b58b71"
BASE_CONTRACT_SHA = "ff412d9916c6a6bedcef3d251e8ecebf97c375bbbcdb8764d548d6c5a3dd3567"
BASE_SCORER_SHA = "fdb0c3e5c364d03d3f9dd73a6a2ffcfd9ce4877a40760f463c90a43574d11c43"
DESIGN_SHA = "92eb16e8bbfba7bb6fb912123eff068dd79c0d71b43345a27453955e51178afa"
ADAPTER_SHA = "6654957b1dbebcfb43235d8d943c27159be45280ed2fbe6582eda69e77a15303"
V11_CONTRACT_SHA = "0a2836499e1abcc39d652cc35ee30a72b52ace9d6f0bc6673475d57d560c7fa2"
REQUIREMENTS_SHA = "23cbb4b0852cb28be4756995d308c73f3e6c23abfca6bcc954683baa9935644d"
ARCHIVES = {
    "main": ROOT + ".zip",
    "M1": "BatVerticalDB_v11_posteriors_M1_" + DATE + ".zip",
    "M2": "BatVerticalDB_v11_posteriors_M2_" + DATE + ".zip",
}
REPORT_NAME = "BatVerticalDB_v11_results_ja_" + DATE + ".md"
FIGURE_NAME = "BatVerticalDB_v11_sensitivity_strict_genus_" + DATE + ".png"
MANIFEST_NAME = "BatVerticalDB_v11_release_manifest_" + DATE + ".json"
RECEIPT_NAME = "BatVerticalDB_v11_package_receipt_" + DATE + ".json"
CHECKSUM_NAME = "BatVerticalDB_v11_archives_SHA256SUMS_" + DATE + ".txt"
OUTPUT_NAMES = (*ARCHIVES.values(), REPORT_NAME, FIGURE_NAME, MANIFEST_NAME,
                RECEIPT_NAME, CHECKSUM_NAME)
FIT_NAME = re.compile(r"cv_(M[12])_([0-9a-f]{16})")
POSTERIOR_PATH = re.compile(
    r"(v11_results|v10_reference)/fits/cv_(M[12])_[0-9a-f]{16}\.npz")
SCORE_FILES = (
    "sensitivity_summary.json", "sensitivity_model_comparison.csv",
    "sensitivity_per_landscape_scores.csv", "sensitivity_panel_scores.csv",
    "sensitivity_row_predictions.csv", "sensitivity_fold_status.csv",
    "sensitivity_seen_unseen_diagnostics.csv", "matched_v10_comparison.csv",
    "matched_v10_per_landscape_scores.csv", "matched_v10_row_predictions.csv",
)
V10_CONTEXT = ("summary.json", "model_comparison.csv", "row_predictions.csv")
V10_CODE = (
    "run_models.py", "summarize.py", "CONTRACT.json", "requirements.txt",
    "README.md", "PRIOR_RECEIPT.json", "collect_execution_receipt.py",
    "diagnostic_mcse.py", "strict_ci_readback.py", "plot_results.py",
)
CHUNK = 1024 * 1024
_HASH_CACHE = {}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def regular(path):
    path = Path(path)
    require(path.is_file() and not path.is_symlink(), "Missing or nonregular file: " + str(path))
    require(stat.S_ISREG(path.stat().st_mode), "Not a regular file: " + str(path))
    return path


def fingerprint(path):
    s = regular(path).stat()
    return (s.st_dev, s.st_ino, s.st_size, s.st_mtime_ns)


def sha(path):
    path = regular(path)
    before = fingerprint(path)
    key = (str(path.resolve()), before)
    if key not in _HASH_CACHE:
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(CHUNK), b""):
                digest.update(block)
        require(fingerprint(path) == before, "Source changed during hashing: " + str(path))
        _HASH_CACHE[key] = digest.hexdigest()
    return _HASH_CACHE[key]


def read(path):
    return json.loads(regular(path).read_text(encoding="utf-8"))


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                    encoding="utf-8")


def plain_name(name):
    require(isinstance(name, str) and name and Path(name).name == name
            and "\\" not in name and name not in {".", ".."}, "Unsafe filename: " + str(name))
    return name


def check_pins(directory, pins):
    for name, digest in pins.items():
        require(sha(directory / plain_name(name)) == digest, "Pinned file differs: " + str(directory / name))


def by_key(records, field, label):
    require(isinstance(records, list), label + ": expected a list")
    output = {r[field]: r for r in records}
    require(len(output) == len(records), label + ": duplicate identity")
    return output


def fit_key(model, tag):
    return "cv_" + model + "_" + tag


def canonical_tag(ids):
    return hashlib.sha256(("\n".join(sorted(ids)) + "\n").encode()).hexdigest()[:16]


def excluded(relative):
    """Exclude transient/stale files, not failed numerical outcomes."""
    p = PurePosixPath(str(relative))
    return (
        any(part.startswith(".") or part in {"__pycache__", ".pytest_cache"} for part in p.parts)
        or p.suffix in {".pyc", ".tmp", ".part", ".zip", ".lock"}
        or p.name.endswith((".importing", ".partial"))
        or p.name.startswith("prior_predictive_superseded_")
        or p.name in {"full_fit_review.md", "release_manifest.json", "SHA256SUMS.txt"}
        or "template" in p.name.lower()
    )


def verify_sources(a):
    c = read(a.v11_dir / "CONTRACT.json")
    d = read(a.design_dir / "design_manifest.json")
    pins = dict(v11_contract_sha256=sha(a.v11_dir / "CONTRACT.json"),
                adapter_sha256=sha(a.v11_dir / "run_sensitivity_ci.py"),
                design_manifest_sha256=sha(a.design_dir / "design_manifest.json"),
                v10_source_code_sha256=sha(a.v10_dir / "run_models.py"),
                v10_contract_sha256=sha(a.v10_dir / "CONTRACT.json"),
                requirements_sha256=sha(a.v11_dir / "requirements.txt"))
    expected = dict(v11_contract_sha256=V11_CONTRACT_SHA, adapter_sha256=ADAPTER_SHA,
                    design_manifest_sha256=DESIGN_SHA, v10_source_code_sha256=SOURCE_SHA,
                    v10_contract_sha256=BASE_CONTRACT_SHA, requirements_sha256=REQUIREMENTS_SHA)
    require(pins == expected, "Frozen v11/v10 source pins differ")
    require(sha(a.v10_dir / "summarize.py") == BASE_SCORER_SHA
            and sha(a.v10_dir / "requirements.txt") == REQUIREMENTS_SHA,
            "Frozen v10 scorer/runtime requirements differ")
    for field in ("adapter_sha256", "design_manifest_sha256", "v10_source_code_sha256",
                  "v10_contract_sha256", "requirements_sha256"):
        require(c[field] == pins[field], "Contract pin differs: " + field)
    require(d["base_source_code_sha256"] == SOURCE_SHA
            and d["base_contract_sha256"] == BASE_CONTRACT_SHA
            and d["base_scorer_sha256"] == BASE_SCORER_SHA, "Design base pins differ")
    require(d["models"] == c["models"] == list(MODELS)
            and d["shards_per_model"] == c["shards_per_model"] == 8, "Frozen model/shard design differs")
    require(c["v09_design_run"] == 49179304310 and c["v09_design_artifact"] == 16703611786,
            "Pinned v09 design artifact differs")
    require(len(d["cohorts"]) == 8
            and {x["name"] for x in d["cohorts"]} == set(c["planned_cohorts"]),
            "Expected all eight frozen sensitivity cohorts")
    require(d["counts"]["new_model_fits"] == 370 and d["counts"]["reused_model_fits"] == 12,
            "Frozen fit census differs")
    require(sha(a.v11_dir / "design_manifest.json") == DESIGN_SHA, "Code design copy differs")
    encoded = "".join((a.v11_dir / "design_manifest.json.gz.b64").read_text(encoding="ascii").split())
    raw = gzip.decompress(base64.b64decode(encoded, validate=True))
    require(hashlib.sha256(raw).hexdigest() == DESIGN_SHA
            and raw == (a.design_dir / "design_manifest.json").read_bytes(),
            "Compressed canonical design is not a lossless copy")
    check_pins(a.input_dir, d["input_pins"])
    checksum_pins = read(a.input_dir / "checksums.json")
    check_pins(a.input_dir, checksum_pins)
    input_files = {p.relative_to(a.input_dir).as_posix() for p in a.input_dir.rglob("*") if p.is_file()}
    require(input_files == set(checksum_pins) | {"checksums.json"}, "The v09 input inventory differs")
    check_pins(a.v10_result_dir, d["v10_reference_pins"])
    ledger = a.v11_dir / "FIELD_SOURCE_LEDGER_v1.0.2.csv"
    ledger_receipt = read(a.v11_dir / "source_ledger_receipt.json")
    require(sha(ledger) == c["source_ledger_sha256"] == d["source_ledger"]["sha256"]
            == ledger_receipt["sha256"], "Source ledger digest differs")
    content = ledger.read_bytes()
    blob = hashlib.sha1(b"blob " + str(len(content)).encode() + b"\0" + content).hexdigest()
    require(blob == ledger_receipt["git_blob_sha1"] == d["source_ledger"]["git_blob_sha1"],
            "Source ledger Git blob identity differs")
    prerequisite_pins = dict(c["prerequisite_metadata_sha256"],
                            **{"prior_predictive.json": c["prior_predictive_sha256"],
                               "runtime.json": c["runtime_sha256"]})
    require(set(prerequisite_pins) == {"full_M1_all99.json", "full_M2_all99.json",
                                      "prior_predictive.json", "runtime.json"},
            "Only the four authentic v10 prerequisites are expected")
    check_pins(a.v10_dir / "ci_prerequisites", prerequisite_pins)
    for model in MODELS:
        m = read(a.v10_dir / "ci_prerequisites" / ("full_" + model + "_all99.json"))
        require(m["kind"] == "full" and m["model"] == model and m["state"] == "completed"
                and m["source_code_sha256"] == SOURCE_SHA and m["contract_sha256"] == BASE_CONTRACT_SHA,
                "The ancillary full metadata are not genuine original prerequisites")
    jobs = by_key(d["jobs"], "tag", "Design jobs")
    require(len(jobs) == 191 and sum(j["owner"] == "NEW" for j in jobs.values()) == 185
            and sum(j["owner"] == "REUSE" for j in jobs.values()) == 6, "Frozen ownership census differs")
    for tag, job in jobs.items():
        require(tag == canonical_tag(job["train_pair_ids"]), "Noncanonical training tag: " + tag)
    folds = by_key(d["folds"], "fold_id", "Design folds")
    require(len(folds) == 249 and sum(f["support_eligible"] for f in folds.values()) == 218,
            "Frozen supported-fold census differs")
    for name in ("ownership_manifest.json", "fold_support.csv", "data_hash_pins.json", "preparation_log.json"):
        require(sha(a.design_dir / name) == sha(a.v11_dir / name), "Code/design readback differs: " + name)
    require(read(a.design_dir / "data_hash_pins.json")["design_manifest_sha256"] == DESIGN_SHA,
            "Design auxiliary pin differs")
    return dict(contract=c, design=d, pins=pins, jobs=jobs, folds=folds,
                prerequisite_pins=prerequisite_pins)


def verify_fit(directory, key, job, recorded, reuse=False):
    require(FIT_NAME.fullmatch(key), "Unexpected authoritative fit key: " + key)
    meta_path, npz_path = directory / (key + ".json"), directory / (key + ".npz")
    meta = read(meta_path)
    hashes = dict(metadata_sha256=sha(meta_path), posterior_npz_sha256=sha(npz_path))
    for field, value in hashes.items():
        require(recorded[field] == value, key + ": ownership hash differs: " + field)
    require(meta["fit_key"] == key and meta["kind"] == "cv" and meta["model"] == key.split("_")[1]
            and meta["state"] == "completed", key + ": fit identity/state differs")
    require(meta["source_code_sha256"] == SOURCE_SHA and meta["contract_sha256"] == BASE_CONTRACT_SHA,
            key + ": original numerical producer differs")
    require(meta["posterior_npz"] == npz_path.name
            and meta["posterior_npz_sha256"] == hashes["posterior_npz_sha256"],
            key + ": posterior binding differs")
    require(sorted(meta["train_pair_ids"]) == sorted(job["train_pair_ids"]),
            key + ": frozen training IDs differ")
    if reuse:
        require(set(job["test_pair_ids"]) <= set(meta["test_pair_ids"]), key + ": reused coverage is insufficient")
    else:
        for name in ("test_pair_ids", "fold_ids", "modes"):
            require(sorted(meta[name]) == sorted(job[name]), key + ": frozen " + name + " differ")
    require(type(meta["diagnostics"]["passed"]) is bool, key + ": missing numerical decision")
    require(1 <= len(meta["attempts"]) <= 2
            and meta["attempts"][-1]["diagnostics"] == meta["diagnostics"], key + ": attempt ledger differs")
    if "diagnostics_passed" in recorded:
        require(recorded["diagnostics_passed"] == meta["diagnostics"]["passed"],
                key + ": recorded numerical decision differs")
    if "attempts" in recorded:
        require(recorded["attempts"] == len(meta["attempts"]), key + ": recorded attempt count differs")
    return dict(fit_key=key, model=meta["model"], **hashes,
                diagnostics_passed=meta["diagnostics"]["passed"], attempts=len(meta["attempts"]))


def verify_fits(a, ctx):
    merge = read(a.result_dir / "merge_receipt.json")
    require(merge["integrity_complete"] is True and merge["all_assigned_completed"] is True
            and merge["receipt_count"] == 16 and merge["new_model_fits"] == 370
            and merge["reused_model_fits"] == 12 and merge["overwrites"] == 0,
            "Final merge is not integrity-complete for the frozen assignments")
    require(str(merge["github_run_id"]) == CI_RUN and merge["github_sha"] == CI_COMMIT,
            "Merge CI run/checkout differs")
    for name, digest in ctx["pins"].items():
        require(merge[name] == digest, "Merge pin differs: " + name)
    require(merge["merger_sha256"] == sha(a.v11_dir / "merge_sensitivity_ci.py"),
            "Current merger source differs from its final receipt")
    new_records = by_key(merge["completed_fits"], "fit_key", "Merged NEW records")
    reuse_records = by_key(merge["reused_fits"], "fit_key", "Merged REUSE records")
    new_jobs = {fit_key(m, tag): j for tag, j in ctx["jobs"].items() if j["owner"] == "NEW" for m in MODELS}
    reuse_jobs = {j["reuse_source_fit_keys"][m]: j for j in ctx["jobs"].values()
                  if j["owner"] == "REUSE" for m in MODELS}
    require(len(new_jobs) == 370 and len(reuse_jobs) == 12
            and set(new_records) == set(new_jobs) and set(reuse_records) == set(reuse_jobs),
            "Merge ownership roster differs from the frozen design")
    fit_dir = a.result_dir / "fits"
    require({p.name for p in fit_dir.iterdir()} ==
            {k + suffix for k in new_jobs for suffix in (".json", ".npz")},
            "v11 fits must contain exactly 370 NEW metadata/posterior pairs")
    new = {k: verify_fit(fit_dir, k, new_jobs[k], new_records[k]) for k in sorted(new_jobs)}
    execution = read(a.v10_result_dir / "execution_receipt.json")
    owners = read(a.v10_result_dir / "final_owner_readback_receipt.json")
    require(execution["complete"] is True and execution["counts"]["expected"] == 145
            and execution["counts"]["completed"] == 145
            and execution["counts"]["missing"] == execution["counts"]["invalid"] == 0,
            "Original v10 execution readback is incomplete")
    require(owners["complete"] is True and owners["total_fits"] == 145,
            "Original v10 ownership readback is incomplete")
    owner_rows = by_key(owners["owner_readback"], "fit_key", "Original v10 owners")
    base_jobs = by_key(read(a.v10_result_dir / "job_manifest.json")["jobs"], "tag", "Original CV jobs")
    require(len(base_jobs) == 28, "Exactly 28 original CV training sets are required")
    reference_jobs = {fit_key(m, tag): j for tag, j in base_jobs.items() for m in MODELS}
    require(len(reference_jobs) == 56 and not set(reference_jobs) & set(new_jobs),
            "Original reference census or separation from NEW differs")
    reference = {}
    for key, job in sorted(reference_jobs.items()):
        pins = execution["verified_fit_file_hashes"][key]
        for field in ("metadata_sha256", "posterior_npz_sha256"):
            require(pins[field] == owner_rows[key][field], key + ": original owner/execution disagree")
        reference[key] = verify_fit(a.v10_result_dir / "fits", key, job, pins)
    reused = {}
    for key, job in sorted(reuse_jobs.items()):
        model = key.split("_")[1]
        require(key in reference and key == job["reuse_source_files"][model]["fit_key"],
                key + ": REUSE is not among the original reference fits")
        record = verify_fit(a.v10_result_dir / "fits", key, job, reuse_records[key], reuse=True)
        for field in ("metadata_sha256", "posterior_npz_sha256"):
            require(record[field] == job["reuse_source_files"][model][field],
                    key + ": frozen REUSE source changed")
        reused[key] = record
    failed = sorted(k for k, r in (new | reused).items() if not r["diagnostics_passed"])
    require(failed == sorted(merge["diagnostic_failed_fit_keys"]), "Final numerical-failure roster differs")
    expected_status = "COMPLETE_WITH_NUMERICAL_GATE_FAILURE" if failed else "COMPLETE_ALL_DIAGNOSTICS_PASSED"
    require(merge["status"] == expected_status, "Merge status does not describe its numerical outcomes")
    return dict(merge=merge, new=new, reused=reused, reference=reference,
                new_records=new_records, execution=execution, owners=owners)


def verify_ci(a, ctx, fits):
    consolidated_path = a.ci_artifact_root / "artifact_retrieval_manifest.json"
    consolidated = read(consolidated_path)
    require(str(consolidated["run_id"]) == CI_RUN and consolidated["commit_sha"] == CI_COMMIT,
            "Consolidated retrieval run/checkout differs")
    require(consolidated["expected_artifact_count"] == consolidated["retrieved_artifact_count"] == 16,
            "All 16 retrieved artifacts must be recorded")
    retrieval_rows = by_key(consolidated["artifacts"], "artifact_name", "Consolidated artifacts")
    require(len(retrieval_rows) == 16, "Consolidated retrieval artifact count differs")
    merge_receipts = fits["merge"]["ci_receipts"]
    merge_map = {(r["model"], r["shard"]): r for r in merge_receipts}
    require(len(merge_map) == len(merge_receipts) == 16, "Merge receipt identity count differs")
    new_tags = sorted(j["tag"] for j in ctx["jobs"].values() if j["owner"] == "NEW")
    expected_identities = {(m, s) for m in MODELS for s in range(8)}
    receipt_paths = sorted(a.ci_artifact_root.rglob("ci_execution_receipt.json"))
    require(len(receipt_paths) == 16, "Exactly 16 original CI execution receipts are required")
    identities, selected, provenance, locations = set(), set(), [], []
    for path in receipt_paths:
        r = read(path)
        model, shard = r["model"], r["shard"]
        identity = (model, shard)
        require(identity in expected_identities and identity not in identities, "Unexpected/duplicate CI identity")
        identities.add(identity)
        artifact_name = "bat-vertical-v11-sensitivity-" + model + "-shard" + str(shard)
        artifact_dir = path.parent.parent
        require(path.parent.name == "payload" and artifact_dir.name == artifact_name,
                "Unexpected CI artifact directory layout")
        require(r["integrity_complete"] is True and r["all_assigned_completed"] is True,
                artifact_name + ": CI execution did not finish all assignments")
        require(str(r["github_run_id"]) == CI_RUN and r["github_sha"] == CI_COMMIT,
                artifact_name + ": wrong CI run/checkout")
        require(r["shards_per_model"] == 8, artifact_name + ": shard dimension differs")
        for name, digest in ctx["pins"].items():
            require(r[name] == digest, artifact_name + ": source pin differs: " + name)
        expected_tags = new_tags[shard::8]
        expected_keys = {fit_key(model, t) for t in expected_tags}
        completed = by_key(r["completed_fits"], "fit_key", artifact_name + " completed fits")
        require(r["selected_tags"] == expected_tags and r["all_new_tags"] == new_tags
                and set(r["selected_fit_keys"]) == expected_keys
                and len(r["selected_fit_keys"]) == len(expected_keys)
                and set(completed) == expected_keys, artifact_name + ": preassigned ownership differs")
        require(r["expected_fit_count"] == r["completed_fit_count"] == len(expected_keys),
                artifact_name + ": assignment completion counts differ")
        require(not r["missing_fit_keys"] and not r["invalid_fits"] and not r["execution_error"],
                artifact_name + ": execution contains missing/invalid outcomes")
        failed = sorted(k for k in expected_keys if not fits["new"][k]["diagnostics_passed"])
        status = "COMPLETE_WITH_NUMERICAL_GATE_FAILURE" if failed else "COMPLETE_ALL_DIAGNOSTICS_PASSED"
        require(r["status"] == status and sorted(r["diagnostic_failed_fit_keys"]) == failed,
                artifact_name + ": recorded numerical outcome differs")
        require(not selected & expected_keys, "A NEW fit has multiple CI owners")
        selected.update(expected_keys)
        digest = sha(path)
        require(digest == merge_map[identity]["sha256"]
                == sha(a.result_dir / "ci_receipts" / (model + "_shard" + str(shard) + ".json")),
                artifact_name + ": merge/original CI receipt differs")
        for key in expected_keys:
            original, merged = completed[key], fits["new_records"][key]
            require(merged["model"] == model and merged["shard"] == shard and merged["owner"] == "NEW"
                    and merged["ci_receipt_sha256"] == digest, key + ": merge owner differs")
            for field in ("metadata_sha256", "posterior_npz_sha256", "diagnostics_passed", "attempts"):
                require(original[field] == merged[field] == fits["new"][key][field],
                        key + ": final fit does not match its CI receipt")
        metadata_path = artifact_dir / "artifact_metadata.json"
        retrieval_path = artifact_dir / "retrieval_receipt.json"
        metadata, retrieval = read(metadata_path), read(retrieval_path)
        require(metadata["name"] == retrieval["artifact_name"] == artifact_name
                and metadata["id"] == retrieval["artifact_id"], artifact_name + ": artifact identity differs")
        require(str(metadata["workflow_run"]["id"]) == CI_RUN
                and metadata["workflow_run"]["head_sha"] == CI_COMMIT
                and str(retrieval["run_id"]) == CI_RUN and retrieval["commit_sha"] == CI_COMMIT,
                artifact_name + ": retrieval is not from the frozen CI checkout")
        require(retrieval["expected_digest_matched"] is True and retrieval["zip_crc"] == "passed",
                artifact_name + ": upstream ZIP verification is incomplete")
        require(metadata["digest"] == "sha256:" + retrieval["archive_sha256"]
                and metadata["size_in_bytes"] == retrieval["archive_bytes"],
                artifact_name + ": artifact digest/length differs from retrieval")
        row = retrieval_rows[artifact_name]
        checks = dict(artifact_id=metadata["id"], artifact_name=artifact_name,
                      archive_sha256=retrieval["archive_sha256"], archive_bytes=retrieval["archive_bytes"],
                      execution_receipt_sha256=digest, retrieval_receipt_sha256=sha(retrieval_path),
                      metadata_sha256=sha(metadata_path), ci_status=r["status"],
                      completed_fit_count=len(expected_keys), expected_fit_count=len(expected_keys))
        for name, value in checks.items():
            require(row[name] == value, artifact_name + ": consolidated retrieval differs: " + name)
        require(sorted(row["diagnostic_failed_fit_keys"]) == failed,
                artifact_name + ": consolidated numerical-failure roster differs")
        require((path.parent / "execution.log").is_file(), artifact_name + ": execution log is missing")
        provenance.append(dict(model=model, shard=shard, **checks,
                               diagnostic_failed_fit_keys=failed,
                               archived_directory="execution/ci/" + artifact_name))
        locations.append(dict(artifact_name=artifact_name, directory=artifact_dir, receipt_path=path))
    require(identities == expected_identities and selected == set(fits["new"]),
            "CI owner union does not cover all 370 NEW fits exactly once")
    upstream = read(a.ci_artifact_root / "upstream_run_final.json")
    require(str(upstream["run_id"]) == CI_RUN and upstream["commit_sha"] == CI_COMMIT,
            "Final upstream run snapshot differs")
    run = upstream["workflow_run"]
    require(str(run["id"]) == CI_RUN and run["head_sha"] == CI_COMMIT and run["status"] == "completed",
            "The upstream workflow run has not reached its final state")
    jobs = upstream["jobs"]
    if isinstance(jobs, dict):
        jobs = jobs["jobs"]
    require(len(jobs) == 16 and all(j["status"] == "completed" for j in jobs),
            "Final upstream snapshot does not contain all 16 completed worker jobs")
    artifacts = upstream["artifacts"]
    if isinstance(artifacts, dict):
        artifacts = artifacts["artifacts"]
    final_ids = {x["name"]: x["id"] for x in artifacts}
    require(len(final_ids) == len(artifacts) == 16
            and final_ids == {x["artifact_name"]: x["artifact_id"] for x in provenance},
            "Final upstream artifact census differs")
    return dict(artifacts=provenance, locations=locations,
                workflow_conclusion=run.get("conclusion"),
                consolidated_sha256=sha(consolidated_path),
                upstream_final_sha256=sha(a.ci_artifact_root / "upstream_run_final.json"))


def verify_scoring(a, ctx, fits):
    summary = read(a.result_dir / "sensitivity_summary.json")
    receipt = read(a.result_dir / "sensitivity_scoring_receipt.json")
    require(summary.get("schema_version") == "BatVerticalDB_v11_sensitivity_summary_v1",
            "Final sensitivity summary is missing or blocked by input integrity")
    require(summary["design_manifest_sha256"] == receipt["design_manifest_sha256"] == DESIGN_SHA,
            "Scorer/design pins differ")
    require(summary["scorer_sha256"] == receipt["scorer_sha256"]
            == sha(a.v11_dir / "summarize_sensitivity.py")
            and summary["numerical_scorer_sha256"] == BASE_SCORER_SHA, "Scorer source binding differs")
    require(receipt["source_files_unchanged"] is True and receipt["model_fitted"] is False
            and summary["fit_performed_by_scorer"] is False, "Scoring is not a readback-only operation")
    require(summary["merge_integrity"]["complete"] is True
            and summary["merge_integrity"]["receipt_sha256"] == sha(a.result_dir / "merge_receipt.json")
            and not summary["merge_integrity"]["errors"], "Scoring is not bound to the final complete merge")
    require(set(receipt["output_sha256"]) == set(SCORE_FILES), "Scorer output inventory differs")
    check_pins(a.result_dir, receipt["output_sha256"])
    require(summary["models"] == list(MODELS) and summary["cohort_count"] == 8 and summary["mode_count"] == 24,
            "Final scoring does not describe all requested conditions")
    records = summary["fit_records"]
    batch = {(r["owner"], r["fit_key"]): r for r in records if r["owner"] in {"NEW", "REUSE"}}
    expected_batch = {("NEW", k) for k in fits["new"]} | {("REUSE", k) for k in fits["reused"]}
    require(set(batch) == expected_batch
            and len(batch) == sum(r["owner"] in {"NEW", "REUSE"} for r in records),
            "Scorer batch ownership census differs")
    for (owner, key), r in batch.items():
        saved = fits["new" if owner == "NEW" else "reused"][key]
        expected_state = "valid" if saved["diagnostics_passed"] else "diagnostics_not_passed"
        require(r["score_state"] == expected_state, key + ": scoring has a missing/invalid/incorrect numerical state")
        require(r["metadata_sha256"] == saved["metadata_sha256"]
                and r["posterior_npz_sha256"] == saved["posterior_npz_sha256"],
                key + ": scoring readback hashes differ")
    refs = [r for r in records if r["owner"] == "V10_REFERENCE"]
    require(len({r["fit_key"] for r in refs}) == len(refs), "Scorer has duplicated v10 reference records")
    for r in refs:
        require(r["fit_key"] in fits["reference"], "Scorer used an unexpected v10 reference")
        saved = fits["reference"][r["fit_key"]]
        require(r["score_state"] == "valid" and saved["diagnostics_passed"]
                and r["metadata_sha256"] == saved["metadata_sha256"]
                and r["posterior_npz_sha256"] == saved["posterior_npz_sha256"],
                r["fit_key"] + ": v10 matched-reference readback is not valid")
    require(all(r["owner"] in {"NEW", "REUSE", "V10_REFERENCE"} for r in records),
            "Scorer contains an unrecognized fit owner")
    claim = {}
    for job in ctx["jobs"].values():
        for model in MODELS:
            key = fit_key(model, job["tag"]) if job["owner"] == "NEW" else job["reuse_source_fit_keys"][model]
            saved = fits["new" if job["owner"] == "NEW" else "reused"][key]
            for fid in job["fold_ids"]:
                require((model, fid) not in claim, "Duplicated design fold ownership")
                claim[model, fid] = saved["diagnostics_passed"]
    scopes = {(s["cohort"], s["mode"]): s for s in summary["comparisons"]}
    require(len(scopes) == len(summary["comparisons"]) == 24
            and set(scopes) == {(c["name"], mode) for c in ctx["design"]["cohorts"] for mode in MODES},
            "Sensitivity summary omits or duplicates a requested condition")
    for (cohort, mode), scope in scopes.items():
        planned = {fid: f for fid, f in ctx["folds"].items() if f["cohort"] == cohort and f["mode"] == mode}
        expected = {fid for fid, f in planned.items() if f["support_eligible"]}
        unsupported = set(planned) - expected
        require(set(scope["expected_supported_fold_ids"]) == expected
                and set(scope["unsupported_fold_ids"]) == unsupported, "Scored support roster differs")
        failed = {(model, fid) for fid in expected for model in MODELS if not claim[model, fid]}
        reported = {(r["model"], r["fold_id"]) for r in scope["missing_failed_or_invalid_assignments"]}
        require(reported == failed and len(reported) == len(scope["missing_failed_or_invalid_assignments"]),
                "Incomplete comparison is not explained exactly by recorded numerical failures")
        complete = bool(expected) and not failed
        require(scope["complete"] is complete and scope["merge_integrity_complete"] is True,
                "Comparison release status disagrees with its complete fixed fit roster")
        expected_status = ("COMPLETE_SUPPORTED_COMPARISON" if complete else
                           "UNSUPPORTED_NO_FOLDS" if not expected else "INCOMPLETE_STATUS_ONLY")
        require(scope["status"] == expected_status, "Comparison status label differs")
        matched = scope["matched_v10_comparison"]
        common = {fid for fid in expected if planned[fid]["core_fold_support_eligible"]}
        require(set(matched["planned_counterpart_fold_ids"]) == common
                and not matched["blocked"], "Matched v10 coverage has unresolved missing/invalid inputs")
        require(matched["complete"] is (complete and bool(common)),
                "Matched comparison status disagrees with the complete available fixed coverage")
        if not common:
            require(matched["status"] == "UNSUPPORTED_NO_COMMON_FOLDS", "Zero-common coverage must be explicit")
    primary_complete = all(s["complete"] or not s["expected_supported_fold_ids"] for s in scopes.values())
    matched_complete = all(s["matched_v10_comparison"]["complete"]
                           or not s["matched_v10_comparison"]["planned_counterpart_fold_ids"] for s in scopes.values())
    flags = dict(primary_complete=primary_complete, matched_complete=matched_complete,
                 all_requested_complete=primary_complete and matched_complete)
    for name, value in flags.items():
        require(summary[name] is value and receipt[name] is value, "Scoring completion flag differs: " + name)
    require(summary["complete_comparisons"] == sum(s["complete"] for s in scopes.values()),
            "Complete-comparison count differs")
    return dict(summary=summary, receipt=receipt, scopes=scopes, flags=flags)


def verify_presentation(a, ctx, scored):
    report_path = a.result_dir / "RESULTS_JA.md"
    rr = read(a.result_dir / "report_receipt.json")
    require(rr["status"] == "REPORT_WRITTEN_FROM_VERIFIED_OUTPUTS" and rr["statistics_verified"] is True,
            "Japanese report is not based on verified scoring outputs")
    require(rr["report_file"] == report_path.name and rr["report_sha256"] == sha(report_path)
            and rr["report_writer_sha256"] == sha(a.v11_dir / "write_report.py")
            and rr["design_manifest_sha256"] == DESIGN_SHA, "Japanese report/source digest differs")
    require(not rr["input_errors"] and not rr["v10_context_errors"] and not rr["figure_errors"],
            "Japanese report has unresolved readback errors")
    require(rr["real_model_fitted_or_scored_by_report_writer"] is False
            and rr["execution_readback"]["verified"] is True
            and rr["execution_readback"]["receipt_sha256"] == sha(a.result_dir / "merge_receipt.json"),
            "Report execution readback is incomplete or changed")
    require(set(rr["scoring_input_sha256"]) == set(SCORE_FILES) | {"sensitivity_scoring_receipt.json"},
            "Report scoring-input inventory differs")
    check_pins(a.result_dir, rr["scoring_input_sha256"])
    require(set(rr["v10_context_input_sha256"]) == set(V10_CONTEXT), "Report v10 context inventory differs")
    check_pins(a.v10_result_dir, rr["v10_context_input_sha256"])
    for name, value in scored["flags"].items():
        require(rr[name] is value, "Report completion flag differs: " + name)
    figure_dir = a.result_dir / "figures"
    figure_receipt_path = figure_dir / "sensitivity_figure_receipt.json"
    fr = read(figure_receipt_path)
    require(fr["schema_version"] == "BatVerticalDB_v11_figure_receipt_v1"
            and fr["code_sha256"] == sha(a.v11_dir / "plot_sensitivity.py")
            and fr["sensitivity_summary_sha256"] == sha(a.result_dir / "sensitivity_summary.json"),
            "Figures are stale or bound to another source/summary")
    require(fr["model_fitted"] is False and fr["scores_recomputed"] is False
            and fr["weights_recomputed"] is False, "Figures recomputed scientific scores")
    expected_files = {"bat_vertical_v11_sensitivity_" + mode + "." + suffix for mode in MODES for suffix in ("png", "pdf")}
    require(set(fr["output_sha256"]) == set(rr["plotted_files"]) == expected_files
            and rr["plotted_files"] == fr["output_sha256"]
            and rr["figure_receipt_sha256"] == sha(figure_receipt_path), "Report/figure inventory or binding differs")
    check_pins(figure_dir, fr["output_sha256"])
    figure_records = by_key(fr["figures"], "mode", "Figure modes")
    require(set(figure_records) == set(MODES), "All three mode figures are required")
    cohort_names = {c["name"] for c in ctx["design"]["cohorts"]}
    for mode, figure in figure_records.items():
        rows = {r["cohort"]: r for r in figure["displayed_rows"] if not r["reference"]}
        require(set(rows) == cohort_names and len(rows) == 8 and figure["sensitivity_conditions"] == 8,
                mode + ": incomplete conditions disappeared from the figure")
        missing = []
        for cohort, row in rows.items():
            scope = scored["scopes"][cohort, mode]
            require(row["complete"] is scope["complete"], mode + ": plotted completion state differs")
            if row["complete"]:
                require(row["forests"] == scope["landscapes"] and row["pairs"] == scope["test_rows"],
                        mode + ": plotted coverage differs")
            else:
                require("logscore_gain" not in row and "absolute_error_reduction" not in row,
                        mode + ": an incomplete condition contains a plotted estimate")
                missing.append(cohort)
        require(set(figure["missing_or_incomplete_cohorts"]) == set(missing)
                and figure["complete_sensitivity_conditions"] == 8 - len(missing),
                mode + ": figure completion census differs")
        require(figure["primary_display"] is (mode == PRIMARY_MODE), "Primary figure identity differs")
        for item in figure["files"]:
            name = plain_name(Path(item["path"]).name)
            require(name in expected_files and item["sha256"] == fr["output_sha256"][name]
                    and item["bytes"] == (figure_dir / name).stat().st_size, "Figure file ledger differs")
    registered_inputs = {
        "sensitivity_summary.json": a.result_dir / "sensitivity_summary.json",
        "sensitivity_scoring_receipt.json": a.result_dir / "sensitivity_scoring_receipt.json",
        "summary.json": a.v10_result_dir / "summary.json",
        "per_landscape_scores.csv": a.v10_result_dir / "per_landscape_scores.csv",
    }
    for item in fr["inputs"]:
        name = Path(item["path"]).name
        require(name in registered_inputs and item["exists"] is True
                and item["sha256"] == sha(registered_inputs[name]), "Figure input readback differs: " + name)
    return dict(report_path=report_path, primary_figure=figure_dir /
                ("bat_vertical_v11_sensitivity_" + PRIMARY_MODE + ".png"),
                report_receipt=rr, figure_receipt=fr)


class Inventory:
    def __init__(self):
        self.files = {}
        self.excluded = []

    def add(self, source, relative):
        source = regular(source)
        relative = PurePosixPath(relative).as_posix()
        p = PurePosixPath(relative)
        require(not p.is_absolute() and all(part not in {".", "..", ""} for part in p.parts)
                and "\\" not in relative and "\n" not in relative, "Unsafe archive path: " + relative)
        require(relative not in self.files, "Duplicate archive member: " + relative)
        match = POSTERIOR_PATH.fullmatch(relative)
        part = match.group(2) if match else "main"
        if source.suffix == ".npz" and not match:
            require(relative in {"inputs/phylogeny_JDF29_verified.npz",
                                 "inputs/capture_gedi_core_design.npz"},
                    "An unplanned posterior or design NPZ entered the main archive: " + relative)
        self.files[relative] = dict(path=source, part=part, sha256=sha(source),
                                    bytes=source.stat().st_size, fingerprint=fingerprint(source))

    def tree(self, directory, prefix):
        for path in sorted(directory.rglob("*")):
            if path.is_dir():
                require(not path.is_symlink(), "Symlinked directory is not accepted: " + str(path))
                continue
            relative = path.relative_to(directory).as_posix()
            if excluded(relative):
                self.excluded.append(prefix + "/" + relative)
            else:
                self.add(path, prefix + "/" + relative)

    def public_files(self):
        return {name: dict(sha256=e["sha256"], bytes=e["bytes"], part=e["part"],
                           zip_name=ARCHIVES[e["part"]], archive_member=ROOT + "/" + name)
                for name, e in sorted(self.files.items())}


def verify_inventory(inventory, fits):
    entries = inventory.files
    census = {}
    for prefix, expected in (("v11_results", fits["new"]), ("v10_reference", fits["reference"])):
        wanted = {prefix + "/fits/" + key + suffix for key in expected for suffix in (".json", ".npz")}
        observed = {name for name in entries if name.startswith(prefix + "/fits/")}
        require(observed == wanted, prefix + ": authoritative fit census differs")
        census[prefix] = dict(fit_metadata=len(expected), posterior_npz=len(expected))
    require(not any("/fits/" in name and not name.startswith(("v11_results/fits/", "v10_reference/fits/"))
                    for name in entries), "Duplicate/non-authoritative fit directory entered the release")
    require(not any(name.endswith(".npz") and "ci_prerequisites/" in name for name in entries),
            "Full prerequisite posterior samples must not be copied or fabricated")
    for part in MODELS:
        members = {name for name, entry in entries.items() if entry["part"] == part}
        require(len(members) == 213 and all(POSTERIOR_PATH.fullmatch(n)
                and POSTERIOR_PATH.fullmatch(n).group(2) == part for n in members),
                part + ": posterior part must contain exactly 213 own-model NPZs")
    json_fits = [name for name in entries if "/fits/" in name and name.endswith(".json")]
    posterior = [name for name in entries if POSTERIOR_PATH.fullmatch(name)]
    require(len(json_fits) == len(posterior) == 426, "Global fit metadata/posterior census differs")
    require(all(entries[n]["part"] == "main" for n in json_fits), "Fit metadata left the main part")
    return dict(authoritative_fit_metadata_count=426, authoritative_posterior_count=426,
                new_fit_pairs=370, original_v10_reference_fit_pairs=56,
                reused_fit_pairs_already_within_original_reference=12,
                ancillary_genuine_full_metadata_count=2, nonposterior_design_npz_count=2,
                posterior_count_by_model={m: 213 for m in MODELS}, by_namespace=census)


def verify_report_links(inventory, report_text):
    checked = []
    for target in re.findall(r"!?\[[^\]]*\]\(([^\s)]+)(?:\s+\"[^\"]*\")?\)", report_text):
        target = target.strip("<>")
        if target.startswith("#") or re.match(r"[A-Za-z][A-Za-z0-9+.-]*:", target):
            continue
        target = target.split("#", 1)[0].split("?", 1)[0]
        if not target:
            continue
        require(not target.startswith("/") and "\\" not in target, "Nonportable report link: " + target)
        resolved = posixpath.normpath(posixpath.join("v11_results", target))
        require(not resolved.startswith("../") and resolved in inventory.files,
                "Japanese report has a local link absent from the release: " + target)
        checked.append(dict(link=target, member=resolved))
    return checked


def collect_files(a, ctx, fits, ci):
    inventory = Inventory()
    inventory.tree(a.result_dir, "v11_results")
    inventory.tree(a.input_dir, "inputs")
    inventory.tree(a.design_dir, "v11_design")
    # Historical context tables keep their original bytes and original 145-fit
    # receipts; this release carries only the 56 CV M1/M2 pairs needed for v11.
    for path in sorted(a.v10_result_dir.iterdir()):
        if path.is_file():
            if excluded(path.name):
                inventory.excluded.append("v10_reference/" + path.name)
            else:
                inventory.add(path, "v10_reference/" + path.name)
    if (a.v10_result_dir / "figures").is_dir():
        inventory.tree(a.v10_result_dir / "figures", "v10_reference/figures")
    for key in sorted(fits["reference"]):
        for suffix in (".json", ".npz"):
            inventory.add(a.v10_result_dir / "fits" / (key + suffix),
                          "v10_reference/fits/" + key + suffix)
    for name in V10_CODE:
        inventory.add(a.v10_dir / name, "code/v10/" + name)
    for name in ctx["prerequisite_pins"]:
        inventory.add(a.v10_dir / "ci_prerequisites" / name, "code/v10/ci_prerequisites/" + name)
    for path in sorted(a.v11_dir.iterdir()):
        if path.is_file() and path.suffix in {".py", ".json", ".md", ".txt", ".csv", ".b64"}:
            if excluded(path.name):
                inventory.excluded.append("code/v11/" + path.name)
            else:
                inventory.add(path, "code/v11/" + path.name)
    require("code/v11/package_release.py" in inventory.files
            and sha(a.v11_dir / "package_release.py") == sha(Path(__file__)),
            "The packaged release script differs from the executing script")
    inventory.add(a.workflow, "code/workflows/bat-vertical-sensitivity-v11.yml")
    for item in ci["locations"]:
        directory, name = item["directory"], item["artifact_name"]
        prefix = "execution/ci/" + name
        for filename in ("artifact_metadata.json", "retrieval_receipt.json"):
            inventory.add(directory / filename, prefix + "/" + filename)
        # Do not copy raw ZIP containers or the already-authoritative payload/fits.
        for path in sorted((directory / "payload").iterdir()):
            if path.is_file() and not excluded(path.name):
                inventory.add(path, prefix + "/payload/" + path.name)
    for filename in ("artifact_retrieval_manifest.json", "upstream_run_final.json"):
        inventory.add(a.ci_artifact_root / filename, "execution/ci/" + filename)
    if (a.ci_artifact_root / "monitor_history.json").is_file():
        inventory.add(a.ci_artifact_root / "monitor_history.json", "execution/ci/monitor_history.json")
    return inventory


def reproduction_text(runtime):
    fence = chr(96) * 3
    python_version = str(runtime["python"]).split()[0]
    return f"""# Reproduce the frozen v11 sensitivity readback

The current Japanese report is [v11_results/RESULTS_JA.md](v11_results/RESULTS_JA.md).
The primary figure uses strict removal of the held landscape and all genera in
the focal test panel. All eight sensitivity conditions remain visible; conditions
blocked by a recorded numerical failure have no aggregate estimate.

## 1. Extract all three parts together

Place the following archives in one directory and extract each into that directory:

- {ARCHIVES["main"]}
- {ARCHIVES["M1"]}
- {ARCHIVES["M2"]}

Each archive uses the same extraction root, {ROOT}/. Their member paths are
disjoint. The main archive carries all metadata, code, inputs, tables, reports and
receipts. Each model part carries only its 213 posterior NPZ files. Keep the
relative paths intact, especially the sibling directories code/v10 and code/v11.
The standalone report is an identical convenience copy; its relative links and
embedded figures resolve inside the extracted release.

From the shared extraction root, verify all three parts' extracted members:

{fence}bash
sha256sum -c SHA256SUMS.txt
{fence}

The global checksum file covers every other archive member across all three
parts, including release_manifest.json. The manifest covers every payload file
except itself and the checksum file. The external package receipt records the
ZIP digests and streaming CRC/SHA-256 member readback. The external archive
checksum file covers the three ZIP containers.

## 2. Recalculate scores from the saved posterior samples

Use a separate Python environment compatible with the recorded Python
{python_version} runtime. Install the pinned dependencies and run from this root:

{fence}bash
python -m pip install -r code/v10/requirements.txt
python code/v11/summarize_sensitivity.py --input-dir inputs --design-dir v11_design --result-dir v11_results --v10-result-dir v10_reference --output-dir readback
{fence}

This reads the retained posterior draws and the unchanged v10 numerical scoring
implementation. It performs no fitting. The output directory keeps the released
tables unchanged. Compare numerical columns, coverage, model ownership and status;
new timestamps and absolute workspace paths can change JSON bytes on rerun.
A return code of 2 explicitly reports unreleased conditions, including any
completed fits that fail the frozen numerical diagnostic gate. It does not
authorize discarding those fits or choosing another retry.

Optional report/figure readback after scoring:

{fence}bash
python code/v11/plot_sensitivity.py --result-dir readback --v10-result-dir v10_reference --mode all
cp v11_results/merge_receipt.json readback/merge_receipt.json
python code/v11/write_report.py --result-dir readback --v10-result-dir v10_reference --design-dir v11_design
{fence}

Both primary sensitivity scores and the restricted original-v10 readbacks use
the exact frozen test-row rosters. Their comparison includes retraining,
changed panel-wide species/genus exclusions, restored or removed training rows
and train-only scaling. It is not a causal estimate of a data-quality filter.

## 3. What is retained and what a refit means

There are 426 distinct CV metadata/posterior pairs: 370 NEW sensitivity fits and
56 original v10 M1/M2 reference fits. The 12 REUSE owners are already among the
56 references and are not duplicated in v11_results/fits. The two original
full99 M1/M2 prerequisite metadata files under code/v10/ci_prerequisites are
ancillary evidence, not sensitivity fits. Their full posterior samples are not
included or needed. The two NPZ files under inputs are frozen design matrices,
not posterior draws.

v10_reference preserves the original v10 root context tables and receipts. Those
historical receipts describe the original 145-fit v10 run, while this release
contains only its 56 M1/M2 CV pairs. It therefore does not contain everything
needed to rerun the entire original v10 scorer for M0-M4 or its full-fit analyses.
The complete original v10 release is a separate deliverable.

A new fit is optional and is not needed for the readback above. To reproduce one
fixed sensitivity worker in a fresh output directory:

{fence}bash
python code/v11/run_sensitivity_ci.py --input-dir inputs --design-manifest v11_design/design_manifest.json --result-dir rerun_M1_shard0 --model 1 --shard 0
{fence}

The frozen execution has 16 isolated workers: models 1 and 2, shards 0 through 7.
code/workflows/bat-vertical-sensitivity-v11.yml preserves the actual CI workflow.
Use isolated workers with suitable memory for a complete refit, retain every
attempt and failure, and keep its outputs separate from this release. The
original sampler, prior, seed, one-repair limit and support floors remain fixed.
No new full-cohort fits or v11 M0/M3/M4 fits are claimed.

CI receipts and logs are under execution/ci; copied worker receipts and the
authoritative merge receipt are also under v11_results. Historical absolute
paths in those receipts describe the source workspace and are not portable file
dependencies. The source ledger and its immutable retrieval record are in
code/v11. The final-readback commit is recorded in release_manifest.json.

## Interpretation boundary

These are retrospective developmental sensitivity checks of already exposed
capture-count data, conditional on the observed total count. They are not a new
independent holdout, an event-independence claim, a causal estimate or an
operational three-dimensional species-distribution model. Descriptive intervals
with few forests retain the limitations stated in the Japanese results report.
"""


def fit_counts(records):
    rows = list(records.values())
    return dict(completed=len(rows), passed=sum(r["diagnostics_passed"] for r in rows),
                failed=sum(not r["diagnostics_passed"] for r in rows),
                second_attempts=sum(r["attempts"] == 2 for r in rows),
                successful_repairs=sum(r["attempts"] == 2 and r["diagnostics_passed"] for r in rows),
                diagnostic_failed_fit_keys=sorted(r["fit_key"] for r in rows if not r["diagnostics_passed"]))


def write_archive(path, part, inventory):
    members = {n: e for n, e in inventory.files.items() if e["part"] == part}
    with zipfile.ZipFile(path, "x", allowZip64=True, compression=zipfile.ZIP_DEFLATED,
                         compresslevel=6) as archive:
        for name, entry in sorted(members.items()):
            require(fingerprint(entry["path"]) == entry["fingerprint"], "Source changed before ZIP creation: " + name)
            # NPZs are already compressed; copying them without nested deflation
            # preserves predictable memory and CPU costs for the large model parts.
            archive.write(entry["path"], arcname=ROOT + "/" + name,
                          compress_type=zipfile.ZIP_STORED if name.endswith(".npz") else zipfile.ZIP_DEFLATED)
            require(fingerprint(entry["path"]) == entry["fingerprint"], "Source changed during ZIP creation: " + name)
    seen = set()
    byte_count = 0
    with zipfile.ZipFile(path, "r") as archive:
        names = archive.namelist()
        expected = {ROOT + "/" + name for name in members}
        require(len(names) == len(set(names)) == len(expected) and set(names) == expected,
                "ZIP member census differs: " + path.name)
        for info in archive.infolist():
            relative = info.filename[len(ROOT) + 1:]
            entry = members[relative]
            require(not info.is_dir() and info.file_size == entry["bytes"], "ZIP member length/type differs: " + relative)
            digest, crc, size = hashlib.sha256(), 0, 0
            # Reading to EOF also invokes zipfile's built-in CRC check.
            with archive.open(info, "r") as stream:
                for block in iter(lambda: stream.read(CHUNK), b""):
                    digest.update(block)
                    crc = zlib.crc32(block, crc)
                    size += len(block)
            require(size == entry["bytes"] and digest.hexdigest() == entry["sha256"]
                    and (crc & 0xFFFFFFFF) == info.CRC, "ZIP CRC/SHA-256 readback differs: " + relative)
            seen.add(info.filename)
            byte_count += size
    return dict(part=part, filename=path.name, sha256=sha(path), bytes=path.stat().st_size,
                members=len(seen), uncompressed_bytes=byte_count,
                zip_crc_readback="passed", all_member_sha256_readback="passed"), seen


def publish_exclusive(temp, destination, names):
    """Use atomic, no-replacement links on the same filesystem; undo our own partial publication."""
    created = []
    try:
        for name in names:
            source, target = temp / name, destination / name
            os.link(source, target)
            created.append((target, fingerprint(source)))
    except BaseException:
        for target, original in reversed(created):
            if target.is_file() and not target.is_symlink() and fingerprint(target) == original:
                target.unlink()
        raise


def package(a):
    require(re.fullmatch(r"[0-9a-f]{40}", a.final_readback_commit),
            "A full lowercase 40-character final readback commit is required")
    for name in ("result_dir", "input_dir", "v11_dir", "v10_dir", "design_dir",
                 "v10_result_dir", "ci_artifact_root", "workflow", "deliverable_dir"):
        setattr(a, name, getattr(a, name).resolve())
    a.deliverable_dir.mkdir(parents=True, exist_ok=True)
    require(not any(os.path.lexists(a.deliverable_dir / n) for n in OUTPUT_NAMES),
            "A named release output already exists; choose a clean deliverable directory")
    print(json.dumps(dict(stage="verifying_frozen_sources_and_fit_ownership")), flush=True)
    ctx = verify_sources(a)
    fits = verify_fits(a, ctx)
    ci = verify_ci(a, ctx, fits)
    scored = verify_scoring(a, ctx, fits)
    presentation = verify_presentation(a, ctx, scored)
    inventory = collect_files(a, ctx, fits, ci)
    census = verify_inventory(inventory, fits)
    local_links = verify_report_links(inventory, presentation["report_path"].read_text(encoding="utf-8"))
    runtime = read(a.v10_dir / "ci_prerequisites" / "runtime.json")
    with tempfile.TemporaryDirectory(prefix="batv11_package_", dir=a.deliverable_dir) as directory:
        temp = Path(directory)
        reproduce = temp / "REPRODUCE.md"
        reproduce.write_text(reproduction_text(runtime), encoding="utf-8")
        inventory.add(reproduce, "REPRODUCE.md")
        scope_note = temp / "CONTENTS_SCOPE.md"
        scope_note.write_text(
            "# Original v10 reference subset\n\n"
            "The original root tables and execution/ownership receipts retain their historical "
            "145-fit scope. This v11 release includes exactly 56 original M1/M2 CV metadata/posterior "
            "pairs, with 28 training sets per model. Its 12 REUSE owners are among those 56. "
            "The other original v10 posterior samples are available in the separate v10 release, "
            "not in these v11 sensitivity parts. Use code/v11/summarize_sensitivity.py and the "
            "root REPRODUCE.md to repeat the sensitivity and matched-reference readbacks.\n",
            encoding="utf-8")
        inventory.add(scope_note, "v10_reference/CONTENTS_SCOPE.md")
        payload = inventory.public_files()
        availability = [dict(cohort=s["cohort"], mode=s["mode"], complete=s["complete"], status=s["status"],
                             supported_panel_folds=len(s["expected_supported_fold_ids"]),
                             unsupported_panel_folds=len(s["unsupported_fold_ids"]),
                             matched_complete=s["matched_v10_comparison"]["complete"],
                             matched_status=s["matched_v10_comparison"]["status"],
                             numerical_failed_assignments=s["missing_failed_or_invalid_assignments"])
                        for s in scored["summary"]["comparisons"]]
        manifest = dict(
            schema_version="BatVerticalDB_v11_release_manifest_v1",
            release="BatVerticalDB v11 retrospective trait-increment sensitivities",
            user_facing_date="2026-12-14 Asia/Tokyo",
            created_utc=dt.datetime.now(dt.timezone.utc).isoformat(), extraction_root=ROOT,
            repository="zuizui0223/batter",
            source_commits=dict(v10_model_freeze=ctx["contract"]["v10_model_freeze_commit"],
                                v10_result=ctx["contract"]["v10_result_commit"],
                                sensitivity_ci=CI_COMMIT, final_readback=a.final_readback_commit),
            actions=dict(v09_design_run=49179304310, v09_design_artifact=16703611786,
                         sensitivity_run=int(CI_RUN), sensitivity_checkout_sha=CI_COMMIT),
            source_pins=dict(ctx["pins"], v10_scorer_sha256=BASE_SCORER_SHA,
                             v11_scorer_sha256=sha(a.v11_dir / "summarize_sensitivity.py"),
                             report_writer_sha256=sha(a.v11_dir / "write_report.py"),
                             plotter_sha256=sha(a.v11_dir / "plot_sensitivity.py"),
                             packager_sha256=sha(Path(__file__)), workflow_sha256=sha(a.workflow)),
            design_counts=ctx["design"]["counts"], fit_census=census,
            execution_counts=dict(new=fit_counts(fits["new"]), original_reference=fit_counts(fits["reference"]),
                                  reuse_already_in_reference=fit_counts(fits["reused"]),
                                  unique_release_fits=fit_counts(fits["new"] | fits["reference"])),
            execution_integrity_complete=True, all_assigned_fits_completed=True,
            numerical_failure_policy="Completed numerical failures remain in the archives; affected fixed comparisons have no aggregate estimate.",
            scoring_status=scored["summary"]["status"], **scored["flags"],
            complete_comparisons=scored["summary"]["complete_comparisons"],
            requested_comparisons=24, comparison_availability=availability,
            report="v11_results/RESULTS_JA.md",
            primary_figure="v11_results/figures/" + presentation["primary_figure"].name,
            checked_report_local_links=local_links,
            ci_workflow_conclusion=ci["workflow_conclusion"], ci_artifacts=ci["artifacts"],
            consolidated_retrieval_sha256=ci["consolidated_sha256"],
            upstream_final_snapshot_sha256=ci["upstream_final_sha256"],
            original_v10_reference_pins=ctx["design"]["v10_reference_pins"],
            original_v09_input_checksums=read(a.input_dir / "checksums.json"),
            authentic_prerequisite_pins=ctx["prerequisite_pins"],
            parts={part: dict(zip_name=name, posterior_count=213 if part in MODELS else 0,
                              payload_files=sum(e["part"] == part for e in inventory.files.values()),
                              control_files=2 if part == "main" else 0)
                   for part, name in ARCHIVES.items()},
            archive_member_count=len(payload) + 2, files=payload,
            control_members={"release_manifest.json": "main", "SHA256SUMS.txt": "main"},
            hash_manifest_rule="files covers all payload members, excluding this manifest and SHA256SUMS.txt. The global SHA256SUMS.txt covers all members except itself, across all three disjoint parts.",
            source_path_note="Absolute paths retained in historical receipts describe the original workspace; archived paths in this manifest are portable.",
            excluded_transient_or_stale_files=inventory.excluded,
            excluded_duplicate_fit_copies=["raw CI ZIP containers", "CI payload/fits directories",
                                          "REUSE fits under v11_results/fits",
                                          "unrequested original v10 full/M0/M3/M4 posterior samples"],
            new_model_fitted_or_rescored_by_packager=False,
        )
        manifest_path = temp / "release_manifest.json"
        write_json(manifest_path, manifest)
        inventory.add(manifest_path, "release_manifest.json")
        checksum_path = temp / "SHA256SUMS.txt"
        checksum_path.write_text("".join(e["sha256"] + "  " + name + "\n"
                                       for name, e in sorted(inventory.files.items())), encoding="utf-8")
        inventory.add(checksum_path, "SHA256SUMS.txt")
        require(len(inventory.files) == manifest["archive_member_count"], "Final control-file census differs")
        verify_inventory(inventory, fits)
        archive_receipts, seen = [], set()
        for part, name in ARCHIVES.items():
            print(json.dumps(dict(stage="writing_and_reading_back_archive", part=part, filename=name)), flush=True)
            receipt, members = write_archive(temp / name, part, inventory)
            require(not seen & members, "Archive parts overlap")
            seen.update(members)
            archive_receipts.append(receipt)
        require(seen == {ROOT + "/" + n for n in inventory.files}, "Cross-part member union differs")
        for source, name in ((presentation["report_path"], REPORT_NAME),
                             (presentation["primary_figure"], FIGURE_NAME), (manifest_path, MANIFEST_NAME)):
            shutil.copyfile(source, temp / name)
            require(sha(temp / name) == sha(source), "Standalone copy differs: " + name)
        archive_checksum = temp / CHECKSUM_NAME
        archive_checksum.write_text("".join(r["sha256"] + "  " + r["filename"] + "\n"
                                          for r in archive_receipts), encoding="utf-8")
        package_receipt = dict(
            schema_version="BatVerticalDB_v11_package_receipt_v1",
            status="PACKAGED_AND_READBACK_VERIFIED",
            generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
            extraction_root=ROOT, archives=archive_receipts,
            output_file_count=8, output_filenames=list(OUTPUT_NAMES),
            output_sha256_excluding_this_receipt={name: sha(temp / name) for name in OUTPUT_NAMES if name != RECEIPT_NAME},
            package_receipt_self_hash_excluded=True,
            release_manifest_sha256=sha(manifest_path), global_sha256sums_sha256=sha(checksum_path),
            archive_sha256sums_sha256=sha(archive_checksum),
            cross_part_member_paths_disjoint=True, union_member_count=len(seen),
            every_member_streamed_to_eof=True, all_member_crc_and_sha256_readback="passed",
            fit_census=census, source_pins=manifest["source_pins"],
            sensitivity_ci_run=int(CI_RUN), sensitivity_ci_commit=CI_COMMIT,
            final_readback_commit=a.final_readback_commit,
            source_report_receipt_sha256=sha(a.result_dir / "report_receipt.json"),
            source_figure_receipt_sha256=sha(a.result_dir / "figures" / "sensitivity_figure_receipt.json"),
            source_scoring_receipt_sha256=sha(a.result_dir / "sensitivity_scoring_receipt.json"),
            source_merge_receipt_sha256=sha(a.result_dir / "merge_receipt.json"),
            complete_comparisons=scored["summary"]["complete_comparisons"],
            requested_comparisons=24, **scored["flags"],
            diagnostic_failed_fit_keys=fits["merge"]["diagnostic_failed_fit_keys"],
            existing_outputs_overwritten=0, fitting_or_rescoring_performed=False,
        )
        write_json(temp / RECEIPT_NAME, package_receipt)
        require(not any(os.path.lexists(a.deliverable_dir / n) for n in OUTPUT_NAMES),
                "A release output appeared during packaging; no output will be replaced")
        # Publish the receipt last: its presence means all seven companions exist.
        publish_exclusive(temp, a.deliverable_dir,
                          [n for n in OUTPUT_NAMES if n != RECEIPT_NAME] + [RECEIPT_NAME])
    print(json.dumps(package_receipt, indent=2, ensure_ascii=False, allow_nan=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("result-dir", "input-dir", "v11-dir", "v10-dir", "design-dir", "v10-result-dir",
                 "ci-artifact-root", "workflow", "deliverable-dir"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--final-readback-commit", required=True)
    args = parser.parse_args()
    try:
        package(args)
    except (ValueError, KeyError, TypeError, OSError, zipfile.BadZipFile) as exc:
        print(json.dumps(dict(status="PACKAGE_BLOCKED", error=str(exc),
                              fitting_or_rescoring_performed=False), ensure_ascii=False), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
