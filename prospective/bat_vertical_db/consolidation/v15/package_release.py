#!/usr/bin/env python3
"""Package all 216 independently verified v15 fits without fitting or uploading.

A common archive and three scenario archives share one extraction root. If the
actual source sizes approach the per-archive ceiling, posterior partitions are
instead six scenario/model archives. Incomplete scientific releases are refused.
Files are streamed from verified sources and every ZIP member is read back.
"""
from __future__ import annotations

import argparse
import base64
import csv
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import struct
import zipfile


HERE = Path(__file__).resolve().parent
V10, V12, V13, V14 = (HERE.parent / name for name in ("v10", "v12", "v13", "v14"))
MODELS = ("DW", "DA")
TRAITS = ["log_FL", "log_LD3_FL", "log_LD5_FL", "log_AR", "log_PF"]
ACTIVE = {"DW": [0, 1, 2, 3], "DA": [4]}
SCENARIOS = {"nominal_6_7": 6 / 7, "ratio_1": 1.0, "ratio_5_7": 5 / 7}
VOLUMES = {}
ARCHIVE_ROOT = "BatVerticalDB_v15_trait_blocks"
MAX_ARCHIVE_BYTES = 512_000_000
BLOCK = 8 * 1024 * 1024
V10_SCORER_SHA = "fdb0c3e5c364d03d3f9dd73a6a2ffcfd9ce4877a40760f463c90a43574d11c43"
SCORE_OUTPUTS = {
    "row_predictions.csv", "reference_row_predictions.csv", "model_scores.csv", "model_comparison.csv",
    "per_landscape_scores.csv", "per_landscape_comparisons.csv", "reference_model_comparison.csv",
    "parameters.csv", "diagnostics.csv", "fold_status.csv", "posterior_predictive_checks.json",
    "execution_completeness.json", "summary.json",
}
INDEPENDENT_OUTPUTS = {"independent_row_predictions.csv", "independent_fit_diagnostics.csv"}
FIGURE_INPUTS = {"model_comparison.csv", "per_landscape_comparisons.csv", "execution_completeness.json"}
FIGURE_NAMES = {stem + extension for stem in ("bat_vertical_v15_trait_blocks_genus",
                                             "bat_vertical_v15_trait_blocks_by_forest")
                for extension in (".png", ".pdf")}
IGNORED_PARTS = {"__pycache__", ".git", ".pytest_cache", ".venv", "node_modules"}
CODE_SUFFIXES = {".py", ".json", ".csv", ".md", ".txt", ".yaml", ".yml", ".b64", ".log", ".tsv"}
MINIMAL_CODE = {
    "v10": ("run_models.py", "summarize.py", "CONTRACT.json", "requirements.txt"),
    "v12": ("CONTRACT.json", "design_manifest.json.gz.b64", "numerical_readback.py",
            "run_diet_models.py", "summarize_diet.py", "prepare_diet.py"),
    "v13": ("run_expansion_models.py", "CONTRACT.json", "design_manifest.json.gz.b64",
            "summarize_expansion.py", "numerical_readback.py", "prepare_expansion.py",
            "materialize_frozen_design.py", "materialize_frozen_inputs.py", "frozen_inputs.zip.b64",
            "SOURCE_REVIEW_ja.md", "SOURCE_PRIMARY_EVIDENCE.json", "VERIFIER_REFERENCE_PINS.json",
            "DESIGN_ja.md", "PREFIT_READBACK.json", "PRE_FIT_RECEIPT.json"),
    "v14": ("run_effort_sensitivity.py", "CONTRACT.json", "frozen_design.zip.b64",
            "summarize_effort_sensitivity.py", "verify_effort_sensitivity.py",
            "prepare_effort_sensitivity.py", "materialize_effort_design.py", "DESIGN_ja.md"),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def read_csv(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle))


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(BLOCK), b""):
            digest.update(block)
    return digest.hexdigest()


def json_bytes(value):
    return (json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode()


def safe_member(name):
    path = PurePosixPath(name)
    require(name and not path.is_absolute() and ".." not in path.parts and "." not in path.parts
            and "\\" not in name and not any(ord(c) < 32 or ord(c) == 127 for c in name)
            and not any(":" in part for part in path.parts) and path.as_posix() == name,
            "Unsafe archive member: " + name)
    return name


def hash_map(directory, mapping, exact=None):
    if exact is not None:
        require(set(mapping) == set(exact), "Hash-map file roster differs")
    for name, digest in mapping.items():
        safe_member(name)
        require(sha(directory / name) == digest, "Pinned source bytes differ: " + str(directory / name))


def final_diagnostics(diag):
    require(diag.get("passed") is True, "Final diagnostic flag did not pass")
    fields = ("max_rhat", "predictive_max_rhat", "min_bulk_ess", "predictive_min_bulk_ess",
              "min_tail_ess", "predictive_min_tail_ess", "divergences")
    values = [diag[name] for name in fields] + diag["bfmi_by_chain"]
    require(len(diag["bfmi_by_chain"]) == 4 and all(math.isfinite(float(x)) for x in values),
            "Diagnostic values are missing, nonfinite, or lack four chains")
    require(max(diag["max_rhat"], diag["predictive_max_rhat"]) < 1.01
            and min(diag["min_bulk_ess"], diag["predictive_min_bulk_ess"]) >= 400
            and min(diag["min_tail_ess"], diag["predictive_min_tail_ess"]) >= 400
            and min(diag["bfmi_by_chain"]) >= .3 and diag["divergences"] == 0,
            "Diagnostic pass flag contradicts frozen thresholds")


def expected_fits(design):
    universe = design["numerical_universe"]
    ids = universe["pair_ids"]
    require(len(ids) == len(set(ids)) == 109 and ids == sorted(ids)
            and len(universe["taxon_keys"]) == 24 and len(universe["landscapes"]) == 13,
            "Frozen numerical universe differs")
    require(len(design["jobs"]) == 35 and len(design["folds"]) == 45
            and sum(f["support_eligible"] is True for f in design["folds"]) == 41,
            "Frozen job/fold denominators differ")
    result = {}
    for model in MODELS:
        result[f"full_{model}_all109"] = dict(kind="full", model=model, train_pair_ids=ids,
                                               test_pair_ids=ids, fold_ids=[], modes=[])
        for job in design["jobs"]:
            key = f"cv_{model}_{job['tag']}"
            require(key not in result, "Duplicate expected fit")
            result[key] = dict(kind="cv", model=model, **{k: job[k] for k in (
                "train_pair_ids", "test_pair_ids", "fold_ids", "modes")})
    require(len(result) == 72, "Expected 72 fits per scenario")
    return result


def expected_workers(design):
    """Reconstruct all worker identities and ordered assignments from frozen jobs."""
    jobs = sorted(design["jobs"], key=lambda job: job["tag"])
    require(len(jobs) == len({job["tag"] for job in jobs}) == 35, "Invalid frozen job roster")
    workers, owner_by_fit = {}, {}
    for scenario in SCENARIOS:
        for model in MODELS:
            for stage, shard, shards in [("full", 0, 1), *[("cv", i, 4) for i in range(4)]]:
                owner = f"{stage}-{scenario}-{model}" + (f"-shard{shard}" if stage == "cv" else "")
                keys = ([f"full_{model}_all109"] if stage == "full" else
                        [f"cv_{model}_{job['tag']}" for i, job in enumerate(jobs) if i % 4 == shard])
                require(len(keys) == len(set(keys)), "Duplicate expected worker fit")
                workers[scenario, owner] = dict(model=model, stage=stage, shard=shard, shards=shards, fit_keys=keys)
                for key in keys:
                    identity = scenario + "|" + key
                    require(identity not in owner_by_fit, "Duplicate expected fit ownership")
                    owner_by_fit[identity] = owner
    require(len(workers) == 30 and len(owner_by_fit) == 216, "Expected worker census changed")
    return workers, owner_by_fit


def scenario_producer_pins(pins, contract, scenario, offset_pins):
    return dict(pins, scenario_id=scenario, scenario_effort_ratio=SCENARIOS[scenario],
                scenario_offset_sha256=offset_pins[scenario],
                model_source_code_sha256=contract["source_code_sha256"],
                base_model_source_code_sha256=contract["v13_source_code_sha256"])


def reference_manifest(directory, anchors, version):
    """Include the full manifest union anchored by the saved historical receipts."""
    hash_map(directory, anchors)
    primary = load(directory / "scoring_receipt.json")
    independent = load(directory / "numerical_readback.json")
    mappings = [anchors, primary["outputs"], independent["verified_score_outputs" if version == "v14" else "checked_output_hashes"]]
    if "independent_outputs" in independent:
        mappings.append(independent["independent_outputs"])
    combined = {}
    for mapping in mappings:
        for name, digest in mapping.items():
            require(Path(name).name == name, "Unexpected nested historical reference")
            require(name not in combined or combined[name] == digest, "Historical manifests disagree: " + name)
            combined[name] = digest
    hash_map(directory, combined)
    return combined


def source_checks(args):
    contract = load(HERE / "CONTRACT.json")
    design = load(args.design_dir / "design_manifest.json")
    baseline = load(args.v13_design_dir / "design_manifest.json")
    pins = dict(source_code_sha256=sha(HERE / "run_trait_blocks.py"),
                contract_sha256=sha(HERE / "CONTRACT.json"),
                design_manifest_sha256=sha(args.design_dir / "design_manifest.json"))
    require(pins["source_code_sha256"] == contract["source_code_sha256"] and
            pins["design_manifest_sha256"] == contract["design_manifest_sha256"], "Scientific source/design changed")
    checks = [
        (HERE / "prepare_trait_blocks.py", contract["prepare_code_sha256"]),
        (HERE / "DESIGN_ja.md", contract["design_document_sha256"]),
        (HERE / "materialize_trait_design.py", contract["materialize_code_sha256"]),
        (HERE / "merge_trait_blocks_ci.py", contract["merge_code_sha256"]),
        (HERE / "runtime_fixtures.py", contract["runtime_fixture_code_sha256"]),
        (HERE / "prefit/runtime_fixture_receipt.json", contract["runtime_fixture_receipt_sha256"]),
        (HERE / "review_prefit_independent.py", contract["independent_prefit_review_code_sha256"]),
        (HERE / "PREFIT_REVIEW.json", contract["independent_prefit_review_receipt_sha256"]),
        (V10 / "run_models.py", contract["v10_source_code_sha256"]),
        (V10 / "CONTRACT.json", contract["v10_contract_sha256"]),
        (V10 / "requirements.txt", contract["requirements_sha256"]),
        (V10 / "summarize.py", V10_SCORER_SHA),
        (V13 / "run_expansion_models.py", contract["v13_source_code_sha256"]),
        (V13 / "CONTRACT.json", contract["v13_contract_sha256"]),
        (V13 / "summarize_expansion.py", contract["v13_scorer_sha256"]),
        (V13 / "numerical_readback.py", contract["v13_verifier_sha256"]),
        (args.v13_design_dir / "design_manifest.json", contract["v13_design_manifest_sha256"]),
        (V14 / "run_effort_sensitivity.py", contract["v14_source_code_sha256"]),
        (V14 / "CONTRACT.json", contract["v14_contract_sha256"]),
        (V14 / "summarize_effort_sensitivity.py", contract["v14_scorer_sha256"]),
        (V14 / "verify_effort_sensitivity.py", contract["v14_verifier_sha256"]),
    ]
    for path, digest in checks:
        require(sha(path) == digest, "Code/design/audit pin differs: " + str(path))
    require(contract["expected_total_fits"] == 216 and contract["fit_reuse"] is False and
            contract["scenario_ids"] == list(SCENARIOS) and tuple(contract["models"]) == MODELS,
            "Release scope differs")
    require(design["input_pins"] == baseline["input_pins"] and
            design["output_pins"] == baseline["output_pins"], "Original/prepared input pins changed")
    hash_map(args.input_dir, design["input_pins"])
    hash_map(args.v13_design_dir, baseline["output_pins"])
    hash_map(args.design_dir, design["v15_output_pins"],
             {"effort_overlay.csv", "job_offset_census.csv", "model_block_membership.csv"})
    preparation = load(args.design_dir / "preparation_receipt.json")
    require(preparation["status"] == "PREPARED_NO_MODEL_FITTING" and preparation["model_fitted"] is False,
            "Trait-block preparation did not finish without fitting")
    hash_map(args.design_dir, preparation["output_pins"])
    bundle = base64.b64decode((HERE / "frozen_design.zip.b64").read_bytes())
    require(hashlib.sha256(bundle).hexdigest() == preparation["frozen_design_zip_sha256"], "Frozen delivery bundle changed")
    with zipfile.ZipFile(io.BytesIO(bundle)) as archive:
        require(archive.testzip() is None and len(archive.namelist()) == 4 and
                set(archive.namelist()) == set(preparation["output_pins"]), "Frozen delivery member roster/CRC changed")
        for name, digest in preparation["output_pins"].items():
            require(hashlib.sha256(archive.read(name)).hexdigest() == digest, "Frozen delivery member changed: " + name)
    for version, digest in ((V13, contract["v13_design_manifest_sha256"]),
                            (V12, baseline["v12_reference"]["design_manifest_sha256"])):
        require(hashlib.sha256(gzip.decompress(base64.b64decode((version / "design_manifest.json.gz.b64").read_bytes()))).hexdigest() == digest,
                "Original frozen design bundle changed: " + str(version))
    old_v14 = base64.b64decode((V14 / "frozen_design.zip.b64").read_bytes())
    with zipfile.ZipFile(io.BytesIO(old_v14)) as archive:
        require(archive.testzip() is None, "Original v14 frozen design CRC failed")
        require(hashlib.sha256(archive.read("design_manifest.json")).hexdigest() == contract["v14_design_manifest_sha256"],
                "Original v14 design changed")
    v12_anchors = dict(baseline["v12_reference"]["readback_pins"])
    v12_reference = load(V13 / "VERIFIER_REFERENCE_PINS.json")["reference_files"]
    v12_anchors["numerical_readback.json"] = v12_reference["readback/numerical_readback.json"]["sha256"]
    require(sha(V12 / "numerical_readback.py") == v12_reference["numerical_readback.py"]["sha256"], "Original v12 verifier changed")
    references = {version: reference_manifest(folder, anchors, version) for version, folder, anchors in [
        ("v12", args.v12_readback_dir, v12_anchors),
        ("v13", args.v13_readback_dir, contract["v13_readback_pins"]),
        ("v14", args.v14_readback_dir, contract["v14_readback_pins"])]}
    archived = {r["pair_id"]: r for r in read_csv(args.input_dir / "pair_decisions_v09.csv")}
    ids = design["numerical_universe"]["pair_ids"]
    entries = {s["scenario_id"]: s for s in design["trait_blocks"]["scenarios"]}
    offset_pins = {}
    import numpy as np
    nominal = np.array([float(archived[p]["log_effort_offset"]) for p in ids], dtype="<f8")
    affected = np.array([archived[p]["landscape_id"] == "Guaribas_SEMA3" for p in ids])
    require(int(affected.sum()) == 8, "Original source effort census changed")
    for scenario, ratio in SCENARIOS.items():
        vector = nominal.copy(); vector[affected] = math.log(ratio)
        offset_pins[scenario] = hashlib.sha256(vector.tobytes(order="C")).hexdigest()
        require(entries[scenario]["offset_vector_sha256"] == offset_pins[scenario], "Scenario offset pin changed")
    return contract, design, baseline, pins, offset_pins, references


def fit_checks(args, contract, design, pins, offset_pins):
    expected = expected_fits(design)
    worker_specs, expected_owners = expected_workers(design)
    merge = load(args.result_dir / "merge_receipt.json")
    require(merge["status"] == "COMPLETE_ALL216_DIAGNOSTICS_PASSED" and
            merge["expected_fits"] == merge["completed_fits"] == 216 and
            merge["full_fits"] == 6 and merge["cv_fits"] == 210 and
            merge["failed_fit_keys"] == [] and merge["owner_count"] == 30 and merge["fit_reuse"] is False,
            "Merged execution is incomplete or failed")
    require(merge["merger_sha256"] == sha(HERE / "merge_trait_blocks_ci.py") and
            all(merge[k] == v for k, v in pins.items()), "Merged provenance changed")
    require(merge["ci_run_id"] == args.run_id and merge["ci_commit"] == args.execution_commit,
            "Packaging parameters do not identify the merged Actions execution")
    require(merge["scenario_offset_sha256"] == offset_pins, "Merged effort vector differs")
    owner_keys = {scenario + "|" + key for scenario in SCENARIOS for key in expected}
    require(set(merge["owner_by_fit"]) == set(merge["source_posteriors"]) == owner_keys,
            "Merged fit ownership is incomplete")
    require(merge["owner_by_fit"] == expected_owners, "Merged workers differ from the frozen assignments")
    records, execution_owners, all_attempts = {}, {}, {}
    for scenario, ratio in SCENARIOS.items():
        directory = args.result_dir / scenario
        require({p.stem for p in (directory / "fits").glob("*.json")} == set(expected) and
                {p.stem for p in (directory / "fits").glob("*.npz")} == set(expected),
                "Exact metadata/posterior roster differs: " + scenario)
        expected_worker_names = {owner for s, owner in worker_specs if s == scenario}
        require({p.name for p in (directory / "execution").iterdir() if p.is_dir()} == expected_worker_names,
                "Execution worker directory roster changed: " + scenario)
        observed_attempts = {}
        for path in sorted((directory / "execution").rglob("*_attempt*.json")):
            observed_attempts.setdefault(path.name, []).append(path)
        expected_attempt_names = set()
        for key, specification in sorted(expected.items()):
            path = directory / "fits" / (key + ".json")
            posterior = path.with_suffix(".npz")
            meta = load(path)
            owner_key = scenario + "|" + key
            expected_pins = scenario_producer_pins(pins, contract, scenario, offset_pins)
            require(meta["state"] == "completed" and meta["fit_key"] == key and
                    all(meta[k] == v for k, v in specification.items()) and
                    all(meta[k] == v for k, v in expected_pins.items()), "Fit identity or provenance differs: " + owner_key)
            require(meta["taxon_keys"] == design["numerical_universe"]["taxon_keys"] and
                    meta["landscapes"] == design["numerical_universe"]["landscapes"], "Latent index changed")
            for flag in ("fresh_warmup", "all_latent_effects_saved", "all_24_latent_species",
                         "shared_landscape_effect", "heldout_outcomes_physically_replaced_by_zero"):
                require(meta[flag] is True, "Frozen fitting policy differs: " + flag)
            require(meta["posterior_reused"] is False and
                    meta["sampler_seed_policy"] == "same_v15_fit_key_attempt_seeds", "Posterior reuse/seed policy differs")
            require(meta["posterior_npz"] == key + ".npz" and sha(posterior) == meta["posterior_npz_sha256"],
                    "Posterior byte hash differs: " + owner_key)
            require(meta["active_trait_indices"] == ACTIVE[specification["model"]] and
                    meta["active_trait_columns"] == [TRAITS[i] for i in ACTIVE[specification["model"]]],
                    "Active trait block changed")
            final_diagnostics(meta["diagnostics"])
            require(1 <= len(meta["attempts"]) <= 2 and meta["diagnostics"] == meta["attempts"][-1]["diagnostics"],
                    "Final attempt/diagnostic history differs")
            owner = expected_owners[owner_key]
            owner_dir = directory / "execution" / owner
            require(owner_dir.is_dir(), "Original execution owner not retained: " + owner)
            execution_owners[scenario, owner] = specification["model"]
            attempt_records = []
            for i, attempt in enumerate(meta["attempts"]):
                require(attempt["attempt"] == i + 1 and attempt["config"] == contract["sampling_schedule"][i],
                        "Prespecified sampling schedule changed")
                label = "BatV15|" + key + "|attempt" + str(i)
                expected_seed = int.from_bytes(hashlib.sha256(label.encode()).digest()[:4], "little") % 2147483647
                require(attempt["seed"] == expected_seed, "v15 sampler seed changed")
                if i:
                    require(meta["attempts"][i - 1]["diagnostics"]["passed"] is False, "A passing fit was retried")
                name = key + f"_attempt{i + 1}.json"
                expected_attempt_names.add(name)
                candidates = observed_attempts.get(name, [])
                require(len(candidates) == 1 and candidates[0].is_relative_to(owner_dir),
                        "Attempt evidence is absent, duplicated, or assigned to another worker: " + owner_key)
                require(load(candidates[0]) == attempt, "Retained attempt differs from fit metadata")
                attempt_records.append(dict(relative_path=candidates[0].relative_to(args.result_dir).as_posix(),
                                            sha256=sha(candidates[0])))
            metadata_sha = sha(path)
            merged_source = merge["source_posteriors"][owner_key]
            require(merged_source["owner"] == owner and merged_source["metadata_sha256"] == metadata_sha and
                    merged_source["posterior_sha256"] == meta["posterior_npz_sha256"] and
                    merged_source["passed"] is True, "Merged evidence hash differs")
            records[owner_key] = dict(scenario_id=scenario, fit_key=key, kind=specification["kind"],
                                     model=specification["model"], metadata_sha256=metadata_sha,
                                     posterior_sha256=meta["posterior_npz_sha256"],
                                     attempts=len(meta["attempts"]), owner=owner, diagnostics_passed=True)
            all_attempts[owner_key] = attempt_records
        require(set(observed_attempts) == expected_attempt_names, "Unaccounted diagnostic attempt file")
    require(len(records) == 216 and set(execution_owners) == set(worker_specs), "Final fit/worker census differs")
    for (scenario, owner), model in execution_owners.items():
        root = args.result_dir / scenario / "execution" / owner
        receipt = load(root / "execution_receipt.json")
        assignment = worker_specs[scenario, owner]
        require(model == assignment["model"] and receipt["stage"] == assignment["stage"] and
                type(receipt["shard"]) is int and receipt["shard"] == assignment["shard"] and
                type(receipt["shards"]) is int and receipt["shards"] == assignment["shards"],
                "Worker stage/model/shard differs from its frozen identity")
        require(receipt["selected_fit_keys"] == receipt["completed_fit_keys"] == assignment["fit_keys"]
                and receipt["all_diagnostics_passed"] is True and receipt["failed_fit_keys"] == [] and
                receipt["status"] == "COMPLETE_ALL_DIAGNOSTICS_PASSED" and receipt["models"] == [model],
                "Worker completion evidence differs")
        expected_pins = scenario_producer_pins(pins, contract, scenario, offset_pins)
        require(all(receipt.get(k) == v for k, v in expected_pins.items()),
                "Worker source/scenario pins changed")
        if assignment["stage"] == "cv":
            gate = load(root / "full_prerequisite_receipt.json")
            require(gate["status"] == "ALL_SIX_FULL_FITS_PASSED_BEFORE_CV" and
                    gate["owners"] == sorted(s + "|" + m for s in SCENARIOS for m in MODELS) and
                    gate["posterior_arrays_loaded"] is False and gate["posterior_arrays_used_for_initialization"] is False and
                    all(gate.get(k) == v for k, v in expected_pins.items()),
                    "Global full-before-CV evidence changed")
        require((root / "execution.log").is_file(), "Original worker execution log is missing")
        transfer, artifact = load(root / "retrieval_receipt.json"), load(root / "artifact_metadata.json")
        require(transfer["status"] == "MATERIALIZED_AND_CRC_VERIFIED" and
                transfer["run_id"] == artifact["run_id"] == args.run_id and
                transfer["head_sha"] == artifact["head_sha"] == args.execution_commit and
                transfer["artifact_id"] == artifact["artifact"]["id"], "Artifact provenance differs")
    require(merge["completed_attempts"] == sum(record["attempts"] for record in records.values()) and
            merge["diagnostic_repair_fits"] == sum(record["attempts"] == 2 for record in records.values()),
            "Merged attempt census changed")
    return records, execution_owners, all_attempts, merge


def readback_checks(args, contract, pins, offsets, records):
    out = args.readback_dir
    summary, execution, scoring, independent = [load(out / name) for name in (
        "summary.json", "execution_completeness.json", "scoring_receipt.json", "numerical_readback.json")]
    require(summary["status"] == scoring["status"] == "COMPLETE_RETROSPECTIVE_TRAIT_BLOCK_ABLATION" and
            summary["performance_released"] is scoring["performance_released"] is True, "Complete scores have not been released")
    require(execution["status"] == "COMPLETE_ALL_216_DIAGNOSTICS_PASSED" and
            execution["expected_fits"] == execution["diagnostic_passed_fits"] == 216 and
            execution["expected_full_fits"] == 6 and execution["expected_cv_fits"] == 210 and
            execution["posterior_reuse"] is False and execution["performance_released"] is True, "Scoring completeness gate failed")
    scenario_pins = {s: dict(pins, scenario_id=s, scenario_effort_ratio=ratio,
                            scenario_offset_sha256=offsets[s], model_source_code_sha256=contract["source_code_sha256"],
                            base_model_source_code_sha256=contract["v13_source_code_sha256"])
                     for s, ratio in SCENARIOS.items()}
    require(scoring["producer_pins"] == execution["expected_producer_pins"] == independent["producer_pins"] == scenario_pins,
            "Scoring or independent readback used another model/design")
    require(scoring["scorer_sha256"] == sha(HERE / "summarize_trait_blocks.py") and
            scoring["frozen_v13_scorer_sha256"] == contract["v13_scorer_sha256"] and
            scoring["v13_readback_pins"] == contract["v13_readback_pins"] and
            scoring["v14_readback_pins"] == contract["v14_readback_pins"], "Scorer/reference source differs")
    require(scoring["row_predictions"] == scoring["reference_row_predictions"] == 2184 and
            scoring["model_fitted"] is False, "Scored row counts changed")
    hash_map(out, scoring["outputs"], SCORE_OUTPUTS)
    require(independent["status"] == "PASS_ALL_216_FITS_AND_PAIRED_TRAIT_BLOCK_SCORES" and
            independent["fits_verified"] == 216 and independent["new_prediction_rows_verified"] == 2184 and
            independent["baseline_prediction_rows_verified"] == 2184 and independent["model_fitted"] is False,
            "Independent numerical verification has not passed")
    require(independent["verifier_sha256"] == sha(HERE / "verify_trait_blocks.py") and
            independent["frozen_independent_v13_verifier_sha256"] == contract["v13_verifier_sha256"] and
            independent["corrected_v14_sign_count_method_sha256"] == contract["v14_verifier_sha256"] and
            independent["reference_verification"] == scoring["reference_verification"] == summary["reference_verification"],
            "Independent verifier/reference source changed")
    require(independent["baseline_posterior_recomputed"] is False and independent["new_independent_ecological_holdouts"] == 0,
            "Retrospective baseline-reuse scope changed")
    hash_map(out, independent["verified_score_outputs"], SCORE_OUTPUTS)
    hash_map(out, independent["independent_outputs"], INDEPENDENT_OUTPUTS)
    scored = {r["scenario_id"] + "|" + r["fit_key"]: r for r in execution["fit_status_records"]}
    verified = {r["scenario_id"] + "|" + r["fit_key"]: r for r in independent["fit_receipts"]}
    require(len(scored) == len(execution["fit_status_records"]) == len(verified) ==
            len(independent["fit_receipts"]) == 216 and set(scored) == set(verified) == set(records),
            "Scoring/independent fit ownership differs")
    for key, record in records.items():
        a, b = scored[key], verified[key]
        require(a["score_state"] == "valid" and a["diagnostics_passed"] is True and
                a["metadata_sha256"] == b["metadata_sha256"] == record["metadata_sha256"] and
                a["posterior_npz_sha256"] == b["posterior_sha256"] == record["posterior_sha256"] and
                a["attempt_count"] == b["attempts"] == record["attempts"] and b["diagnostics_recomputed"] is True,
                "Fit hash/history changed after verification: " + key)
        final_diagnostics(b["diagnostics"])
    require(execution["retained_fit_attempts"] == sum(r["attempts"] for r in records.values()) and
            execution["repaired_fits"] == sum(r["attempts"] == 2 for r in records.values()), "Scored attempt census changed")
    counts = {"row_predictions.csv": 2184, "reference_row_predictions.csv": 2184, "model_scores.csv": 108,
              "model_comparison.csv": 108, "reference_model_comparison.csv": 27,
              "per_landscape_scores.csv": 840, "per_landscape_comparisons.csv": 840,
              "parameters.csv": 51, "diagnostics.csv": 216, "fold_status.csv": 270}
    for name, count in counts.items():
        require(len(read_csv(out / name)) == count, "Saved table count changed: " + name)
    figure_pins = figure_checks(out)
    report = load(out / "REPORT_RECEIPT.json")
    require(report["status"] == "REPORT_CREATED_FROM_VERIFIED_V15_OUTPUTS" and
            report["report_sha256"] == sha(out / "RESULTS_JA.md") and
            report["report_code_sha256"] == sha(HERE / "make_report_ja.py") and
            report["contract_sha256"] == pins["contract_sha256"] and str(report["ci_run_id"]) == str(args.run_id) and
            report["fit_source_commit"] == args.execution_commit and report["scoring_freeze_commit"] == args.freeze_commit,
            "Final report provenance changed")
    hash_map(out, report["input_pins"], SCORE_OUTPUTS | {"scoring_receipt.json", "numerical_readback.json"})
    require(report["figure_pins"] == figure_pins, "Report/figure linkage changed")
    return dict(summary_status=summary["status"], independent_status=independent["status"],
                scoring_receipt_sha256=sha(out / "scoring_receipt.json"),
                independent_receipt_sha256=sha(out / "numerical_readback.json"),
                report_receipt_sha256=sha(out / "REPORT_RECEIPT.json"),
                figure_receipt_sha256=sha(out / "figures/FIGURE_RECEIPT.json"),
                scored_new_rows=2184, frozen_reference_rows=2184, independently_checked_fits=216, figure_files=4)


def figure_checks(out):
    figures = list((out / "figures").glob("*.png")) + list((out / "figures").glob("*.pdf"))
    require({p.name for p in figures} == FIGURE_NAMES and len(figures) == 4, "The four fixed figure files differ")
    receipt = load(out / "figures/FIGURE_RECEIPT.json")
    require(receipt["status"] == "PLOTTED_INDEPENDENTLY_VERIFIED_V15_RESULTS" and
            receipt["plotter_sha256"] == sha(HERE / "plot_trait_blocks.py") and receipt["model_fitted"] is False,
            "Figure producer or scope changed")
    require(receipt["scoring_receipt_sha256"] == sha(out / "scoring_receipt.json") and
            receipt["independent_readback_sha256"] == sha(out / "numerical_readback.json"), "Figure source receipt changed")
    hash_map(out, receipt["inputs"], FIGURE_INPUTS)
    require(set(receipt["outputs"]) == FIGURE_NAMES, "Figure output manifest differs")
    for path in figures:
        item = receipt["outputs"][path.name]
        require(path.stat().st_size == item["bytes"] and sha(path) == item["sha256"], "Figure bytes changed")
    return {"figures/" + name: item["sha256"] for name, item in receipt["outputs"].items()}


def choose_volumes(result_dir, records, owners):
    """Choose only by actual stored source bytes, never by statistical results."""
    scenario_bytes = {}
    for scenario in SCENARIOS:
        scenario_bytes[scenario] = sum(p.stat().st_size for p in (result_dir / scenario).rglob("*") if p.is_file())
    # A conservative 1% DEFLATE/header margin and 2 MB of generated manifests.
    upper = {s: math.ceil(n * 1.01) + 2_000_000 for s, n in scenario_bytes.items()}
    combined = all(n < MAX_ARCHIVE_BYTES for n in upper.values())
    if combined:
        volumes = {s + "_models_DW_DA": (s, MODELS) for s in SCENARIOS}
    else:
        volumes = {s + "_model_" + m: (s, (m,)) for s in SCENARIOS for m in MODELS}
    return volumes, dict(policy="actual_source_byte_sizes_only", source_bytes_by_scenario=scenario_bytes,
                         conservative_zip_bounds_by_scenario=upper,
                         chosen_partition="scenario" if combined else "scenario_model",
                         posterior_archive_count=len(volumes), actual_zip_size_ceiling_bytes=MAX_ARCHIVE_BYTES)


def make_collections(args, contract, design, baseline, records, owners, references):
    collections = {key: {} for key in ("common", *VOLUMES)}
    all_names, omitted = set(), []

    def bucket_for(scenario, model):
        return next(key for key, (s, models) in VOLUMES.items() if s == scenario and model in models)

    def add(path, member, bucket="common", digest=None):
        path = Path(path)
        require(path.is_file() and not path.is_symlink(), "Only regular source files may be archived: " + str(path))
        name = safe_member(ARCHIVE_ROOT + "/" + member)
        require(name not in all_names, "Duplicate extraction target across archive volumes: " + name)
        all_names.add(name)
        collections[bucket][name] = dict(path=path, bytes=path.stat().st_size, sha256=digest or sha(path))

    def walk(root, prefix, accept, route=None):
        for path in sorted(root.rglob("*")):
            require(not path.is_symlink(), "Symbolic link in source tree: " + str(path))
            if not path.is_file():
                continue
            relative = path.relative_to(root)
            if any(part in IGNORED_PARTS for part in relative.parts) or relative.suffix in {".pyc", ".pyo", ".tmp", ".lock"}:
                omitted.append(prefix + relative.as_posix())
                continue
            if not accept(relative):
                if ARCHIVE_ROOT + "/" + prefix + relative.as_posix() not in all_names:
                    omitted.append(prefix + relative.as_posix())
                continue
            bucket = route(relative) if route else "common"
            add(path, prefix + relative.as_posix(), bucket)

    for name, digest in design["input_pins"].items():
        add(args.input_dir / name, "inputs/v09/" + name, digest=digest)
    walk(args.v13_design_dir, "inputs/v13/", lambda rel: len(rel.parts) == 1)
    for name in ["design_manifest.json", "effort_overlay.csv", "job_offset_census.csv", "model_block_membership.csv",
                 "preparation_receipt.json", "frozen_design.zip.b64"]:
        add(args.design_dir / name, "inputs/v15/" + name)
    for version, folder in [("v12", args.v12_readback_dir), ("v13", args.v13_readback_dir), ("v14", args.v14_readback_dir)]:
        for name, digest in references[version].items():
            add(folder / name, "references/" + version + "/readback/" + name, digest=digest)
    for version, names in MINIMAL_CODE.items():
        for name in names:
            add(HERE.parent / version / name, "code/" + version + "/" + name)
    walk(HERE, "code/v15/", lambda rel: rel.parts[0] != "readback" and rel.suffix in CODE_SUFFIXES)
    walk(args.readback_dir, "readback/", lambda rel: rel.suffix in CODE_SUFFIXES | {".png", ".pdf", ".svg"})
    candidates = [HERE.parents[3] / ".github/workflows/bat-vertical-trait-blocks-v15.yml",
                  HERE.parent.parent / "workflow/bat-vertical-trait-blocks-v15.yml"]
    workflows = [path for path in candidates if path.is_file()]
    require(workflows, "Original CI workflow is missing")
    expected_workflow_sha = contract["workflow_sha256"]
    require(all(sha(path) == expected_workflow_sha for path in workflows), "The reviewed CI workflow changed")
    workflow = workflows[0]
    add(workflow, "workflow/bat-vertical-trait-blocks-v15.yml")
    for key, record in records.items():
        scenario, fit = record["scenario_id"], record["fit_key"]
        bucket = bucket_for(scenario, record["model"])
        for suffix, digest in ((".json", record["metadata_sha256"]), (".npz", record["posterior_sha256"])):
            add(args.result_dir / scenario / "fits" / (fit + suffix),
                "results/" + scenario + "/fits/" + fit + suffix, bucket, digest)

    def result_accept(relative):
        if len(relative.parts) >= 2 and relative.parts[0] in SCENARIOS and relative.parts[1] == "fits":
            return False
        require(relative.suffix != ".npz", "Unexpected posterior outside a canonical fit directory")
        require(relative.suffix.lower() not in {".zip", ".tar", ".tgz", ".7z"},
                "Nested archive in merged provenance must be handled explicitly")
        return True

    def result_bucket(relative):
        parts = relative.parts
        if len(parts) >= 4 and parts[0] in SCENARIOS and parts[1] == "execution" and (parts[0], parts[2]) in owners:
            return bucket_for(parts[0], owners[parts[0], parts[2]])
        return "common"

    walk(args.result_dir, "results/", result_accept, result_bucket)
    for volume, (scenario, models) in VOLUMES.items():
        fits = [r for r in records.values() if r["scenario_id"] == scenario and r["model"] in models]
        require(len(fits) == 36 * len(models) and sum(r["kind"] == "full" for r in fits) == len(models),
                "Posterior volume does not contain its fixed model partition")
    return collections, omitted


def add_bytes(collection, name, data):
    name = safe_member(ARCHIVE_ROOT + "/" + name)
    require(name not in collection, "Duplicate generated archive member")
    collection[name] = dict(data=data, bytes=len(data), sha256=hashlib.sha256(data).hexdigest())


def inventory(collection):
    return {name: dict(bytes=entry["bytes"], sha256=entry["sha256"]) for name, entry in sorted(collection.items())}


def write_verified_zip(path, collection):
    """Write once, then stream every member through ZIP CRC and SHA256 checks."""
    require(not path.exists(), "Refusing to replace an existing archive/partial archive: " + str(path))
    for name in collection:
        safe_member(name)
    upper_bound = sum(entry["bytes"] for entry in collection.values())
    with path.open("xb") as destination:
        with zipfile.ZipFile(destination, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6,
                             allowZip64=True) as archive:
            for name, entry in sorted(collection.items()):
                info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
                info.compress_type = zipfile.ZIP_DEFLATED
                info.external_attr = 0o600 << 16
                info.create_system = 3
                digest, count = hashlib.sha256(), 0
                source = io.BytesIO(entry["data"]) if "data" in entry else entry["path"].open("rb")
                with source:
                    with archive.open(info, "w", force_zip64=True) as target:
                        for block in iter(lambda: source.read(BLOCK), b""):
                            target.write(block)
                            digest.update(block)
                            count += len(block)
                require(count == entry["bytes"] and digest.hexdigest() == entry["sha256"],
                        "Source changed while packaging: " + name)
    require(path.stat().st_size < MAX_ARCHIVE_BYTES, "ZIP exceeds 512,000,000 bytes")
    with zipfile.ZipFile(path) as archive:
        require(len(archive.namelist()) == len(collection) and set(archive.namelist()) == set(collection),
                "Archive member census differs after writing")
        for name, entry in sorted(collection.items()):
            digest, count = hashlib.sha256(), 0
            # Reading each member through EOF also checks its stored ZIP CRC.
            with archive.open(name) as stream:
                for block in iter(lambda: stream.read(BLOCK), b""):
                    digest.update(block)
                    count += len(block)
            require(count == entry["bytes"] and digest.hexdigest() == entry["sha256"],
                    "Archive member byte readback failed: " + name)
    return dict(zip_bytes=path.stat().st_size, zip_sha256=sha(path), archive_members=len(collection),
                uncompressed_bytes=upper_bound, crc_readback="passed",
                every_member_sha256_readback="passed", verified_members=inventory(collection))


def reproduce_text(prefix):
    names = [prefix + "_common.zip", *[prefix + "_" + volume + ".zip" for volume in VOLUMES]]
    return ("# BatVerticalDB v15：翼・音声ブロック比較の再現\n\n"
            "## 展開\n\n"
            + "\n".join("- " + name for name in names)
            + "\n\nすべて同じ場所へ展開してください。展開先は `" + ARCHIVE_ROOT + "` です。各ZIPは512,000,000 bytes未満で、相互にファイル名は重複しません。\n\n"
            + "外側の " + prefix + "_checksums.sha256 がZIP本体、各ZIP内の release/checksums_*.sha256 が個別ファイルのSHA256です。\n\n"
            "## 成績と独立検証の再計算\n\n"
            "Python 3.12.16を使い、展開先を作業ディレクトリとして実行します。固定済みreadbackを残し、別のreplay_readbackを生成します。\n\n"
            "```bash\n"
            "python -m venv replay_env\n"
            "replay_env/bin/python -m pip install -r code/v10/requirements.txt\n"
            "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1\n"
            "replay_env/bin/python code/v15/summarize_trait_blocks.py --input-dir inputs/v13 --design-manifest inputs/v15/design_manifest.json --result-dir results --out-dir replay_readback --v12-readback-dir references/v12/readback --v13-readback-dir references/v13/readback --v14-readback-dir references/v14/readback\n"
            "replay_env/bin/python code/v15/verify_trait_blocks.py --input-dir inputs/v13 --design-manifest inputs/v15/design_manifest.json --result-dir results --readback-dir replay_readback --v12-readback-dir references/v12/readback --v13-readback-dir references/v13/readback --v14-readback-dir references/v14/readback\n"
            "replay_env/bin/python code/v15/plot_trait_blocks.py --readback-dir replay_readback\n"
            "```\n\n"
            "## 内容\n\n"
            "DWは食性＋翼形態・サイズ4指標の係数、DAは食性＋音声PF1係数。3努力量条件で全216件（6全データ＋210CV）を新規推定しています。共通階層、train-only scaling、4chains、診断閾値と1回限定の修復は固定です。\n\n"
            "D/TDはv13/v14の固定済み成績と独立検証receiptを参照します。旧事後標本は重複収録していません。参照receiptの全output manifestに含まれるファイルを同梱しています。\n\n"
            "主評価は属holdoutのposterior-mixture log score、MAEは補助指標です。ブロック間相関があるため増分を足し合わせて寄与率にはできません。3努力量条件は同じデータに対する感度分析で、新しい独立生態学的検証ではありません。\n\n"
            "成果は記録された上下層捕獲配分に関する条件付き予測です。検出補正された利用、飛翔高度、因果効果を意味しません。\n").encode()


def main():
    global VOLUMES
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("input-dir", "v13-design-dir", "design-dir", "result-dir", "readback-dir",
                 "v12-readback-dir", "v13-readback-dir", "v14-readback-dir", "output-dir"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--prefix", default="BatVerticalDB_v15_trait_blocks_20261215")
    parser.add_argument("--freeze-commit", required=True)
    parser.add_argument("--execution-commit", required=True)
    parser.add_argument("--final-readback-commit", required=True)
    parser.add_argument("--run-id", type=int, required=True)
    args = parser.parse_args()
    require(args.output_dir.is_absolute(), "Output directory must be absolute")
    require(re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.prefix), "Unsafe filename prefix")
    for value in (args.freeze_commit, args.execution_commit, args.final_readback_commit):
        require(re.fullmatch(r"[0-9a-f]{40}", value), "A full Git commit SHA is required")
    require(args.run_id > 0, "A real Actions run ID is required")
    for name in ("input_dir", "v13_design_dir", "design_dir", "result_dir", "readback_dir",
                 "v12_readback_dir", "v13_readback_dir", "v14_readback_dir"):
        path = getattr(args, name).resolve()
        require(path.is_dir(), "Missing required source directory: " + str(path))
        setattr(args, name, path)
    args.output_dir = args.output_dir.resolve()
    for name in ("input_dir", "v13_design_dir", "design_dir", "result_dir", "readback_dir",
                 "v12_readback_dir", "v13_readback_dir", "v14_readback_dir"):
        source = getattr(args, name)
        require(source != args.output_dir and source not in args.output_dir.parents,
                "Output directory must be outside every source tree")
    contract, design, baseline, pins, offsets, references = source_checks(args)
    records, owners, attempts, merge = fit_checks(args, contract, design, pins, offsets)
    readback = readback_checks(args, contract, pins, offsets, records)
    VOLUMES, partition = choose_volumes(args.result_dir, records, owners)
    names = {bucket: args.prefix + "_" + bucket + ".zip" for bucket in ("common", *VOLUMES)}
    targets = {bucket: args.output_dir / name for bucket, name in names.items()}
    sidecars = {"manifest": args.output_dir / (args.prefix + "_release_manifest.json"),
                "receipt": args.output_dir / (args.prefix + "_package_receipt.json"),
                "checksums": args.output_dir / (args.prefix + "_checksums.sha256")}
    for path in [*targets.values(), *sidecars.values(), *[p.with_suffix(p.suffix + ".partial") for p in targets.values()]]:
        require(not path.exists(), "Refusing to overwrite an existing release or retained partial: " + str(path))
    collections, omitted = make_collections(args, contract, design, baseline, records, owners, references)
    add_bytes(collections["common"], "README_REPRODUCE_JA.md", reproduce_text(args.prefix))
    manifest = dict(release="BatVerticalDB_v15_trait_blocks",
                    status="COMPLETE_VERIFIED_RETROSPECTIVE_TRAIT_BLOCK_ABLATION", analysis_complete=True,
                    date_jst=contract["date_jst"], archive_root=ARCHIVE_ROOT,
                    repository="zuizui0223/batter", freeze_commit=args.freeze_commit,
                    execution_commit=args.execution_commit, final_readback_commit=args.final_readback_commit,
                    ci_run_id=args.run_id, source_pins=pins, packager_sha256=sha(Path(__file__)),
                    scenario_offset_sha256=offsets,
                    fit_counts=dict(expected=216, completed=216, passed=216, failed=0,
                                    full=6, cv=210, workers=30,
                                    repair_fits=sum(r["attempts"] == 2 for r in records.values()),
                                    retained_attempts=sum(r["attempts"] for r in records.values()), posterior_reuse=0),
                    readback_verification=readback, fit_records=records, retained_attempt_provenance=attempts,
                    original_input_pins=design["input_pins"], historical_reference_manifest_union=references,
                    archive_partition=partition,
                    numerical_fit_performed_by_packager=False, new_independent_ecological_holdouts=0,
                    extraction="Extract every ZIP into one directory; member paths are disjoint",
                    maximum_archive_bytes_exclusive=MAX_ARCHIVE_BYTES,
                    omitted_nonpayload_paths=sorted(omitted),
                    determinism="Sorted members, fixed ZIP timestamps/mode, unchanged source bytes; external receipt records final ZIP hashes",
                    checksum_policy="Every payload is hashed before writing, while streaming, and after ZIP CRC-checked readback; metadata/checksum files do not hash themselves",
                    volumes={})
    for bucket in VOLUMES:
        scenario, models = VOLUMES[bucket]
        selected = {k: r for k, r in records.items() if r["scenario_id"] == scenario and r["model"] in models}
        metadata = dict(volume=bucket, scientific_status=manifest["status"], scenario_id=scenario,
                        models=list(models), fit_count=36 * len(models), full_fits=len(models), cv_fits=35 * len(models),
                        execution_workers=5 * len(models), fit_records=selected, source_pins=pins,
                        required_common_archive=names["common"],
                        payload=inventory(collections[bucket]))
        add_bytes(collections[bucket], "release/volume_" + bucket + ".json", json_bytes(metadata))
        lines = "".join(entry["sha256"] + "  " + name[len(ARCHIVE_ROOT) + 1:] + "\n"
                        for name, entry in sorted(collections[bucket].items()))
        add_bytes(collections[bucket], "release/checksums_" + bucket + ".sha256", lines.encode())
    projected = math.ceil(sum(entry["bytes"] for collection in collections.values() for entry in collection.values()) * 1.03) + 32 * 1024 * 1024
    args.output_dir.mkdir(parents=True, exist_ok=True)
    require(shutil.disk_usage(args.output_dir).free >= projected,
            "Insufficient free space for streaming all archives without overwriting existing files")
    results = {}
    for bucket in VOLUMES:
        partial = targets[bucket].with_suffix(".zip.partial")
        results[bucket] = write_verified_zip(partial, collections[bucket])
        results[bucket]["filename"] = names[bucket]
        manifest["volumes"][bucket] = {k: v for k, v in results[bucket].items() if k != "verified_members"}
        print(json.dumps(dict(event="POSTERIOR_VOLUME_VERIFIED", volume=bucket,
                              bytes=results[bucket]["zip_bytes"], members=results[bucket]["archive_members"])), flush=True)
    manifest["common_payload"] = inventory(collections["common"])
    manifest["common_archive"] = names["common"]
    manifest["common_archive_hash_location"] = "External package receipt and checksums; a ZIP cannot contain its own hash"
    add_bytes(collections["common"], "release/RELEASE_MANIFEST.json", json_bytes(manifest))
    common_lines = "".join(entry["sha256"] + "  " + name[len(ARCHIVE_ROOT) + 1:] + "\n"
                           for name, entry in sorted(collections["common"].items()))
    add_bytes(collections["common"], "release/checksums_common.sha256", common_lines.encode())
    require(sum(len(c) for c in collections.values()) == len(set().union(*(set(c) for c in collections.values()))),
            "Generated member paths collide across archive volumes")
    partial = targets["common"].with_suffix(".zip.partial")
    results["common"] = write_verified_zip(partial, collections["common"])
    results["common"]["filename"] = names["common"]
    receipt = dict(status="ALL_ARCHIVES_BYTE_VERIFIED", archive_count=len(results), scientific_status=manifest["status"],
                   analysis_complete=True, packager_sha256=sha(Path(__file__)),
                   freeze_commit=args.freeze_commit, execution_commit=args.execution_commit,
                   final_readback_commit=args.final_readback_commit, ci_run_id=args.run_id,
                   source_pins=pins, fit_counts=manifest["fit_counts"], archives=results,
                   all_archive_member_paths_disjoint=True, source_files_copied_to_staging=False,
                   archive_crc_readback="passed", every_member_sha256_readback="passed",
                   archive_size_ceiling_bytes_exclusive=MAX_ARCHIVE_BYTES)
    # Hardlink publication is atomic and refuses any existing destination.  It
    # creates no second data copy; the verified partial link is removed next.
    for bucket, destination in targets.items():
        partial = destination.with_suffix(".zip.partial")
        os.link(partial, destination)
        partial.unlink()
    external_manifest = dict(manifest, archives={k: {n: v for n, v in item.items() if n != "verified_members"}
                                               for k, item in results.items()})
    payloads = {"manifest": json_bytes(external_manifest), "receipt": json_bytes(receipt),
                "checksums": "".join(results[key]["zip_sha256"] + "  " + names[key] + "\n"
                                      for key in ("common", *VOLUMES)).encode()}
    for label, path in sidecars.items():
        with path.open("xb") as handle:
            handle.write(payloads[label])
    print(json.dumps(dict(status=manifest["status"], archive_count=len(results), fit_counts=manifest["fit_counts"],
                          archives={k: {n: v for n, v in item.items() if n != "verified_members"}
                                    for k, item in results.items()},
                          sidecars={k: str(v) for k, v in sidecars.items()}), ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
