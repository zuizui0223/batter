#!/usr/bin/env python3
"""Execute a frozen v11 sensitivity shard through the unchanged v10 runner.

Only build_jobs enumeration is overridden. The full99 prerequisites are genuine
v10 metadata, not sensitivity full fits; their original posteriors are neither
used for initialization nor replaced with placeholder files.
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import shutil
import sys
import traceback

HERE = Path(__file__).resolve().parent
SOURCE_SHA = "8433726bee1ed4d4df641480243e8a381751636626c76c0d0815bba5e4b58b71"
BASE_CONTRACT_SHA = "ff412d9916c6a6bedcef3d251e8ecebf97c375bbbcdb8764d548d6c5a3dd3567"
SHARDS = 8
COHORTS = {
    "capture_gedi_n10", "capture_gedi_vouchers2_n5",
    "capture_gedi_exact_spelling_n5", "capture_gedi_exact_no_collision_n5",
    "capture_gedi_no_gap_placement_n5", "capture_gedi_without_madre2012_n5",
    "capture_gedi_no_unverified_zero_n5", "capture_gedi_no_nominal_amana_n5",
}
MODES = {"leave_landscape", "leave_landscape_and_panel_species", "leave_landscape_and_panel_genera"}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def check(ok, message):
    if not bool(ok):
        raise ValueError(message)


def write_json(path, value):
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temp.replace(path)


def copy_identical(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        check(sha(source) == sha(destination), "Existing prerequisite differs: " + str(destination))
    else:
        shutil.copyfile(source, destination)


def canonical_tag(train_ids):
    return hashlib.sha256(("\n".join(sorted(train_ids)) + "\n").encode()).hexdigest()[:16]


def validate_design(design, data, runner, inp):
    """Read-only validation of the frozen subset jobs; no data-dependent choice."""
    rows = data["rows"]
    universe = set(data["ids"])
    check(len(rows) == len(universe) == 99 and len(data["keys"]) == 29 and len(data["forests"]) == 9,
          "Adapter requires the unchanged 99-row / 29-key / 9-forest universe")
    cohort_records = design["cohorts"]
    cohort_ids = {c["name"]: set(c["retained_pair_ids"]) for c in cohort_records}
    check(len(cohort_records) == len(cohort_ids) == 8 and set(cohort_ids) == COHORTS,
          "Design is not the frozen eight-cohort batch")
    memberships = runner.readcsv(inp / "cohort_membership.csv")
    for c, ids in cohort_ids.items():
        check(bool(ids) and ids <= universe, "Cohort extends or empties the full99 universe: " + c)
        if c == "capture_gedi_no_nominal_amana_n5":
            # Operationalizes the v09 nominal-effort exclusion text. This roster
            # was fixed before v11 fitting, not materialized as a v09 cohort.
            evidence = design["source_ledger"]["capture_amana_evidence"]
            check(evidence["forest"] == "Amana" and evidence["effort_class"] == "nominal_net_number"
                  and evidence["method"] == "capture" and evidence["candidate_campaign_id"] == "capture_Amana"
                  and evidence["condition"] == "pooled", "Pinned nominal-effort source identity differs")
            check(all(r["method"] == "capture" and r["campaign_id"] == "capture_Amana" and r["condition"] == "pooled"
                      for r in rows if r["landscape_id"] == "Amana"), "Amana cohort contains another source representation")
            remaining = [r for r in rows if r["landscape_id"] != "Amana"]
            counts = collections.Counter(r["panel_id"] for r in remaining)
            original = {r["pair_id"] for r in remaining if counts[r["panel_id"]] >= 2}
        else:
            original = {r["pair_id"] for r in memberships if r["cohort"] == c and r["included"] == "1"}
        check(ids == original, "Cohort differs from its frozen roster definition: " + c)
    folds = {f["fold_id"]: f for f in design["folds"]}
    check(len(folds) == len(design["folds"]), "Duplicate canonical folds")
    for fold in folds.values():
        check(type(fold["support_eligible"]) is bool, "Fold support flag is not boolean")
        check(fold["cohort"] in COHORTS and fold["mode"] in MODES, "Unknown cohort or CV mode")
    jobs = design["jobs"]
    check(len({j["tag"] for j in jobs}) == len(jobs), "Duplicate training-set tags")
    mapped_folds = []
    for job in jobs:
        tag = job["tag"]
        train, test = job["train_pair_ids"], job["test_pair_ids"]
        check(job["owner"] in {"NEW", "REUSE"}, "Unknown job owner")
        check(train == sorted(set(train)) and test == sorted(set(test)), "Job row IDs must be unique and sorted")
        check(set(train) <= universe and set(test) <= universe and not set(train).intersection(test),
              "Unknown or leaking train/test rows: " + tag)
        check(canonical_tag(train) == tag, "Training-set tag differs: " + tag)
        fids = job["fold_ids"]
        check(fids == sorted(set(fids)) and bool(fids), "Job has duplicate or missing fold IDs")
        check(all(fid in folds and folds[fid]["support_eligible"] for fid in fids), "Job includes unsupported fold")
        mapped_folds.extend(fids)
        served = [folds[fid] for fid in fids]
        check(set(test) == {p for f in served for p in f["test_pair_ids"]}, "Prediction union differs: " + tag)
        check(sorted(job["modes"]) == sorted({f["mode"] for f in served}), "Job mode union differs")
        check(sorted(job["cohorts"]) == sorted({f["cohort"] for f in served}), "Job cohort union differs")
        args, scale = runner.transform(data, train)
        check(tuple(args[0].shape) == (99, 5) and tuple(args[5].shape) == (99,), "Transformed universe changed")
        mask = runner.np.asarray(args[5], dtype=bool)
        check(mask.sum() == len(train) and all(mask[i] == (p in set(train)) for i, p in enumerate(data["ids"])),
              "Training likelihood mask differs")
        check((runner.np.asarray(args[3])[~mask] == 0).all() and (runner.np.asarray(args[4])[~mask] == 0).all(),
              "Excluded outcomes or denominators were not physically zeroed")
        for fold in served:
            check(set(fold["train_pair_ids"]) == set(train), "Canonical training IDs differ")
            cohort_rows = [r for r in rows if r["pair_id"] in cohort_ids[fold["cohort"]]]
            target = [r for r in cohort_rows if r["panel_id"] == fold["test_panel"]]
            check({r["pair_id"] for r in target} == set(fold["test_pair_ids"]), "Incomplete focal test panel")
            check(target and {r["landscape_id"] for r in target} == {fold["held_landscape"]}, "Test landscape differs")
            keys, genera = {r["taxon_key"] for r in target}, {r["genus"] for r in target}
            outside = [r for r in cohort_rows if r["landscape_id"] != fold["held_landscape"]]
            if fold["mode"].endswith("_species"):
                outside = [r for r in outside if r["taxon_key"] not in keys]
            elif fold["mode"].endswith("_genera"):
                outside = [r for r in outside if r["genus"] not in genera]
            counts = collections.Counter(r["panel_id"] for r in outside)
            expected = [r for r in outside if counts[r["panel_id"]] >= 2]
            check({r["pair_id"] for r in expected} == set(train), "Frozen post-purge panel rule differs")
            check(len({r["landscape_id"] for r in expected}) >= 5 and len({r["taxon_key"] for r in expected}) >= 8
                  and len({r["genus"] for r in expected}) >= 5 and len(keys) >= 2, "Frozen support floor violated")
            for key in ["trait_scaling_keys", "forest_scaling_landscapes"]:
                check(scale[key] == fold["scaling"][key], "Training scaling roster differs: " + key)
            for key in ["trait_mean", "trait_sd", "forest_mean", "forest_sd"]:
                check(runner.np.allclose(scale[key], fold["scaling"][key], rtol=1e-12, atol=1e-12),
                      "Training scaling values differ: " + key)
        if job["owner"] == "REUSE":
            check(set(job["reuse_source_fit_keys"]) == {"M1", "M2"}, "Reuse must cover both models")
            for model in ["M1", "M2"]:
                check(job["reuse_source_fit_keys"][model] == f"cv_{model}_{tag}", "Reuse identity differs")
    supported = {fid for fid, f in folds.items() if f["support_eligible"]}
    check(len(mapped_folds) == len(set(mapped_folds)) and set(mapped_folds) == supported,
          "Supported canonical folds must have exactly one owner")
    return sorted(jobs, key=lambda j: j["tag"]), [f for f in folds.values() if not f["support_eligible"]]


def validate_cv(path, job, model, runner, source_sha=SOURCE_SHA, contract_sha=BASE_CONTRACT_SHA):
    meta = json.loads(path.read_text())
    key = f"cv_{model}_{job['tag']}"
    check(meta["state"] == "completed" and meta["kind"] == "cv", "Incomplete CV state")
    check(meta["fit_key"] == key and meta["model"] == model, "CV identity differs")
    check(meta["source_code_sha256"] == source_sha and meta["contract_sha256"] == contract_sha, "CV base pins differ")
    for field in ["train_pair_ids", "test_pair_ids", "fold_ids", "modes"]:
        check(sorted(meta[field]) == sorted(job[field]), "CV membership differs: " + field)
    check(meta["posterior_npz"] == key + ".npz", "Unexpected CV posterior path")
    posterior = path.with_suffix(".npz")
    check(sha(posterior) == meta["posterior_npz_sha256"], "CV posterior hash differs")
    check(type(meta["diagnostics"]["passed"]) is bool, "CV diagnostic pass flag is not boolean")
    for flag in ["all_29_latent_species", "shared_landscape_effect", "heldout_outcomes_physically_replaced_by_zero", "fresh_warmup"]:
        check(meta[flag] is True, "Frozen computational flag changed: " + flag)
    schedule = json.loads((runner.HERE / "CONTRACT.json").read_text())["sampling_schedule"]
    check(1 <= len(meta["attempts"]) <= len(schedule), "Unexpected attempt count")
    for i, attempt in enumerate(meta["attempts"]):
        check(attempt["config"] == schedule[i] and attempt["seed"] == runner.seed(key + "|attempt" + str(i)),
              "Seed or sampling configuration changed")
    with runner.np.load(posterior, allow_pickle=False) as z:
        check([str(x) for x in z["test_pair_ids"]] == job["test_pair_ids"], "Saved test order differs")
        expected = (4, meta["attempts"][-1]["config"]["draws"], len(job["test_pair_ids"]))
        check(z["eta"].shape == expected and z["p"].shape == expected, "Saved predictive shape differs")
        check(z["rho"].shape == expected[:2], "Saved dispersion shape differs")
        check(all(runner.np.isfinite(z[k]).all() for k in ["eta", "p", "rho"]), "Nonfinite saved predictions")
    return dict(fit_key=key, metadata_sha256=sha(path), posterior_npz_sha256=sha(posterior),
                diagnostics_passed=meta["diagnostics"]["passed"], attempts=len(meta["attempts"]))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir", type=Path, required=True)
    ap.add_argument("--result-dir", type=Path, required=True)
    ap.add_argument("--model", type=int, choices=[1, 2], required=True)
    ap.add_argument("--shard", type=int, choices=range(SHARDS), required=True)
    ap.add_argument("--design-manifest", type=Path, default=HERE / "design_manifest.json")
    ap.add_argument("--contract", type=Path, default=HERE / "CONTRACT.json")
    ap.add_argument("--producer-dir", type=Path, default=HERE.parent / "v10")
    ap.add_argument("--prepare-only", action="store_true")
    a = ap.parse_args()
    producer = a.producer_dir.resolve()
    contract = json.loads(a.contract.read_text())
    design = json.loads(a.design_manifest.read_text())
    check(contract["models"] == ["M1", "M2"] and contract["shards_per_model"] == SHARDS, "Focused comparison or partition changed")
    check(set(contract["planned_cohorts"]) == COHORTS and len(contract["planned_cohorts"]) == 8, "Contract cohort list differs")
    check(design["models"] == ["M1", "M2"] and design["shards_per_model"] == SHARDS, "Design comparison or partition differs")
    check(contract["source_ledger_sha256"] == design["source_ledger"]["sha256"], "Nominal-effort ledger pin differs")
    check(contract["v10_source_code_sha256"] == SOURCE_SHA and sha(producer / "run_models.py") == SOURCE_SHA, "Frozen v10 source changed")
    check(contract["v10_contract_sha256"] == BASE_CONTRACT_SHA and sha(producer / "CONTRACT.json") == BASE_CONTRACT_SHA, "Frozen v10 contract changed")
    check(sha(Path(__file__)) == contract["adapter_sha256"], "Adapter differs from v11 contract")
    check(sha(a.design_manifest) == contract["design_manifest_sha256"], "Design differs from v11 contract")
    check(sha(producer / "requirements.txt") == contract["requirements_sha256"], "Frozen requirements changed")
    prereq = producer / "ci_prerequisites"
    for name, pin_key in [("prior_predictive.json", "prior_predictive_sha256"), ("runtime.json", "runtime_sha256")]:
        check(sha(prereq / name) == contract[pin_key], "Authentic prerequisite changed: " + name)
    recorded_runtime = json.loads((prereq / "runtime.json").read_text())
    expected_python = ".".join(recorded_runtime["python"].split(".")[:2])
    check(f"{sys.version_info.major}.{sys.version_info.minor}" == expected_python, "Python major.minor differs")
    prior = json.loads((prereq / "prior_predictive.json").read_text())
    check(prior["source_code_sha256"] == SOURCE_SHA and prior["contract_sha256"] == BASE_CONTRACT_SHA
          and prior["implementation_checks"]["passed"] is True, "Frozen prior/implementation gate failed")
    inp = a.input_dir.resolve()
    if not (inp / "capture_gedi_core_n5.csv").is_file():
        matches = list(inp.rglob("capture_gedi_core_n5.csv"))
        check(len(matches) == 1, "Artifact must contain one unambiguous core roster")
        inp = matches[0].parent
    check(design["base_source_code_sha256"] == SOURCE_SHA and design["base_contract_sha256"] == BASE_CONTRACT_SHA,
          "Design refers to a different frozen v10 model")
    for name, checksum in design["input_pins"].items():
        check(Path(name).name == name and sha(inp / name) == checksum, "Design input pin differs: " + name)
    spec = importlib.util.spec_from_file_location("bat_vertical_frozen_v10", producer / "run_models.py")
    check(spec is not None and spec.loader is not None, "Could not load pinned producer")
    runner = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = runner
    spec.loader.exec_module(runner)
    check(runner.SOURCE_SHA == SOURCE_SHA, "Imported producer source differs")
    observed_runtime = dict(python=runner.platform.python_version(), numpy=runner.np.__version__, scipy=runner.scipy.__version__,
                            jax=runner.jax.__version__, numpyro=runner.numpyro.__version__, arviz=runner.az.__version__,
                            x64=bool(runner.jax.config.jax_enable_x64))
    check(all(observed_runtime[k] == recorded_runtime[k] for k in ["numpy", "scipy", "jax", "numpyro", "arviz", "x64"]),
          "Numerical runtime differs from frozen v10 versions")
    data = runner.load_inputs(inp)
    jobs, unsupported = validate_design(design, data, runner, inp)
    new_jobs = [j for j in jobs if j["owner"] == "NEW"]
    selected = [j for i, j in enumerate(new_jobs) if i % SHARDS == a.shard]
    model = f"M{a.model}"
    selected_keys = [f"cv_{model}_{j['tag']}" for j in selected]
    out = a.result_dir.resolve()
    (out / "fits").mkdir(parents=True, exist_ok=True)
    pins = dict(v11_contract_sha256=sha(a.contract), adapter_sha256=sha(Path(__file__)),
                design_manifest_sha256=sha(a.design_manifest), v10_source_code_sha256=SOURCE_SHA,
                v10_contract_sha256=BASE_CONTRACT_SHA, requirements_sha256=contract["requirements_sha256"])
    receipt_path = out / "ci_execution_receipt.json"
    previous = json.loads(receipt_path.read_text()) if receipt_path.exists() else None
    if previous:
        check(all(previous[k] == v for k, v in pins.items()), "Execution pins changed on resume")
        check(previous["model"] == model and previous["shard"] == a.shard and previous["selected_fit_keys"] == selected_keys,
              "Shard ownership changed on resume")
    existing = list((out / "fits").glob("cv_*.json"))
    check({p.stem for p in existing} <= set(selected_keys), "Output contains another worker's CV fit")
    check(not existing or previous is not None, "Existing CV fits lack a v11 execution receipt")
    by_key = {f"cv_{model}_{j['tag']}": j for j in selected}
    for path in existing:
        validate_cv(path, by_key[path.stem], model, runner)
    full_receipts = []
    for m in ["M1", "M2"]:
        key = f"full_{m}_all99"
        path = prereq / (key + ".json")
        check(sha(path) == contract["prerequisite_metadata_sha256"][path.name], "Authentic full metadata changed: " + key)
        meta = json.loads(path.read_text())
        check(meta["state"] == "completed" and meta["kind"] == "full" and meta["fit_key"] == key and meta["model"] == m,
              "Full prerequisite identity differs")
        check(meta["diagnostics"]["passed"] is True and meta["source_code_sha256"] == SOURCE_SHA
              and meta["contract_sha256"] == BASE_CONTRACT_SHA, "Full prerequisite gate failed")
        for field in ["train_pair_ids", "test_pair_ids"]:
            check(len(meta[field]) == len(set(meta[field])) == 99 and set(meta[field]) == set(data["ids"]), "Full99 prerequisite roster differs")
        check(meta["fold_ids"] == [] and meta["posterior_npz"] == key + ".npz", "Full prerequisite role differs")
        check(re.fullmatch(r"[0-9a-f]{64}", meta["posterior_npz_sha256"]) is not None, "Missing authentic full posterior reference")
        check(not (out / "fits" / meta["posterior_npz"]).exists(), "Full posterior bytes are outside this CI task")
        copy_identical(path, out / "fits" / path.name)
        full_receipts.append(dict(fit_key=key, metadata_sha256=sha(path), retained_original_posterior_sha256=meta["posterior_npz_sha256"],
                                  posterior_bytes_present_in_ci=False, sensitivity_full_fit=False))
    copy_identical(prereq / "prior_predictive.json", out / "prior_predictive.json")
    (out / "CI_PREREQUISITE_NOTE.txt").write_text(
        "Two authentic v10 full99 M1/M2 metadata records satisfy the unchanged stage=cv implementation gate.\n"
        "They are not sensitivity full fits. Their posterior bytes remain in the v10 release and are not used for initialization.\n"
        "No placeholder full posterior is created. The inherited prior receipt checks the frozen v10 model, not a new subset full fit.\n"
        "Only build_jobs enumeration changes; every selected NEW job receives the original seeds, fresh warmup, priors and gates.\n"
        "Only real CV files are uploaded; the two full prerequisite metadata files are excluded.\n")
    execution = dict(schema_version="BatVerticalDB_v11_ci_receipt_v1", status="PREPARED", model=model, shard=a.shard,
        shards_per_model=SHARDS, selected_tags=[j["tag"] for j in selected], selected_fit_keys=selected_keys,
        all_new_tags=[j["tag"] for j in new_jobs], partition_rule="NEW jobs only; sorted tag index modulo 8 per model",
        expected_fit_count=len(selected_keys), prerequisites=full_receipts, **pins,
        prior_predictive_sha256=contract["prior_predictive_sha256"], recorded_runtime_sha256=contract["runtime_sha256"],
        observed_runtime=observed_runtime, original_input_pins=runner.PINS,
        v11_design_input_pins=design["input_pins"],
        cohort_membership_sha256=sha(inp / "cohort_membership.csv"),
        full_posteriors_used_for_initialization=False, full_metadata_only_prerequisite=True,
        sensitivity_full_fits_claimed=False, only_producer_override="build_jobs enumeration",
        model_implementation_modified=False, diagnostic_gates_modified=False, reuse_jobs_executed=False,
        prior_execution_status=previous["status"] if previous else None,
        existing_completed_fit_keys=sorted(p.stem for p in existing),
        github_run_id=os.environ.get("GITHUB_RUN_ID"), github_run_attempt=os.environ.get("GITHUB_RUN_ATTEMPT"),
        github_job=os.environ.get("GITHUB_JOB"), github_sha=os.environ.get("GITHUB_SHA"),
        completed_fit_count=0, completed_fits=[], missing_fit_keys=selected_keys, diagnostic_failed_fit_keys=[],
        invalid_fits=[], execution_error=None, integrity_complete=False, all_assigned_completed=False)
    write_json(receipt_path, execution)
    print(json.dumps(dict(event="SENSITIVITY_CI_PREPARED", model=model, shard=a.shard, expected=len(selected))), flush=True)
    if a.prepare_only:
        return
    original_build_jobs, original_argv = runner.build_jobs, sys.argv
    error = None
    try:
        # Sole producer override: model(), run(), seed(), diagnostics() and the
        # original fresh-warmup sampling loop remain exactly the pinned source.
        runner.build_jobs = lambda _inp, _data: (selected, unsupported)
        sys.argv = ["run_models.py", "--input-dir", str(inp), "--result-dir", str(out),
                    "--stage", "cv", "--cv-mode", "all", "--models", str(a.model)]
        runner.main()
    except BaseException as exc:
        error = dict(type=type(exc).__name__, message=str(exc))
        traceback.print_exc()
    finally:
        runner.build_jobs, sys.argv = original_build_jobs, original_argv
    completed, invalid = [], []
    for key, job in by_key.items():
        path = out / "fits" / (key + ".json")
        if not path.exists():
            continue
        try:
            completed.append(validate_cv(path, job, model, runner))
        except (OSError, ValueError, KeyError, TypeError) as exc:
            invalid.append(dict(fit_key=key, error=str(exc)))
    unexpected = sorted(p.stem for p in (out / "fits").glob("cv_*.json") if p.stem not in by_key)
    invalid.extend(dict(fit_key=k, error="Unassigned CV result") for k in unexpected)
    missing = sorted(set(selected_keys) - {r["fit_key"] for r in completed})
    complete = not missing and not invalid and len(completed) == len(selected_keys)
    failed = [r["fit_key"] for r in completed if not r["diagnostics_passed"]]
    status = ("COMPLETE_ALL_DIAGNOSTICS_PASSED" if complete and not failed and error is None else
              "COMPLETE_WITH_NUMERICAL_GATE_FAILURE" if complete and error is None else "INCOMPLETE_OR_EXECUTION_ERROR")
    execution.update(status=status, completed_fit_count=len(completed), completed_fits=completed,
                     missing_fit_keys=missing, diagnostic_failed_fit_keys=failed, invalid_fits=invalid,
                     execution_error=error, integrity_complete=complete, all_assigned_completed=complete)
    write_json(receipt_path, execution)
    print(json.dumps(dict(event="SENSITIVITY_CI_FINISHED", model=model, shard=a.shard, status=status,
                          completed=len(completed), expected=len(selected_keys), diagnostic_failed=failed)), flush=True)
    if not complete or failed or error is not None:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
