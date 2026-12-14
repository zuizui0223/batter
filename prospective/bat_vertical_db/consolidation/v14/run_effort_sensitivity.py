#!/usr/bin/env python3
"""Refit the frozen v13 models under two source-specified effort alternatives.

The SHA-pinned v13 model, transformations, priors and v10 diagnostics are imported
unchanged.  An explicitly audited numerical offset overlay changes eight
Guaribas rows.  Every fit is new, including four likelihood-unchanged CV jobs.
The original BatV13 fit/attempt seeds are deliberately shared across scenarios.
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import base64
import gzip
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import platform
import sys
import time

import numpy as np


HERE = Path(__file__).resolve().parent
V13 = HERE.parent / "v13"
V13_SOURCE_SHA = "b9f3b09f6b858c2c7c9dde79e7b842af17738f964dcf6b987b36d8e1df0b14f7"
V13_CONTRACT_SHA = "1855ccc631b058a26e5f1a4cd128c99e61a12cf2ff9258717613cb799079e0dd"
V13_DESIGN_SHA = "a331469bcd60b6394fdb6b54be0a2f4f487e3b8aba55588927b0ecd4c9a52d92"
V13_FINAL_COMMIT = "b11d968a64e06b8f2f1efdb7c628fc1c2c9f6d07"
MODELS = ("B", "T", "D", "TD")
SCENARIOS = {"ratio_1": (1, 1), "ratio_5_7": (5, 7)}
LANDSCAPE = "Guaribas_SEMA3"
NOMINAL_RATIO = 6 / 7
NOMINAL_OFFSET = -0.15415067982725836
SOURCE_SHA = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
SCHEDULE = [dict(warmup=1500, draws=1000, target_accept=0.95),
            dict(warmup=2500, draws=2000, target_accept=0.99)]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def dump(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    temp.replace(path)


def emit(**value):
    print(json.dumps(value, ensure_ascii=False, allow_nan=False), flush=True)


def seed(label):
    """Same original v13 seed: pairing concerns sampler noise, not new evidence."""
    return int.from_bytes(hashlib.sha256(("BatV13|" + label).encode()).digest()[:4], "little") % 2147483647


def offset_sha(values):
    return hashlib.sha256(np.asarray(values, dtype="<f8").tobytes(order="C")).hexdigest()


def load_v13(contract=None):
    require(sha(V13 / "run_expansion_models.py") == V13_SOURCE_SHA, "Frozen v13 model source changed")
    require(sha(V13 / "CONTRACT.json") == V13_CONTRACT_SHA, "Frozen v13 model contract changed")
    if contract is not None:
        require(contract["v13_source_code_sha256"] == V13_SOURCE_SHA and
                contract["v13_contract_sha256"] == V13_CONTRACT_SHA and
                contract["v13_design_manifest_sha256"] == V13_DESIGN_SHA,
                "v14 refers to another original v13 model")
    spec = importlib.util.spec_from_file_location("batvertical_v14_frozen_v13", V13 / "run_expansion_models.py")
    require(spec is not None and spec.loader is not None, "Cannot import frozen v13 producer")
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    require(runner.SOURCE_SHA == V13_SOURCE_SHA and tuple(runner.MODELS) == MODELS,
            "Imported v13 producer identity differs")
    return runner


def frozen_v13_design():
    payload = gzip.decompress(base64.b64decode((V13 / "design_manifest.json.gz.b64").read_bytes()))
    require(hashlib.sha256(payload).hexdigest() == V13_DESIGN_SHA, "Original frozen v13 design changed")
    return json.loads(payload)


def validate_sensitivity_manifest(design):
    base = frozen_v13_design()
    amended_metadata = {"schema_version", "status", "analysis_role", "builder_sha256", "design_document_sha256"}
    for name, value in base.items():
        if name not in amended_metadata:
            require(design[name] == value, "A preserved v13 design field changed: " + name)
    require(design["schema_version"] == "batverticaldb_v14_effort_sensitivity_design_v1" and
            design["status"] == "PRE_FIT_SOURCE_EFFORT_SENSITIVITY_FROZEN", "Wrong v14 design status")
    require(design["source_head_before_v14"] == V13_FINAL_COMMIT, "Baseline branch head changed")
    require(design["v13_reference"] == dict(source_code_sha256=V13_SOURCE_SHA,
                                            contract_sha256=V13_CONTRACT_SHA,
                                            design_manifest_sha256=V13_DESIGN_SHA,
                                            final_readback_commit=V13_FINAL_COMMIT),
            "Original v13 reference changed")
    sensitivity = design["effort_sensitivity"]
    require(sensitivity["scenario_ids"] == list(SCENARIOS) and
            [s["scenario_id"] for s in sensitivity["scenarios"]] == list(SCENARIOS),
            "Exactly both source-recorded alternatives are required")
    require(sensitivity["landscape_id"] == LANDSCAPE and
            sensitivity["nominal_effort_ratio"] == NOMINAL_RATIO and
            sensitivity["nominal_log_effort_offset"] == NOMINAL_OFFSET, "Nominal source effort changed")
    for key in ["refit_all_scenarios", "likelihood_and_test_prediction_offsets_both_updated",
                "alternatives_exhaust_source_recorded_list", "unchanged_likelihood_jobs_retained_as_controls",
                "no_new_independent_ecological_data"]:
        require(sensitivity[key] is True, "Required sensitivity policy changed: " + key)
    for key in ["posterior_reuse", "cohort_membership_changed", "archived_source_rows_modified",
                "outcome_based_choice_of_effort", "posterior_arrays_used_for_initialization"]:
        require(sensitivity[key] is False, "Prohibited sensitivity policy: " + key)
    require(sensitivity["seed_policy"] == "same_v13_fit_key_attempt_seeds" and
            sensitivity["seed_prefix"] == "BatV13|", "Paired sampler-seed policy changed")
    require([sensitivity[k] for k in ["model_fits_per_scenario", "cv_fits_per_scenario",
                                      "full_fits_per_scenario", "total_new_fits"]] == [144, 140, 4, 288],
            "Planned fit denominators changed")
    return sensitivity


def load_scenario_data(inp, design, scenario_id, runner=None):
    """Apply an audited offset vector, leaving the archived row dictionaries intact."""
    require(scenario_id in SCENARIOS, "Unknown effort scenario")
    sensitivity = validate_sensitivity_manifest(design)
    runner = runner or load_v13()
    data = runner.load_data(inp, design)
    changed_ids = [row["pair_id"] for row in data["rows"] if row["landscape_id"] == LANDSCAPE]
    require(changed_ids == sensitivity["changed_pair_ids"] and len(changed_ids) == 8,
            "Effort overlay is not the exact eight source rows")
    changed_index = [i for i, pid in enumerate(data["ids"]) if pid in set(changed_ids)]
    nominal = data["offset"].copy()
    require(offset_sha(nominal) == sensitivity["nominal_offset_vector_sha256"], "Nominal offset vector changed")
    for i in changed_index:
        row = data["rows"][i]
        require(float(row["effort_ratio"]) == NOMINAL_RATIO and
                float(row["log_effort_offset"]) == NOMINAL_OFFSET and
                json.loads(row["effort_ratio_alternatives"]) == [1, 5 / 7],
                "Archived Guaribas source convention changed")
    scenarios = {s["scenario_id"]: s for s in sensitivity["scenarios"]}
    for name, (numerator, denominator) in SCENARIOS.items():
        entry = scenarios[name]
        ratio = numerator / denominator
        value = math.log(ratio)
        expected = nominal.copy()
        expected[changed_index] = value
        require(entry["ratio_numerator"] == numerator and entry["ratio_denominator"] == denominator and
                entry["effort_ratio"] == ratio and entry["log_effort_offset"] == value and
                entry["offset_delta_from_nominal"] == value - NOMINAL_OFFSET and
                entry["changed_pair_ids"] == changed_ids and
                entry["offset_vector_sha256"] == offset_sha(expected),
                "Frozen numerical effort overlay differs: " + name)
    affected = sorted(job["tag"] for job in design["jobs"] if set(job["train_pair_ids"]) & set(changed_ids))
    unaffected = sorted(job["tag"] for job in design["jobs"] if not set(job["train_pair_ids"]) & set(changed_ids))
    require(affected == sensitivity["affected_cv_job_tags"] and
            unaffected == sensitivity["unaffected_cv_job_tags"] and
            len(affected) == 31 and len(unaffected) == 4, "Training-effect census changed")
    chosen = scenarios[scenario_id]
    data["offset"] = nominal.copy()
    data["offset"][changed_index] = chosen["log_effort_offset"]
    require(np.flatnonzero(data["offset"] != nominal).tolist() == changed_index,
            "The numerical overlay changed any row outside Guaribas")
    data["scenario_info"] = dict(chosen)
    return data


def validate_full_prerequisites(prerequisite_dir, data, design, pins):
    """Select authentic same-scenario full fits from a multi-worker artifact tree."""
    prerequisite_dir = Path(prerequisite_dir)
    for label in MODELS:
        key = f"full_{label}_all109"
        candidates = []
        for path in prerequisite_dir.rglob(key + ".json"):
            meta = json.loads(path.read_text())
            require(meta.get("scenario_id") in SCENARIOS, "Unlabelled or unknown full-prerequisite scenario")
            if meta["scenario_id"] == pins["scenario_id"]:
                candidates.append((path, meta))
        require(len(candidates) == 1, "Expected one same-scenario full prerequisite: " + key)
        path, meta = candidates[0]
        require(meta["state"] == "completed" and meta["kind"] == "full" and
                meta["model"] == label and meta["fit_key"] == key, "Full prerequisite identity differs: " + key)
        require(meta["train_pair_ids"] == data["ids"] and meta["test_pair_ids"] == data["ids"] and
                meta["fold_ids"] == [] and meta["modes"] == [], "Full prerequisite roster differs: " + key)
        require(meta["taxon_keys"] == data["keys"] and meta["landscapes"] == data["forests"],
                "Full prerequisite numerical index differs: " + key)
        require(meta["posterior_npz"] == key + ".npz" and len(meta["posterior_npz_sha256"]) == 64,
                "Full prerequisite posterior reference differs: " + key)
        require(type(meta["diagnostics"]["passed"]) is bool and meta["diagnostics"]["passed"] and
                all(meta.get(k) == v for k, v in pins.items()), "Full diagnostic/provenance gate: " + key)
        require(meta["fresh_warmup"] is True and meta["posterior_reused"] is False and
                meta["all_latent_effects_saved"] is True, "Full prerequisite was not a fresh fit: " + key)
        require(1 <= len(meta["attempts"]) <= 2, "Invalid full prerequisite attempt count")
        for i, attempt in enumerate(meta["attempts"]):
            require(attempt["config"] == SCHEDULE[i] and
                    attempt["seed"] == seed(key + "|attempt" + str(i)), "Full prerequisite schedule or seed differs")
            if i < len(meta["attempts"]) - 1:
                require(attempt["diagnostics"]["passed"] is False, "Repair attempted after a passing initial fit")
        posterior = path.with_suffix(".npz")
        if posterior.exists():
            require(sha(posterior) == meta["posterior_npz_sha256"], "Full prerequisite posterior changed: " + key)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--design-manifest", type=Path, default=HERE / "design_manifest.json")
    parser.add_argument("--contract", type=Path, default=HERE / "CONTRACT.json")
    parser.add_argument("--scenario", choices=list(SCENARIOS), required=True)
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--stage", choices=["prior", "full", "cv", "all"], default="all")
    parser.add_argument("--models", default="B,T,D,TD")
    parser.add_argument("--shard", type=int, default=0)
    parser.add_argument("--shards", type=int, default=1)
    parser.add_argument("--full-prerequisite-dir", type=Path)
    args = parser.parse_args()
    require(0 <= args.shard < args.shards, "Invalid shard")
    contract = json.loads(args.contract.read_text())
    require(sha(Path(__file__)) == contract["source_code_sha256"], "Frozen v14 adapter changed")
    require(sha(args.design_manifest) == contract["design_manifest_sha256"], "Frozen v14 design changed")
    require(sha(HERE / "prepare_effort_sensitivity.py") == contract["prepare_code_sha256"], "Frozen v14 builder changed")
    require(contract["scenario_ids"] == list(SCENARIOS), "Contract alternatives differ")
    require(tuple(contract["models"]) == MODELS and contract["sampling_schedule"] == SCHEDULE and
            contract["chains"] == 4, "Frozen models or sampling policy differ")
    design = json.loads(args.design_manifest.read_text())
    require(design["builder_sha256"] == contract["prepare_code_sha256"], "Design builder pin differs")
    runner = load_v13(contract)
    base = runner.load_base(contract)
    require(sha(HERE.parent / "v10" / "requirements.txt") == contract["requirements_sha256"],
            "Frozen runtime requirements changed")
    data = load_scenario_data(args.input_dir, design, args.scenario, runner=runner)
    runner.validate_jobs(data, design)
    pins = dict(source_code_sha256=SOURCE_SHA, contract_sha256=sha(args.contract),
                design_manifest_sha256=sha(args.design_manifest),
                scenario_id=args.scenario,
                scenario_effort_ratio=data["scenario_info"]["effort_ratio"],
                scenario_offset_sha256=offset_sha(data["offset"]),
                model_source_code_sha256=V13_SOURCE_SHA)
    versions = dict(python=platform.python_version(), numpy=np.__version__, scipy=runner.scipy.__version__,
                    jax=runner.jax.__version__, numpyro=runner.numpyro.__version__,
                    arviz=runner.az.__version__, x64=bool(runner.jax.config.jax_enable_x64))
    require(all(versions.get(k) == v for k, v in contract["runtime_versions"].items()), "Frozen runtime differs")
    require(".".join(versions["python"].split(".")[:2]) == contract["python_major_minor"], "Python major/minor differs")
    selected_models = args.models.split(",")
    require(len(selected_models) == len(set(selected_models)) and bool(selected_models) and
            set(selected_models) <= set(MODELS), "Invalid model selection")
    out = args.result_dir.resolve()
    (out / "fits").mkdir(parents=True, exist_ok=True)
    prior_path = out / "prior_predictive.json"
    if prior_path.exists():
        old = json.loads(prior_path.read_text())
        require(all(old.get(k) == v for k, v in pins.items()), "Prior provenance differs on resume")
        require(old["implementation_checks"]["passed"] is True, "Prior numerical gate failed")
    else:
        prior = runner.prior_predictive(data, base, pins)
        dump(prior_path, prior)
        emit(event="PRIOR_COMPLETE", scenario=args.scenario, status=prior["status"],
             implementation_checks=prior["implementation_checks"])
    dump(out / "runtime.json", versions)
    if args.stage == "prior":
        return
    jobs = sorted(design["jobs"], key=lambda job: job["tag"])
    selected = [job for i, job in enumerate(jobs) if i % args.shards == args.shard]
    keys = ([f"full_{model}_all109" for model in selected_models]
            if args.stage in ["full", "all"] else [])
    if args.stage in ["cv", "all"]:
        keys += [f"cv_{model}_{job['tag']}" for job in selected for model in selected_models]
    receipt = dict(status="RUNNING", selected_fit_keys=keys, stage=args.stage,
                   models=selected_models, shard=args.shard, shards=args.shards,
                   completed_fit_keys=[], versions=versions, **pins)
    receipt_path = out / "execution_receipt.json"
    if receipt_path.exists():
        old = json.loads(receipt_path.read_text())
        require(all(old.get(k) == receipt[k] for k in ["selected_fit_keys", "stage", "models", "shard", "shards", *pins]),
                "Execution ownership changed")
    require({p.stem for p in (out / "fits").glob("*.json")} <= set(keys), "Unexpected result owner")
    dump(receipt_path, receipt)
    dump(out / "job_manifest.json", dict(jobs=selected, selected_fit_keys=keys, **pins))
    samplers = {}

    def fit(label, job, kind):
        key = f"{kind}_{label}_{job['tag']}"
        meta_path = out / "fits" / (key + ".json")
        if meta_path.exists():
            old = json.loads(meta_path.read_text())
            require(all(old.get(k) == v for k, v in pins.items()), "Fit provenance changed")
            require(old["state"] == "completed" and old["kind"] == kind and old["model"] == label and
                    old["fit_key"] == key, "Fit identity differs on resume")
            require(type(old["diagnostics"]["passed"]) is bool, "Fit diagnostic flag is not boolean")
            require(old["posterior_npz"] == key + ".npz", "Unexpected posterior metadata path")
            require(old["train_pair_ids"] == job["train_pair_ids"] and
                    old["test_pair_ids"] == job["test_pair_ids"], "Fit membership changed")
            require(old["fold_ids"] == job["fold_ids"] and old["modes"] == job.get("modes", []),
                    "Fit fold metadata differs on resume")
            require(old["fresh_warmup"] is True and old["posterior_reused"] is False,
                    "The scenario was not freshly fitted")
            require(sha(meta_path.with_suffix(".npz")) == old["posterior_npz_sha256"], "Posterior changed")
            emit(event="FIT_RESUME", scenario=args.scenario, fit_key=key, passed=old["diagnostics"]["passed"])
            return old
        model_args, scaling = runner.transform(data, job["train_pair_ids"])
        test_ix = [data["ids"].index(pid) for pid in job["test_pair_ids"]]
        attempts = []
        for attempt, config in enumerate(contract["sampling_schedule"]):
            cache = (label, attempt)
            if cache not in samplers:
                kernel = runner.NUTS(runner.make_model(label, base), target_accept_prob=config["target_accept"],
                                     max_tree_depth=12, init_strategy=runner.init_to_median(num_samples=15))
                samplers[cache] = runner.MCMC(kernel, num_warmup=config["warmup"], num_samples=config["draws"],
                                               num_chains=4, chain_method="vectorized", progress_bar=False,
                                               jit_model_args=True)
            mc = samplers[cache]
            mc.post_warmup_state = None
            random_seed = seed(key + "|attempt" + str(attempt))
            require(random_seed == runner.seed(key + "|attempt" + str(attempt)), "Original sampler seed differs")
            emit(event="FIT_START", scenario=args.scenario, fit_key=key, attempt=attempt + 1,
                 seed=random_seed, config=config)
            start = time.monotonic()
            mc.run(runner.jax.random.PRNGKey(random_seed), *model_args,
                   extra_fields=("energy", "diverging", "num_steps", "accept_prob"))
            samples = {k: np.asarray(v) for k, v in mc.get_samples(group_by_chain=True).items()}
            extras = {k: np.asarray(v) for k, v in mc.get_extra_fields(group_by_chain=True).items()}
            require(all(np.isfinite(value).all() for value in samples.values()), "Nonfinite posterior")
            diagnostics = base.diagnostics(samples, extras)
            attempts.append(dict(attempt=attempt + 1, seed=random_seed, config=config,
                                 elapsed_seconds=time.monotonic() - start, diagnostics=diagnostics))
            dump(out / "attempts" / (key + f"_attempt{attempt + 1}.json"), attempts[-1])
            emit(event="FIT_DIAGNOSTICS", scenario=args.scenario, fit_key=key, attempt=attempt + 1,
                 seconds=round(attempts[-1]["elapsed_seconds"], 2), diagnostics=diagnostics)
            if diagnostics["passed"]:
                break
        saved = dict(samples)
        saved["eta"] = samples["eta"][:, :, test_ix]
        saved["p"] = samples["p"][:, :, test_ix]
        saved["test_pair_ids"] = np.array(job["test_pair_ids"])
        saved.update({k: extras[k] for k in ["energy", "diverging", "num_steps", "accept_prob"]})
        posterior_path = meta_path.with_suffix(".npz")
        np.savez_compressed(posterior_path, **saved)
        names = [name for name in ["alpha", "sigma_landscape", "sigma_phylo", "sigma_species", "beta", "theta_diet", "rho"]
                 if name in samples]
        metadata = dict(state="completed", model=label, kind=kind, fit_key=key,
                        train_pair_ids=job["train_pair_ids"], test_pair_ids=job["test_pair_ids"],
                        fold_ids=job["fold_ids"], modes=job.get("modes", []),
                        posterior_npz=posterior_path.name, posterior_npz_sha256=sha(posterior_path),
                        diagnostics=diagnostics, attempts=attempts, scaling=scaling,
                        main_parameter_names=names, taxon_keys=data["keys"], landscapes=data["forests"],
                        all_24_latent_species=True, shared_landscape_effect=True,
                        heldout_outcomes_physically_replaced_by_zero=True,
                        fresh_warmup=True, all_latent_effects_saved=True, posterior_reused=False,
                        sampler_seed_policy="same_v13_fit_key_attempt_seeds",
                        scenario_affected_train_rows=len(set(job["train_pair_ids"]) & set(design["effort_sensitivity"]["changed_pair_ids"])),
                        scenario_affected_test_rows=len(set(job["test_pair_ids"]) & set(design["effort_sensitivity"]["changed_pair_ids"])),
                        versions=versions, **pins)
        dump(meta_path, metadata)
        emit(event="FIT_DONE", scenario=args.scenario, fit_key=key, passed=diagnostics["passed"])
        return metadata

    if args.stage in ["full", "all"]:
        full = dict(tag="all109", train_pair_ids=data["ids"], test_pair_ids=data["ids"], fold_ids=[], modes=[])
        for label in selected_models:
            metadata = fit(label, full, "full")
            receipt["completed_fit_keys"].append(metadata["fit_key"])
            dump(receipt_path, receipt)
    if args.stage in ["cv", "all"]:
        prerequisite_dir = args.full_prerequisite_dir or out / "fits"
        validate_full_prerequisites(prerequisite_dir, data, design, pins)
        for job in selected:
            for label in selected_models:
                metadata = fit(label, job, "cv")
                receipt["completed_fit_keys"].append(metadata["fit_key"])
                dump(receipt_path, receipt)
    all_meta = [json.loads((out / "fits" / (key + ".json")).read_text()) for key in keys]
    receipt["all_diagnostics_passed"] = all(meta["diagnostics"]["passed"] for meta in all_meta)
    receipt["status"] = ("COMPLETE_ALL_DIAGNOSTICS_PASSED" if receipt["all_diagnostics_passed"]
                         else "COMPLETE_WITH_DIAGNOSTIC_FAILURES")
    receipt["completed_fit_keys"] = keys
    receipt["failed_fit_keys"] = [meta["fit_key"] for meta in all_meta if not meta["diagnostics"]["passed"]]
    dump(receipt_path, receipt)
    emit(event="REQUESTED_STAGE_COMPLETED", scenario=args.scenario, status=receipt["status"], fits=len(keys))
    if not receipt["all_diagnostics_passed"]:
        # A diagnostic failure must block dependent Actions jobs.  Failed fits
        # and their prespecified repair attempts are retained above.
        raise SystemExit(2)


if __name__ == "__main__":
    main()
