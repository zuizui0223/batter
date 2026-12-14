#!/usr/bin/env python3
"""Fresh wing/acoustic block fits on the frozen 109-row design and three efforts.

DW adds four wing coefficients and diet; DA adds one acoustic coefficient and
diet. The SHA-pinned v13 data, transformations and v10 PMF/diagnostics are
imported unchanged. All hierarchy terms remain. All six full fits must pass
before any CV. Every scenario is independently refitted from fresh warmup;
BatV15 fit/attempt seeds are shared across effort scenarios, not with baselines.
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
MODELS = ("DW", "DA")
TRAITS = ["log_FL", "log_LD3_FL", "log_LD5_FL", "log_AR", "log_PF"]
MODEL_TRAIT_INDICES = {"DW": [0, 1, 2, 3], "DA": [4]}
MODEL_TRAIT_COLUMNS = {m: [TRAITS[i] for i in ix] for m, ix in MODEL_TRAIT_INDICES.items()}
SCENARIOS = {"nominal_6_7": (6, 7), "ratio_1": (1, 1), "ratio_5_7": (5, 7)}
SEED_POLICY = "same_v15_fit_key_attempt_seeds"
SEED_PREFIX = "BatV15|"
PRIOR_SEED = 20261215
PRIOR_DRAWS = 6000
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
    """A v15 fit/attempt seed shared by effort scenarios; no baseline coupling."""
    return int.from_bytes(hashlib.sha256((SEED_PREFIX + label).encode()).digest()[:4], "little") % 2147483647


def offset_sha(values):
    return hashlib.sha256(np.asarray(values, dtype="<f8").tobytes(order="C")).hexdigest()


def load_v13(contract=None):
    require(sha(V13 / "run_expansion_models.py") == V13_SOURCE_SHA, "Frozen v13 model source changed")
    require(sha(V13 / "CONTRACT.json") == V13_CONTRACT_SHA, "Frozen v13 model contract changed")
    if contract is not None:
        require(contract["v13_source_code_sha256"] == V13_SOURCE_SHA and
                contract["v13_contract_sha256"] == V13_CONTRACT_SHA and
                contract["v13_design_manifest_sha256"] == V13_DESIGN_SHA,
                "v15 refers to another original v13 model")
    spec = importlib.util.spec_from_file_location("batvertical_v15_frozen_v13", V13 / "run_expansion_models.py")
    require(spec is not None and spec.loader is not None, "Cannot import frozen v13 producer")
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    require(runner.SOURCE_SHA == V13_SOURCE_SHA and tuple(runner.MODELS) == ("B", "T", "D", "TD"),
            "Imported v13 producer identity differs")
    return runner


def frozen_v13_design():
    payload = gzip.decompress(base64.b64decode((V13 / "design_manifest.json.gz.b64").read_bytes()))
    require(hashlib.sha256(payload).hexdigest() == V13_DESIGN_SHA, "Original frozen v13 design changed")
    return json.loads(payload)


def validate_trait_manifest(design):
    base = frozen_v13_design()
    amended = {"schema_version", "status", "date_jst", "analysis_role", "builder_sha256",
               "design_document_sha256", "models", "model_definitions", "contrasts", "counts",
               "ownership_policy", "secondary_evaluation", "limits", "jobs"}
    for name, value in base.items():
        if name not in amended:
            require(design[name] == value, "A preserved v13 design field changed: " + name)
    require(design["schema_version"] == "batverticaldb_v15_trait_blocks_design_v1" and
            design["status"] == "PRE_FIT_TRAIT_BLOCK_ABLATION_FROZEN", "Wrong v15 design status")
    require(design["limits"][:len(base["limits"])] == base["limits"], "Original scientific limitations removed")
    require(len(design["jobs"]) == len(base["jobs"]) == 35, "Training job count changed")
    for job, original in zip(design["jobs"], base["jobs"]):
        require(set(job) == set(original) and job["models"] == list(MODELS), "Job model ownership changed")
        require({k: v for k, v in job.items() if k != "models"} ==
                {k: v for k, v in original.items() if k != "models"}, "Training job scientific fields changed")
    for name in ["cohort", "candidate_panel_folds", "supported_panel_folds", "unsupported_panel_folds",
                 "unique_training_jobs"]:
        require(design["counts"][name] == base["counts"][name], "Frozen cohort/fold count changed: " + name)
    require(tuple(design["models"]) == MODELS, "Only the two new trait-block models may be fitted")
    blocks = design["trait_blocks"]
    require(blocks["model_trait_columns"] == MODEL_TRAIT_COLUMNS and
            blocks["model_trait_indices"] == MODEL_TRAIT_INDICES, "Trait block membership changed")
    require(blocks["scenario_ids"] == list(SCENARIOS) and
            [s["scenario_id"] for s in blocks["scenarios"]] == list(SCENARIOS), "Effort scenario roster changed")
    require(blocks["seed_policy"] == SEED_POLICY and blocks["seed_prefix"] == SEED_PREFIX,
            "Frozen v15 seed policy changed")
    require(blocks["prior_predictive_seed"] == PRIOR_SEED and blocks["prior_predictive_draws"] == PRIOR_DRAWS,
            "Frozen prior-predictive policy changed")
    require([blocks[k] for k in ["model_fits_per_scenario", "cv_fits_per_scenario",
                                "full_fits_per_scenario", "total_new_fits"]] == [72, 70, 2, 216],
            "Planned fit counts changed")
    require(blocks["posterior_reuse"] is False and
            blocks["posterior_arrays_used_for_initialization"] is False,
            "Old posterior reuse or initialization is prohibited")
    require(blocks["all_full_fits_required_before_any_cv"] == 6 and
            blocks["block_dimension"] == {"DW": 4, "DA": 1}, "Execution gate or block dimension changed")
    for name in ["refit_all_scenarios", "likelihood_and_test_prediction_offsets_both_updated",
                 "no_new_independent_ecological_data", "drop_column_by_refitting_not_posterior_zeroing",
                 "common_original_five_column_training_scalers"]:
        require(blocks[name] is True, "Required trait-block policy changed: " + name)
    for name in ["archived_source_rows_modified", "cohort_membership_changed", "outcome_based_choice_of_effort"]:
        require(blocks[name] is False, "Prohibited trait-block policy: " + name)
    return blocks


def load_scenario_data(inp, design, scenario_id, runner=None):
    """Audit all three offsets while preserving every archived row dictionary."""
    require(scenario_id in SCENARIOS, "Unknown effort scenario")
    blocks = validate_trait_manifest(design)
    runner = runner or load_v13()
    data = runner.load_data(inp, design)
    overlay_ids = [r["pair_id"] for r in data["rows"] if r["landscape_id"] == LANDSCAPE]
    require(overlay_ids == blocks["overlay_pair_ids"] and len(overlay_ids) == 8,
            "Effort overlay is not the exact eight source rows")
    overlay_index = [i for i, pid in enumerate(data["ids"]) if pid in set(overlay_ids)]
    nominal = data["offset"].copy()
    require(offset_sha(nominal) == blocks["nominal_offset_vector_sha256"], "Nominal offset vector changed")
    for i in overlay_index:
        row = data["rows"][i]
        require(float(row["effort_ratio"]) == NOMINAL_RATIO and
                float(row["log_effort_offset"]) == NOMINAL_OFFSET and
                json.loads(row["effort_ratio_alternatives"]) == [1, 5 / 7],
                "Archived Guaribas effort convention changed")
    entries = {s["scenario_id"]: s for s in blocks["scenarios"]}
    for name, (numerator, denominator) in SCENARIOS.items():
        entry = entries[name]
        ratio = numerator / denominator
        value = math.log(ratio)
        expected = nominal.copy()
        expected[overlay_index] = value
        changed = [data["ids"][i] for i in np.flatnonzero(expected != nominal)]
        require(entry["ratio_numerator"] == numerator and entry["ratio_denominator"] == denominator and
                entry["effort_ratio"] == ratio and entry["log_effort_offset"] == value and
                entry["offset_delta_from_nominal"] == value - NOMINAL_OFFSET and
                entry["overlay_pair_ids"] == overlay_ids and entry["changed_pair_ids"] == changed and
                entry["offset_vector_sha256"] == offset_sha(expected),
                "Frozen numerical effort overlay differs: " + name)
        require(len(changed) == (0 if name == "nominal_6_7" else 8), "Unexpected changed-offset count")
    affected = sorted(j["tag"] for j in design["jobs"] if set(j["train_pair_ids"]) & set(overlay_ids))
    unaffected = sorted(j["tag"] for j in design["jobs"] if not set(j["train_pair_ids"]) & set(overlay_ids))
    require(affected == blocks["affected_cv_job_tags"] and
            unaffected == blocks["unaffected_cv_job_tags"] and len(affected) == 31 and len(unaffected) == 4,
            "Training-effect census changed")
    chosen = entries[scenario_id]
    data["offset"] = nominal.copy()
    data["offset"][overlay_index] = chosen["log_effort_offset"]
    require(offset_sha(data["offset"]) == chosen["offset_vector_sha256"], "Chosen offset differs")
    data["scenario_info"] = dict(chosen)
    return data


def make_model(label, base, runner=None):
    """The v13 TD hierarchy, with exactly four wing or one acoustic coefficients."""
    require(label in MODELS, "Unknown trait-block model")
    runner = runner or load_v13()
    numpyro, dist, jnp, jax = runner.numpyro, runner.dist, runner.jnp, runner.jax
    indices = tuple(MODEL_TRAIT_INDICES[label])
    def model(X, P, offset, N, U, mask, si, fi, chol):
        alpha = numpyro.sample("alpha", dist.Normal(0, 2))
        sl = numpyro.sample("sigma_landscape", dist.HalfNormal(1))
        zl = numpyro.sample("z_landscape", dist.Normal(0, 1).expand([13]).to_event(1))
        sp = numpyro.sample("sigma_phylo", dist.HalfNormal(1))
        ss = numpyro.sample("sigma_species", dist.HalfNormal(1))
        zp = numpyro.sample("z_phylo", dist.Normal(0, 1).expand([24]).to_event(1))
        zs = numpyro.sample("z_species", dist.Normal(0, 1).expand([24]).to_event(1))
        eta = offset + alpha + sl*zl[fi] + (sp*(chol@zp) + ss*zs)[si]
        beta = numpyro.sample("beta", dist.Normal(0, 1).expand([len(indices)]).to_event(1))
        eta = eta + X[:, indices]@beta
        theta = numpyro.sample("theta_diet", dist.Normal(0, 1))
        eta = eta + theta*P
        rho = numpyro.sample("rho", dist.Beta(1, 4))
        logk = jnp.log1p(-rho) - jnp.log(rho)
        aa = jnp.exp(jax.nn.log_sigmoid(eta) + logk)
        bb = jnp.exp(jax.nn.log_sigmoid(-eta) + logk)
        numpyro.deterministic("eta", eta)
        numpyro.deterministic("p", jax.nn.sigmoid(eta))
        numpyro.factor("obs", jnp.sum(jnp.where(mask, base.beta_binomial_logpmf(U, N, aa, bb), 0.)))
    return model


def implementation_checks(data, base, runner=None):
    """Check new parameter dimensions, nesting, unused predictors and leakage."""
    runner = runner or load_v13()
    jnp = runner.jnp
    inherited = runner.implementation_checks(data, base)
    train = [r["pair_id"] for r in data["rows"] if r["landscape_id"] != "Amana"]
    args, _ = runner.transform(data, train)
    common = dict(alpha=.2, sigma_landscape=.5, z_landscape=jnp.linspace(-.4, .4, 13),
                  sigma_phylo=.6, sigma_species=.3, z_phylo=jnp.linspace(-.2, .2, 24),
                  z_species=jnp.linspace(-.3, .3, 24), rho=.2, theta_diet=.31)
    _, dtrace = runner.log_density(runner.make_model("D", base), args, {}, common)
    records = {}
    for label in MODELS:
        indices = MODEL_TRAIT_INDICES[label]
        beta = jnp.linspace(.17, .43, len(indices))
        params = dict(common, beta=beta)
        density, trace = runner.log_density(make_model(label, base, runner), args, {}, params)
        padded = np.zeros(5); padded[indices] = np.asarray(beta)
        _, tdtrace = runner.log_density(runner.make_model("TD", base), args, {}, dict(common, beta=jnp.asarray(padded)))
        eta_error = float(np.max(abs(np.asarray(trace["eta"]["value"] - tdtrace["eta"]["value"]))))
        require(eta_error < 1e-12, "Selected-block eta differs from padded TD: " + label)
        _, zero_trace = runner.log_density(make_model(label, base, runner), args, {}, dict(common, beta=jnp.zeros(len(indices))))
        zero_error = float(np.max(abs(np.asarray(zero_trace["eta"]["value"] - dtrace["eta"]["value"]))))
        require(zero_error == 0, "Trait block does not nest D at zero: " + label)
        changed_args = list(args)
        unused = [i for i in range(5) if i not in indices]
        changed_x = np.asarray(args[0]).copy(); changed_x[:, unused] += 17.3
        changed_args[0] = jnp.asarray(changed_x)
        changed_density, changed_trace = runner.log_density(make_model(label, base, runner), tuple(changed_args), {}, params)
        unused_error = float(abs(density-changed_density))
        require(unused_error == 0 and np.array_equal(trace["eta"]["value"], changed_trace["eta"]["value"]),
                "Unused columns affect model: " + label)
        aa = list(args); aa[3] = jnp.asarray(data["N"]); aa[4] = jnp.asarray(data["U"])
        bb = list(aa); bb[3] = jnp.where(aa[5], aa[3], aa[3]+13); bb[4] = jnp.where(aa[5], aa[4], 0)
        la, _ = runner.log_density(make_model(label, base, runner), tuple(aa), {}, params)
        lb, _ = runner.log_density(make_model(label, base, runner), tuple(bb), {}, params)
        leakage = float(abs(la-lb)); require(leakage == 0, "Heldout U/N affect likelihood: " + label)
        require(tuple(trace["beta"]["value"].shape) == (len(indices),), "Wrong beta dimension")
        for name, size in [("z_landscape", 13), ("z_phylo", 24), ("z_species", 24)]:
            require(tuple(trace[name]["value"].shape) == (size,), "Latent effects missing: " + name)
        records[label] = dict(beta_dimensions=len(indices), active_trait_columns=MODEL_TRAIT_COLUMNS[label],
                              heldout_count_and_total_logdensity_change=leakage,
                              padded_td_max_eta_error=eta_error, zero_block_d_max_eta_error=zero_error,
                              unused_trait_logdensity_change=unused_error, all_latent_effects_present=True)
    return dict(passed=True, inherited_v13_checks=inherited, trait_block_checks=records)


def prior_predictive(data, base, pins, runner=None):
    runner = runner or load_v13()
    args, _ = runner.transform(data, data["ids"])
    X, P = np.asarray(args[0]), np.asarray(args[1])
    rng = np.random.default_rng(PRIOR_SEED)
    alpha = rng.normal(0, 2, PRIOR_DRAWS)
    sl, sp, ss = abs(rng.normal(size=(3, PRIOR_DRAWS)))
    zl = rng.normal(size=(PRIOR_DRAWS, 13)); zp = rng.normal(size=(PRIOR_DRAWS, 24))
    zs = rng.normal(size=(PRIOR_DRAWS, 24)); beta = rng.normal(size=(PRIOR_DRAWS, 5))
    theta = rng.normal(size=PRIOR_DRAWS); rho = rng.beta(1, 4, PRIOR_DRAWS); kappa = (1-rho)/rho
    origin = data["offset"] + alpha[:, None] + (sl[:, None]*zl)[:, data["fi"]] + (sp[:, None]*(zp@data["chol"].T)+ss[:, None]*zs)[:, data["si"]]
    records = []
    for label in MODELS:
        indices = MODEL_TRAIT_INDICES[label]
        eta = origin + beta[:, indices]@X[:, indices].T + theta[:, None]*P
        p = runner.expit(eta)
        aa = np.exp(-np.logaddexp(0., -eta) + np.log(kappa)[:, None])
        bb = np.exp(-np.logaddexp(0., eta) + np.log(kappa)[:, None])
        q = rng.beta(aa, bb); u = rng.binomial(data["N"], q)
        require(np.isfinite(p).all() and (u >= 0).all() and (u <= data["N"]).all(), "Invalid prior predictive")
        records.append(dict(model=label, draws=PRIOR_DRAWS, active_trait_columns=MODEL_TRAIT_COLUMNS[label],
                            probability_quantiles=np.quantile(p, [.005, .025, .5, .975, .995]).tolist(),
                            probability_below_001=float((p < .001).mean()), probability_above_999=float((p > .999).mean()),
                            all_lower_fraction=float((u == 0).mean()), all_upper_fraction=float((u == data["N"]).mean()), finite=True))
    return dict(status="PASSED_NUMERICAL_AND_BROAD_PRIOR_SUPPORT", models=records,
                implementation_checks=implementation_checks(data, base, runner), **pins,
                prior_amended=False, observed_upper_counts_used_for_prior_tuning=False,
                assessment="Original priors retained for included coefficients; no outcome-based calibration.",
                seed=PRIOR_SEED)


def validate_diagnostic_pass(diagnostic):
    """Verify a passing flag against every unchanged numeric threshold."""
    require(diagnostic.get("passed") is True and diagnostic.get("failure_reasons") == [], "Diagnostic gate did not pass")
    fields = ["max_rhat", "predictive_max_rhat", "min_bulk_ess", "min_tail_ess",
              "predictive_min_bulk_ess", "predictive_min_tail_ess"]
    values = [diagnostic[name] for name in fields]
    bfmi = diagnostic["bfmi_by_chain"]
    require(len(bfmi) == 4 and np.isfinite(values + bfmi).all(), "Nonfinite/invalid diagnostics")
    require(max(values[:2]) < 1.01 and min(values[2:]) >= 400 and
            diagnostic["divergences"] == 0 and min(bfmi) >= .3, "Passing diagnostic flag contradicts thresholds")


def validate_attempts(meta):
    attempts = meta["attempts"]
    require(1 <= len(attempts) <= 2, "Invalid attempt count")
    for i, attempt in enumerate(attempts):
        require(attempt["attempt"] == i + 1 and attempt["config"] == SCHEDULE[i] and
                attempt["seed"] == seed(meta["fit_key"] + "|attempt" + str(i)), "Attempt schedule or seed differs")
        require(type(attempt["diagnostics"]["passed"]) is bool, "Attempt gate is not boolean")
        if i < len(attempts)-1:
            require(attempt["diagnostics"]["passed"] is False, "Repair attempted after a passing initial fit")
    require(meta["diagnostics"] == attempts[-1]["diagnostics"], "Final diagnostics differ from the saved final attempt")
    if meta["diagnostics"]["passed"]:
        validate_diagnostic_pass(meta["diagnostics"])


def validate_full_prerequisites(prerequisite_dir, data, design, pins):
    """Require all six authentic full fits before any scenario's CV may run."""
    entries = {s["scenario_id"]: s for s in design["trait_blocks"]["scenarios"]}
    common_pins = {k: v for k, v in pins.items() if k not in ["scenario_id", "scenario_effort_ratio", "scenario_offset_sha256"]}
    paths = [p for p in Path(prerequisite_dir).rglob("full_*.json") if p.parent.name == "fits"]
    require(len(paths) == 6, "Expected exactly all six full prerequisites")
    owners = set()
    for path in paths:
        meta = json.loads(path.read_text())
        scenario, label = meta["scenario_id"], meta["model"]
        require(scenario in SCENARIOS and label in MODELS, "Unknown full prerequisite owner")
        owner = scenario + "|" + label
        require(owner not in owners, "Duplicate full prerequisite owner")
        owners.add(owner)
        key = f"full_{label}_all109"
        require(path.stem == key and meta["state"] == "completed" and meta["kind"] == "full" and meta["fit_key"] == key,
                "Full prerequisite identity differs: " + owner)
        require(meta["train_pair_ids"] == data["ids"] and meta["test_pair_ids"] == data["ids"] and
                meta["fold_ids"] == [] and meta["modes"] == [], "Full prerequisite roster differs: " + owner)
        require(meta["taxon_keys"] == data["keys"] and meta["landscapes"] == data["forests"], "Full latent index differs")
        require(meta["active_trait_columns"] == MODEL_TRAIT_COLUMNS[label] and
                meta["active_trait_indices"] == MODEL_TRAIT_INDICES[label], "Full prerequisite trait block differs")
        require(all(meta.get(k) == v for k, v in common_pins.items()) and
                meta["scenario_effort_ratio"] == entries[scenario]["effort_ratio"] and
                meta["scenario_offset_sha256"] == entries[scenario]["offset_vector_sha256"], "Full prerequisite provenance differs")
        require(meta["sampler_seed_policy"] == SEED_POLICY and meta["fresh_warmup"] is True and
                meta["posterior_reused"] is False and meta["all_latent_effects_saved"] is True and
                meta["heldout_outcomes_physically_replaced_by_zero"] is True, "Full prerequisite fitting policy differs")
        validate_attempts(meta)
        validate_diagnostic_pass(meta["diagnostics"])
        posterior = path.with_suffix(".npz")
        require(meta["posterior_npz"] == key + ".npz" and posterior.is_file() and
                sha(posterior) == meta["posterior_npz_sha256"], "Full prerequisite posterior missing or changed")
    require(owners == {s + "|" + m for s in SCENARIOS for m in MODELS}, "Incomplete full prerequisite ownership")
    return dict(status="ALL_SIX_FULL_FITS_PASSED_BEFORE_CV", owners=sorted(owners),
                posterior_arrays_loaded=False, posterior_arrays_used_for_initialization=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--design-manifest", type=Path, default=HERE / "design_manifest.json")
    parser.add_argument("--contract", type=Path, default=HERE / "CONTRACT.json")
    parser.add_argument("--scenario", choices=list(SCENARIOS), required=True)
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--stage", choices=["prior", "full", "cv", "all"], default="all")
    parser.add_argument("--models", default="DW,DA")
    parser.add_argument("--shard", type=int, default=0)
    parser.add_argument("--shards", type=int, default=1)
    parser.add_argument("--full-prerequisite-dir", type=Path)
    args = parser.parse_args()
    require(0 <= args.shard < args.shards, "Invalid shard")
    contract = json.loads(args.contract.read_text())
    require(sha(Path(__file__)) == contract["source_code_sha256"], "Frozen v15 adapter changed")
    require(sha(args.design_manifest) == contract["design_manifest_sha256"], "Frozen v15 design changed")
    require(sha(HERE / "prepare_trait_blocks.py") == contract["prepare_code_sha256"], "Frozen v15 builder changed")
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
                model_source_code_sha256=SOURCE_SHA, base_model_source_code_sha256=V13_SOURCE_SHA)
    versions = dict(python=platform.python_version(), numpy=np.__version__, scipy=runner.scipy.__version__,
                    jax=runner.jax.__version__, numpyro=runner.numpyro.__version__,
                    arviz=runner.az.__version__, x64=bool(runner.jax.config.jax_enable_x64))
    require(all(versions.get(k) == v for k, v in contract["runtime_versions"].items()), "Frozen runtime differs")
    require(contract["seed_policy"] == SEED_POLICY, "Contract seed policy differs")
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
        prior = prior_predictive(data, base, pins, runner)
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
            require(old["active_trait_columns"] == MODEL_TRAIT_COLUMNS[label] and old["active_trait_indices"] == MODEL_TRAIT_INDICES[label], "Resume trait block changed")
            validate_attempts(old)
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
                kernel = runner.NUTS(make_model(label, base, runner), target_accept_prob=config["target_accept"],
                                     max_tree_depth=12, init_strategy=runner.init_to_median(num_samples=15))
                samplers[cache] = runner.MCMC(kernel, num_warmup=config["warmup"], num_samples=config["draws"],
                                               num_chains=4, chain_method="vectorized", progress_bar=False,
                                               jit_model_args=True)
            mc = samplers[cache]
            mc.post_warmup_state = None
            random_seed = seed(key + "|attempt" + str(attempt))
            emit(event="FIT_START", scenario=args.scenario, fit_key=key, attempt=attempt + 1,
                 seed=random_seed, config=config)
            start = time.monotonic()
            mc.run(runner.jax.random.PRNGKey(random_seed), *model_args,
                   extra_fields=("energy", "diverging", "num_steps", "accept_prob"))
            samples = {k: np.asarray(v) for k, v in mc.get_samples(group_by_chain=True).items()}
            extras = {k: np.asarray(v) for k, v in mc.get_extra_fields(group_by_chain=True).items()}
            require(all(np.isfinite(value).all() for value in samples.values()), "Nonfinite posterior")
            require(samples["beta"].shape[-1] == len(MODEL_TRAIT_INDICES[label]), "Wrong posterior beta dimension")
            diagnostics = base.diagnostics(samples, extras)
            if diagnostics["passed"]:
                validate_diagnostic_pass(diagnostics)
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
                        sampler_seed_policy=SEED_POLICY,
                        active_trait_columns=MODEL_TRAIT_COLUMNS[label], active_trait_indices=MODEL_TRAIT_INDICES[label],
                        scenario_affected_train_rows=len(set(job["train_pair_ids"]) & set(data["scenario_info"]["changed_pair_ids"])),
                        scenario_affected_test_rows=len(set(job["test_pair_ids"]) & set(data["scenario_info"]["changed_pair_ids"])),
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
        prerequisite_receipt = validate_full_prerequisites(prerequisite_dir, data, design, pins)
        dump(out / "full_prerequisite_receipt.json", dict(prerequisite_receipt, **pins))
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
