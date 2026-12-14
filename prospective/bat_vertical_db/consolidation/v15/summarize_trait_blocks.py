#!/usr/bin/env python3
"""Score every prespecified v15 trait-block fit against frozen D/TD references.

All 216 fresh fits must pass before releasing performance. The primary scorer
uses the pinned historical mixture-PMF implementation; no model is fitted here.
Every comparison uses identical target rows and forest/panel/row weights.
"""
from __future__ import annotations

import argparse
import collections
import copy
import datetime as dt
import hashlib
import importlib.util
import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.special import expit

HERE = Path(__file__).resolve().parent
V13, V14 = HERE.parent / "v13", HERE.parent / "v14"
NEW_MODELS = ("DW", "DA")
MODELS = ("D", "DW", "DA", "TD")
MODES = ("leave_landscape", "leave_landscape_and_panel_species", "leave_landscape_and_panel_genera")
TRAITS = ("log_FL", "log_LD3_FL", "log_LD5_FL", "log_AR", "log_PF")
ACTIVE = {"DW": (0, 1, 2, 3), "DA": (4,)}
SCENARIOS = {"nominal_6_7": (6, 7), "ratio_1": (1, 1), "ratio_5_7": (5, 7)}
BASELINE, FOREST = "nominal_6_7", "Guaribas_SEMA3"
GROUPS = ("all_forests", "guaribas", "other_forests")
CONTRASTS = (("wing_beyond_acoustics_and_diet", "DA", "TD", "primary"),
             ("acoustics_beyond_wing_and_diet", "DW", "TD", "primary"),
             ("wing_beyond_diet", "D", "DW", "secondary"),
             ("acoustics_beyond_diet", "D", "DA", "secondary"))
REFERENCE_CONTRAST = ("traits_beyond_diet", "D", "TD", "frozen_context_reference")
V13_SCORER_SHA = "76eb9477aac2d10ba4165f197faafe8e9ade341b41da8aa1e85bd71642206f7c"
V13_PRODUCER_SHA = "b9f3b09f6b858c2c7c9dde79e7b842af17738f964dcf6b987b36d8e1df0b14f7"
V13_VERIFIER_SHA = "1d6566b2bab677dbe7531f96a393cd30602cc50138fb93d190831654fc236813"
V13_CONTRACT_SHA = "1855ccc631b058a26e5f1a4cd128c99e61a12cf2ff9258717613cb799079e0dd"
V13_DESIGN_SHA = "a331469bcd60b6394fdb6b54be0a2f4f487e3b8aba55588927b0ecd4c9a52d92"
V14_SCORER_SHA = "18de192be00e083f3b03d43f71ae37eea193206e23e9cf9ec59d09ca025c31d4"
V14_VERIFIER_SHA = "d35b4960ac010be703d40a9142092283ee6425b4e7e9ed59467c1124c05dd756"
V14_PRODUCER_SHA = "cc27deef82ce8146d441af27c1981ff0ad6e1a90b8c3e727f3e91c021316ae34"
V14_CONTRACT_SHA = "73e16e286897e2321904bfe51524ef4c426b885d542ef369ab3d7c1c4b0aa3cf"
V14_DESIGN_SHA = "f15aa47be0c7815151f3924af1ca8dcf0af4744ca4a0fd14e1615e71e3b99a60"
SCHEDULE = [{"warmup": 1500, "draws": 1000, "target_accept": 0.95},
            {"warmup": 2500, "draws": 2000, "target_accept": 0.99}]
RUNTIME_SCALING_FIELDS = ("trait_mean", "trait_sd", "plant_fraction_mean", "plant_fraction_sd",
                          "trait_scaling_keys", "forest_scaling_landscapes")
CORE_DESIGN_FIELDS = ("cohort", "data_file", "cohort_definition", "cohort_roster_sha256", "input_pins",
                     "output_pins", "response", "common_hierarchy", "diet_definition", "trait_columns",
                     "numerical_universe", "covariance", "frozen_rules", "priors", "sampling",
                     "diagnostic_gate", "scoring", "uncertainty", "prediction_rules", "support",
                     "folds", "unsupported_folds", "full_scaling_for_prior_or_full_fit_only")
TABLES = ("row_predictions.csv", "reference_row_predictions.csv", "model_scores.csv", "model_comparison.csv",
          "per_landscape_scores.csv", "per_landscape_comparisons.csv", "reference_model_comparison.csv",
          "parameters.csv", "diagnostics.csv", "fold_status.csv")
OUTPUTS = (*TABLES, "posterior_predictive_checks.json", "execution_completeness.json", "summary.json")


def require(ok, message):
    if not bool(ok):
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def unique(rows, fields):
    result = {tuple(r[f] for f in fields): r for r in rows}
    require(len(result) == len(rows), "Duplicate row identities: " + str(fields))
    return result

V13_REFERENCE_PINS = {'row_predictions.csv': 'b437ff478d93df9204140e05f08099a50a1b8ae6a73d69bbdfe66ab17bf8fb97', 'summary.json': 'd5761d8d1ac8464d66760160a4f8459b0e7479ab439c0bd6b3184591b2452ba4', 'model_comparison.csv': '327cbd868f06b4c35d03987b465d6575fc6d0e09682e3b4ca31fecc6d6d4aa1b', 'per_landscape_scores.csv': '4a01d9341e857b4b38756910e30c8600ff0ba8f6b507148499dce093c8ca24c4', 'per_landscape_comparisons.csv': '19800743832617581eb9a04360b4057e73861f4f28a210a534ccacc473b5c595', 'execution_completeness.json': 'f1f657e7048683582694522cd7bbb031e41bb8f98c20a47ec8d8a0f8e6510874', 'scoring_receipt.json': '5f8cdc2570c65e795822421c8e63918cf9fcbfba81aa1d005783bbdf4a6b4d64', 'numerical_readback.json': 'e9dd2cdcd5e7c4249bbe5bd54d20723e0a4d1a7b7fcf11294858cb3bc520ec8c'}
V14_REFERENCE_PINS = {'row_predictions.csv': 'ca783b4c2d0b91e582c75227d073057eba8958060d68a8118aa9262e4f022337', 'summary.json': 'fe84efe0a4553f7bbe5bc61e691afebadd6f680c8a3468b805cd0c63baff2e11', 'model_comparison.csv': 'f9d6f9e81bce793adae9b2082bd24e2ee28bc6221925b05b06fc38e48c74b38a', 'per_landscape_scores.csv': 'd9aed7360da7c1f4a9889183af9bbe380889750bdd8a4fc247fa533bc38da8a5', 'per_landscape_comparisons.csv': 'b7bae84f7eabda4e30bdacf6e9a503c241665508ddf6ff81d67fe8b471748fdd', 'execution_completeness.json': '9355dada20c11e820ff5515f49392792a640d5624d499c24814355f01657f115', 'scoring_receipt.json': 'a62b0b416a17f73886ce078a5325f9b4b8dfbb9eb46e185e59e1aea22c39ee0c', 'numerical_readback.json': 'f9f68ce8e2566eb9375ceadd277462c73207d13a46074448d6d1b8a35d946d7a'}

def verify_reference_chain(args, contract):
    """Bind every reused row to immutable primary and independent receipts."""
    proof = {}
    for version, folder, pins, source, verifier in (
            ("v13", args.v13_readback_dir, V13_REFERENCE_PINS, V13_SCORER_SHA, V13_VERIFIER_SHA),
            ("v14", args.v14_readback_dir, V14_REFERENCE_PINS, V14_SCORER_SHA, V14_VERIFIER_SHA)):
        require(contract[version + "_readback_pins"] == pins, "Fixed reference pin roster: " + version)
        for name, digest in pins.items():
            require(sha(folder / name) == digest, "Frozen reference bytes: " + version + "/" + name)
        score, independent, execution = (read_json(folder / name) for name in
                                         ("scoring_receipt.json", "numerical_readback.json", "execution_completeness.json"))
        checked = independent["checked_output_hashes" if version == "v13" else "verified_score_outputs"]
        require(score["scorer_sha256"] == source and independent["verifier_sha256"] == verifier,
                "Frozen reference implementation chain: " + version)
        for table in ("row_predictions.csv", "summary.json", "model_comparison.csv", "per_landscape_scores.csv",
                      "per_landscape_comparisons.csv", "execution_completeness.json"):
            require(score["outputs"][table] == checked[table] == pins[table], "Linked independent reference table: " + table)
        # The two pinned receipts bind their full manifests, including the old
        # cohort/matched-target tables. Do not substitute unpinned independent rows.
        for mapping in (score["outputs"], checked):
            for name, digest in mapping.items():
                require(Path(name).name == name and sha(folder / name) == digest,
                        "Reference receipt output changed: " + version + "/" + name)
        expected = 144 if version == "v13" else 288
        require(execution["expected_fits"] == execution["diagnostic_passed_fits"] == expected,
                "Complete historical diagnostic gate: " + version)
        if version == "v13":
            require(independent["status"] == "PASSED_INDEPENDENT_NUMERICAL_READBACK"
                    and independent["passed"] is True and independent["fits"] == 144
                    and independent["diagnostics_recomputed_all_fits"] is True,
                    "Historical v13 independent verification")
            require(independent["source_pins"] == score["source_pins"], "Historical v13 source chain")
        else:
            require(independent["status"] == "PASS_ALL_288_FITS_AND_PAIRED_EFFORT_SCORES"
                    and independent["fits_verified"] == 288
                    and independent["producer_pins"] == score["producer_pins"]
                    and independent["baseline_reference_pins"] == V13_REFERENCE_PINS,
                    "Historical v14 independent verification")
            require(independent["aggregation_verification"]["discrete_sign_validation"]["continuous_tolerance_changed"] is False,
                    "Use corrected v14 verifier without a tolerance change")
        proof[version] = dict(reference_files=pins, scorer_sha256=source, verifier_sha256=verifier,
                              posterior_recomputed_in_v15=False, historical_fits_independently_verified=expected,
                              reference_scope="Frozen primary row scores linked to their prior independent numerical receipt")
    return proof


def contexts(args):
    for path, digest in ((V13 / "summarize_expansion.py", V13_SCORER_SHA),
                         (V13 / "run_expansion_models.py", V13_PRODUCER_SHA),
                         (V13 / "numerical_readback.py", V13_VERIFIER_SHA),
                         (V13 / "CONTRACT.json", V13_CONTRACT_SHA),
                         (V14 / "summarize_effort_sensitivity.py", V14_SCORER_SHA),
                         (V14 / "verify_effort_sensitivity.py", V14_VERIFIER_SHA),
                         (V14 / "run_effort_sensitivity.py", V14_PRODUCER_SHA),
                         (V14 / "CONTRACT.json", V14_CONTRACT_SHA),
                         (args.input_dir / "design_manifest.json", V13_DESIGN_SHA)):
        require(sha(path) == digest, "Frozen historical implementation/input changed: " + path.name)
    spec = importlib.util.spec_from_file_location("bat_v15_frozen_v13_scorer", V13 / "summarize_expansion.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    base = module.load_context(SimpleNamespace(design_dir=args.input_dir, producer=V13 / "run_expansion_models.py",
                                               contract=V13 / "CONTRACT.json", v12_readback_dir=args.v12_readback_dir))
    design, contract = read_json(args.design_manifest), read_json(args.contract)
    require(sha(args.producer) == contract["source_code_sha256"]
            and sha(args.design_manifest) == contract["design_manifest_sha256"], "New producer/design pins")
    require(contract["expected_total_fits"] == 216 and contract["fit_reuse"] is False, "All 216 fresh fits required")
    for field, value in (("v13_source_code_sha256", V13_PRODUCER_SHA), ("v13_contract_sha256", V13_CONTRACT_SHA),
                         ("v13_design_manifest_sha256", V13_DESIGN_SHA), ("v13_scorer_sha256", V13_SCORER_SHA),
                         ("v13_verifier_sha256", V13_VERIFIER_SHA), ("v14_scorer_sha256", V14_SCORER_SHA),
                         ("v14_verifier_sha256", V14_VERIFIER_SHA)):
        require(contract[field] == value, "Historical contract pin: " + field)
    for field in CORE_DESIGN_FIELDS:
        require(design[field] == base["design"][field], "Preserved scientific design: " + field)
    for field in ("sampling_schedule", "chains", "python_major_minor"):
        require(contract[field] == base["contract"][field], "Preserved runtime rule: " + field)
    require(contract["runtime_versions"] == dict(base["contract"]["runtime_versions"], python="3.12.16"),
            "Frozen numerical runtime")
    require(design["models"] == list(NEW_MODELS) and
            [(r["name"], r["previous_model"], r["added_model"], r["role"]) for r in design["contrasts"]] == list(CONTRASTS),
            "Prespecified trait-block models and contrasts")
    jobs = {j["tag"]: j for j in design["jobs"]}
    require(set(jobs) == set(base["jobs"]) and len(jobs) == 35, "Frozen 35 training sets")
    for tag, job in jobs.items():
        require(job["models"] == list(NEW_MODELS), "Each new training set fits DW and DA")
        for field in ("train_pair_ids", "test_pair_ids", "fold_ids", "modes", "scaling"):
            require(job[field] == base["jobs"][tag][field], "Frozen training-set definition: " + tag + "/" + field)
    block = design["trait_blocks"]
    require(block["scenario_ids"] == list(SCENARIOS) and block["seed_policy"] == "same_v15_fit_key_attempt_seeds",
            "Prespecified effort scenario and common seed roster")
    overlay = sorted(p for p, r in base["by_id"].items() if r["landscape_id"] == FOREST)
    require(len(overlay) == 8 and block["overlay_pair_ids"] == overlay, "Exact Guaribas overlay roster")
    entries = {s["scenario_id"]: s for s in block["scenarios"]}
    require(len(entries) == len(block["scenarios"]) == 3 and set(entries) == set(SCENARIOS), "Exactly three effort scenarios")
    cases = {}
    for scenario, (numerator, denominator) in SCENARIOS.items():
        entry, ratio = entries[scenario], numerator / denominator
        changed = [] if scenario == BASELINE else overlay
        require(entry["ratio_numerator"] == numerator and entry["ratio_denominator"] == denominator
                and entry["effort_ratio"] == ratio and entry["changed_pair_ids"] == changed
                and entry["overlay_pair_ids"] == overlay, "Scenario ratio and intervention roster")
        require(abs(entry["log_effort_offset"] - math.log(ratio)) < 1e-15
                and abs(entry["offset_delta_from_nominal"] - (math.log(ratio) - math.log(6/7))) < 1e-15,
                "Scenario offsets")
        ctx = dict(base, contract=contract, scenario_id=scenario, scenario_effort_ratio=ratio,
                   changed_pair_ids=changed, overlay_pair_ids=overlay)
        ctx["by_id"] = copy.deepcopy(base["by_id"])
        for pid in overlay:
            require(abs(float(base["by_id"][pid]["effort_ratio"]) - 6/7) < 1e-15, "Source nominal effort")
            ctx["by_id"][pid].update(effort_ratio=str(ratio), log_effort_offset=str(math.log(ratio)))
        vector = np.asarray([float(ctx["by_id"][p]["log_effort_offset"])
                             for p in base["design"]["numerical_universe"]["pair_ids"]], dtype="<f8")
        digest = hashlib.sha256(vector.tobytes()).hexdigest()
        require(digest == entry["offset_vector_sha256"], "Scenario offset vector bytes")
        ctx["expected"] = {f"cv_{model}_{tag}": dict(job, model=model, kind="cv")
                           for tag, job in jobs.items() for model in NEW_MODELS}
        for model in NEW_MODELS:
            ctx["expected"][f"full_{model}_all109"] = dict(model=model, kind="full", train_pair_ids=sorted(base["by_id"]),
                test_pair_ids=sorted(base["by_id"]), fold_ids=[], modes=[],
                scaling=base["design"]["full_scaling_for_prior_or_full_fit_only"])
        require(len(ctx["expected"]) == 72, "72 fresh model fits per effort scenario")
        ctx["pins"] = dict(source_code_sha256=sha(args.producer), model_source_code_sha256=sha(args.producer),
                           base_model_source_code_sha256=V13_PRODUCER_SHA, contract_sha256=sha(args.contract),
                           design_manifest_sha256=sha(args.design_manifest), scenario_id=scenario,
                           scenario_effort_ratio=ratio, scenario_offset_sha256=digest)
        cases[scenario] = ctx
    return module, base, cases, design, contract, verify_reference_chain(args, contract)


def metadata_preflight(module, cases, root):
    records, errors = [], []
    for scenario, ctx in cases.items():
        directory = root / scenario / "fits"
        for suffix in ("*.json", "*.npz"):
            unexpected = {p.stem for p in directory.glob(suffix)} - set(ctx["expected"])
            errors.extend(scenario + ": unexpected fit " + k for k in sorted(unexpected))
        for record in module.preflight_fits(ctx, directory):
            record["scenario_id"] = scenario
            if record["score_state"] == "ready_unscored":
                try:
                    meta = read_json(directory / (record["fit_key"] + ".json"))
                    expected = ctx["expected"][record["fit_key"]]
                    for field in ("train_pair_ids", "test_pair_ids", "fold_ids", "modes"):
                        require(meta[field] == expected[field], "Exact ordered fit membership: " + field)
                    for field, value in ctx["contract"]["runtime_versions"].items():
                        require(meta["versions"][field] == value, "Frozen runtime: " + field)
                    indices = list(ACTIVE[record["model"]])
                    require(meta["active_trait_indices"] == indices
                            and meta["active_trait_columns"] == [TRAITS[i] for i in indices], "Model active predictor block")
                    require(meta["taxon_keys"] == ctx["keys"] and meta["landscapes"] == ctx["forests"], "Latent indices")
                    require(meta["posterior_reused"] is False and meta["sampler_seed_policy"] == "same_v15_fit_key_attempt_seeds",
                            "Fresh fit / fixed common scenario seed")
                    require(meta["scenario_affected_train_rows"] == len(set(expected["train_pair_ids"]) & set(ctx["changed_pair_ids"]))
                            and meta["scenario_affected_test_rows"] == len(set(expected["test_pair_ids"]) & set(ctx["changed_pair_ids"])),
                            "Actual effort intervention metadata")
                    for flag in ("all_24_latent_species", "shared_landscape_effect", "heldout_outcomes_physically_replaced_by_zero",
                                 "fresh_warmup", "all_latent_effects_saved"):
                        require(meta[flag] is True, "Execution flag: " + flag)
                    for i, attempt in enumerate(meta["attempts"]):
                        seed = int.from_bytes(hashlib.sha256(("BatV15|" + record["fit_key"] + "|attempt" + str(i)).encode()).digest()[:4], "little") % 2147483647
                        require(attempt["seed"] == seed, "Frozen common sampler seed")
                except (KeyError, ValueError, TypeError, OSError) as exc:
                    record.update(score_state="invalid", error=str(exc), error_type=type(exc).__name__)
            records.append(record)
    require(len(records) == 216, "Exact 216-fit census before scoring")
    return records, errors


def stopped(args, module, records, errors, phase):
    out, helper = args.out_dir, module.load_helper()
    require(not any((out / name).exists() for name in OUTPUTS if name not in
                    ("diagnostics.csv", "execution_completeness.json", "summary.json")),
            "Incomplete run must not overwrite an existing performance release")
    status = dict(status="INCOMPLETE_STATUS_ONLY_NO_PERFORMANCE_RELEASE", phase=phase, expected_fits=216,
                  performance_released=False, errors=errors,
                  fit_state_counts=dict(collections.Counter(r["score_state"] for r in records)), fit_status_records=records)
    helper.write_json(out / "execution_completeness.json", status)
    helper.write_json(out / "summary.json", {k: v for k, v in status.items() if k != "fit_status_records"})
    helper.write_csv(out / "diagnostics.csv", records, ["scenario_id", "fit_key", "kind", "model", "score_state"])
    helper.write_json(out / "scoring_receipt.json", dict(status=status["status"], scorer_sha256=sha(__file__),
                      performance_released=False, row_predictions=0,
                      outputs={n: sha(out / n) for n in ("execution_completeness.json", "summary.json", "diagnostics.csv")}))
    print(json.dumps({k: v for k, v in status.items() if k != "fit_status_records"}), flush=True)
    return status


def parameter_rows(meta, arrays, helper):
    names = ["alpha", "sigma_landscape", "sigma_phylo", "sigma_species", "rho"]
    if meta["model"] in NEW_MODELS:
        names.append("beta")
    if meta["model"] in NEW_MODELS:
        names.append("theta_diet")
    output = []
    for name in names:
        arr = arrays[name]
        components = [(name, arr)] if name != "beta" else [
            ("beta[" + t + "]", arr[:, :, i]) for i, t in enumerate(TRAITS[j] for j in ACTIVE[meta["model"]])]
        for label, vals in components:
            output.append(dict(model=meta["model"], fit_key=meta["fit_key"], kind="full", parameter=label,
                               diagnostics_passed=1, chains=vals.shape[0], draws_per_chain=vals.shape[1],
                               **helper.summarize_draws(vals),
                               posterior_probability_positive=float((vals > 0).mean())
                               if name in ("beta", "theta_diet") else "",
                               interpretation="full-fit conditional posterior description; no causal or mediation interpretation"))
    return output


def load_fit(key, ctx, fits_dir, module):
    expected = ctx["expected"][key]
    record = dict(fit_key=key, model=expected["model"], kind=expected["kind"], score_state="missing",
                  train_rows=len(expected["train_pair_ids"]), test_rows=len(expected["test_pair_ids"]))
    path = fits_dir / (key + ".json")
    if not path.is_file():
        return dict(record=record)
    try:
        meta = read_json(path)
        record.update(metadata_sha256=sha(path), state=meta.get("state"))
        require(meta["fit_key"] == key and meta["model"] == expected["model"]
                and meta["kind"] == expected["kind"], "Fit identity mismatch")
        for field, value in ctx["pins"].items():
            require(meta[field] == value, "Producer pin mismatch: " + field)
        for field in ("train_pair_ids", "test_pair_ids", "fold_ids", "modes"):
            require(meta[field] == expected[field], "Membership differs: " + field)
        # Preparation-only fields (two null GEDI scalers and the explicit false
        # forest-use flag) are validated in load_context. The pinned producer
        # writes exactly these six numerical-scaler and latent-index fields.
        runtime_scaling = {k: expected["scaling"][k] for k in RUNTIME_SCALING_FIELDS}
        module.same_scaling(meta["scaling"], runtime_scaling, key)
        if meta.get("state") != "completed":
            record["score_state"] = "not_completed"
            return dict(record=record)
        require(meta["posterior_npz"] == key + ".npz", "Unexpected posterior filename")
        npz = fits_dir / meta["posterior_npz"]
        require(npz.is_file() and sha(npz) == meta["posterior_npz_sha256"], "Posterior hash mismatch")
        record["posterior_npz_sha256"] = sha(npz)
        record["integrity_verified"] = True
        passed = module.validate_diagnostics(meta)
        diag = meta["diagnostics"]
        record.update(diagnostics_passed=passed, attempt_count=len(meta["attempts"]),
                      repaired=len(meta["attempts"]) == 2,
                      elapsed_seconds=sum(float(a["elapsed_seconds"]) for a in meta["attempts"]),
                      diagnostics=diag, versions=meta.get("versions", {}))
        if not passed:
            record["score_state"] = "diagnostics_not_passed"
            return dict(record=record)
        with np.load(npz, allow_pickle=False) as z:
            arrays = {name: z[name] for name in z.files}
        test = meta["test_pair_ids"]
        require(arrays["test_pair_ids"].astype(str).tolist() == test, "Posterior test order mismatch")
        shape = (4, meta["attempts"][-1]["config"]["draws"])
        required_shapes = dict(alpha=shape, sigma_landscape=shape, sigma_phylo=shape,
                               sigma_species=shape, rho=shape, z_landscape=(*shape, len(ctx["forests"])),
                               z_phylo=(*shape, len(ctx["keys"])), z_species=(*shape, len(ctx["keys"])),
                               p=(*shape, len(test)), eta=(*shape, len(test)))
        if meta["model"] in NEW_MODELS:
            required_shapes["beta"] = (*shape, len(ACTIVE[meta["model"]]))
        if meta["model"] in NEW_MODELS:
            required_shapes["theta_diet"] = shape
        for name, target in required_shapes.items():
            require(name in arrays and arrays[name].shape == target
                    and arrays[name].dtype == np.dtype("float64") and np.isfinite(arrays[name]).all(),
                    "Invalid posterior array: " + name)
        require(((arrays["rho"] > 0) & (arrays["rho"] < 1)).all(), "Dispersion out of support")
        require(all((arrays[name] > 0).all() for name in ("sigma_landscape", "sigma_phylo", "sigma_species")),
                "Random-effect standard deviation out of support")
        rows = [ctx["by_id"][p] for p in test]
        si = np.array([ctx["keys"].index(r["taxon_key"]) for r in rows])
        fi = np.array([ctx["forests"].index(r["landscape_id"]) for r in rows])
        eta = (np.array([float(r["log_effort_offset"]) for r in rows])[None, None, :]
               + arrays["alpha"][..., None]
               + arrays["sigma_landscape"][..., None] * arrays["z_landscape"][..., fi])
        species = (arrays["sigma_phylo"][..., None] * (arrays["z_phylo"] @ ctx["chol"].T)
                   + arrays["sigma_species"][..., None] * arrays["z_species"])
        eta += species[..., si]
        scale = expected["scaling"]
        if meta["model"] in NEW_MODELS:
            x = np.array([[float(r[t]) for t in TRAITS] for r in rows])
            x = (x - np.asarray(scale["trait_mean"])) / np.asarray(scale["trait_sd"])
            eta += arrays["beta"] @ x[:, ACTIVE[meta["model"]]].T
        if meta["model"] in NEW_MODELS:
            d = np.array([float(r["plant_diet_fraction"]) for r in rows])
            d = (d - scale["plant_fraction_mean"]) / scale["plant_fraction_sd"]
            eta += arrays["theta_diet"][..., None] * d
        reconstruction_error = float(np.max(abs(eta - arrays["eta"])))
        require(reconstruction_error < 1e-9, "Saved eta differs from latent/feature reconstruction")
        require(np.max(abs(expit(arrays["eta"]) - arrays["p"])) < 1e-12, "Saved p differs from eta")
        y = np.array([r["upper_count"] for r in rows], dtype=np.int64)
        n = y + np.array([r["lower_count"] for r in rows], dtype=np.int64)
        predictions, ppc = ctx["helper"].posterior_predictions(
            arrays["p"], arrays["rho"], y, n, "v15:" + key, eta=arrays["eta"])
        record.update(score_state="valid", predictor_max_abs_reconstruction_error=reconstruction_error,
                      chains=shape[0], draws_per_chain=shape[1])
        parameters = parameter_rows(meta, arrays, ctx["helper"]) if meta["kind"] == "full" else []
        return dict(record=record, meta=meta, scores=dict(zip(test, predictions)), ppc=ppc, parameters=parameters)
    except (KeyError, ValueError, TypeError, OSError, IndexError, OverflowError) as error:
        record.update(score_state="invalid", error_type=type(error).__name__, error=str(error))
        return dict(record=record)




def predictions_from_fits(ctx, fits, module):
    rows, params, ppcs, folds_out = [], [], {}, []
    for model in NEW_MODELS:
        key = f"full_{model}_all109"
        fit = fits[key]
        params.extend(dict(r, scenario_id=ctx["scenario_id"]) for r in fit["parameters"])
        ppcs[model] = fit["ppc"]
        for pid in ctx["by_id"]:
            r = ctx["by_id"][pid]
            rows.append(dict(scenario_id=ctx["scenario_id"], scenario_effort_ratio=ctx["scenario_effort_ratio"],
                             kind="full", model=model, fit_key=key, mode="full_descriptive", fold_id="full", pair_id=pid,
                             landscape_id=r["landscape_id"], panel_id=r["panel_id"], taxon_key=r["taxon_key"], genus=r["genus"],
                             final_row_weight=1/109, diagnostics_passed=1, cv_mode_complete="",
                             test_offset_changed=int(pid in ctx["changed_pair_ids"]), training_contains_guaribas=1,
                             taxon_seen_in_training=1, genus_seen_in_training=1,
                             score_role="in_sample_posterior_predictive_diagnostic", **fit["scores"][pid]))
        for fid, fold in sorted(ctx["folds"].items()):
            supported = fold["support_eligible"]
            key = f"cv_{model}_{ctx['fold_owner'][fid]}" if supported else ""
            folds_out.append(dict(scenario_id=ctx["scenario_id"], model=model, mode=fold["mode"], fold_id=fid,
                                  held_landscape=fold["held_landscape"], test_panel=fold["test_panel"],
                                  support_eligible=int(supported), fit_key=key,
                                  score_state="valid" if supported else "unsupported",
                                  support_failure_reasons=fold["failure_reasons"]))
            if not supported:
                continue
            fit, train = fits[key], ctx["expected"][key]["train_pair_ids"]
            forests = {f["held_landscape"] for f in ctx["folds"].values() if f["mode"] == fold["mode"] and f["support_eligible"]}
            panels = sum(f["mode"] == fold["mode"] and f["support_eligible"] and f["held_landscape"] == fold["held_landscape"]
                         for f in ctx["folds"].values())
            weight = 1/(len(forests)*panels*len(fold["test_pair_ids"]))
            taxa = {ctx["by_id"][p]["taxon_key"] for p in train}
            genera = {ctx["by_id"][p]["genus"] for p in train}
            for pid in fold["test_pair_ids"]:
                r = ctx["by_id"][pid]
                rows.append(dict(scenario_id=ctx["scenario_id"], scenario_effort_ratio=ctx["scenario_effort_ratio"],
                                 kind="cv", model=model, fit_key=key, mode=fold["mode"], fold_id=fid, pair_id=pid,
                                 landscape_id=r["landscape_id"], panel_id=r["panel_id"], taxon_key=r["taxon_key"], genus=r["genus"],
                                 final_row_weight=weight, diagnostics_passed=1, cv_mode_complete=1,
                                 test_offset_changed=int(pid in ctx["changed_pair_ids"]),
                                 training_contains_guaribas=int(bool(set(train) & set(ctx["overlay_pair_ids"]))),
                                 taxon_seen_in_training=int(r["taxon_key"] in taxa), genus_seen_in_training=int(r["genus"] in genera),
                                 score_role="retrospective_held_forest_prediction", **fit["scores"][pid]))
    require(len(rows) == 728 and len(folds_out) == 90, "Complete per-scenario prediction/fold roster")
    return rows, params, ppcs, folds_out


def mean_metrics(rows, helper):
    return helper.mean_metrics(rows)


def summarize_delta(values, label, helper):
    values = np.asarray(values, dtype=float)
    if values.size > 1:
        return helper.delta_summary(values, label)
    require(values.shape == (1,) and np.isfinite(values).all(), "Invalid single-forest descriptive delta")
    value = float(values[0])
    return dict(mean=value, positive_landscapes=int(value > 0), zero_landscapes=int(value == 0),
                negative_landscapes=int(value < 0), landscapes=1, delete_one_landscape_mean_min=None,
                delete_one_landscape_mean_max=None, descriptive_paired_bootstrap_lower_95=None,
                descriptive_paired_bootstrap_upper_95=None, bootstrap_replicates=0,
                interval_note="One forest only; no forest resampling interval is estimated")


def flat_deltas(log_stats, error_stats):
    return {**{"logscore_gain_" + k: v for k, v in log_stats.items()},
            **{"absolute_error_reduction_" + k: v for k, v in error_stats.items()}}


def aggregate_fixed_rows(rows, helper):
    """Aggregate the explicitly supplied common target roster, never native weights."""
    require(rows, "Cannot aggregate an empty target roster")
    forests = sorted({r["landscape_id"] for r in rows})
    ids_by_model = {m: {(r["panel_id"], r["pair_id"]) for r in rows if r["model"] == m} for m in MODELS}
    require(all(ids_by_model[m] == ids_by_model[MODELS[0]] for m in MODELS), "Different model targets in subgroup")
    target = ids_by_model[MODELS[0]]
    require(all(sum(r["model"] == m for r in rows) == len(target) for m in MODELS), "Duplicate subgroup prediction")
    model_scores, forest_scores, weighted_rows, forest_rows = {}, {}, [], []
    for model in MODELS:
        selected = [r for r in rows if r["model"] == model]
        groups = collections.defaultdict(list)
        for row in selected:
            groups[row["landscape_id"], row["panel_id"]].append(row)
        for forest in forests:
            panel_keys = sorted(k for k in groups if k[0] == forest)
            require(panel_keys, "Missing subgroup forest")
            score = mean_metrics([mean_metrics(groups[k], helper) for k in panel_keys], helper)
            forest_scores[model, forest] = score
            forest_rows.append(dict(model=model, landscape_id=forest, panels=len(panel_keys),
                                    pairs=sum(len(groups[k]) for k in panel_keys), **score))
            for panel_key in panel_keys:
                weight = 1 / (len(forests) * len(panel_keys) * len(groups[panel_key]))
                weighted_rows.extend(dict(r, final_row_weight=weight) for r in groups[panel_key])
        model_scores[model] = mean_metrics([forest_scores[model, f] for f in forests], helper)
        weighted = [r for r in weighted_rows if r["model"] == model]
        require(abs(sum(r["final_row_weight"] for r in weighted) - 1) < 1e-12, "Subgroup weights do not sum to one")
        for metric in helper.METRICS:
            require(abs(sum(r["final_row_weight"] * float(r[metric]) for r in weighted)
                        - model_scores[model][metric]) < 1e-11, "Subgroup weighted score differs from hierarchy")
    info = dict(landscapes=forests, panels=len({p for p, _ in target}), test_rows=len(target),
                model_scores=model_scores, aggregation="Equal rows within nonempty panel; equal panels within forest; equal forests")
    return info, forest_scores, weighted_rows, forest_rows


def contrast_summaries(info, forest_scores, helper, seed_prefix, role_override=None, comparisons=CONTRASTS):
    details, tables, local = [], [], []
    forests = info["landscapes"]
    for name, previous, added, original_role in comparisons:
        logs = np.array([forest_scores[added, f]["log_predictive_density"]
                         - forest_scores[previous, f]["log_predictive_density"] for f in forests])
        errors = np.array([forest_scores[previous, f]["absolute_fraction_error"]
                           - forest_scores[added, f]["absolute_fraction_error"] for f in forests])
        ls = summarize_delta(logs, seed_prefix + ":" + name + ":logscore", helper)
        es = summarize_delta(errors, seed_prefix + ":" + name + ":absolute_error", helper)
        role = original_role if role_override is None else role_override
        per_forest = [dict(landscape_id=f, logscore_gain=float(l), absolute_fraction_error_reduction=float(e))
                      for f, l, e in zip(forests, logs, errors)]
        details.append(dict(name=name, previous_model=previous, added_model=added, role=role,
                            within_version_role=original_role, logscore_gain=ls,
                            absolute_fraction_error_reduction=es, per_landscape=per_forest))
        tables.append(dict(comparison=name, previous_model=previous, added_model=added, role=role,
                           within_version_role=original_role, landscapes=len(forests), panels=info["panels"],
                           test_rows=info["test_rows"], **flat_deltas(ls, es),
                           interval_interpretation="Descriptive paired forest bootstrap; one-forest groups have no interval"))
        local.extend(dict(comparison=name, previous_model=previous, added_model=added, role=role,
                          within_version_role=original_role, **r) for r in per_forest)
    return details, tables, local


def baseline_predictions(args, base):
    helper, rows = base["helper"], []
    for version, directory, pins in (("v13", args.v13_readback_dir, V13_REFERENCE_PINS),
                                     ("v14", args.v14_readback_dir, V14_REFERENCE_PINS)):
        for original in helper.read_csv(directory / "row_predictions.csv"):
            if original["model"] not in ("D", "TD"):
                continue
            scenario = BASELINE if version == "v13" else original["scenario_id"]
            require(scenario in SCENARIOS and (version == "v13" or scenario != BASELINE), "Reference scenario ownership")
            row = dict(original, scenario_id=scenario, scenario_effort_ratio=SCENARIOS[scenario][0] / SCENARIOS[scenario][1],
                       reference_source_version=version, reference_row_predictions_sha256=pins["row_predictions.csv"],
                       reference_scoring_receipt_sha256=pins["scoring_receipt.json"],
                       reference_numerical_readback_sha256=pins["numerical_readback.json"])
            for name in (*helper.METRICS, "final_row_weight"):
                row[name] = float(row[name])
            require(row["pair_id"] in base["by_id"], "Reference target outside fixed cohort")
            rows.append(row)
    require(len(rows) == 2184, "Exactly 2184 frozen D/TD reference rows")
    expected = set()
    for scenario in SCENARIOS:
        for model in ("D", "TD"):
            expected.update((scenario, "full", model, "full_descriptive", "full", pid) for pid in base["by_id"])
            for fid, fold in base["folds"].items():
                if fold["support_eligible"]:
                    expected.update((scenario, "cv", model, fold["mode"], fid, pid) for pid in fold["test_pair_ids"])
    require(set(unique(rows, ("scenario_id", "kind", "model", "mode", "fold_id", "pair_id"))) == expected,
            "Exact frozen D/TD evaluation target identities")
    return rows


def aggregate(rows, reference, base, args):
    helper = base["helper"]
    output = {name: [] for name in ("model_scores.csv", "model_comparison.csv", "per_landscape_scores.csv",
                                    "per_landscape_comparisons.csv", "reference_model_comparison.csv")}
    old_table = unique([r for r in helper.read_csv(args.v14_readback_dir / "model_comparison.csv")
                        if r["comparison"] == "traits_beyond_diet"], ("scenario_id", "target_group", "mode"))
    require(len(old_table) == 27, "All fixed TD-D contexts across efforts/modes/groups")
    combined, summaries = [*reference, *rows], {}
    for scenario in SCENARIOS:
        summaries[scenario] = {}
        for mode in MODES:
            summaries[scenario][mode] = {}
            native = [r for r in combined if r["scenario_id"] == scenario and r["kind"] == "cv" and r["mode"] == mode]
            require(len(native) == 4 * dict(zip(MODES, (109, 73, 73)))[mode], "Fixed CV denominator")
            nominal = {(r["model"], r["fold_id"], r["pair_id"]) for r in combined
                       if r["scenario_id"] == BASELINE and r["kind"] == "cv" and r["mode"] == mode}
            require({(r["model"], r["fold_id"], r["pair_id"]) for r in native} == nominal,
                    "Identical targets across all effort interpretations")
            for group in GROUPS:
                selected = [r for r in native if group == "all_forests" or (r["landscape_id"] == FOREST) == (group == "guaribas")]
                info, forest_scores, weighted, forest_rows = aggregate_fixed_rows(selected, helper)
                role = None if group == "all_forests" else "descriptive_sensitivity_subgroup"
                details, tables, local = contrast_summaries(info, forest_scores, helper, "v15:" + group + ":" + mode, role)
                labels = dict(scenario_id=scenario, target_group=group, mode=mode)
                output["model_comparison.csv"].extend(dict(labels, **r) for r in tables)
                output["per_landscape_comparisons.csv"].extend(dict(labels, **r) for r in local)
                output["per_landscape_scores.csv"].extend(dict(labels, **r) for r in forest_rows)
                for model, scores in info["model_scores"].items():
                    output["model_scores.csv"].append(dict(labels, model=model, landscapes=len(info["landscapes"]),
                                                         panels=info["panels"], test_rows=info["test_rows"], **scores))
                # TD-D is fixed context, not a fifth new v15 test. Preserve its
                # original paired bootstrap labels, values, roles and intervals.
                old_prefix = "v13:" + mode if group == "all_forests" else "v14:" + group + ":" + mode
                reference_detail, reference_table, _ = contrast_summaries(
                    info, forest_scores, helper, old_prefix,
                    None if group == "all_forests" else "descriptive_sensitivity_subgroup",
                    comparisons=(("traits_beyond_diet", "D", "TD", "primary"),))
                frozen = old_table[scenario, group, mode]
                for name, value in reference_table[0].items():
                    if name not in frozen:
                        continue
                    if value is None:
                        require(frozen[name] == "", "Fixed single-forest reference interval")
                    elif isinstance(value, (int, float)):
                        require(math.isfinite(float(frozen[name])) and abs(float(value) - float(frozen[name])) < 1e-11,
                                "Frozen TD-D reference statistic: " + name)
                    else:
                        require(frozen[name] == value, "Frozen TD-D reference identity: " + name)
                output["reference_model_comparison.csv"].append(dict(frozen,
                    reference_role="frozen_context_reference", reference_source_version="v14",
                    reference_source_sha256=V14_REFERENCE_PINS["model_comparison.csv"]))
                summaries[scenario][mode][group] = dict(info, comparisons=details,
                    reference_comparison=dict(reference_detail[0], reference_role="frozen_context_reference",
                                              source_sha256=V14_REFERENCE_PINS["model_comparison.csv"]))
    require(len(output["model_scores.csv"]) == len(output["model_comparison.csv"]) == 108
            and len(output["reference_model_comparison.csv"]) == 27
            and len(output["per_landscape_scores.csv"]) == len(output["per_landscape_comparisons.csv"]) == 840,
            "Complete trait-block score and reference tables")
    return summaries, output


def run(args):
    module, base, cases, design, contract, reference_chain = contexts(args)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    records, errors = metadata_preflight(module, cases, args.result_dir)
    if errors or any(r["score_state"] != "ready_unscored" for r in records):
        return stopped(args, module, records, errors, "all_216_metadata_and_diagnostics")
    rows, parameters, ppcs, fold_rows, final_records = [], [], {}, [], []
    for scenario, ctx in cases.items():
        fits = {}
        for index, key in enumerate(sorted(ctx["expected"]), 1):
            fits[key] = load_fit(key, ctx, args.result_dir / scenario / "fits", module)
            if index % 12 == 0 or index == 72:
                print(json.dumps(dict(event="trait_block_scoring", scenario=scenario, completed=index, expected=72)), flush=True)
        final_records.extend(dict(fit["record"], scenario_id=scenario) for fit in fits.values())
        if any(fit["record"]["score_state"] != "valid" for fit in fits.values()):
            return stopped(args, module, final_records, [], "posterior_numerical_integrity")
        new_rows, new_parameters, new_ppcs, new_folds = predictions_from_fits(ctx, fits, module)
        rows.extend(new_rows)
        parameters.extend(new_parameters)
        ppcs[scenario] = new_ppcs
        fold_rows.extend(new_folds)
    require(len(final_records) == 216 and len(rows) == 2184, "Global fit and new prediction census")
    reference = baseline_predictions(args, base)
    summaries, tables = aggregate(rows, reference, base, args)
    tables.update({"row_predictions.csv": rows, "reference_row_predictions.csv": reference,
                   "parameters.csv": parameters, "fold_status.csv": fold_rows})
    tables["diagnostics.csv"] = [{k: json.dumps(v, sort_keys=True) if isinstance(v, (dict, list)) else v
                                  for k, v in r.items()} for r in final_records]
    execution = dict(status="COMPLETE_ALL_216_DIAGNOSTICS_PASSED", expected_fits=216, expected_full_fits=6,
                     expected_cv_fits=210, diagnostic_passed_fits=216, performance_released=True, posterior_reuse=False,
                     fit_status_records=final_records, repaired_fits=sum(r["repaired"] for r in final_records),
                     retained_fit_attempts=sum(r["attempt_count"] for r in final_records),
                     expected_producer_pins={s: c["pins"] for s, c in cases.items()})
    summary = dict(status="COMPLETE_RETROSPECTIVE_TRAIT_BLOCK_ABLATION", generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                   performance_released=True, analysis_role="retrospective_development_trait_block_ablation",
                   scenarios=design["trait_blocks"], baseline_scenario=BASELINE, roster_pairs=109, roster_taxon_keys=24,
                   roster_genera=16, roster_forests=13, roster_panels=15, new_models=list(NEW_MODELS), models=list(MODELS),
                   model_trait_columns={m: [TRAITS[i] for i in ACTIVE[m]] for m in NEW_MODELS},
                   primary_cv_mode="leave_landscape_and_panel_genera", primary_endpoint="log_predictive_density",
                   secondary_endpoint="absolute_fraction_error", primary_contrasts=["TD-DA", "TD-DW"],
                   secondary_contrasts=["DW-D", "DA-D"], frozen_context_contrast="TD-D",
                   score_definition=base["contract"]["primary_score"], scenario_results=summaries,
                   execution_summary={k: execution[k] for k in ("expected_fits", "expected_full_fits", "expected_cv_fits",
                       "diagnostic_passed_fits", "repaired_fits", "retained_fit_attempts", "posterior_reuse")},
                   reference_verification=reference_chain, new_independent_ecological_holdouts=0, model_fitted_by_scorer=False,
                   aggregation="Equal rows within panel, equal panels within forest, equal forests; identical targets across models and efforts",
                   bootstrap="10000 descriptive paired forest resamples; scenario-common v15 labels; no interval for one forest",
                   bootstrap_label="v15:{target_group}:{mode}:{comparison}:{logscore|absolute_error}",
                   reference_interval_policy="Frozen TD-D uses original v13 all-forest and v14 subgroup bootstrap labels",
                   limitations=["Conditional block gains are not an additive decomposition and need not sum to TD-D.",
                                "An interval containing zero does not establish equivalence or that a block is unnecessary.",
                                "The three effort interpretations are dependent sensitivity scenarios; they are not pooled or selected by performance.",
                                "All records were previously exposed; no new independent ecological holdouts were created.",
                                "Predictive gains concern recorded upper/lower captures, not detection-corrected occupancy, flight height or causality.",
                                "DW has four wing coefficients while DA has one acoustic coefficient; conditional block comparisons do not isolate equal-complexity effects.",
                                "Guaribas subgroup has one forest and therefore no forest-bootstrap interval.",
                                "The 13-forest bootstrap is descriptive; overlapping CV training sets do not create independent replications."])
    helper = base["helper"]
    for name, values in tables.items():
        helper.write_csv(args.out_dir / name, values, list(dict.fromkeys(k for row in values for k in row)))
    helper.write_json(args.out_dir / "posterior_predictive_checks.json", dict(status="IN_SAMPLE_DESCRIPTIVE_ONLY", scenarios=ppcs))
    helper.write_json(args.out_dir / "execution_completeness.json", execution)
    helper.write_json(args.out_dir / "summary.json", summary)
    helper.write_json(args.out_dir / "scoring_receipt.json", dict(status=summary["status"], scorer_sha256=sha(__file__),
        frozen_v13_scorer_sha256=V13_SCORER_SHA, v13_readback_pins=V13_REFERENCE_PINS, v14_readback_pins=V14_REFERENCE_PINS,
        reference_verification=reference_chain, producer_pins={s: c["pins"] for s, c in cases.items()},
        row_predictions=2184, reference_row_predictions=2184, outputs={name: sha(args.out_dir / name) for name in OUTPUTS},
        performance_released=True, model_fitted=False))
    print(json.dumps(dict(status=summary["status"], fit_count=216, row_predictions=2184,
                         reference_row_predictions=2184, new_contrasts=108, frozen_context_comparisons=27)), flush=True)
    return summary


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True, help="Frozen prepared v13 input directory")
    parser.add_argument("--design-manifest", type=Path, required=True)
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--producer", type=Path, default=HERE / "run_trait_blocks.py")
    parser.add_argument("--contract", type=Path, default=HERE / "CONTRACT.json")
    parser.add_argument("--v13-readback-dir", type=Path, default=V13 / "readback")
    parser.add_argument("--v14-readback-dir", type=Path, default=V14 / "readback")
    parser.add_argument("--v12-readback-dir", type=Path, default=HERE.parent / "v12" / "readback")
    return parser.parse_args()


if __name__ == "__main__":
    run(arguments())


