#!/usr/bin/env python3
"""Independently verify all 216 new trait-block fits and paired published scores.

No producer or scorer is imported. Frozen independent v13 validation supplies
source-cohort checks, ArviZ diagnostics and independent forest resampling. New
predictors and SciPy beta-binomial mixture densities are reconstructed here.
The corrected v14 exact serialized sign-count protocol is preserved explicitly.
"""
from __future__ import annotations

import argparse
import collections
import copy
import csv
import datetime as dt
import hashlib
import importlib.util
import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.special import expit, logsumexp
from scipy.stats import betabinom

HERE = Path(__file__).resolve().parent
V13, V14 = HERE.parent / "v13", HERE.parent / "v14"
NEW_MODELS = ("DW", "DA")
MODELS = ("D", "DW", "DA", "TD")
MODES = ("leave_landscape", "leave_landscape_and_panel_species", "leave_landscape_and_panel_genera")
TRAITS = ("log_FL", "log_LD3_FL", "log_LD5_FL", "log_AR", "log_PF")
ACTIVE = {"DW": (0, 1, 2, 3), "DA": (4,)}
SCENARIOS = {"nominal_6_7": (6, 7), "ratio_1": (1, 1), "ratio_5_7": (5, 7)}
NOMINAL, FOCAL = "nominal_6_7", "Guaribas_SEMA3"
GROUPS = ("all_forests", "guaribas", "other_forests")
CONTRASTS = (("wing_beyond_acoustics_and_diet", "DA", "TD", "primary"),
             ("acoustics_beyond_wing_and_diet", "DW", "TD", "primary"),
             ("wing_beyond_diet", "D", "DW", "secondary"),
             ("acoustics_beyond_diet", "D", "DA", "secondary"))
SIGN_COUNTS = ("positive_landscapes", "negative_landscapes", "zero_landscapes")
V13_VERIFIER_SHA = "1d6566b2bab677dbe7531f96a393cd30602cc50138fb93d190831654fc236813"
V13_PRODUCER_SHA = "b9f3b09f6b858c2c7c9dde79e7b842af17738f964dcf6b987b36d8e1df0b14f7"
V13_SCORER_SHA = "76eb9477aac2d10ba4165f197faafe8e9ade341b41da8aa1e85bd71642206f7c"
V13_CONTRACT_SHA = "1855ccc631b058a26e5f1a4cd128c99e61a12cf2ff9258717613cb799079e0dd"
V13_DESIGN_SHA = "a331469bcd60b6394fdb6b54be0a2f4f487e3b8aba55588927b0ecd4c9a52d92"
V14_VERIFIER_SHA = "d35b4960ac010be703d40a9142092283ee6425b4e7e9ed59467c1124c05dd756"
V14_PRODUCER_SHA = "cc27deef82ce8146d441af27c1981ff0ad6e1a90b8c3e727f3e91c021316ae34"
V14_SCORER_SHA = "18de192be00e083f3b03d43f71ae37eea193206e23e9cf9ec59d09ca025c31d4"
V14_CONTRACT_SHA = "73e16e286897e2321904bfe51524ef4c426b885d542ef369ab3d7c1c4b0aa3cf"
V14_DESIGN_SHA = "f15aa47be0c7815151f3924af1ca8dcf0af4744ca4a0fd14e1615e71e3b99a60"
OUTPUTS = ("row_predictions.csv", "reference_row_predictions.csv", "model_scores.csv", "model_comparison.csv",
           "per_landscape_scores.csv", "per_landscape_comparisons.csv", "reference_model_comparison.csv",
           "parameters.csv", "diagnostics.csv", "fold_status.csv", "posterior_predictive_checks.json",
           "execution_completeness.json", "summary.json")


def require(ok, message):
    if not bool(ok):
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def load_csv(path):
    with Path(path).open(newline="") as f:
        return list(csv.DictReader(f))


def keys(rows, fields):
    result = {tuple(r[f] for f in fields): r for r in rows}
    require(len(result) == len(rows), "Duplicate exact identity: " + str(fields))
    return result

V13_REFERENCE_PINS = {'row_predictions.csv': 'b437ff478d93df9204140e05f08099a50a1b8ae6a73d69bbdfe66ab17bf8fb97', 'summary.json': 'd5761d8d1ac8464d66760160a4f8459b0e7479ab439c0bd6b3184591b2452ba4', 'model_comparison.csv': '327cbd868f06b4c35d03987b465d6575fc6d0e09682e3b4ca31fecc6d6d4aa1b', 'per_landscape_scores.csv': '4a01d9341e857b4b38756910e30c8600ff0ba8f6b507148499dce093c8ca24c4', 'per_landscape_comparisons.csv': '19800743832617581eb9a04360b4057e73861f4f28a210a534ccacc473b5c595', 'execution_completeness.json': 'f1f657e7048683582694522cd7bbb031e41bb8f98c20a47ec8d8a0f8e6510874', 'scoring_receipt.json': '5f8cdc2570c65e795822421c8e63918cf9fcbfba81aa1d005783bbdf4a6b4d64', 'numerical_readback.json': 'e9dd2cdcd5e7c4249bbe5bd54d20723e0a4d1a7b7fcf11294858cb3bc520ec8c'}
V14_REFERENCE_PINS = {'row_predictions.csv': 'ca783b4c2d0b91e582c75227d073057eba8958060d68a8118aa9262e4f022337', 'summary.json': 'fe84efe0a4553f7bbe5bc61e691afebadd6f680c8a3468b805cd0c63baff2e11', 'model_comparison.csv': 'f9d6f9e81bce793adae9b2082bd24e2ee28bc6221925b05b06fc38e48c74b38a', 'per_landscape_scores.csv': 'd9aed7360da7c1f4a9889183af9bbe380889750bdd8a4fc247fa533bc38da8a5', 'per_landscape_comparisons.csv': 'b7bae84f7eabda4e30bdacf6e9a503c241665508ddf6ff81d67fe8b471748fdd', 'execution_completeness.json': '9355dada20c11e820ff5515f49392792a640d5624d499c24814355f01657f115', 'scoring_receipt.json': 'a62b0b416a17f73886ce078a5325f9b4b8dfbb9eb46e185e59e1aea22c39ee0c', 'numerical_readback.json': 'f9f68ce8e2566eb9375ceadd277462c73207d13a46074448d6d1b8a35d946d7a'}


def reference_chain(args, contract):
    proofs = {}
    for version, directory, pins, scorer_pin, verifier_pin in (
            ("v13", args.v13_readback_dir, V13_REFERENCE_PINS, V13_SCORER_SHA, V13_VERIFIER_SHA),
            ("v14", args.v14_readback_dir, V14_REFERENCE_PINS, V14_SCORER_SHA, V14_VERIFIER_SHA)):
        require(contract[version + "_readback_pins"] == pins, "Fixed reference manifest: " + version)
        for name, digest in pins.items():
            require(sha(directory / name) == digest, "Fixed reference bytes: " + version + "/" + name)
        score = read_json(directory / "scoring_receipt.json")
        check = read_json(directory / "numerical_readback.json")
        execution = read_json(directory / "execution_completeness.json")
        require(score["scorer_sha256"] == scorer_pin and check["verifier_sha256"] == verifier_pin,
                "Reference scorer/independent verifier chain")
        checked = check["checked_output_hashes" if version == "v13" else "verified_score_outputs"]
        for name in ("row_predictions.csv", "summary.json", "model_comparison.csv", "per_landscape_scores.csv",
                     "per_landscape_comparisons.csv", "execution_completeness.json"):
            require(score["outputs"][name] == checked[name] == pins[name], "Reference table linked to both receipts")
        for mapping in (score["outputs"], checked):
            for name, digest in mapping.items():
                require(Path(name).name == name and sha(directory / name) == digest, "Historical receipt output hash")
        count = 144 if version == "v13" else 288
        require(execution["expected_fits"] == execution["diagnostic_passed_fits"] == count, "Complete historical fit gate")
        if version == "v13":
            require(check["passed"] is True and check["status"] == "PASSED_INDEPENDENT_NUMERICAL_READBACK"
                    and check["fits"] == 144 and check["diagnostics_recomputed_all_fits"] is True
                    and check["source_pins"] == score["source_pins"], "Original v13 independent fit verification")
            require(check["source_pins"] == dict(source_code_sha256=V13_PRODUCER_SHA, contract_sha256=V13_CONTRACT_SHA,
                                                design_manifest_sha256=V13_DESIGN_SHA), "Original v13 numerical provenance")
        else:
            require(check["status"] == "PASS_ALL_288_FITS_AND_PAIRED_EFFORT_SCORES" and check["fits_verified"] == 288
                    and check["producer_pins"] == score["producer_pins"]
                    and check["baseline_reference_pins"] == V13_REFERENCE_PINS, "Corrected v14 independent fit verification")
            audit = check["aggregation_verification"]["discrete_sign_validation"]
            require(audit["continuous_tolerance_changed"] is False and audit["continuous_tolerance"] == 1e-9,
                    "v14 exact sign-count verification keeps continuous tolerance")
            for scenario, source in check["producer_pins"].items():
                require(scenario in ("ratio_1", "ratio_5_7") and source["source_code_sha256"] == V14_PRODUCER_SHA
                        and source["contract_sha256"] == V14_CONTRACT_SHA and source["design_manifest_sha256"] == V14_DESIGN_SHA
                        and source["model_source_code_sha256"] == V13_PRODUCER_SHA, "Original v14 numerical provenance")
        proofs[version] = dict(reference_files=pins, scorer_sha256=scorer_pin, verifier_sha256=verifier_pin,
                               posterior_recomputed_in_v15=False, historical_fits_independently_verified=count,
                               reference_scope="Frozen primary row scores linked to their prior independent numerical receipt")
    return proofs


def contexts(args):
    expected_paths = ((V13 / "numerical_readback.py", V13_VERIFIER_SHA),
                      (V13 / "run_expansion_models.py", V13_PRODUCER_SHA),
                      (V13 / "summarize_expansion.py", V13_SCORER_SHA),
                      (V13 / "CONTRACT.json", V13_CONTRACT_SHA),
                      (V14 / "verify_effort_sensitivity.py", V14_VERIFIER_SHA),
                      (V14 / "summarize_effort_sensitivity.py", V14_SCORER_SHA),
                      (V14 / "run_effort_sensitivity.py", V14_PRODUCER_SHA),
                      (V14 / "CONTRACT.json", V14_CONTRACT_SHA),
                      (args.input_dir / "design_manifest.json", V13_DESIGN_SHA))
    for path, digest in expected_paths:
        require(sha(path) == digest, "Immutable historical implementation/design: " + str(path))
    spec = importlib.util.spec_from_file_location("bat_v15_independent_v13_verifier", V13 / "numerical_readback.py")
    old = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    base = old.context(SimpleNamespace(input_dir=args.input_dir, design_manifest=args.input_dir / "design_manifest.json",
                                       contract=V13 / "CONTRACT.json", v12_readback_dir=args.v12_readback_dir))
    design, contract = read_json(args.design_manifest), read_json(args.contract)
    require(sha(args.design_manifest) == contract["design_manifest_sha256"]
            and sha(args.producer) == contract["source_code_sha256"], "New design/producer provenance")
    for field, digest in (("v13_verifier_sha256", V13_VERIFIER_SHA), ("v13_source_code_sha256", V13_PRODUCER_SHA),
                          ("v13_scorer_sha256", V13_SCORER_SHA), ("v13_contract_sha256", V13_CONTRACT_SHA),
                          ("v13_design_manifest_sha256", V13_DESIGN_SHA), ("v14_verifier_sha256", V14_VERIFIER_SHA),
                          ("v14_scorer_sha256", V14_SCORER_SHA)):
        require(contract[field] == digest, "Frozen historical pin: " + field)
    for field in ("cohort", "data_file", "cohort_definition", "cohort_roster_sha256", "input_pins", "output_pins",
                  "response", "common_hierarchy", "diet_definition", "trait_columns", "numerical_universe", "covariance",
                  "frozen_rules", "priors", "sampling", "diagnostic_gate", "scoring", "uncertainty", "prediction_rules",
                  "support", "folds", "unsupported_folds", "full_scaling_for_prior_or_full_fit_only"):
        require(design[field] == base["design"][field], "Preserved numerical design: " + field)
    require(design["forest_fixed_predictor_in_any_v13_model"] is False, "No added forest fixed predictor")
    require(design["models"] == list(NEW_MODELS)
            and [(r["name"], r["previous_model"], r["added_model"], r["role"]) for r in design["contrasts"]] == list(CONTRASTS),
            "Exact new model/contrast roster")
    for field in ("sampling_schedule", "python_major_minor", "chains"):
        require(contract[field] == base["contract"][field], "Preserved numerical fitting rules: " + field)
    require(contract["runtime_versions"] == dict(base["contract"]["runtime_versions"], python="3.12.16")
            and contract["fit_reuse"] is False and contract["expected_total_fits"] == 216, "Fresh 216-fit contract")
    block = design["trait_blocks"]
    require(block["model_trait_indices"] == {m: list(ACTIVE[m]) for m in NEW_MODELS}
            and block["model_trait_columns"] == {m: [TRAITS[j] for j in ACTIVE[m]] for m in NEW_MODELS}, "Trait-block columns")
    require(block["scenario_ids"] == list(SCENARIOS) and block["seed_policy"] == "same_v15_fit_key_attempt_seeds"
            and block["seed_prefix"] == "BatV15|" and block["posterior_reuse"] is False
            and block["refit_all_scenarios"] is True and block["total_new_fits"] == 216, "Three fresh effort scenarios")
    overlay = [p for p in base["ids"] if base["rows"][p]["landscape_id"] == FOCAL]
    require(len(overlay) == 8 and block["overlay_pair_ids"] == overlay and block["landscape_id"] == FOCAL, "Guaribas overlay identities")
    jobs, previous_jobs = {j["tag"]: j for j in design["jobs"]}, {j["tag"]: j for j in base["design"]["jobs"]}
    require(len(jobs) == len(design["jobs"]) == 35 and set(jobs) == set(previous_jobs), "Exact 35 training sets")
    for tag, job in jobs.items():
        require(job["models"] == list(NEW_MODELS), "DW/DA model list for each training set")
        for field in ("train_pair_ids", "test_pair_ids", "fold_ids", "modes", "scaling"):
            require(job[field] == previous_jobs[tag][field], "Training set unchanged: " + tag + "/" + field)
    affected = sorted(tag for tag, job in jobs.items() if set(job["train_pair_ids"]) & set(overlay))
    require(block["affected_cv_job_tags"] == affected and len(affected) == 31
            and block["unaffected_cv_job_tags"] == sorted(set(jobs) - set(affected)), "31 affected and 4 unaffected training sets")
    definitions = {d["scenario_id"]: d for d in block["scenarios"]}
    require(len(definitions) == len(block["scenarios"]) == 3 and set(definitions) == set(SCENARIOS), "Complete effort definitions")
    result = {}
    for scenario, (numerator, denominator) in SCENARIOS.items():
        definition, ratio = definitions[scenario], numerator / denominator
        changed = [] if scenario == NOMINAL else overlay
        require(definition["ratio_numerator"] == numerator and definition["ratio_denominator"] == denominator
                and definition["effort_ratio"] == ratio and definition["changed_pair_ids"] == changed
                and definition["overlay_pair_ids"] == overlay, "Effort definition and changed roster")
        old.near(definition["log_effort_offset"], math.log(ratio), "Scenario log offset", 1e-15)
        old.near(definition["offset_delta_from_nominal"], math.log(ratio) - math.log(6/7), "Scenario delta offset", 1e-15)
        ctx = dict(base)
        ctx["rows_list"] = copy.deepcopy(base["rows_list"])
        ctx["rows"] = {r["pair_id"]: r for r in ctx["rows_list"]}
        for pid in overlay:
            old.near(ctx["rows"][pid]["effort_ratio"], 6/7, "Nominal source effort", 1e-15)
            ctx["rows"][pid].update(effort_ratio=ratio, log_effort_offset=math.log(ratio))
        vector = np.asarray([float(ctx["rows"][p]["log_effort_offset"]) for p in ctx["ids"]], dtype="<f8")
        digest = hashlib.sha256(vector.tobytes()).hexdigest()
        require(definition["offset_vector_sha256"] == digest, "Complete numerical effort vector bytes")
        specs = {f"cv_{m}_{tag}": dict(job, kind="cv", model=m) for tag, job in jobs.items() for m in NEW_MODELS}
        for model in NEW_MODELS:
            specs[f"full_{model}_all109"] = dict(kind="full", model=model, train_pair_ids=base["ids"],
                                                test_pair_ids=base["ids"], fold_ids=[], modes=[])
        require(len(specs) == 72, "72 new fits per scenario")
        ctx.update(contract=contract, specs=specs, scenario_id=scenario, changed=changed, overlay=overlay)
        ctx["pins"] = dict(source_code_sha256=sha(args.producer), model_source_code_sha256=sha(args.producer),
                           base_model_source_code_sha256=V13_PRODUCER_SHA, contract_sha256=sha(args.contract),
                           design_manifest_sha256=sha(args.design_manifest), scenario_id=scenario,
                           scenario_effort_ratio=ratio, scenario_offset_sha256=digest)
        result[scenario] = ctx
    # Namespace keeps frozen independent helper globals untouched. No scorer or
    # producer module is loaded, directly or transitively.
    helper = SimpleNamespace(**{name: getattr(old, name) for name in
        ("scale", "check_scale", "near", "diagnose", "bootstrap_stats", "write_json", "write_csv", "EXACT_METRICS", "ALL_METRICS")},
        MODELS=MODELS, MODES=MODES, CONTRASTS=CONTRASTS)
    return helper, base, result, design, contract, reference_chain(args, contract)


def replay_fit(key, spec, ctx, directory, module):
    path = directory/'fits'/(key+'.json')
    meta = read_json(path)
    require(meta['state'] == 'completed' and meta['fit_key'] == key and meta['kind'] == spec['kind']
            and meta['model'] == spec['model'], 'Fit identity: '+key)
    require(meta['active_trait_indices'] == list(ACTIVE[spec['model']])
            and meta['active_trait_columns'] == [TRAITS[j] for j in ACTIVE[spec['model']]], 'Active predictor block')
    require(meta['posterior_reused'] is False and meta['sampler_seed_policy'] == 'same_v15_fit_key_attempt_seeds',
            'Fresh posterior / scenario-common fixed seeds')
    require(meta['scenario_affected_train_rows'] == len(set(spec['train_pair_ids']) & set(ctx['changed']))
            and meta['scenario_affected_test_rows'] == len(set(spec['test_pair_ids']) & set(ctx['changed'])),
            'Actual intervention train/test counts')
    for field, pin in ctx['pins'].items():
        require(meta[field] == pin, 'Fit provenance: '+key+'/'+field)
    for field, value in ctx['contract']['runtime_versions'].items():
        require(meta['versions'][field] == value, 'Frozen numerical runtime: '+field)
    require('.'.join(meta['versions']['python'].split('.')[:2]) == ctx['contract']['python_major_minor'],
            'Frozen Python major/minor')
    for field in ('train_pair_ids', 'test_pair_ids', 'fold_ids', 'modes'):
        require(meta[field] == spec[field], 'Fit membership: '+key+'/'+field)
    require(meta['taxon_keys'] == ctx['keys'] and meta['landscapes'] == ctx['forests'], 'Posterior indices')
    for flag in ('all_24_latent_species', 'shared_landscape_effect', 'heldout_outcomes_physically_replaced_by_zero',
                 'fresh_warmup', 'all_latent_effects_saved'):
        require(meta[flag] is True, 'Computational provenance flag: '+flag)
    schedule = ctx['contract']['sampling_schedule']
    require(1 <= len(meta['attempts']) <= len(schedule), 'Attempt count')
    for i, attempt in enumerate(meta['attempts']):
        expected_seed = int.from_bytes(hashlib.sha256(('BatV15|'+key+'|attempt'+str(i)).encode()).digest()[:4], 'little') % 2147483647
        require(attempt['attempt'] == i+1 and attempt['config'] == schedule[i] and attempt['seed'] == expected_seed,
                'Fixed sampling/seed')
        if i+1 < len(meta['attempts']):
            require(attempt['diagnostics']['passed'] is False, 'Successful trial was repeated')
    require(meta['diagnostics'] == meta['attempts'][-1]['diagnostics'] and meta['diagnostics']['passed'] is True,
            'Final diagnostic gate')
    npz = path.with_suffix('.npz')
    require(meta['posterior_npz'] == npz.name and sha(npz) == meta['posterior_npz_sha256'], 'Posterior bytes')
    with np.load(npz, allow_pickle=False) as archive:
        a = {n: archive[n] for n in archive.files}
    require(a['test_pair_ids'].astype(str).tolist() == meta['test_pair_ids'], 'Saved test order')
    shape = (4, schedule[len(meta['attempts'])-1]['draws'])
    dimensions = dict(alpha=shape, sigma_landscape=shape, sigma_phylo=shape, sigma_species=shape,
                      rho=shape, z_landscape=(*shape, 13), z_phylo=(*shape, 24), z_species=(*shape, 24),
                      eta=(*shape, len(spec['test_pair_ids'])), p=(*shape, len(spec['test_pair_ids'])),
                      energy=shape, diverging=shape, num_steps=shape, accept_prob=shape)
    for name, size in dimensions.items():
        require(name in a and a[name].shape == size and np.isfinite(a[name]).all(), 'Posterior dimensions: '+name)
        if name not in ('diverging', 'num_steps'):
            require(a[name].dtype == np.dtype('float64'), 'Float64 posterior: '+name)
    require(((a['rho'] > 0) & (a['rho'] < 1)).all(), 'rho support')
    for name in ('sigma_landscape', 'sigma_phylo', 'sigma_species'):
        require((a[name] > 0).all(), 'Positive scale')
    scaler = module.scale(ctx['rows'], spec['train_pair_ids'])
    scale_error = module.check_scale(meta['scaling'], scaler, key)
    allrows = ctx['rows_list']
    species = np.array([ctx['keys'].index(r['taxon_key']) for r in allrows])
    forest = np.array([ctx['forests'].index(r['landscape_id']) for r in allrows])
    eta = np.array([float(r['log_effort_offset']) for r in allrows])[None, None, :] + a['alpha'][..., None]
    eta = eta + a['sigma_landscape'][..., None] * a['z_landscape'][..., forest]
    correlated = np.einsum('ij,cdj->cdi', ctx['chol'], a['z_phylo'])
    effects = a['sigma_phylo'][..., None] * correlated + a['sigma_species'][..., None] * a['z_species']
    eta = eta + effects[..., species]
    if spec['model'] in NEW_MODELS:
        require(a['beta'].shape == (*shape, len(ACTIVE[spec['model']])) and a['beta'].dtype == np.dtype('float64')
                and np.isfinite(a['beta']).all(), 'Exact active trait-block coefficients')
        features = np.array([[float(r[t]) for t in TRAITS] for r in allrows])
        x = (features-np.asarray(scaler['trait_mean']))/np.asarray(scaler['trait_sd'])
        eta += np.einsum('ni,cdi->cdn', x[:, ACTIVE[spec['model']]], a['beta'])
    else:
        require('beta' not in a, 'Unplanned trait parameter')
    if spec['model'] in NEW_MODELS:
        require(a['theta_diet'].shape == shape and a['theta_diet'].dtype == np.dtype('float64')
                and np.isfinite(a['theta_diet']).all(), 'Diet coefficient')
        plant = np.array([float(r['plant_diet_fraction']) for r in allrows])
        plant = (plant-scaler['plant_fraction_mean'])/scaler['plant_fraction_sd']
        eta += a['theta_diet'][..., None]*plant
    else:
        require('theta_diet' not in a, 'Unplanned diet parameter')
    test_index = [ctx['ids'].index(p) for p in spec['test_pair_ids']]
    eta_error = module.near(eta[..., test_index], a['eta'], key+': reconstructed eta')
    p_error = module.near(expit(eta[..., test_index]), a['p'], key+': probability', 1e-12)
    recomputed_diagnostics = module.diagnose(a, eta, meta['diagnostics'], eta[..., test_index])
    y = np.array([ctx['rows'][p]['upper_count'] for p in spec['test_pair_ids']])
    n = y+np.array([ctx['rows'][p]['lower_count'] for p in spec['test_pair_ids']])
    target_eta = eta[..., test_index]
    log_kappa = (np.log1p(-a['rho'])-np.log(a['rho']))[..., None]
    concentration_a = np.exp(log_kappa-np.logaddexp(0., -target_eta))
    concentration_b = np.exp(log_kappa-np.logaddexp(0., target_eta))
    likelihood = betabinom.logpmf(y, n, concentration_a, concentration_b)
    require(np.isfinite(likelihood).all(), 'Finite independent beta-binomial log density')
    score = logsumexp(likelihood, axis=(0, 1))-math.log(np.prod(shape))
    means = expit(target_eta).mean(axis=(0, 1))
    output = {}
    for i, pid in enumerate(spec['test_pair_ids']):
        observed = y[i]/n[i]
        output[pid] = dict(log_predictive_density=float(score[i]), predicted_mean_fraction=float(means[i]),
                           observed_fraction=float(observed), absolute_fraction_error=float(abs(means[i]-observed)),
                           signed_fraction_error=float(means[i]-observed), upper_count=int(y[i]),
                           lower_count=int(n[i]-y[i]), total_count=int(n[i]), posterior_draws=int(np.prod(shape)))
    parameters = []
    if spec['kind'] == 'full':
        components = [(name, a[name]) for name in ('alpha', 'sigma_landscape', 'sigma_phylo', 'sigma_species', 'rho')]
        if 'beta' in a:
            components += [('beta['+t+']', a['beta'][..., i]) for i, t in enumerate(TRAITS[j] for j in ACTIVE[spec['model']])]
        if 'theta_diet' in a:
            components.append(('theta_diet', a['theta_diet']))
        for name, values in components:
            q = np.quantile(values, [.025, .05, .5, .95, .975])
            parameters.append(dict(model=spec['model'], parameter=name, mean=float(values.mean()), median=float(q[2]),
                                   lower_95=float(q[0]), upper_95=float(q[4]), lower_90=float(q[1]), upper_90=float(q[3]),
                                   posterior_probability_positive=float((values > 0).mean())))
    receipt = dict(fit_key=key, model=spec['model'], kind=spec['kind'],
                   metadata_sha256=sha(path), posterior_sha256=sha(npz), attempts=len(meta['attempts']),
                   train_rows=len(spec['train_pair_ids']), test_rows=len(spec['test_pair_ids']),
                   eta_max_abs_error=eta_error, p_max_abs_error=p_error, scaling_max_abs_error=scale_error,
                   diagnostics_recomputed=True, diagnostics=recomputed_diagnostics)
    return output, parameters, receipt




def verify_rows(module, base, contexts_by_scenario, scores, out):
    fields = ("scenario_id", "kind", "model", "mode", "fold_id", "pair_id")
    published = keys(load_csv(out/"row_predictions.csv"), fields)
    expected, independent, errors = {}, [], collections.defaultdict(float)
    for scenario, ctx in contexts_by_scenario.items():
        for model in NEW_MODELS:
            for pid in ctx["ids"]:
                expected[scenario, "full", model, "full_descriptive", "full", pid] = (f"full_{model}_all109", 1/109)
            for fid, fold in ctx["folds"].items():
                if not fold["support_eligible"]:
                    continue
                eligible = [f for f in ctx["folds"].values() if f["support_eligible"] and f["mode"] == fold["mode"]]
                nforests = len({f["held_landscape"] for f in eligible})
                npanels = sum(f["held_landscape"] == fold["held_landscape"] for f in eligible)
                for pid in fold["test_pair_ids"]:
                    expected[scenario, "cv", model, fold["mode"], fid, pid] = (f"cv_{model}_{ctx['owner'][fid]}", 1/(nforests*npanels*len(fold["test_pair_ids"])))
    require(set(published) == set(expected) and len(expected) == 2184, "Exact 2184 new prediction-row identities")
    for key, (fit, weight) in expected.items():
        scenario, kind, model, mode, fid, pid = key
        ref, ctx, own = published[key], contexts_by_scenario[scenario], dict(scores[scenario, fit][pid])
        require(ref["fit_key"] == fit and ref["landscape_id"] == ctx["rows"][pid]["landscape_id"]
                and ref["panel_id"] == ctx["rows"][pid]["panel_id"], "Row source/provenance")
        require(ref["taxon_key"] == ctx["rows"][pid]["taxon_key"] and ref["genus"] == ctx["rows"][pid]["genus"], "Taxon row index")
        for metric in module.EXACT_METRICS:
            errors[metric] = max(errors[metric], module.near(own[metric], ref[metric], "Predictive row: "+metric))
        for field in ("upper_count", "lower_count", "total_count", "posterior_draws"):
            require(int(ref[field]) == own[field], "Prediction count/draw field: " + field)
        errors["row_weight"] = max(errors["row_weight"], module.near(weight, ref["final_row_weight"], "Fixed row weight", 1e-14))
        module.near(ref["scenario_effort_ratio"], ctx["pins"]["scenario_effort_ratio"], "Row scenario effort", 1e-15)
        train = ctx["specs"][fit]["train_pair_ids"]
        require(int(ref["test_offset_changed"]) == int(pid in ctx["changed"])
                and int(ref["training_contains_guaribas"]) == int(bool(set(train) & set(ctx["overlay"]))), "Training/target intervention flags")
        for name, field in (("taxon_seen_in_training", "taxon_key"), ("genus_seen_in_training", "genus")):
            require(int(ref[name]) == int(ctx["rows"][pid][field] in {ctx["rows"][p][field] for p in train}), "Seen training taxon/genus flag")
        require(ref["diagnostics_passed"] == "1" and (kind == "full" or ref["cv_mode_complete"] == "1"), "Released row gate")
        for level in (90, 95):
            lo, hi = int(ref[f"predictive_count_lower_{level}"]), int(ref[f"predictive_count_upper_{level}"])
            require(0 <= lo <= hi <= own["total_count"], "Predictive count interval support")
            covered = int(lo <= own["upper_count"] <= hi)
            require(covered == int(ref[f"covered_{level}"]), "Saved count interval inclusion")
            own[f"covered_{level}"] = covered
        independent.append(dict(zip(fields, key), fit_key=fit, landscape_id=ref["landscape_id"], panel_id=ref["panel_id"],
                                final_row_weight=weight, **own))
    return independent, dict(errors)


def reference_rows(module, base, args):
    fields = ("scenario_id", "kind", "model", "mode", "fold_id", "pair_id")
    copied = keys(load_csv(args.readback_dir / "reference_row_predictions.csv"), fields)
    originals = []
    for version, directory, pins in (("v13", args.v13_readback_dir, V13_REFERENCE_PINS),
                                     ("v14", args.v14_readback_dir, V14_REFERENCE_PINS)):
        for original in load_csv(directory / "row_predictions.csv"):
            if original["model"] not in ("D", "TD"):
                continue
            scenario = NOMINAL if version == "v13" else original["scenario_id"]
            require(scenario in SCENARIOS and (version == "v13" or scenario != NOMINAL), "Reference source scenario")
            row = dict(original, scenario_id=scenario)
            key = tuple(row[f] for f in fields)
            require(key in copied, "Missing frozen D/TD reference row")
            ref = copied[key]
            require(ref["reference_source_version"] == version
                    and ref["reference_row_predictions_sha256"] == pins["row_predictions.csv"]
                    and ref["reference_scoring_receipt_sha256"] == pins["scoring_receipt.json"]
                    and ref["reference_numerical_readback_sha256"] == pins["numerical_readback.json"], "Reference row receipt chain")
            for metric in (*module.ALL_METRICS, "final_row_weight"):
                # Copying frozen values requires equality, not a fresh tolerance.
                value = float(row[metric])
                require(math.isfinite(value) and value == float(ref[metric]), "Exact frozen numerical row copy: " + metric)
                row[metric] = value
            for name in ("fit_key", "landscape_id", "panel_id", "taxon_key", "genus", "upper_count", "lower_count", "total_count",
                         "posterior_draws", "score_role", "diagnostics_passed", "cv_mode_complete"):
                require(ref[name] == original[name], "Exact frozen row metadata: " + name)
            source = base["rows"][row["pair_id"]]
            require(all(row[f] == source[f] for f in ("landscape_id", "panel_id", "taxon_key", "genus")), "Reference source row index")
            require(int(row["upper_count"]) == source["upper_count"] and int(row["lower_count"]) == source["lower_count"],
                    "Reference counts match frozen source")
            module.near(ref["scenario_effort_ratio"], SCENARIOS[scenario][0] / SCENARIOS[scenario][1], "Reference scenario ratio", 1e-15)
            originals.append(row)
    original = keys(originals, fields)
    expected = set()
    for scenario in SCENARIOS:
        for model in ("D", "TD"):
            for pid in base["ids"]:
                key = (scenario, "full", model, "full_descriptive", "full", pid)
                expected.add(key)
                require(original[key]["fit_key"] == f"full_{model}_all109"
                        and original[key]["final_row_weight"] == 1/109, "Frozen full-fit reference identity/weight")
            for fid, fold in base["folds"].items():
                if not fold["support_eligible"]:
                    continue
                eligible = [f for f in base["folds"].values() if f["mode"] == fold["mode"] and f["support_eligible"]]
                nforests = len({f["held_landscape"] for f in eligible})
                npanels = sum(f["held_landscape"] == fold["held_landscape"] for f in eligible)
                for pid in fold["test_pair_ids"]:
                    key = (scenario, "cv", model, fold["mode"], fid, pid)
                    expected.add(key)
                    require(original[key]["fit_key"] == f"cv_{model}_{base['owner'][fid]}"
                            and original[key]["final_row_weight"] == 1/(nforests*npanels*len(fold["test_pair_ids"])),
                            "Frozen CV reference identity/weight")
    require(set(copied) == set(original) == expected and len(expected) == 2184, "Exact 2184 frozen D/TD reference rows")
    return originals


def verify_aggregates(module, base, rows, nominal, out, summary, args):
    """Use explicit per-observation weights, independent of grouped scorer means."""
    combined, errors = [*nominal, *rows], collections.defaultdict(float)
    versions = tuple(SCENARIOS)
    means = keys(load_csv(out/"model_scores.csv"), ("scenario_id", "target_group", "mode", "model"))
    contrasts = keys(load_csv(out/"model_comparison.csv"), ("scenario_id", "target_group", "mode", "comparison"))
    forest_table = keys(load_csv(out/"per_landscape_scores.csv"), ("scenario_id", "target_group", "mode", "model", "landscape_id"))
    local_contrasts = keys(load_csv(out/"per_landscape_comparisons.csv"), ("scenario_id", "target_group", "mode", "comparison", "landscape_id"))
    references = keys(load_csv(out / "reference_model_comparison.csv"), ("scenario_id", "target_group", "mode"))
    frozen_references = keys([r for r in load_csv(args.v14_readback_dir / "model_comparison.csv")
                              if r["comparison"] == "traits_beyond_diet"], ("scenario_id", "target_group", "mode"))
    frozen_local = keys([r for r in load_csv(args.v14_readback_dir / "per_landscape_comparisons.csv")
                         if r["comparison"] == "traits_beyond_diet"], ("scenario_id", "target_group", "mode", "landscape_id"))
    require(set(references) == set(frozen_references) and len(references) == 27, "All 27 immutable TD-D contexts")
    for identity, frozen in frozen_references.items():
        require(all(references[identity][field] == value for field, value in frozen.items()), "Exact copied TD-D reference table")
        require(references[identity]["reference_role"] == "frozen_context_reference"
                and references[identity]["reference_source_version"] == "v14"
                and references[identity]["reference_source_sha256"] == V14_REFERENCE_PINS["model_comparison.csv"],
                "TD-D reference table provenance")
    touched = collections.defaultdict(set)
    forest_scores, target_info = {}, {}
    sign_audit = dict(
        continuous_tolerance=1e-9,
        continuous_tolerance_changed=False,
        zero_definition="Exact serialized float equality to zero; no near-zero threshold or rounding",
        count_source="Serialized local deltas, exactly rederived from serialized forest means and independently checked numerically",
        exact_local_delta_values_checked=0,
        exact_csv_sign_count_fields_checked=0,
        exact_nested_sign_count_fields_checked=0,
        raw_independent_count_field_disagreements=0,
        raw_independent_sign_disagreements=[])

    def numeric(value, other, label, tolerance=1e-9):
        errors[label] = max(errors[label], module.near(value, other, label, tolerance))

    def exact_count(value, expected, label):
        number = float(value)
        require(math.isfinite(number) and number.is_integer() and number >= 0
                and number == expected, "Exact integer sign count: " + label)

    def checked_local_values(independent_values, serialized_values, derived_values, identity, forests, metric):
        independent_values = np.asarray(independent_values, dtype=float)
        serialized_values = np.asarray(serialized_values, dtype=float)
        derived_values = np.asarray(derived_values, dtype=float)
        require(independent_values.shape == serialized_values.shape == derived_values.shape == (len(forests),)
                and np.isfinite(independent_values).all() and np.isfinite(serialized_values).all()
                and np.isfinite(derived_values).all(), "Finite identical local delta rosters")
        require(np.array_equal(serialized_values, derived_values),
                "Serialized local delta differs from exact forest-mean subtraction: " + str(identity) + "/" + metric)
        sign_audit["exact_local_delta_values_checked"] += len(forests)
        # This is the same continuous tolerance used before the erratum. It is
        # checked before any reported integer count is read or accepted.
        numeric(independent_values, serialized_values, "independent_local_delta_readback")
        mask = np.sign(independent_values) != np.sign(serialized_values)
        if mask.any():
            changes = [dict(landscape_id=forest, independent_delta=float(independent),
                            serialized_delta=float(serialized), absolute_difference=float(abs(independent-serialized)),
                            independent_sign=int(np.sign(independent)), serialized_sign=int(np.sign(serialized)))
                       for forest, independent, serialized, changed in zip(
                           forests, independent_values, serialized_values, mask) if changed]
            sign_audit["raw_independent_sign_disagreements"].append(
                dict(identity=identity, metric=metric, differences=changes,
                     every_serialized_disagreement_is_exact_zero=all(x["serialized_delta"] == 0. for x in changes)))
        return serialized_values

    def stats_check(values, prefix, label, row, category, checked_serialized_values):
        statistics = module.bootstrap_stats(values, label)
        counts = dict(positive_landscapes=int((checked_serialized_values > 0).sum()),
                      negative_landscapes=int((checked_serialized_values < 0).sum()),
                      zero_landscapes=int((checked_serialized_values == 0).sum()))
        require(sum(counts.values()) == len(values), "Exhaustive exact sign categories")
        confirmed = dict(statistics)
        for name, value in statistics.items():
            field = prefix+name
            if name in SIGN_COUNTS:
                exact_count(row[field], counts[name], field)
                sign_audit["exact_csv_sign_count_fields_checked"] += 1
                sign_audit["raw_independent_count_field_disagreements"] += int(value != counts[name])
                confirmed[name] = counts[name]
            elif value is None:
                require(row[field] in ("", None), "Single forest has no resampling interval: " + field)
            else:
                numeric(value, row[field], category)
        require(sum(float(row[prefix+name]) for name in SIGN_COUNTS) == len(values), "Reported sign counts sum to forest count")
        return confirmed

    for scenario in versions:
        for mode in module.MODES:
            selected = [r for r in combined if r["scenario_id"] == scenario and r["kind"] == "cv" and r["mode"] == mode]
            all_forests = sorted({r["landscape_id"] for r in selected})
            require(len(selected) == 4*dict(zip(module.MODES, (109, 73, 73)))[mode], "Same native target cardinality")
            for model in module.MODELS:
                for forest in all_forests:
                    rr = [r for r in selected if r["model"] == model and r["landscape_id"] == forest]
                    w = [float(r["final_row_weight"])*len(all_forests) for r in rr]
                    numeric(math.fsum(w), 1., "within_forest_weights", 1e-14)
                    score = {m: math.fsum(float(r[m])*weight for r, weight in zip(rr, w)) for m in module.ALL_METRICS}
                    forest_scores[scenario, mode, model, forest] = score
            for group in GROUPS:
                forests = [f for f in all_forests if group == "all_forests" or (f == FOCAL) == (group == "guaribas")]
                target = [r for r in selected if r["model"] == "D" and r["landscape_id"] in forests]
                panels, nrows = len({r["panel_id"] for r in target}), len(target)
                target_info[mode, group] = (forests, panels, nrows)
                nested = summary["scenario_results"][scenario][mode][group]
                require(nested["landscapes"] == forests and nested["panels"] == panels and nested["test_rows"] == nrows, "Nested target roster")
                for model in module.MODELS:
                    identity = scenario, group, mode, model
                    touched["means"].add(identity)
                    ref = means[identity]
                    require(int(ref["landscapes"]) == len(forests) and int(ref["panels"]) == panels and int(ref["test_rows"]) == nrows, "Model target sizes")
                    for metric in module.ALL_METRICS:
                        overall = math.fsum(forest_scores[scenario, mode, model, f][metric] for f in forests)/len(forests)
                        numeric(overall, ref[metric], "model_means")
                        numeric(overall, nested["model_scores"][model][metric], "nested_model_means")
                    for f in forests:
                        identity_f = (*identity, f)
                        touched["forests"].add(identity_f)
                        ref_f = forest_table[identity_f]
                        local_rows = [r for r in target if r["landscape_id"] == f]
                        require(int(ref_f["panels"]) == len({r["panel_id"] for r in local_rows})
                                and int(ref_f["pairs"]) == len(local_rows), "Forest target sizes")
                        for metric in module.ALL_METRICS:
                            numeric(forest_scores[scenario, mode, model, f][metric], ref_f[metric], "forest_means")
                for name, previous, added, original_role in module.CONTRASTS:
                    identity = scenario, group, mode, name
                    touched["contrasts"].add(identity)
                    ref = contrasts[identity]
                    role = original_role if group == "all_forests" else "descriptive_sensitivity_subgroup"
                    require(ref["role"] == role and ref["previous_model"] == previous and ref["added_model"] == added,
                            "Scheduled contrast identity")
                    require(int(ref["landscapes"]) == len(forests) and int(ref["panels"]) == panels
                            and int(ref["test_rows"]) == nrows and ref["within_version_role"] == original_role,
                            "Contrast denominators and original role")
                    log = [forest_scores[scenario, mode, added, f]["log_predictive_density"]
                           - forest_scores[scenario, mode, previous, f]["log_predictive_density"] for f in forests]
                    error = [forest_scores[scenario, mode, previous, f]["absolute_fraction_error"]
                             - forest_scores[scenario, mode, added, f]["absolute_fraction_error"] for f in forests]
                    prefix = "v15:"+group+":"+mode
                    identity_note = dict(scenario_id=scenario, target_group=group, mode=mode,
                                         change_kind="within_scenario_contrast", comparison=name)
                    serialized_log = checked_local_values(
                        log, [float(local_contrasts[(*identity, f)]["logscore_gain"]) for f in forests],
                        [float(forest_table[scenario, group, mode, added, f]["log_predictive_density"])
                         - float(forest_table[scenario, group, mode, previous, f]["log_predictive_density"]) for f in forests],
                        identity_note, forests, "logscore_gain")
                    serialized_error = checked_local_values(
                        error, [float(local_contrasts[(*identity, f)]["absolute_fraction_error_reduction"]) for f in forests],
                        [float(forest_table[scenario, group, mode, previous, f]["absolute_fraction_error"])
                         - float(forest_table[scenario, group, mode, added, f]["absolute_fraction_error"]) for f in forests],
                        identity_note, forests, "absolute_fraction_error_reduction")
                    ls = stats_check(log, "logscore_gain_", prefix+":"+name+":logscore", ref, "contrast_statistics", serialized_log)
                    es = stats_check(error, "absolute_error_reduction_", prefix+":"+name+":absolute_error", ref, "contrast_statistics", serialized_error)
                    detail = next(c for c in nested["comparisons"] if c["name"] == name)
                    require(detail["previous_model"] == previous and detail["added_model"] == added
                            and detail["role"] == role and detail["within_version_role"] == original_role,
                            "Nested contrast model and role identities")
                    for own, field in ((ls, "logscore_gain"), (es, "absolute_fraction_error_reduction")):
                        for k, v in own.items():
                            if k in SIGN_COUNTS:
                                exact_count(detail[field][k], v, "Nested " + field + "/" + k)
                                sign_audit["exact_nested_sign_count_fields_checked"] += 1
                            elif v is None:
                                require(detail[field][k] is None, "Nested single-forest interval")
                            else:
                                numeric(v, detail[field][k], "nested_contrast_statistics")
                    for f, lg, er in zip(forests, log, error):
                        identity_f = (*identity, f)
                        touched["local_contrasts"].add(identity_f)
                        lr = local_contrasts[identity_f]
                        require(lr["previous_model"] == previous and lr["added_model"] == added
                                and lr["role"] == role and lr["within_version_role"] == original_role,
                                "Local contrast model and role identities")
                        numeric(lg, lr["logscore_gain"], "local_contrast")
                        numeric(er, lr["absolute_fraction_error_reduction"], "local_contrast")
                    local_nested = keys(detail["per_landscape"], ("landscape_id",))
                    require(set(local_nested) == {(f,) for f in forests}, "Nested per-forest contrast roster")
                    for i, f in enumerate(forests):
                        require(local_nested[f,]["logscore_gain"] == serialized_log[i]
                                and local_nested[f,]["absolute_fraction_error_reduction"] == serialized_error[i],
                                "Nested exact serialized contrast values")
                # The original TD-D gain is a frozen context reference. Check
                # its old bootstrap label and independent continuous values,
                # while retaining its already verified exact serialized signs.
                identity = scenario, group, mode
                touched["references"].add(identity)
                rr = references[identity]
                log = [forest_scores[scenario, mode, "TD", f]["log_predictive_density"]
                       - forest_scores[scenario, mode, "D", f]["log_predictive_density"] for f in forests]
                error = [forest_scores[scenario, mode, "D", f]["absolute_fraction_error"]
                         - forest_scores[scenario, mode, "TD", f]["absolute_fraction_error"] for f in forests]
                identity_note = dict(scenario_id=scenario, target_group=group, mode=mode,
                                     change_kind="frozen_context_reference", comparison="traits_beyond_diet")
                # Frozen values were computed by the same immutable weighted
                # aggregation. Exact subtraction is checked again in v15.
                sl = checked_local_values(log,
                    [float(frozen_local[(*identity, f)]["logscore_gain"]) for f in forests],
                    [float(forest_table[scenario, group, mode, "TD", f]["log_predictive_density"])
                     - float(forest_table[scenario, group, mode, "D", f]["log_predictive_density"]) for f in forests],
                    identity_note, forests, "reference_logscore_gain")
                se = checked_local_values(error,
                    [float(frozen_local[(*identity, f)]["absolute_fraction_error_reduction"]) for f in forests],
                    [float(forest_table[scenario, group, mode, "D", f]["absolute_fraction_error"])
                     - float(forest_table[scenario, group, mode, "TD", f]["absolute_fraction_error"]) for f in forests],
                    identity_note, forests, "reference_absolute_fraction_error_reduction")
                prefix = ("v13:" + mode if group == "all_forests" else "v14:" + group + ":" + mode) + ":traits_beyond_diet"
                ls = stats_check(log, "logscore_gain_", prefix + ":logscore", rr, "reference_statistics", sl)
                es = stats_check(error, "absolute_error_reduction_", prefix + ":absolute_error", rr, "reference_statistics", se)
                detail = nested["reference_comparison"]
                require(detail["name"] == "traits_beyond_diet" and detail["previous_model"] == "D" and detail["added_model"] == "TD"
                        and detail["reference_role"] == "frozen_context_reference"
                        and detail["source_sha256"] == V14_REFERENCE_PINS["model_comparison.csv"], "Nested frozen context identity")
                for stats, label in ((ls, "logscore_gain"), (es, "absolute_fraction_error_reduction")):
                    for k, value in stats.items():
                        if k in SIGN_COUNTS:
                            exact_count(detail[label][k], value, "Nested frozen reference sign count")
                            sign_audit["exact_nested_sign_count_fields_checked"] += 1
                        elif value is None:
                            require(detail[label][k] is None, "Nested reference one-forest interval")
                        else:
                            numeric(value, detail[label][k], "nested_reference_statistics")
                local_nested = keys(detail["per_landscape"], ("landscape_id",))
                require(set(local_nested) == {(f,) for f in forests}, "Nested frozen reference forest roster")
                for i, f in enumerate(forests):
                    require(local_nested[f,]["logscore_gain"] == sl[i]
                            and local_nested[f,]["absolute_fraction_error_reduction"] == se[i], "Nested frozen reference local values")
    for label, table in (("means", means), ("contrasts", contrasts), ("forests", forest_table),
                         ("local_contrasts", local_contrasts), ("references", references)):
        require(touched[label] == set(table), "Exact complete table roster: " + label)
    require(len(means) == len(contrasts) == 108 and len(references) == 27
            and len(forest_table) == len(local_contrasts) == 840, "Complete aggregate table cardinalities")
    require(set(summary["scenario_results"]) == set(SCENARIOS)
            and all(set(summary["scenario_results"][s]) == set(MODES) for s in SCENARIOS)
            and all(set(summary["scenario_results"][s][m]) == set(GROUPS) for s in SCENARIOS for m in MODES),
            "Exact nested effort/mode/group identities")
    for s in SCENARIOS:
        for m in MODES:
            for g in GROUPS:
                require([c["name"] for c in summary["scenario_results"][s][m][g]["comparisons"]]
                        == [c[0] for c in CONTRASTS], "Exactly four nested new contrasts")
    return dict(max_abs_errors=dict(errors), discrete_sign_validation=sign_audit,
                verified_table_rows={"model_scores.csv": len(means), "model_comparison.csv": len(contrasts),
                    "per_landscape_scores.csv": len(forest_table), "per_landscape_comparisons.csv": len(local_contrasts),
                    "reference_model_comparison.csv": len(references)},
                fixed_old_reference_posteriors_recomputed=False, scenario_pooling_performed=False)


def run(args):
    module, base, cases, design, contract, reference_proof = contexts(args)
    out = args.readback_dir
    summary, execution, receipt = (read_json(out / name) for name in
                                   ("summary.json", "execution_completeness.json", "scoring_receipt.json"))
    require(summary["status"] == "COMPLETE_RETROSPECTIVE_TRAIT_BLOCK_ABLATION" and summary["performance_released"] is True,
            "Scoring must complete before independent verification")
    require(summary["primary_cv_mode"] == "leave_landscape_and_panel_genera"
            and summary["primary_endpoint"] == "log_predictive_density"
            and summary["secondary_endpoint"] == "absolute_fraction_error"
            and summary["primary_contrasts"] == ["TD-DA", "TD-DW"]
            and summary["secondary_contrasts"] == ["DW-D", "DA-D"]
            and summary["new_independent_ecological_holdouts"] == 0, "Frozen retrospective interpretation")
    require(summary["scenarios"] == design["trait_blocks"]
            and summary["reference_verification"] == reference_proof
            and receipt["reference_verification"] == reference_proof, "Published design/reference chain")
    require(execution["status"] == "COMPLETE_ALL_216_DIAGNOSTICS_PASSED"
            and execution["expected_fits"] == execution["diagnostic_passed_fits"] == 216
            and execution["expected_full_fits"] == 6 and execution["expected_cv_fits"] == 210
            and execution["posterior_reuse"] is False and execution["performance_released"] is True,
            "Complete joint 216-fit release gate")
    require(set(receipt["outputs"]) == set(OUTPUTS) and receipt["row_predictions"] == receipt["reference_row_predictions"] == 2184,
            "Exact complete score-output manifest")
    require(receipt["scorer_sha256"] == sha(HERE / "summarize_trait_blocks.py")
            and receipt["frozen_v13_scorer_sha256"] == V13_SCORER_SHA
            and receipt["v13_readback_pins"] == V13_REFERENCE_PINS and receipt["v14_readback_pins"] == V14_REFERENCE_PINS,
            "Published scorer and reference pins")
    expected_pins = {s: c["pins"] for s, c in cases.items()}
    require(receipt["producer_pins"] == execution["expected_producer_pins"] == expected_pins, "All published producer pins")
    for name, digest in receipt["outputs"].items():
        require(sha(out / name) == digest, "Released score output bytes: " + name)
    for scenario, ctx in cases.items():
        fits_dir = args.result_dir / scenario / "fits"
        require({p.stem for p in fits_dir.glob("*.json")} == set(ctx["specs"])
                and {p.stem for p in fits_dir.glob("*.npz")} == set(ctx["specs"]), "Exact 72 metadata/posterior pairs per scenario")
    scores, parameters, fit_receipts = {}, [], []
    for scenario, ctx in cases.items():
        for index, (key, spec) in enumerate(sorted(ctx["specs"].items()), 1):
            values, pars, fit_receipt = replay_fit(key, spec, ctx, args.result_dir / scenario, module)
            scores[scenario, key] = values
            parameters.extend(dict(p, scenario_id=scenario, fit_key=key) for p in pars)
            fit_receipts.append(dict(fit_receipt, scenario_id=scenario))
            if index % 12 == 0 or index == 72:
                print(json.dumps(dict(event="independent_trait_block_readback", scenario=scenario, completed=index, expected=72)), flush=True)
    require(len(fit_receipts) == 216, "Every fresh fit independently verified")
    independent, row_errors = verify_rows(module, base, cases, scores, out)
    reference = reference_rows(module, base, args)
    aggregates = verify_aggregates(module, base, independent, reference, out, summary, args)
    published_parameters = keys(load_csv(out / "parameters.csv"), ("scenario_id", "fit_key", "model", "parameter"))
    own_parameters = keys(parameters, ("scenario_id", "fit_key", "model", "parameter"))
    require(set(published_parameters) == set(own_parameters) and len(own_parameters) == 51, "Exact full-fit active parameter roster")
    parameter_error = 0.
    for key, own in own_parameters.items():
        row = published_parameters[key]
        require(row["kind"] == "full" and row["diagnostics_passed"] == "1", "Full parameter descriptive scope")
        for metric in ("mean", "median", "lower_95", "upper_95", "lower_90", "upper_90"):
            parameter_error = max(parameter_error, module.near(own[metric], row[metric], "Conditional full parameter summary"))
        if own["parameter"].startswith("beta[") or own["parameter"] == "theta_diet":
            parameter_error = max(parameter_error, module.near(own["posterior_probability_positive"], row["posterior_probability_positive"],
                                                               "Conditional coefficient probability"))
    fold_table = keys(load_csv(out / "fold_status.csv"), ("scenario_id", "model", "fold_id"))
    require(set(fold_table) == {(s, m, f) for s in SCENARIOS for m in NEW_MODELS for f in base["folds"]}
            and len(fold_table) == 270, "Complete supported and unsupported fold status roster")
    for (scenario, model, fid), row in fold_table.items():
        fold = base["folds"][fid]
        require(int(row["support_eligible"]) == int(fold["support_eligible"])
                and row["score_state"] == ("valid" if fold["support_eligible"] else "unsupported")
                and row["mode"] == fold["mode"] and row["held_landscape"] == fold["held_landscape"]
                and row["test_panel"] == fold["test_panel"]
                and row["fit_key"] == (f"cv_{model}_{base['owner'][fid]}" if fold["support_eligible"] else ""), "Exact fold status/fit identity")
    diagnostic_table = keys(load_csv(out / "diagnostics.csv"), ("scenario_id", "fit_key"))
    execution_rows = keys(execution["fit_status_records"], ("scenario_id", "fit_key"))
    fit_keys = {(r["scenario_id"], r["fit_key"]) for r in fit_receipts}
    require(set(diagnostic_table) == set(execution_rows) == fit_keys and len(fit_keys) == 216, "Exact diagnostics/execution fit roster")
    for check in fit_receipts:
        identity = check["scenario_id"], check["fit_key"]
        row, record = diagnostic_table[identity], execution_rows[identity]
        meta = read_json(args.result_dir / identity[0] / "fits" / (identity[1] + ".json"))
        require(record["score_state"] == "valid" and record["diagnostics_passed"] is True
                and row["score_state"] == "valid" and row["diagnostics_passed"] == "True", "Complete diagnostic table gate")
        require(json.loads(row["diagnostics"]) == record["diagnostics"] == meta["diagnostics"], "Serialized diagnostic table values")
        require(row["metadata_sha256"] == record["metadata_sha256"] == check["metadata_sha256"]
                and row["posterior_npz_sha256"] == record["posterior_npz_sha256"] == check["posterior_sha256"], "Diagnostic byte provenance")
        require(int(row["attempt_count"]) == record["attempt_count"] == check["attempts"]
                and int(row["train_rows"]) == record["train_rows"] == check["train_rows"]
                and int(row["test_rows"]) == record["test_rows"] == check["test_rows"], "Diagnostic attempt and row census")
    require(execution["repaired_fits"] == sum(r["attempts"] == 2 for r in fit_receipts)
            and execution["retained_fit_attempts"] == sum(r["attempts"] for r in fit_receipts), "Retained attempt census")
    require(summary["execution_summary"] == {k: execution[k] for k in summary["execution_summary"]}, "Nested execution census")
    module.write_csv(out / "independent_row_predictions.csv", independent)
    module.write_csv(out / "independent_fit_diagnostics.csv", [dict(
        scenario_id=r["scenario_id"], fit_key=r["fit_key"], model=r["model"], kind=r["kind"],
        eta_max_abs_error=r["eta_max_abs_error"], p_max_abs_error=r["p_max_abs_error"],
        max_rhat=max(r["diagnostics"]["max_rhat"], r["diagnostics"]["predictive_max_rhat"]),
        min_bulk_ess=min(r["diagnostics"]["min_bulk_ess"], r["diagnostics"]["predictive_min_bulk_ess"]),
        min_tail_ess=min(r["diagnostics"]["min_tail_ess"], r["diagnostics"]["predictive_min_tail_ess"]),
        min_bfmi=min(r["diagnostics"]["bfmi_by_chain"]), divergences=r["diagnostics"]["divergences"],
        attempts=r["attempts"], passed=r["diagnostics"]["passed"]) for r in fit_receipts])
    output = dict(status="PASS_ALL_216_FITS_AND_PAIRED_TRAIT_BLOCK_SCORES", generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                  verifier_sha256=sha(__file__), frozen_independent_v13_verifier_sha256=V13_VERIFIER_SHA,
                  corrected_v14_sign_count_method_sha256=V14_VERIFIER_SHA,
                  producer_pins=expected_pins, reference_verification=reference_proof,
                  fits_verified=216, new_prediction_rows_verified=2184, baseline_prediction_rows_verified=2184,
                  row_max_abs_errors=row_errors, aggregation_verification=aggregates, parameter_max_abs_error=parameter_error,
                  fit_receipts=fit_receipts, verified_score_outputs={name: sha(out / name) for name in OUTPUTS},
                  independent_outputs={name: sha(out / name) for name in ("independent_row_predictions.csv", "independent_fit_diagnostics.csv")},
                  baseline_posterior_recomputed=False, model_fitted=False, new_independent_ecological_holdouts=0,
                  limitations=["Predictive count intervals are checked for support, inclusion and aggregate coverage; their random draws are not independently regenerated.",
                               "Full in-sample posterior predictive checks are hashed and retained but not regenerated by this verifier.",
                               "Old D/TD scores are linked by fixed hashes to prior independent numerical receipts; old posterior arrays are not loaded.",
                               "Sign counts use exactly verified serialized local model differences; independent continuous scores retain the unchanged 1e-9 tolerance and raw sign discrepancies are audited.",
                               "Numerical agreement does not create independent ecological replication or an additive causal trait decomposition."])
    module.write_json(out / "numerical_readback.json", output)
    print(json.dumps(dict(status=output["status"], fits_verified=216, new_prediction_rows=2184,
                         max_logscore_error=row_errors["log_predictive_density"])), flush=True)
    return output


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True, help="Frozen prepared v13 input directory")
    parser.add_argument("--design-manifest", type=Path, required=True)
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--readback-dir", type=Path, required=True)
    parser.add_argument("--producer", type=Path, default=HERE / "run_trait_blocks.py")
    parser.add_argument("--contract", type=Path, default=HERE / "CONTRACT.json")
    parser.add_argument("--v13-readback-dir", type=Path, default=V13 / "readback")
    parser.add_argument("--v14-readback-dir", type=Path, default=V14 / "readback")
    parser.add_argument("--v12-readback-dir", type=Path, default=HERE.parent / "v12" / "readback")
    return parser.parse_args()


if __name__ == "__main__":
    run(arguments())
