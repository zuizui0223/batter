#!/usr/bin/env python3
"""Independently verify v14 offsets, 288 fits, scores, and paired summaries.

No producer or primary scorer is imported. The exact, separately implemented
v13 verifier supplies latent reconstruction, SciPy beta-binomial PMFs and ArviZ
diagnostics. Scenario overlays, row weights and all new comparisons below are
independent implementations. Frozen v13 baseline results are linked by hashes;
their historical posterior draws are not fitted or replayed again here.

Discrete signs are checked in two layers: every serialized forest delta must
equal its serialized forest-mean subtraction exactly and independently agree
numerically with raw posterior reconstruction under the original tolerance.
Positive/negative/exact-zero counts must then match those serialized deltas
exactly. Raw independent sign disagreements are retained, never rounded away.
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


HERE = Path(__file__).resolve().parent
V13 = HERE.parent / "v13"
SCENARIOS = {"ratio_1": (1, 1), "ratio_5_7": (5, 7)}
NOMINAL = "nominal_6_7"
FOCAL = "Guaribas_SEMA3"
GROUPS = ("all_forests", "guaribas", "other_forests")
SIGN_COUNTS = ("positive_landscapes", "negative_landscapes", "zero_landscapes")
VERIFIER_PIN = "1d6566b2bab677dbe7531f96a393cd30602cc50138fb93d190831654fc236813"
DESIGN_PIN = "a331469bcd60b6394fdb6b54be0a2f4f487e3b8aba55588927b0ecd4c9a52d92"
PRODUCER_PIN = "b9f3b09f6b858c2c7c9dde79e7b842af17738f964dcf6b987b36d8e1df0b14f7"
CONTRACT_PIN = "1855ccc631b058a26e5f1a4cd128c99e61a12cf2ff9258717613cb799079e0dd"
REFERENCE_PINS = {
    "row_predictions.csv": "b437ff478d93df9204140e05f08099a50a1b8ae6a73d69bbdfe66ab17bf8fb97",
    "summary.json": "d5761d8d1ac8464d66760160a4f8459b0e7479ab439c0bd6b3184591b2452ba4",
    "model_comparison.csv": "327cbd868f06b4c35d03987b465d6575fc6d0e09682e3b4ca31fecc6d6d4aa1b",
    "per_landscape_scores.csv": "4a01d9341e857b4b38756910e30c8600ff0ba8f6b507148499dce093c8ca24c4",
    "per_landscape_comparisons.csv": "19800743832617581eb9a04360b4057e73861f4f28a210a534ccacc473b5c595",
    "execution_completeness.json": "f1f657e7048683582694522cd7bbb031e41bb8f98c20a47ec8d8a0f8e6510874",
    "scoring_receipt.json": "5f8cdc2570c65e795822421c8e63918cf9fcbfba81aa1d005783bbdf4a6b4d64",
    "numerical_readback.json": "e9dd2cdcd5e7c4249bbe5bd54d20723e0a4d1a7b7fcf11294858cb3bc520ec8c",
}
OUTPUTS = (
    "row_predictions.csv", "reference_row_predictions.csv", "model_scores.csv", "model_comparison.csv",
    "per_landscape_scores.csv", "per_landscape_comparisons.csv", "scenario_model_changes.csv",
    "scenario_contrast_changes.csv", "scenario_per_landscape_changes.csv", "parameters.csv",
    "diagnostics.csv", "fold_status.csv", "posterior_predictive_checks.json", "execution_completeness.json", "summary.json")


def require(ok, message):
    if not bool(ok):
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_json(path):
    return json.loads(Path(path).read_text())


def load_csv(path):
    with Path(path).open(newline="") as stream:
        return list(csv.DictReader(stream))


def keys(rows, fields):
    result = {tuple(row[k] for k in fields): row for row in rows}
    require(len(result) == len(rows), "Duplicate composite keys: " + ",".join(fields))
    return result


def contexts(args):
    require(sha(V13/"numerical_readback.py") == VERIFIER_PIN, "Frozen independent numerical implementation")
    require(sha(args.input_dir/"design_manifest.json") == DESIGN_PIN and sha(V13/"CONTRACT.json") == CONTRACT_PIN,
            "Frozen baseline design and contract")
    spec = importlib.util.spec_from_file_location("bat_v14_independent_v13_verifier", V13/"numerical_readback.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    old = module.context(SimpleNamespace(input_dir=args.input_dir, design_manifest=args.input_dir/"design_manifest.json",
                                         contract=V13/"CONTRACT.json", v12_readback_dir=args.v12_readback_dir))
    design, contract = load_json(args.design_manifest), load_json(args.contract)
    require(sha(args.design_manifest) == contract["design_manifest_sha256"]
            and sha(args.producer) == contract["source_code_sha256"], "New scientific provenance")
    require(contract["v13_verifier_sha256"] == VERIFIER_PIN and contract["v13_design_manifest_sha256"] == DESIGN_PIN
            and contract["v13_source_code_sha256"] == PRODUCER_PIN and contract["v13_contract_sha256"] == CONTRACT_PIN,
            "Baseline scientific pins")
    require(contract["v13_readback_pins"] == REFERENCE_PINS, "Baseline score pin roster")
    for name, pin in REFERENCE_PINS.items():
        require(sha(args.v13_readback_dir/name) == pin, "Baseline result bytes: " + name)
    for field in ("cohort", "cohort_roster_sha256", "models", "model_definitions", "contrasts", "response",
                  "diet_definition", "trait_columns", "numerical_universe", "input_pins", "output_pins", "covariance",
                  "folds", "jobs", "support", "frozen_rules", "priors", "sampling", "diagnostic_gate", "scoring",
                  "uncertainty", "prediction_rules", "full_scaling_for_prior_or_full_fit_only"):
        require(design[field] == old["design"][field], "Preserved numerical design: " + field)
    for field in ("sampling_schedule", "python_major_minor", "chains"):
        require(contract[field] == old["contract"][field], "Preserved runtime rule: " + field)
    require(contract["runtime_versions"] == dict(old["contract"]["runtime_versions"], python="3.12.16"),
            "Preserved numerical versions plus exact frozen Python patch version")
    require(contract["fit_reuse"] is False and contract["expected_total_fits"] == 288, "Fresh 288-fit contract")
    block = design["effort_sensitivity"]
    changed = [p for p in old["ids"] if old["rows"][p]["landscape_id"] == FOCAL]
    require(len(changed) == 8 and block["changed_pair_ids"] == changed and block["landscape_id"] == FOCAL, "Focal eight rows")
    require(block["scenario_ids"] == list(SCENARIOS) and block["posterior_reuse"] is False
            and block["refit_all_scenarios"] is True and block["seed_policy"] == "same_v13_fit_key_attempt_seeds",
            "Scenario/fitting definition")
    require(block["nominal_effort_ratio"] == 6/7, "Nominal effort ratio")
    entries = {e["scenario_id"]: e for e in block["scenarios"]}
    require(len(entries) == len(block["scenarios"]) == 2 and set(entries) == set(SCENARIOS), "All effort alternatives")
    affected = sorted(j["tag"] for j in old["design"]["jobs"] if any(p in changed for p in j["train_pair_ids"]))
    unchanged = sorted(j["tag"] for j in old["design"]["jobs"] if not any(p in changed for p in j["train_pair_ids"]))
    require(affected == block["affected_cv_job_tags"] and unchanged == block["unaffected_cv_job_tags"]
            and len(affected) == 31 and len(unchanged) == 4, "Affected likelihood census")
    result = {}
    for scenario, (numerator, denominator) in SCENARIOS.items():
        definition, ratio = entries[scenario], numerator/denominator
        require(definition["ratio_numerator"] == numerator and definition["ratio_denominator"] == denominator
                and definition["effort_ratio"] == ratio and definition["changed_pair_ids"] == changed,
                "Declared alternative identity")
        module.near(definition["log_effort_offset"], math.log(ratio), "Alternative log offset", 1e-15)
        module.near(definition["offset_delta_from_nominal"], math.log(ratio)-math.log(6/7), "Offset difference", 1e-15)
        ctx = dict(old)
        ctx["rows_list"] = copy.deepcopy(old["rows_list"])
        ctx["rows"] = {r["pair_id"]: r for r in ctx["rows_list"]}
        for pid in changed:
            module.near(float(ctx["rows"][pid]["effort_ratio"]), 6/7, "Original effort ratio", 1e-15)
            ctx["rows"][pid]["effort_ratio"] = ratio
            ctx["rows"][pid]["log_effort_offset"] = math.log(ratio)
        vector = np.asarray([float(ctx["rows"][p]["log_effort_offset"]) for p in ctx["ids"]], dtype="<f8")
        digest = hashlib.sha256(vector.tobytes()).hexdigest()
        require(digest == definition["offset_vector_sha256"], "Complete numerical offset vector")
        ctx.update(contract=contract, scenario_id=scenario, changed=changed)
        ctx["pins"] = dict(source_code_sha256=sha(args.producer), contract_sha256=sha(args.contract),
                            design_manifest_sha256=sha(args.design_manifest), scenario_id=scenario,
                            scenario_effort_ratio=ratio, scenario_offset_sha256=digest,
                            model_source_code_sha256=PRODUCER_PIN)
        result[scenario] = ctx
    return module, old, result, design, contract


def verify_rows(module, base, contexts_by_scenario, scores, out):
    fields = ("scenario_id", "kind", "model", "mode", "fold_id", "pair_id")
    published = keys(load_csv(out/"row_predictions.csv"), fields)
    expected, independent, errors = {}, [], collections.defaultdict(float)
    for scenario, ctx in contexts_by_scenario.items():
        for model in module.MODELS:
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
    require(set(published) == set(expected) and len(expected) == 2912, "Exact 2912 new prediction-row identities")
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
                and int(ref["training_contains_guaribas"]) == int(bool(set(train) & set(ctx["changed"]))), "Training/target intervention flags")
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
    fields = ("kind", "model", "mode", "fold_id", "pair_id")
    original = keys(load_csv(args.v13_readback_dir/"row_predictions.csv"), fields)
    copied = keys(load_csv(args.readback_dir/"reference_row_predictions.csv"), fields)
    require(set(copied) == set(original) and len(original) == 1456, "Exact frozen baseline row identities")
    result = []
    for key, row in original.items():
        ref = copied[key]
        require(ref["scenario_id"] == NOMINAL and ref["fit_key"] == row["fit_key"], "Reference scenario and fit")
        own = dict(row, scenario_id=NOMINAL)
        for metric in (*module.ALL_METRICS, "final_row_weight"):
            module.near(row[metric], ref[metric], "Frozen nominal row copy", 1e-14)
            own[metric] = float(row[metric])
        for field in ("landscape_id", "panel_id", "taxon_key", "genus", "upper_count", "lower_count", "total_count"):
            require(ref[field] == row[field], "Frozen nominal identity/count: " + field)
        module.near(ref["scenario_effort_ratio"], 6/7, "Nominal copied effort", 1e-15)
        result.append(own)
    return result


def verify_aggregates(module, base, rows, nominal, out, summary):
    """Use explicit per-observation weights, independent of grouped scorer means."""
    combined, errors = [*nominal, *rows], collections.defaultdict(float)
    versions = (NOMINAL, *SCENARIOS)
    means = keys(load_csv(out/"model_scores.csv"), ("scenario_id", "target_group", "mode", "model"))
    contrasts = keys(load_csv(out/"model_comparison.csv"), ("scenario_id", "target_group", "mode", "comparison"))
    forest_table = keys(load_csv(out/"per_landscape_scores.csv"), ("scenario_id", "target_group", "mode", "model", "landscape_id"))
    local_contrasts = keys(load_csv(out/"per_landscape_comparisons.csv"), ("scenario_id", "target_group", "mode", "comparison", "landscape_id"))
    changes = keys(load_csv(out/"scenario_model_changes.csv"), ("scenario_id", "target_group", "mode", "model"))
    contrast_changes = keys(load_csv(out/"scenario_contrast_changes.csv"), ("scenario_id", "target_group", "mode", "comparison"))
    local_changes = keys(load_csv(out/"scenario_per_landscape_changes.csv"), ("scenario_id", "target_group", "mode", "change_kind", "model", "comparison", "landscape_id"))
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
                target = [r for r in selected if r["model"] == "B" and r["landscape_id"] in forests]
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
                    log = [forest_scores[scenario, mode, added, f]["log_predictive_density"]
                           - forest_scores[scenario, mode, previous, f]["log_predictive_density"] for f in forests]
                    error = [forest_scores[scenario, mode, previous, f]["absolute_fraction_error"]
                             - forest_scores[scenario, mode, added, f]["absolute_fraction_error"] for f in forests]
                    prefix = "v13:"+mode if group == "all_forests" else "v14:"+group+":"+mode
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
                        numeric(lg, lr["logscore_gain"], "local_contrast")
                        numeric(er, lr["absolute_fraction_error_reduction"], "local_contrast")
    for scenario in SCENARIOS:
        for mode in module.MODES:
            for group in GROUPS:
                forests, panels, nrows = target_info[mode, group]
                for model in module.MODELS:
                    identity = scenario, group, mode, model
                    touched["changes"].add(identity)
                    ref = changes[identity]
                    require(ref["reference_scenario"] == NOMINAL and int(ref["test_rows"]) == nrows
                            and int(ref["landscapes"]) == len(forests), "Paired model identities")
                    log = [forest_scores[scenario, mode, model, f]["log_predictive_density"]
                           - forest_scores[NOMINAL, mode, model, f]["log_predictive_density"] for f in forests]
                    error = [forest_scores[NOMINAL, mode, model, f]["absolute_fraction_error"]
                             - forest_scores[scenario, mode, model, f]["absolute_fraction_error"] for f in forests]
                    prefix = "v14:"+group+":"+mode+":model_change:"+model
                    identity_note = dict(scenario_id=scenario, target_group=group, mode=mode,
                                         change_kind="model", model=model)
                    serialized_log = checked_local_values(
                        log, [float(local_changes[scenario, group, mode, "model", model, "", f]["logscore_gain"]) for f in forests],
                        [float(forest_table[scenario, group, mode, model, f]["log_predictive_density"])
                         - float(forest_table[NOMINAL, group, mode, model, f]["log_predictive_density"]) for f in forests],
                        identity_note, forests, "logscore_gain")
                    serialized_error = checked_local_values(
                        error, [float(local_changes[scenario, group, mode, "model", model, "", f]["absolute_fraction_error_reduction"]) for f in forests],
                        [float(forest_table[NOMINAL, group, mode, model, f]["absolute_fraction_error"])
                         - float(forest_table[scenario, group, mode, model, f]["absolute_fraction_error"]) for f in forests],
                        identity_note, forests, "absolute_fraction_error_reduction")
                    stats_check(log, "logscore_gain_", prefix+":logscore", ref, "paired_model_statistics", serialized_log)
                    stats_check(error, "absolute_error_reduction_", prefix+":absolute_error", ref, "paired_model_statistics", serialized_error)
                    for f, lg, er in zip(forests, log, error):
                        identity_f = scenario, group, mode, "model", model, "", f
                        touched["local_changes"].add(identity_f)
                        lr = local_changes[identity_f]
                        numeric(lg, lr["logscore_gain"], "paired_local_change")
                        numeric(er, lr["absolute_fraction_error_reduction"], "paired_local_change")
                for name, previous, added, role in module.CONTRASTS:
                    identity = scenario, group, mode, name
                    touched["contrast_changes"].add(identity)
                    ref = contrast_changes[identity]
                    require(ref["reference_scenario"] == NOMINAL and ref["previous_model"] == previous
                            and ref["added_model"] == added and ref["within_scenario_role"] == role, "Paired contrast identity")
                    log, error = [], []
                    for f in forests:
                        new_added, new_previous = forest_scores[scenario, mode, added, f], forest_scores[scenario, mode, previous, f]
                        old_added, old_previous = forest_scores[NOMINAL, mode, added, f], forest_scores[NOMINAL, mode, previous, f]
                        log.append((new_added["log_predictive_density"]-new_previous["log_predictive_density"])
                                   -(old_added["log_predictive_density"]-old_previous["log_predictive_density"]))
                        error.append((new_previous["absolute_fraction_error"]-new_added["absolute_fraction_error"])
                                     -(old_previous["absolute_fraction_error"]-old_added["absolute_fraction_error"]))
                    prefix = "v14:"+group+":"+mode+":contrast_change:"+name
                    identity_note = dict(scenario_id=scenario, target_group=group, mode=mode,
                                         change_kind="contrast", comparison=name)
                    serialized_log = checked_local_values(
                        log, [float(local_changes[scenario, group, mode, "contrast", "", name, f]["logscore_gain"]) for f in forests],
                        [(float(forest_table[scenario, group, mode, added, f]["log_predictive_density"])
                          - float(forest_table[scenario, group, mode, previous, f]["log_predictive_density"]))
                         - (float(forest_table[NOMINAL, group, mode, added, f]["log_predictive_density"])
                            - float(forest_table[NOMINAL, group, mode, previous, f]["log_predictive_density"])) for f in forests],
                        identity_note, forests, "logscore_gain")
                    serialized_error = checked_local_values(
                        error, [float(local_changes[scenario, group, mode, "contrast", "", name, f]["absolute_fraction_error_reduction"]) for f in forests],
                        [(float(forest_table[scenario, group, mode, previous, f]["absolute_fraction_error"])
                          - float(forest_table[scenario, group, mode, added, f]["absolute_fraction_error"]))
                         - (float(forest_table[NOMINAL, group, mode, previous, f]["absolute_fraction_error"])
                            - float(forest_table[NOMINAL, group, mode, added, f]["absolute_fraction_error"])) for f in forests],
                        identity_note, forests, "absolute_fraction_error_reduction")
                    stats_check(log, "logscore_gain_", prefix+":logscore", ref, "paired_contrast_statistics", serialized_log)
                    stats_check(error, "absolute_error_reduction_", prefix+":absolute_error", ref, "paired_contrast_statistics", serialized_error)
                    for f, lg, er in zip(forests, log, error):
                        identity_f = scenario, group, mode, "contrast", "", name, f
                        touched["local_changes"].add(identity_f)
                        lr = local_changes[identity_f]
                        numeric(lg, lr["logscore_gain"], "paired_local_change")
                        numeric(er, lr["absolute_fraction_error_reduction"], "paired_local_change")
    for label, table in (("means", means), ("contrasts", contrasts), ("forests", forest_table),
                         ("local_contrasts", local_contrasts), ("changes", changes), ("contrast_changes", contrast_changes),
                         ("local_changes", local_changes)):
        require(touched[label] == set(table), "Exact complete table roster: " + label)
    require(len(means) == len(contrasts) == 108 and len(changes) == len(contrast_changes) == 72, "All planned aggregate identities")
    sign_audit["vectors_with_raw_sign_disagreements"] = len(sign_audit["raw_independent_sign_disagreements"])
    sign_audit["forest_sign_disagreements"] = sum(len(x["differences"]) for x in sign_audit["raw_independent_sign_disagreements"])
    sign_audit["maximum_absolute_sign_disagreement_drift"] = max(
        (d["absolute_difference"] for entry in sign_audit["raw_independent_sign_disagreements"] for d in entry["differences"]), default=0.)
    return dict(max_abs_errors=dict(errors), discrete_sign_validation=sign_audit,
                verified_table_rows={name: len(value) for name, value in (
        ("model_scores", means), ("model_comparison", contrasts), ("per_landscape_scores", forest_table),
        ("per_landscape_comparisons", local_contrasts), ("scenario_model_changes", changes),
        ("scenario_contrast_changes", contrast_changes), ("scenario_per_landscape_changes", local_changes))})


def run(args):
    module, base, cases, design, contract = contexts(args)
    out = args.readback_dir
    summary, execution, receipt = (load_json(out/name) for name in ("summary.json", "execution_completeness.json", "scoring_receipt.json"))
    require(summary["status"] == "COMPLETE_GUARIBAS_EFFORT_SENSITIVITY" and summary["performance_released"] is True,
            "Scoring must complete before verification")
    require(execution["status"] == "COMPLETE_ALL_288_DIAGNOSTICS_PASSED"
            and execution["expected_fits"] == execution["diagnostic_passed_fits"] == 288
            and execution["posterior_reuse"] is False, "Joint 288-fit release gate")
    require(set(receipt["outputs"]) == set(OUTPUTS) and receipt["row_predictions"] == 2912
            and receipt["reference_row_predictions"] == 1456, "Complete score-output manifest")
    require(receipt["scorer_sha256"] == sha(HERE/"summarize_effort_sensitivity.py")
            and receipt["v13_readback_pins"] == REFERENCE_PINS, "Released scorer/reference pins")
    for name, pin in receipt["outputs"].items():
        require(sha(out/name) == pin, "Released score bytes: " + name)
    scores, parameters, fit_receipts = {}, [], []
    for scenario, ctx in cases.items():
        fits_dir = args.result_dir/scenario/"fits"
        require({p.stem for p in fits_dir.glob("*.json")} == set(ctx["specs"])
                and {p.stem for p in fits_dir.glob("*.npz")} == set(ctx["specs"]), "Exact 144 metadata/posterior pairs")
        for index, (key, specification) in enumerate(sorted(ctx["specs"].items()), 1):
            meta = load_json(fits_dir/(key+".json"))
            require(meta["posterior_reused"] is False and meta["sampler_seed_policy"] == "same_v13_fit_key_attempt_seeds", "No reuse / fixed sampler seed policy")
            require(meta["scenario_affected_train_rows"] == len(set(specification["train_pair_ids"]) & set(ctx["changed"]))
                    and meta["scenario_affected_test_rows"] == len(set(specification["test_pair_ids"]) & set(ctx["changed"])), "Scenario intervention metadata")
            values, pars, fit_receipt = module.replay_fit(key, specification, ctx, args.result_dir/scenario)
            scores[scenario, key] = values
            parameters.extend(dict(p, scenario_id=scenario, fit_key=key) for p in pars)
            fit_receipts.append(dict(fit_receipt, scenario_id=scenario))
            if index % 12 == 0 or index == 144:
                print(json.dumps(dict(event="independent_fit_readback", scenario=scenario, completed=index, expected=144)), flush=True)
    require(len(fit_receipts) == 288, "All fresh fits independently verified")
    independent, row_errors = verify_rows(module, base, cases, scores, out)
    nominal = reference_rows(module, base, args)
    aggregates = verify_aggregates(module, base, independent, nominal, out, summary)
    published_parameters = keys(load_csv(out/"parameters.csv"), ("scenario_id", "fit_key", "model", "parameter"))
    own_parameters = keys(parameters, ("scenario_id", "fit_key", "model", "parameter"))
    require(set(published_parameters) == set(own_parameters), "Full-fit conditional parameter roster")
    parameter_error = 0.
    for key, p in own_parameters.items():
        for metric in ("mean", "median", "lower_95", "upper_95", "lower_90", "upper_90"):
            parameter_error = max(parameter_error, module.near(p[metric], published_parameters[key][metric], "Full parameter summary"))
        if p["parameter"].startswith("beta[") or p["parameter"] == "theta_diet":
            parameter_error = max(parameter_error, module.near(p["posterior_probability_positive"], published_parameters[key]["posterior_probability_positive"], "Conditional coefficient probability"))
    fold_table = keys(load_csv(out/"fold_status.csv"), ("scenario_id", "model", "fold_id"))
    expected_folds = {(s, m, f) for s in cases for m in module.MODELS for f in base["folds"]}
    require(set(fold_table) == expected_folds and len(fold_table) == 360, "Complete supported and unsupported fold status")
    for (s, m, fid), row in fold_table.items():
        f = base["folds"][fid]
        require(int(row["support_eligible"]) == int(f["support_eligible"])
                and row["score_state"] == ("valid" if f["support_eligible"] else "unsupported"), "Fold release status")
    record_keys = {(r["scenario_id"], r["fit_key"]) for r in execution["fit_status_records"]}
    require(len(record_keys) == len(execution["fit_status_records"]) == 288
            and record_keys == {(r["scenario_id"], r["fit_key"]) for r in fit_receipts}, "Execution fit identities")
    require(execution["repaired_fits"] == sum(r["attempts"] == 2 for r in fit_receipts)
            and execution["retained_fit_attempts"] == sum(r["attempts"] for r in fit_receipts), "Attempt census")
    module.write_csv(out/"independent_row_predictions.csv", independent)
    module.write_csv(out/"independent_fit_diagnostics.csv", [dict(
        scenario_id=r["scenario_id"], fit_key=r["fit_key"], model=r["model"], kind=r["kind"],
        eta_max_abs_error=r["eta_max_abs_error"], p_max_abs_error=r["p_max_abs_error"],
        max_rhat=max(r["diagnostics"]["max_rhat"], r["diagnostics"]["predictive_max_rhat"]),
        min_bulk_ess=min(r["diagnostics"]["min_bulk_ess"], r["diagnostics"]["predictive_min_bulk_ess"]),
        min_tail_ess=min(r["diagnostics"]["min_tail_ess"], r["diagnostics"]["predictive_min_tail_ess"]),
        min_bfmi=min(r["diagnostics"]["bfmi_by_chain"]), divergences=r["diagnostics"]["divergences"],
        attempts=r["attempts"], passed=r["diagnostics"]["passed"]) for r in fit_receipts])
    output = dict(status="PASS_ALL_288_FITS_AND_PAIRED_EFFORT_SCORES", generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                  verifier_sha256=sha(__file__), frozen_independent_v13_verifier_sha256=VERIFIER_PIN,
                  producer_pins={s: c["pins"] for s, c in cases.items()}, baseline_reference_pins=REFERENCE_PINS,
                  fits_verified=288, new_prediction_rows_verified=2912, baseline_prediction_rows_verified=1456,
                  row_max_abs_errors=row_errors, aggregation_verification=aggregates,
                  parameter_max_abs_error=parameter_error, fit_receipts=fit_receipts,
                  verified_score_outputs={name: sha(out/name) for name in OUTPUTS},
                  independent_outputs={name: sha(out/name) for name in ("independent_row_predictions.csv", "independent_fit_diagnostics.csv")},
                  baseline_posterior_recomputed=False, model_fitted=False,
                  limitations=["Predictive count intervals are checked for support, inclusion and aggregate coverage; interval random draws are not independently regenerated.",
                               "Full in-sample posterior predictive replicate diagnostics are retained and hashed but not regenerated here.",
                               "Frozen v13 baseline scores are connected to their prior independent receipt by hashes; the v13 posterior is not recomputed.",
                               "Discontinuous sign counts are checked exactly against serialized forest deltas, after exact subtraction and unchanged independent continuous checks; raw independent sign disagreements are retained in the audit.",
                               "Numerical agreement is distinct from independent ecological replication."])
    module.write_json(out/"numerical_readback.json", output)
    print(json.dumps(dict(status=output["status"], fits_verified=288, new_prediction_rows=2912,
                         max_logscore_error=row_errors["log_predictive_density"])), flush=True)
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--design-manifest", type=Path, required=True)
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--readback-dir", type=Path, required=True)
    parser.add_argument("--producer", type=Path, default=HERE/"run_effort_sensitivity.py")
    parser.add_argument("--contract", type=Path, default=HERE/"CONTRACT.json")
    parser.add_argument("--v13-readback-dir", type=Path, default=V13/"readback")
    parser.add_argument("--v12-readback-dir", type=Path, default=HERE.parent/"v12"/"readback")
    run(parser.parse_args())
