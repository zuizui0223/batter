#!/usr/bin/env python3
"""Score both frozen Guaribas effort alternatives, with a joint 288-fit gate.

The archived source rows are immutable. Eight numerical effort offsets are
overlaid in memory, independently of the fit producer. The primary numerical
scorer and latent-reconstruction checks are imported from their exact v13 bytes.
This script neither fits models nor selects an effort interpretation by score.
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


HERE = Path(__file__).resolve().parent
V13 = HERE.parent / "v13"
SCENARIOS = {"ratio_1": (1, 1), "ratio_5_7": (5, 7)}
BASELINE = "nominal_6_7"
FOREST = "Guaribas_SEMA3"
GROUPS = ("all_forests", "guaribas", "other_forests")
SCORER_SHA = "76eb9477aac2d10ba4165f197faafe8e9ade341b41da8aa1e85bd71642206f7c"
V13_PRODUCER_SHA = "b9f3b09f6b858c2c7c9dde79e7b842af17738f964dcf6b987b36d8e1df0b14f7"
V13_CONTRACT_SHA = "1855ccc631b058a26e5f1a4cd128c99e61a12cf2ff9258717613cb799079e0dd"
V13_DESIGN_SHA = "a331469bcd60b6394fdb6b54be0a2f4f487e3b8aba55588927b0ecd4c9a52d92"
V13_REFERENCE_PINS = {
    "row_predictions.csv": "b437ff478d93df9204140e05f08099a50a1b8ae6a73d69bbdfe66ab17bf8fb97",
    "summary.json": "d5761d8d1ac8464d66760160a4f8459b0e7479ab439c0bd6b3184591b2452ba4",
    "model_comparison.csv": "327cbd868f06b4c35d03987b465d6575fc6d0e09682e3b4ca31fecc6d6d4aa1b",
    "per_landscape_scores.csv": "4a01d9341e857b4b38756910e30c8600ff0ba8f6b507148499dce093c8ca24c4",
    "per_landscape_comparisons.csv": "19800743832617581eb9a04360b4057e73861f4f28a210a534ccacc473b5c595",
    "execution_completeness.json": "f1f657e7048683582694522cd7bbb031e41bb8f98c20a47ec8d8a0f8e6510874",
    "scoring_receipt.json": "5f8cdc2570c65e795822421c8e63918cf9fcbfba81aa1d005783bbdf4a6b4d64",
    "numerical_readback.json": "e9dd2cdcd5e7c4249bbe5bd54d20723e0a4d1a7b7fcf11294858cb3bc520ec8c",
}
CORE_DESIGN_FIELDS = (
    "cohort", "data_file", "full_fit_tag", "cohort_definition", "cohort_roster_sha256",
    "input_pins", "output_pins", "models", "model_definitions", "contrasts", "response",
    "common_hierarchy", "diet_definition", "trait_columns", "forest_fixed_predictor_in_any_v13_model",
    "numerical_universe", "covariance", "frozen_rules", "priors", "sampling", "diagnostic_gate",
    "scoring", "uncertainty", "prediction_rules", "counts", "support", "folds", "jobs",
    "unsupported_folds", "full_scaling_for_prior_or_full_fit_only",
    "full_predictor_design_diagnostics", "v12_reference", "policy_preservation")
TABLES = (
    "row_predictions.csv", "reference_row_predictions.csv", "model_scores.csv", "model_comparison.csv",
    "per_landscape_scores.csv", "per_landscape_comparisons.csv", "scenario_model_changes.csv",
    "scenario_contrast_changes.csv", "scenario_per_landscape_changes.csv", "parameters.csv",
    "diagnostics.csv", "fold_status.csv")


def require(ok, message):
    if not bool(ok):
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def base_context(args):
    """Validate the archived baseline through its frozen, strict scorer."""
    require(sha(V13 / "summarize_expansion.py") == SCORER_SHA, "Frozen v13 scorer changed")
    require(sha(V13 / "run_expansion_models.py") == V13_PRODUCER_SHA, "Frozen v13 producer changed")
    require(sha(V13 / "CONTRACT.json") == V13_CONTRACT_SHA, "Frozen v13 contract changed")
    require(sha(args.input_dir / "design_manifest.json") == V13_DESIGN_SHA, "Frozen v13 design changed")
    spec = importlib.util.spec_from_file_location("bat_v14_frozen_v13_scorer", V13 / "summarize_expansion.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    prior_args = SimpleNamespace(design_dir=args.input_dir, producer=V13 / "run_expansion_models.py",
                                 contract=V13 / "CONTRACT.json", v12_readback_dir=args.v12_readback_dir)
    ctx = module.load_context(prior_args)
    for name, pin in V13_REFERENCE_PINS.items():
        require(sha(args.v13_readback_dir / name) == pin, "Frozen baseline readback changed: " + name)
    return module, ctx


def scenario_contexts(args, base):
    design, contract = read_json(args.design_manifest), read_json(args.contract)
    require(sha(args.producer) == contract["source_code_sha256"], "v14 producer pin")
    require(sha(args.design_manifest) == contract["design_manifest_sha256"], "v14 design pin")
    for field in CORE_DESIGN_FIELDS:
        require(design[field] == base["design"][field], "Changed v13 scientific design field: " + field)
    for field in ("python_major_minor", "sampling_schedule", "chains"):
        require(contract[field] == base["contract"][field], "Changed fitting rule: " + field)
    require(contract["runtime_versions"] == dict(base["contract"]["runtime_versions"], python="3.12.16"),
            "v14 must retain every v13 numerical version and the exact Python patch version")
    for field, value in (("v13_source_code_sha256", V13_PRODUCER_SHA),
                         ("v13_contract_sha256", V13_CONTRACT_SHA),
                         ("v13_design_manifest_sha256", V13_DESIGN_SHA),
                         ("v13_scorer_sha256", SCORER_SHA)):
        require(contract[field] == value, "Changed baseline pin: " + field)
    require(contract["v13_readback_pins"] == V13_REFERENCE_PINS, "Changed baseline score pins")
    require(contract["expected_total_fits"] == 288 and contract["fit_reuse"] is False, "All 288 fresh fits required")
    block = design["effort_sensitivity"]
    require(block["scenario_ids"] == list(SCENARIOS) and block["landscape_id"] == FOREST,
            "Unplanned scenario roster or forest")
    require(block["refit_all_scenarios"] is True and block["posterior_reuse"] is False,
            "Scenario posterior reuse is prohibited")
    require(block["seed_policy"] == "same_v13_fit_key_attempt_seeds", "Changed common random-number policy")
    require(block["nominal_effort_ratio"] == 6/7
            and abs(block["nominal_log_effort_offset"] - math.log(6/7)) < 1e-15, "Nominal effort value")
    changed = sorted(p for p, row in base["by_id"].items() if row["landscape_id"] == FOREST)
    require(len(changed) == 8 and block["changed_pair_ids"] == changed, "Exact eight-row overlay roster")
    affected = sorted(tag for tag, job in base["jobs"].items() if set(job["train_pair_ids"]) & set(changed))
    unaffected = sorted(set(base["jobs"]) - set(affected))
    require(block["affected_cv_job_tags"] == affected and block["unaffected_cv_job_tags"] == unaffected
            and len(affected) == 31 and len(unaffected) == 4, "Training intervention census")
    entries = {item["scenario_id"]: item for item in block["scenarios"]}
    require(len(entries) == len(block["scenarios"]) == 2 and set(entries) == set(SCENARIOS), "Scenario identities")
    contexts = {}
    for scenario, (num, den) in SCENARIOS.items():
        item, ratio = entries[scenario], num/den
        require(item["ratio_numerator"] == num and item["ratio_denominator"] == den
                and item["effort_ratio"] == ratio and item["changed_pair_ids"] == changed, "Scenario ratio/IDs")
        require(abs(item["log_effort_offset"] - math.log(ratio)) < 1e-15
                and abs(item["offset_delta_from_nominal"] - math.log(ratio/(6/7))) < 1e-15, "Scenario offset")
        ctx = dict(base)
        ctx["by_id"] = copy.deepcopy(base["by_id"])
        for pid in changed:
            require(abs(float(base["by_id"][pid]["effort_ratio"]) - 6/7) < 1e-15, "Baseline source ratio")
            ctx["by_id"][pid]["effort_ratio"] = str(ratio)
            ctx["by_id"][pid]["log_effort_offset"] = str(math.log(ratio))
        ids = base["design"]["numerical_universe"]["pair_ids"]
        offsets = np.array([float(ctx["by_id"][p]["log_effort_offset"]) for p in ids], dtype="<f8")
        offset_pin = hashlib.sha256(offsets.tobytes()).hexdigest()
        require(offset_pin == item["offset_vector_sha256"], "Scenario numerical offset bytes")
        ctx.update(scenario_id=scenario, scenario_effort_ratio=ratio, changed_pair_ids=changed,
                   contract=contract, scenario_definition=item)
        ctx["pins"] = dict(source_code_sha256=sha(args.producer), contract_sha256=sha(args.contract),
                           design_manifest_sha256=sha(args.design_manifest), scenario_id=scenario,
                           scenario_effort_ratio=ratio, scenario_offset_sha256=offset_pin,
                           model_source_code_sha256=V13_PRODUCER_SHA)
        contexts[scenario] = ctx
    return contexts, design, contract


def metadata_preflight(module, contexts, root):
    records, errors = [], []
    for scenario, ctx in contexts.items():
        folder = root / scenario / "fits"
        unexpected = [p.name for p in folder.glob("*") if p.suffix in (".json", ".npz") and p.stem not in ctx["expected"]]
        errors.extend(scenario + ": unexpected " + p for p in unexpected)
        for record in module.preflight_fits(ctx, folder):
            record["scenario_id"] = scenario
            if record["score_state"] == "ready_unscored":
                try:
                    meta = read_json(folder / (record["fit_key"] + ".json"))
                    for field, value in ctx["contract"]["runtime_versions"].items():
                        require(meta["versions"][field] == value, "Frozen runtime: " + field)
                    require(".".join(meta["versions"]["python"].split(".")[:2]) == ctx["contract"]["python_major_minor"],
                            "Frozen Python major/minor")
                    require(meta["taxon_keys"] == ctx["keys"] and meta["landscapes"] == ctx["forests"], "Latent index")
                    require(meta["posterior_reused"] is False
                            and meta["sampler_seed_policy"] == "same_v13_fit_key_attempt_seeds", "No reuse / common sampler seed policy")
                    expected = ctx["expected"][record["fit_key"]]
                    require(meta["scenario_affected_train_rows"] == len(set(expected["train_pair_ids"]) & set(ctx["changed_pair_ids"]))
                            and meta["scenario_affected_test_rows"] == len(set(expected["test_pair_ids"]) & set(ctx["changed_pair_ids"])),
                            "Scenario intervention metadata")
                    for flag in ("all_24_latent_species", "shared_landscape_effect", "heldout_outcomes_physically_replaced_by_zero",
                                 "fresh_warmup", "all_latent_effects_saved"):
                        require(meta[flag] is True, "Required execution flag: " + flag)
                    for i, trial in enumerate(meta["attempts"]):
                        seed = int.from_bytes(hashlib.sha256(("BatV13|" + record["fit_key"] + "|attempt" + str(i)).encode()).digest()[:4], "little") % 2147483647
                        require(trial["seed"] == seed, "Fixed common v13 fit/attempt seed")
                except (KeyError, ValueError, TypeError, OSError) as exc:
                    record.update(score_state="invalid", error=str(exc), error_type=type(exc).__name__)
            records.append(record)
    require(len(records) == 288, "Expected 288 fit status records")
    return records, errors


def stopped(args, module, records, errors, phase):
    out, helper = args.out_dir, module.load_helper()
    require(not any((out/name).exists() for name in TABLES if name not in ("diagnostics.csv", "fold_status.csv")),
            "Incomplete run must use fresh directory without numerical tables")
    status = dict(status="INCOMPLETE_STATUS_ONLY_NO_PERFORMANCE_RELEASE", phase=phase,
                  expected_fits=288, performance_released=False, errors=errors,
                  fit_state_counts=dict(collections.Counter(r["score_state"] for r in records)), fit_status_records=records)
    helper.write_json(out / "execution_completeness.json", status)
    helper.write_json(out / "summary.json", {k: v for k, v in status.items() if k != "fit_status_records"})
    helper.write_csv(out / "diagnostics.csv", records, ["scenario_id", "fit_key", "kind", "model", "score_state"])
    helper.write_json(out / "scoring_receipt.json", dict(status=status["status"], scorer_sha256=sha(__file__),
                      performance_released=False, row_predictions=0,
                      outputs={n: sha(out/n) for n in ("execution_completeness.json", "summary.json", "diagnostics.csv")}))
    print(json.dumps({k: v for k, v in status.items() if k != "fit_status_records"}))
    return status


def predictions_from_fits(ctx, fits, module):
    rows, params, ppcs, folds_out = [], [], {}, []
    for model in module.MODELS:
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
                                 training_contains_guaribas=int(bool(set(train) & set(ctx["changed_pair_ids"]))),
                                 taxon_seen_in_training=int(r["taxon_key"] in taxa), genus_seen_in_training=int(r["genus"] in genera),
                                 score_role="retrospective_held_forest_prediction", **fit["scores"][pid]))
    require(len(rows) == 1456 and len(folds_out) == 180, "Complete per-scenario prediction/fold roster")
    return rows, params, ppcs, folds_out


def baseline_predictions(args, base, module):
    helper = base["helper"]
    rows = helper.read_csv(args.v13_readback_dir / "row_predictions.csv")
    require(len(rows) == 1456, "Complete nominal prediction roster")
    for row in rows:
        row["scenario_id"], row["scenario_effort_ratio"] = BASELINE, 6/7
        for metric in helper.METRICS:
            row[metric] = float(row[metric])
        for field in ("final_row_weight",):
            row[field] = float(row[field])
        require(row["pair_id"] in base["by_id"], "Nominal target outside fixed cohort")
    return rows


def aggregate(rows, reference, base, module):
    helper = base["helper"]
    versions = [BASELINE, *SCENARIOS]
    output = {n: [] for n in ("model_scores.csv", "model_comparison.csv", "per_landscape_scores.csv",
              "per_landscape_comparisons.csv", "scenario_model_changes.csv", "scenario_contrast_changes.csv",
              "scenario_per_landscape_changes.csv")}
    summaries, stored = {}, {}
    combined = [*reference, *rows]
    for scenario in versions:
        summaries[scenario] = {}
        for mode in module.MODES:
            summaries[scenario][mode] = {}
            native = [r for r in combined if r["scenario_id"] == scenario and r["kind"] == "cv" and r["mode"] == mode]
            require(len(native) == 4*dict(zip(module.MODES, (109, 73, 73)))[mode], "CV denominator")
            for group in GROUPS:
                selected = [r for r in native if group == "all_forests" or (r["landscape_id"] == FOREST) == (group == "guaribas")]
                info, forest_scores, weighted, forest_rows = module.aggregate_fixed_rows(selected, helper)
                ids = {(r["model"], r["fold_id"], r["pair_id"]) for r in selected}
                if scenario != BASELINE:
                    nominal = [r for r in reference if r["kind"] == "cv" and r["mode"] == mode
                               and (group == "all_forests" or (r["landscape_id"] == FOREST) == (group == "guaribas"))]
                    require(ids == {(r["model"], r["fold_id"], r["pair_id"]) for r in nominal}, "Scenario targets differ from nominal")
                prefix = "v13:" + mode if group == "all_forests" else "v14:" + group + ":" + mode
                role = None if group == "all_forests" else "descriptive_sensitivity_subgroup"
                detail, tables, local = module.contrast_summaries(info, forest_scores, helper, prefix, role_override=role)
                labels = dict(scenario_id=scenario, target_group=group, mode=mode)
                output["model_comparison.csv"].extend(dict(labels, **r) for r in tables)
                output["per_landscape_comparisons.csv"].extend(dict(labels, **r) for r in local)
                output["per_landscape_scores.csv"].extend(dict(labels, **r) for r in forest_rows)
                for model, score in info["model_scores"].items():
                    output["model_scores.csv"].append(dict(labels, model=model, landscapes=len(info["landscapes"]),
                                                        panels=info["panels"], test_rows=info["test_rows"], **score))
                summaries[scenario][mode][group] = dict(info, comparisons=detail)
                stored[scenario, mode, group] = (info, forest_scores)
    for scenario in SCENARIOS:
        for mode in module.MODES:
            for group in GROUPS:
                info, new = stored[scenario, mode, group]
                nominal_info, old = stored[BASELINE, mode, group]
                require(info["landscapes"] == nominal_info["landscapes"] and info["test_rows"] == nominal_info["test_rows"], "Paired forest targets")
                forests = info["landscapes"]
                labels = dict(scenario_id=scenario, reference_scenario=BASELINE, target_group=group, mode=mode,
                              role="prespecified_effort_sensitivity", landscapes=len(forests),
                              panels=info["panels"], test_rows=info["test_rows"])
                for model in module.MODELS:
                    log = np.array([new[model, f]["log_predictive_density"] - old[model, f]["log_predictive_density"] for f in forests])
                    err = np.array([old[model, f]["absolute_fraction_error"] - new[model, f]["absolute_fraction_error"] for f in forests])
                    prefix = "v14:" + group + ":" + mode + ":model_change:" + model
                    ls, es = (module.summarize_delta(v, prefix+suffix, helper)
                              for v, suffix in ((log, ":logscore"), (err, ":absolute_error")))
                    output["scenario_model_changes.csv"].append(dict(labels, model=model, **module.flat_deltas(ls, es)))
                    output["scenario_per_landscape_changes.csv"].extend(
                        dict(labels, change_kind="model", model=model, comparison="", landscape_id=f,
                             logscore_gain=float(l), absolute_fraction_error_reduction=float(e)) for f, l, e in zip(forests, log, err))
                for name, previous, added, role in module.CONTRASTS:
                    log = np.array([(new[added, f]["log_predictive_density"] - new[previous, f]["log_predictive_density"])
                                    - (old[added, f]["log_predictive_density"] - old[previous, f]["log_predictive_density"]) for f in forests])
                    err = np.array([(new[previous, f]["absolute_fraction_error"] - new[added, f]["absolute_fraction_error"])
                                    - (old[previous, f]["absolute_fraction_error"] - old[added, f]["absolute_fraction_error"]) for f in forests])
                    prefix = "v14:" + group + ":" + mode + ":contrast_change:" + name
                    ls, es = (module.summarize_delta(v, prefix+suffix, helper)
                              for v, suffix in ((log, ":logscore"), (err, ":absolute_error")))
                    output["scenario_contrast_changes.csv"].append(dict(labels, comparison=name, previous_model=previous,
                        added_model=added, within_scenario_role=role, **module.flat_deltas(ls, es),
                        direction_note="Positive is a larger added-model gain under the alternative, not an absolute model improvement"))
                    output["scenario_per_landscape_changes.csv"].extend(
                        dict(labels, change_kind="contrast", model="", comparison=name, landscape_id=f,
                             logscore_gain=float(l), absolute_fraction_error_reduction=float(e)) for f, l, e in zip(forests, log, err))
    require(len(output["model_comparison.csv"]) == 108 and len(output["scenario_model_changes.csv"]) == 72
            and len(output["scenario_contrast_changes.csv"]) == 72, "Every planned contrast and paired change")
    return summaries, output


def run(args):
    module, base = base_context(args)
    contexts, design, contract = scenario_contexts(args, base)
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    records, errors = metadata_preflight(module, contexts, args.result_dir)
    if errors or any(r["score_state"] != "ready_unscored" for r in records):
        return stopped(args, module, records, errors, "all_288_metadata_and_diagnostics")
    rows, params, ppcs, fold_rows, final_records = [], [], {}, [], []
    for scenario, ctx in contexts.items():
        fits = {key: module.load_fit(key, ctx, args.result_dir/scenario/"fits") for key in sorted(ctx["expected"])}
        final_records.extend(dict(f["record"], scenario_id=scenario) for f in fits.values())
        if any(f["record"]["score_state"] != "valid" for f in fits.values()):
            return stopped(args, module, final_records, [], "posterior_numerical_integrity")
        newrows, newparams, newppc, newfolds = predictions_from_fits(ctx, fits, module)
        rows.extend(newrows); params.extend(newparams); fold_rows.extend(newfolds); ppcs[scenario] = newppc
    require(len(final_records) == 288 and len(rows) == 2912, "Global completed-fit and score denominator")
    reference = baseline_predictions(args, base, module)
    summaries, tables = aggregate(rows, reference, base, module)
    tables.update({"row_predictions.csv": rows, "reference_row_predictions.csv": reference,
                   "parameters.csv": params, "fold_status.csv": fold_rows})
    tables["diagnostics.csv"] = [{k: json.dumps(v, sort_keys=True) if isinstance(v, (dict, list)) else v
                                  for k, v in r.items()} for r in final_records]
    execution = dict(status="COMPLETE_ALL_288_DIAGNOSTICS_PASSED", expected_fits=288,
                     expected_full_fits=8, expected_cv_fits=280, diagnostic_passed_fits=288,
                     performance_released=True, posterior_reuse=False, fit_status_records=final_records,
                     repaired_fits=sum(r["repaired"] for r in final_records),
                     retained_fit_attempts=sum(r["attempt_count"] for r in final_records),
                     expected_producer_pins={s: c["pins"] for s, c in contexts.items()})
    summary = dict(status="COMPLETE_GUARIBAS_EFFORT_SENSITIVITY", generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                   performance_released=True, scenarios=design["effort_sensitivity"], baseline_scenario=BASELINE,
                   roster_pairs=109, roster_taxon_keys=24, roster_forests=13, models=list(module.MODELS),
                   score_definition=base["contract"]["primary_score"], primary_contrasts=["TD-T", "TD-D"],
                   secondary_contrasts=["T-B", "D-B"], scenario_results=summaries,
                   execution_summary={k: execution[k] for k in ("expected_fits", "expected_full_fits", "expected_cv_fits",
                       "diagnostic_passed_fits", "repaired_fits", "retained_fit_attempts", "posterior_reuse")},
                   new_independent_ecological_holdouts=0, model_fitted_by_scorer=False,
                   aggregation="Equal rows within panel, equal panels within forest, equal forests; fixed same targets for every scenario",
                   bootstrap="10000 paired descriptive forest resamples; common seeds across effort interpretations; one-forest groups have no interval",
                   baseline_interval_policy="All-forest baseline and alternatives use original v13 bootstrap labels; subset and change labels are fixed v14 labels",
                   limitations=["Effort alternatives are source interpretations, not randomly assigned ecological treatments.",
                                "Scores describe recorded upper/lower captures, not detection-corrected occupancy or flight height.",
                                "All records were previously exposed; this is sensitivity analysis, not independent confirmation.",
                                "No alternative is selected by performance. Common sampler seeds do not guarantee identical Monte Carlo paths.",
                                "Guaribas alone has one forest, so no forest bootstrap interval is attached.",
                                "For other forests the target offset is unchanged, but training may include Guaribas; that is a training-data sensitivity."])
    helper = base["helper"]
    for name, values in tables.items():
        helper.write_csv(out/name, values, list(values[0]) if values else [])
    helper.write_json(out/"posterior_predictive_checks.json", dict(status="IN_SAMPLE_DESCRIPTIVE_ONLY", scenarios=ppcs))
    helper.write_json(out/"execution_completeness.json", execution)
    helper.write_json(out/"summary.json", summary)
    output_names = (*TABLES, "posterior_predictive_checks.json", "execution_completeness.json", "summary.json")
    helper.write_json(out/"scoring_receipt.json", dict(status=summary["status"], scorer_sha256=sha(__file__),
        frozen_v13_scorer_sha256=SCORER_SHA, v13_readback_pins=V13_REFERENCE_PINS,
        producer_pins={s: c["pins"] for s, c in contexts.items()}, row_predictions=len(rows), reference_row_predictions=len(reference),
        outputs={name: sha(out/name) for name in output_names}, performance_released=True, model_fitted=False))
    print(json.dumps(dict(status=summary["status"], fit_count=len(final_records), row_predictions=len(rows),
                         reference_row_predictions=len(reference), all_forest_comparisons_per_scenario=12)))
    return summary


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True, help="Unchanged v13 prepared directory")
    parser.add_argument("--design-manifest", type=Path, required=True)
    parser.add_argument("--result-dir", type=Path, required=True, help="Contains ratio_1/fits and ratio_5_7/fits")
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--producer", type=Path, default=HERE/"run_effort_sensitivity.py")
    parser.add_argument("--contract", type=Path, default=HERE/"CONTRACT.json")
    parser.add_argument("--v13-readback-dir", type=Path, default=V13/"readback")
    parser.add_argument("--v12-readback-dir", type=Path, default=HERE.parent/"v12"/"readback")
    return parser.parse_args()


if __name__ == "__main__":
    result = run(arguments())
    raise SystemExit(0 if result["performance_released"] else 2)
