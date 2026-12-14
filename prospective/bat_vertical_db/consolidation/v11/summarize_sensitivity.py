#!/usr/bin/env python3
"""Independently score the frozen v11 M1/M2 sensitivity design; never fit a model.

Numerical predictions and descriptive landscape bootstrap use the SHA-pinned
v10 scorer. Each cohort/mode releases aggregate scores only after its complete
supported M1/M2 roster passes, and after the final CI merge integrity receipt.
The v10 comparison uses the identical evaluation rows of supported counterpart
folds. Its training populations can differ, including restored training taxa.
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import hashlib
import importlib.util
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
MODELS = ("M1", "M2")
MODES = ("leave_landscape", "leave_landscape_and_panel_species",
         "leave_landscape_and_panel_genera")
BASE_SOURCE_SHA = "8433726bee1ed4d4df641480243e8a381751636626c76c0d0815bba5e4b58b71"
BASE_CONTRACT_SHA = "ff412d9916c6a6bedcef3d251e8ecebf97c375bbbcdb8764d548d6c5a3dd3567"
BASE_SCORER_SHA = "fdb0c3e5c364d03d3f9dd73a6a2ffcfd9ce4877a40760f463c90a43574d11c43"
MATCH_NOTE = ("Identical evaluation rows within each matched panel. Differences include "
              "refitting, exclusions, training-only scaling and training coverage; smaller "
              "strict test panels can restore training taxa. This is not an isolated "
              "causal effect of source or taxonomy quality.")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def ids(value, label):
    require(isinstance(value, list) and all(isinstance(x, str) and x for x in value),
            label + ": invalid ID list")
    require(len(value) == len(set(value)), label + ": duplicate IDs")
    return set(value)


def same_scaling(actual, expected, label):
    require(isinstance(actual, dict) and isinstance(expected, dict), label + ": missing scaling")
    require(set(actual) == set(expected), label + ": scaling fields differ")
    for key in expected:
        if key in ("trait_scaling_keys", "forest_scaling_landscapes"):
            require(actual[key] == expected[key], label + ": scaling roster differs: " + key)
        else:
            a, b = np.asarray(actual[key], dtype=float), np.asarray(expected[key], dtype=float)
            require(a.shape == b.shape and np.isfinite(a).all()
                    and np.allclose(a, b, rtol=1e-11, atol=1e-12),
                    label + ": scaling differs: " + key)


def independent_scaling(by_id, train, traits):
    rows = [by_id[x] for x in sorted(train)]
    taxa = {r["taxon_key"]: r for r in rows}
    forests = {r["landscape_id"]: r for r in rows}
    if not taxa or not forests:
        return None
    x = np.array([[float(taxa[k][t]) for t in traits] for k in sorted(taxa)])
    f = np.array([float(forests[k]["foliage_centroid_m"]) for k in sorted(forests)])
    if np.any(x.std(0) <= 1e-10) or f.std() <= 1e-10:
        return None
    return dict(trait_mean=x.mean(0).tolist(), trait_sd=x.std(0).tolist(),
                forest_mean=float(f.mean()), forest_sd=float(f.std()),
                trait_scaling_keys=sorted(taxa), forest_scaling_landscapes=sorted(forests))


def load_design(args):
    manifest_path = args.design_dir / "design_manifest.json"
    manifest = read_json(manifest_path)
    require(manifest["models"] == list(MODELS), "design must compare exactly M1 and M2")
    require(manifest["base_source_code_sha256"] == BASE_SOURCE_SHA, "unfrozen base producer")
    require(manifest["base_contract_sha256"] == BASE_CONTRACT_SHA, "unfrozen base contract")
    require(manifest["base_scorer_sha256"] == BASE_SCORER_SHA, "unfrozen numerical scorer")
    base_dir = HERE.parent / "v10"
    for path, expected in ((base_dir / "run_models.py", BASE_SOURCE_SHA),
                           (base_dir / "CONTRACT.json", BASE_CONTRACT_SHA),
                           (base_dir / "summarize.py", BASE_SCORER_SHA)):
        require(sha(path) == expected, "local source pin mismatch: " + path.name)
    spec = importlib.util.spec_from_file_location("bat_vertical_v10_scoring", base_dir / "summarize.py")
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    for name, expected in manifest["input_pins"].items():
        require(pathlib.Path(name).name == name, "invalid input pin path")
        require(sha(args.input_dir / name) == expected, "v09 input changed: " + name)
    for name, expected in manifest["v10_reference_pins"].items():
        require(pathlib.Path(name).name == name, "invalid reference pin path")
        require(sha(args.v10_result_dir / name) == expected, "v10 reference changed: " + name)
    by_id, base_support, base_folds, _ = helper.prepare_inputs(args.input_dir)
    cohorts = {r["name"]: r for r in manifest["cohorts"]}
    require(len(cohorts) == len(manifest["cohorts"]), "duplicate cohort name")
    frozen_membership = collections.defaultdict(set)
    for row in helper.read_csv(args.input_dir / "cohort_membership.csv"):
        if row["included"] == "1":
            frozen_membership[row["cohort"]].add(row["pair_id"])
    for name, cohort in cohorts.items():
        retained = ids(cohort["retained_pair_ids"], name)
        require(retained and retained.issubset(by_id), "cohort outside core99: " + name)
        if cohort["provenance_class"] == "exact_frozen_v09_roster":
            require(retained == frozen_membership[name], "changed v09 roster: " + name)
        else:
            require(name == "capture_gedi_no_nominal_amana_n5", "unrecognized amended roster")
            require(retained == {i for i, r in by_id.items() if r["landscape_id"] != "Amana"},
                    "nominal-source roster differs from the Amana deletion")
    folds = {f["fold_id"]: f for f in manifest["folds"]}
    require(len(folds) == len(manifest["folds"]), "duplicate canonical fold")
    for fid, fold in folds.items():
        cohort, mode = fold["cohort"], fold["mode"]
        require(cohort in cohorts and mode in MODES, "unrecognized fold scope: " + fid)
        require(fid == "|".join([cohort, mode, fold["test_panel"]]), "noncanonical fold ID")
        retained = set(cohorts[cohort]["retained_pair_ids"])
        train, test = ids(fold["train_pair_ids"], fid), ids(fold["test_pair_ids"], fid)
        require(test == {i for i in retained if by_id[i]["panel_id"] == fold["test_panel"]},
                "test roster differs from full eligible panel: " + fid)
        require(all(by_id[i]["landscape_id"] == fold["held_landscape"] for i in test),
                "held landscape mismatch: " + fid)
        expected_train = {i for i in retained if by_id[i]["landscape_id"] != fold["held_landscape"]}
        if mode != "leave_landscape":
            key = "taxon_key" if mode.endswith("_species") else "genus"
            purge = {by_id[i][key] for i in test}
            expected_train = {i for i in expected_train if by_id[i][key] not in purge}
        pc = collections.Counter(by_id[i]["panel_id"] for i in expected_train)
        expected_train = {i for i in expected_train if pc[by_id[i]["panel_id"]] >= 2}
        require(train == expected_train, "training purge or panel floor mismatch: " + fid)
        scaler = independent_scaling(by_id, train, helper.TRAITS)
        support = (len({by_id[i]["taxon_key"] for i in test}) >= 2
                   and len({by_id[i]["landscape_id"] for i in train}) >= 5
                   and len({by_id[i]["taxon_key"] for i in train}) >= 8
                   and len({by_id[i]["genus"] for i in train}) >= 5 and scaler is not None)
        require(fold["support_eligible"] is support, "support floor mismatch: " + fid)
        if scaler is not None:
            same_scaling(fold["scaling"], scaler, fid)
        cfid = fold["core_fold_id"]
        require(cfid == "|".join([helper.CORE, mode, fold["test_panel"]]) and cfid in base_support,
                "incorrect v10 counterpart: " + fid)
        require(fold["core_fold_support_eligible"] is (base_support[cfid]["support_eligible"] == "1"),
                "v10 counterpart support mismatch")
        core_train = set(base_folds[cfid]["train_pair_ids"])
        require(ids(fold["train_pair_ids_added_vs_core_fold"], fid) == train - core_train,
                "restored training rows not recorded correctly")
        require(ids(fold["train_pair_ids_removed_vs_core_fold"], fid) == core_train - train,
                "removed training rows not recorded correctly")
    expected_fold_ids = {"|".join([name, mode, panel]) for name, c in cohorts.items()
                         for mode in MODES
                         for panel in {by_id[i]["panel_id"] for i in c["retained_pair_ids"]}}
    require(set(folds) == expected_fold_ids, "missing or extra planned cohort/panel/mode fold")
    jobs = {j["tag"]: j for j in manifest["jobs"]}
    require(len(jobs) == len(manifest["jobs"]), "duplicate numerical job tag")
    claims = collections.Counter()
    for tag, job in jobs.items():
        train, test = ids(job["train_pair_ids"], tag), ids(job["test_pair_ids"], tag)
        require(job["owner"] in {"NEW", "REUSE"}, "invalid job owner")
        union = set()
        for fid in ids(job["fold_ids"], tag):
            require(fid in folds and folds[fid]["support_eligible"], "job claims an unsupported fold")
            require(train == set(folds[fid]["train_pair_ids"]), "job training differs from canonical fold")
            union.update(folds[fid]["test_pair_ids"])
            claims[fid] += 1
        require(test == union and not train.intersection(test), "job test union mismatch")
        require(set(job["modes"]) == {folds[f]["mode"] for f in job["fold_ids"]}, "job modes mismatch")
    require(set(claims) == {fid for fid, f in folds.items() if f["support_eligible"]}
            and all(n == 1 for n in claims.values()), "supported fold ownership is not exactly once")
    base_execution = read_json(args.v10_result_dir / "execution_receipt.json")
    base_hashes = base_execution["verified_fit_file_hashes"]
    base_jobs = read_json(args.v10_result_dir / "job_manifest.json")["jobs"]
    base_claims = {}
    for job in base_jobs:
        for model in MODELS:
            key = "cv_" + model + "_" + job["tag"]
            for fid in job["fold_ids"]:
                require((model, fid) not in base_claims, "duplicate v10 fold owner")
                base_claims[model, fid] = key
    return dict(manifest=manifest, manifest_sha256=sha(manifest_path), helper=helper,
                by_id=by_id, cohorts=cohorts, folds=folds, jobs=jobs,
                base_support=base_support, base_folds=base_folds,
                base_hashes=base_hashes, base_claims=base_claims)


def merge_gate(args, ctx):
    """A numerical failure can be integrity-complete; it still blocks its mode."""
    path = args.result_dir / "merge_receipt.json"
    result = dict(complete=False, receipt_path=str(path), errors=[])
    if not path.is_file():
        result["errors"].append("final merge_receipt.json is missing")
        return result, {}
    try:
        receipt = read_json(path)
        pins = dict(design_manifest_sha256=ctx["manifest_sha256"],
                    v10_source_code_sha256=BASE_SOURCE_SHA, v10_contract_sha256=BASE_CONTRACT_SHA,
                    v11_contract_sha256=sha(HERE / "CONTRACT.json"),
                    adapter_sha256=sha(HERE / "run_sensitivity_ci.py"),
                    requirements_sha256=sha(HERE / "requirements.txt"))
        for field, expected in pins.items():
            require(receipt.get(field) == expected, "merge receipt pin mismatch: " + field)
        require(receipt.get("integrity_complete") is True, "merge integrity is incomplete")
        require(receipt.get("all_assigned_completed") is True, "merge assignments are incomplete")
        require(receipt.get("receipt_count") == len(MODELS) * ctx["manifest"]["shards_per_model"],
                "not all model/shard receipts are present")
        require(receipt.get("status") in {"COMPLETE_ALL_DIAGNOSTICS_PASSED",
                                          "COMPLETE_WITH_NUMERICAL_GATE_FAILURE"},
                "merge receipt does not declare complete execution")
        records = receipt.get("completed_fits", [])
        entries = {r["fit_key"]: r for r in records}
        expected_keys = {"cv_" + m + "_" + j["tag"] for j in ctx["jobs"].values()
                         if j["owner"] == "NEW" for m in MODELS}
        require(len(entries) == len(records) and set(entries) == expected_keys,
                "merge completed-fit roster differs from NEW ownership")
        result.update(complete=True, receipt_sha256=sha(path), pins=pins,
                      status=receipt["status"], expected_new_fits=len(expected_keys))
        return result, entries
    except (ValueError, KeyError, TypeError, OSError) as exc:
        result["errors"].append(str(exc))
        return result, {}


def check_metadata(meta, path, support, membership, by_id):
    require(meta.get("fit_key") == path.stem, "metadata filename/fit_key mismatch")
    require(meta.get("kind") == "cv" and meta.get("model") in MODELS, "unexpected model or fit kind")
    require(meta.get("source_code_sha256") == BASE_SOURCE_SHA
            and meta.get("contract_sha256") == BASE_CONTRACT_SHA, "producer pin mismatch")
    train = ids(meta.get("train_pair_ids"), "fit train")
    test = ids(meta.get("test_pair_ids"), "fit test")
    require(train.issubset(by_id) and test.issubset(by_id) and not train.intersection(test),
            "non-core IDs or overlapping training/test")
    union = set()
    fold_ids = ids(meta.get("fold_ids"), "fit canonical folds")
    require(fold_ids, "CV fit has no canonical folds")
    for fid in fold_ids:
        require(fid in support and str(support[fid]["support_eligible"]) in {"1", "True"},
                "unknown or unsupported fit fold")
        require(train == set(membership[fid]["train_pair_ids"]), "fit training differs from frozen fold")
        same_scaling(meta.get("scaling"), membership[fid]["scaling"], meta["fit_key"])
        union.update(membership[fid]["test_pair_ids"])
    require(test == union, "posterior test roster differs from canonical union")
    return train, test, fold_ids


def load_scored_fit(path, ctx, support, membership, pinned_hashes=None):
    helper = ctx["helper"]
    record = dict(metadata_file=str(path), fit_key=path.stem, score_state="missing")
    if not path.is_file():
        return dict(record=record)
    try:
        meta = read_json(path)
        record.update(model=meta.get("model"), state=meta.get("state"),
                      diagnostics=meta.get("diagnostics"), metadata_sha256=sha(path))
        check_metadata(meta, path, support, membership, ctx["by_id"])
        if pinned_hashes is not None:
            require(record["metadata_sha256"] == pinned_hashes["metadata_sha256"],
                    "metadata digest differs from ownership receipt")
        if meta.get("state") != "completed":
            record["score_state"] = "not_completed"
            return dict(record=record, meta=meta)
        npz_name = meta.get("posterior_npz")
        require(isinstance(npz_name, str) and pathlib.Path(npz_name).name == npz_name,
                "invalid posterior path")
        npz = path.parent / npz_name
        require(npz.is_file(), "posterior file is missing")
        posterior_sha = sha(npz)
        require(posterior_sha == meta.get("posterior_npz_sha256"), "posterior digest mismatch")
        if pinned_hashes is not None:
            require(posterior_sha == pinned_hashes["posterior_npz_sha256"],
                    "posterior digest differs from ownership receipt")
        record.update(posterior_npz_sha256=posterior_sha, integrity_verified=True)
        fit = helper.read_fit(path, path.parent, ctx["by_id"], support, membership,
                              dict(source_code_sha256=BASE_SOURCE_SHA, contract_sha256=BASE_CONTRACT_SHA))
        fit["record"] = record | fit["record"]
        fit.setdefault("meta", meta)
        return fit
    except (ValueError, KeyError, TypeError, OSError) as exc:
        record.update(score_state="invalid", error=str(exc))
        return dict(record=record)


def aggregate(panel_metrics, fids, folds, helper):
    grouped = collections.defaultdict(list)
    for fid in fids:
        grouped[folds[fid]["held_landscape"]].append(panel_metrics[fid])
    forest = {f: helper.mean_metrics(rows) for f, rows in sorted(grouped.items())}
    return forest, helper.mean_metrics(list(forest.values()))


def comparison(forest_scores, label, helper):
    forests = sorted(forest_scores["M1"])
    require(forests and forests == sorted(forest_scores["M2"]), "model forest rosters differ")
    log_delta = np.array([forest_scores["M2"][f]["log_predictive_density"]
                          - forest_scores["M1"][f]["log_predictive_density"] for f in forests])
    error_delta = np.array([forest_scores["M1"][f]["absolute_fraction_error"]
                            - forest_scores["M2"][f]["absolute_fraction_error"] for f in forests])
    stats = dict(logscore_gain=helper.delta_summary(log_delta, label + ":M2-M1:logscore"),
                 absolute_error_reduction=helper.delta_summary(error_delta, label + ":M2-M1:absolute_error"))
    return stats, {f: dict(logscore_gain=float(l), absolute_error_reduction=float(e))
                   for f, l, e in zip(forests, log_delta, error_delta)}


def flat_comparison(header, detail):
    return header | {prefix + "_" + k: v for prefix, stats in detail.items() for k, v in stats.items()}


def subgroup_rows(cohort, mode, rows, helper):
    output = []
    for field in ("taxon_seen_in_training", "genus_seen_in_training"):
        for seen in (0, 1):
            for model in MODELS:
                selected = [r for r in rows if r["model"] == model and r[field] == seen]
                panels = collections.defaultdict(list)
                forests = collections.defaultdict(list)
                for row in selected:
                    panels[row["fold_id"]].append(row)
                for panel in panels.values():
                    forests[panel[0]["landscape_id"]].append(helper.mean_metrics(panel))
                scores = [helper.mean_metrics(pp) for pp in forests.values()]
                record = dict(cohort=cohort, mode=mode, model=model, grouping=field,
                              subgroup="seen" if seen else "unseen", test_rows=len(selected),
                              taxon_keys=len({r["taxon_key"] for r in selected}),
                              genera=len({r["genus"] for r in selected}),
                              panels=len(panels), landscapes=len(forests),
                              landscape_ids=";".join(sorted(forests)),
                              status="complete_mode_subgroup_diagnostic" if selected else "empty_subgroup",
                              interpretation="Each subgroup has its own row/panel/landscape coverage; the seen-versus-unseen contrast is not matched.")
                if scores:
                    record.update(helper.mean_metrics(scores))
                output.append(record)
    return output


def run(args):
    ctx = load_design(args)
    h, folds, by_id = ctx["helper"], ctx["folds"], ctx["by_id"]
    gate, merged_hashes = merge_gate(args, ctx)
    support = {fid: f | {"support_eligible": "1" if f["support_eligible"] else "0"}
               for fid, f in folds.items()}
    fit_records, new_cache, base_cache, claims = [], {}, {}, {}

    def base_fit(key):
        if key not in base_cache:
            if key not in ctx["base_hashes"]:
                base_cache[key] = dict(record=dict(fit_key=key, score_state="invalid",
                                                   error="v10 fit absent from pinned execution receipt"))
            else:
                base_cache[key] = load_scored_fit(args.v10_result_dir / "fits" / (key + ".json"),
                    ctx, ctx["base_support"], ctx["base_folds"], ctx["base_hashes"][key])
        return base_cache[key]

    for tag, job in sorted(ctx["jobs"].items()):
        for model in MODELS:
            key = "cv_" + model + "_" + tag
            if job["owner"] == "NEW":
                fit = load_scored_fit(args.result_dir / "fits" / (key + ".json"),
                                      ctx, support, folds, merged_hashes.get(key))
                new_cache[key] = fit
            else:
                source_key = job["reuse_source_fit_keys"][model]
                fit = base_fit(source_key)
            record = dict(fit["record"], owner=job["owner"], model=model, v11_job_tag=tag,
                          canonical_v11_fold_ids=job["fold_ids"])
            try:
                if fit["record"]["score_state"] == "valid":
                    meta = fit["meta"]
                    require(meta["model"] == model and set(meta["train_pair_ids"]) == set(job["train_pair_ids"]),
                            "job owner model or training mismatch")
                    if job["owner"] == "NEW":
                        require(meta["fit_key"] == key and set(meta["fold_ids"]) == set(job["fold_ids"]),
                                "NEW fit canonical ownership mismatch")
                        require(set(meta["test_pair_ids"]) == set(job["test_pair_ids"]), "NEW test union mismatch")
                        require(set(meta["modes"]) == set(job["modes"]), "NEW mode ownership mismatch")
                    else:
                        pins = job["reuse_source_files"][model]
                        require(fit["record"]["metadata_sha256"] == pins["metadata_sha256"]
                                and fit["record"]["posterior_sha256"] == pins["posterior_npz_sha256"],
                                "REUSE source differs from frozen design")
                        require(set(job["test_pair_ids"]).issubset(meta["test_pair_ids"]),
                                "REUSE posterior does not cover the requested tests")
                        for fid in job["fold_ids"]:
                            same_scaling(meta["scaling"], folds[fid]["scaling"], fid)
                    for fid in job["fold_ids"]:
                        claims[model, fid] = fit
            except (ValueError, KeyError, TypeError) as exc:
                record.update(score_state="invalid", error=str(exc))
            fit_records.append(record)

    planned_new = {key + ".json" for key in new_cache}
    unexpected = sorted(p.name for p in (args.result_dir / "fits").glob("*.json")
                        if p.name not in planned_new)
    if unexpected:
        gate["complete"] = False
        gate["errors"].append("unexpected metadata files in v11 fits: " + ", ".join(unexpected))
    rows_out, panels_out, forests_out, comparisons_out, subgroups_out = [], [], [], [], []
    matched_rows, matched_forests, matched_comparisons, fold_states, modes_out = [], [], [], [], []
    for cohort in ctx["cohorts"]:
        for mode in MODES:
            scope = sorted(fid for fid, f in folds.items() if f["cohort"] == cohort and f["mode"] == mode)
            expected = [fid for fid in scope if folds[fid]["support_eligible"]]
            missing = [dict(model=m, fold_id=fid) for fid in expected for m in MODELS if (m, fid) not in claims]
            complete = bool(expected) and not missing and gate["complete"]
            status = dict(cohort=cohort, mode=mode, complete=complete,
                          status=("COMPLETE_SUPPORTED_COMPARISON" if complete else
                                  "UNSUPPORTED_NO_FOLDS" if not expected else "INCOMPLETE_STATUS_ONLY"),
                          expected_supported_fold_ids=expected, unsupported_fold_ids=[f for f in scope if f not in expected],
                          missing_failed_or_invalid_assignments=missing, merge_integrity_complete=gate["complete"])
            mode_rows, panel_scores = [], {m: {} for m in MODELS}
            for fid in scope:
                f = folds[fid]
                fold_states.append(dict(cohort=cohort, mode=mode, fold_id=fid,
                    support_eligible=int(f["support_eligible"]), failure_reasons=f["failure_reasons"],
                    M1_valid=int(("M1", fid) in claims), M2_valid=int(("M2", fid) in claims),
                    comparison_released=int(complete), core_fold_id=f["core_fold_id"],
                    core_fold_support_eligible=int(f["core_fold_support_eligible"]),
                    restored_training_rows_vs_v10=len(f["train_pair_ids_added_vs_core_fold"]),
                    removed_training_rows_vs_v10=len(f["train_pair_ids_removed_vs_core_fold"])))
                if not f["support_eligible"]:
                    continue
                for model in MODELS:
                    fit = claims.get((model, fid))
                    if fit is None:
                        continue
                    train = [by_id[i] for i in fit["meta"]["train_pair_ids"]]
                    tk, tg = {r["taxon_key"] for r in train}, {r["genus"] for r in train}
                    selected = []
                    for pid in f["test_pair_ids"]:
                        original = by_id[pid]
                        row = dict(cohort=cohort, kind="cv", model=model, mode=mode, fold_id=fid,
                                   fit_key=fit["meta"]["fit_key"], pair_id=pid,
                                   landscape_id=original["landscape_id"], panel_id=original["panel_id"],
                                   taxon_key=original["taxon_key"], genus=original["genus"],
                                   taxon_seen_in_training=int(original["taxon_key"] in tk),
                                   genus_seen_in_training=int(original["genus"] in tg),
                                   cv_mode_complete=int(complete), diagnostics_passed=1,
                                   **fit["scores"][pid])
                        mode_rows.append(row)
                        selected.append(fit["scores"][pid])
                    panel_scores[model][fid] = h.mean_metrics(selected)
                    panels_out.append(dict(cohort=cohort, mode=mode, fold_id=fid, model=model,
                        landscape_id=f["held_landscape"], pairs=len(selected),
                        comparison_released=int(complete), **panel_scores[model][fid]))
            rows_out.extend(mode_rows)
            if complete:
                forest_scores, model_scores = {}, {}
                for model in MODELS:
                    forest_scores[model], model_scores[model] = aggregate(panel_scores[model], expected, folds, h)
                detail, per_forest = comparison(forest_scores, cohort + ":" + mode, h)
                coverage = dict(landscapes=len(per_forest), canonical_panel_folds=len(expected),
                                test_rows=sum(len(folds[fid]["test_pair_ids"]) for fid in expected))
                status.update(model_scores=model_scores, comparison=detail, **coverage)
                comparisons_out.append(flat_comparison(dict(cohort=cohort, mode=mode, status=status["status"],
                    previous_model="M1", added_model="M2", **coverage), detail))
                for forest, delta in per_forest.items():
                    for model in MODELS:
                        ff = [fid for fid in expected if folds[fid]["held_landscape"] == forest]
                        forests_out.append(dict(cohort=cohort, mode=mode, model=model, landscape_id=forest,
                            panels=len(ff), pairs=sum(len(folds[fid]["test_pair_ids"]) for fid in ff),
                            **forest_scores[model][forest], **delta))
                subgroups_out.extend(subgroup_rows(cohort, mode, mode_rows, h))

            common = [fid for fid in expected if folds[fid]["core_fold_support_eligible"]]
            matched_status = dict(complete=False,
                status="INCOMPLETE_STATUS_ONLY" if common else "UNSUPPORTED_NO_COMMON_FOLDS",
                planned_counterpart_fold_ids=common,
                no_supported_v10_counterpart=[fid for fid in expected if fid not in common],
                interpretation=MATCH_NOTE, blocked=[])
            baseline_panels = {m: {} for m in MODELS}
            if complete and common:
                for fid in common:
                    f = folds[fid]
                    for model in MODELS:
                        source_key = ctx["base_claims"].get((model, f["core_fold_id"]))
                        fit = base_fit(source_key) if source_key else None
                        if fit is None or fit["record"]["score_state"] != "valid":
                            matched_status["blocked"].append(dict(fold_id=fid, model=model,
                                                                 reason="v10 counterpart is missing, invalid, or failed"))
                            continue
                        test_ids = f["test_pair_ids"]
                        require(set(test_ids).issubset(ctx["base_folds"][f["core_fold_id"]]["test_pair_ids"]),
                                "restricted v10 comparison has unmatched evaluation rows")
                        baseline_panels[model][fid] = h.mean_metrics([fit["scores"][i] for i in test_ids])
                        for pid in test_ids:
                            matched_rows.append(dict(cohort=cohort, mode=mode, fold_id=fid,
                                core_fold_id=f["core_fold_id"], pair_id=pid, model=model,
                                v10_fit_key=fit["meta"]["fit_key"], landscape_id=f["held_landscape"],
                                v11_fit_key=claims[model, fid]["meta"]["fit_key"],
                                v10_log_predictive_density=fit["scores"][pid]["log_predictive_density"],
                                v11_log_predictive_density=claims[model, fid]["scores"][pid]["log_predictive_density"],
                                v10_absolute_fraction_error=fit["scores"][pid]["absolute_fraction_error"],
                                v11_absolute_fraction_error=claims[model, fid]["scores"][pid]["absolute_fraction_error"]))
                if not matched_status["blocked"]:
                    v10_forests, v11_forests = {}, {}
                    for model in MODELS:
                        v10_forests[model], _ = aggregate(baseline_panels[model], common, folds, h)
                        v11_forests[model], _ = aggregate(panel_scores[model], common, folds, h)
                    base_detail, base_delta = comparison(v10_forests, cohort + ":" + mode + ":matched_v10", h)
                    new_detail, new_delta = comparison(v11_forests, cohort + ":" + mode + ":matched_v11", h)
                    forests = sorted(base_delta)
                    shift = {metric: h.delta_summary(np.array([new_delta[f][metric] - base_delta[f][metric]
                                                               for f in forests]),
                                cohort + ":" + mode + ":matched_increment_shift:" + metric)
                             for metric in ("logscore_gain", "absolute_error_reduction")}
                    matched_status.update(complete=True, status="COMPLETE_MATCHED_EVALUATION_COMPARISON",
                        landscapes=forests, canonical_panel_folds=len(common),
                        test_rows=sum(len(folds[f]["test_pair_ids"]) for f in common),
                        v10_restricted_increment=base_detail, v11_matched_increment=new_detail,
                        change_in_M2_minus_M1_increment=shift)
                    header = dict(cohort=cohort, mode=mode, status="COMPLETE_MATCHED_EVALUATION_COMPARISON",
                        landscapes=len(forests), canonical_panel_folds=len(common),
                        test_rows=matched_status["test_rows"], interpretation=MATCH_NOTE)
                    for version, detail in (("v10_restricted", base_detail), ("v11_matched", new_detail),
                                            ("v11_minus_v10_increment", shift)):
                        matched_comparisons.append(flat_comparison(header | {"comparison_scope": version}, detail))
                    for forest in forests:
                        ff = [fid for fid in common if folds[fid]["held_landscape"] == forest]
                        matched_forests.append(dict(cohort=cohort, mode=mode, landscape_id=forest,
                            panels=len(ff), pairs=sum(len(folds[f]["test_pair_ids"]) for f in ff),
                            v10_M2_minus_M1_logscore_gain=base_delta[forest]["logscore_gain"],
                            v11_M2_minus_M1_logscore_gain=new_delta[forest]["logscore_gain"],
                            change_in_logscore_increment=new_delta[forest]["logscore_gain"]-base_delta[forest]["logscore_gain"],
                            v10_M1_minus_M2_absolute_error=base_delta[forest]["absolute_error_reduction"],
                            v11_M1_minus_M2_absolute_error=new_delta[forest]["absolute_error_reduction"],
                            restored_training_rows_by_panel=";".join(str(len(folds[f]["train_pair_ids_added_vs_core_fold"])) for f in ff)))
            for row in matched_rows:
                if row["cohort"] == cohort and row["mode"] == mode:
                    row["matched_comparison_complete"] = int(matched_status["complete"])
            status["matched_v10_comparison"] = matched_status
            modes_out.append(status)
    fit_records.extend(dict(fit["record"], owner="V10_REFERENCE") for _, fit in sorted(base_cache.items()))
    primary_complete = all(s["complete"] or not s["expected_supported_fold_ids"] for s in modes_out)
    matched_complete = all(s["matched_v10_comparison"]["complete"]
                           or not s["matched_v10_comparison"]["planned_counterpart_fold_ids"]
                           for s in modes_out)
    all_requested_complete = primary_complete and matched_complete
    overall_status = ("COMPLETE_FOR_ALL_SUPPORTED_COMPARISONS" if all_requested_complete else
                      "PRIMARY_COMPLETE_MATCHED_READBACK_INCOMPLETE" if primary_complete else
                      "INCOMPLETE_STATUS_ONLY_FOR_UNFINISHED_COMPONENTS")
    summary = dict(schema_version="BatVerticalDB_v11_sensitivity_summary_v1",
        status=overall_status, primary_complete=primary_complete, matched_complete=matched_complete,
        all_requested_complete=all_requested_complete,
        generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        design_manifest_sha256=ctx["manifest_sha256"], scorer_sha256=sha(pathlib.Path(__file__).resolve()),
        numerical_scorer_sha256=BASE_SCORER_SHA, merge_integrity=gate,
        models=list(MODELS), cohort_count=len(ctx["cohorts"]), mode_count=len(modes_out),
        complete_comparisons=sum(s["complete"] for s in modes_out),
        cohort_definitions=[{k: c[k] for k in ("name", "definition", "provenance_class", "counts")}
                            for c in ctx["cohorts"].values()],
        comparisons=modes_out, fit_records=fit_records, unsupported_folds=ctx["manifest"]["unsupported_folds"],
        score_definition="Row log mean posterior beta-binomial PMF at observed N, using stable saved eta and rho.",
        aggregation="Mean rows within canonical panel; mean panels within landscape; mean landscapes. M1 and M2 share every evaluation row.",
        delta_signs="Positive logscore gain=M2-M1; positive absolute-error reduction=error(M1)-error(M2).",
        uncertainty="Seed20261214;10000 paired-landscape bootstrap draws and delete-one-landscape mean ranges are descriptive with few previously exposed landscapes.",
        new_independent_holdouts=0, matched_comparison_interpretation=MATCH_NOTE,
        fit_performed_by_scorer=False, input_pins=ctx["manifest"]["input_pins"])
    out = args.output_dir or args.result_dir
    out.mkdir(parents=True, exist_ok=True)
    h.write_json(out / "sensitivity_summary.json", summary)
    outputs = [
        ("sensitivity_model_comparison.csv", comparisons_out, ["cohort", "mode", "status"]),
        ("sensitivity_per_landscape_scores.csv", forests_out, ["cohort", "mode", "model", "landscape_id"]),
        ("sensitivity_panel_scores.csv", panels_out, ["cohort", "mode", "model", "fold_id", "comparison_released"]),
        ("sensitivity_row_predictions.csv", rows_out, ["cohort", "mode", "model", "fold_id", "pair_id", "cv_mode_complete"]),
        ("sensitivity_fold_status.csv", fold_states, ["cohort", "mode", "fold_id", "support_eligible"]),
        ("sensitivity_seen_unseen_diagnostics.csv", subgroups_out, ["cohort", "mode", "model", "grouping", "subgroup"]),
        ("matched_v10_comparison.csv", matched_comparisons, ["cohort", "mode", "comparison_scope"]),
        ("matched_v10_per_landscape_scores.csv", matched_forests, ["cohort", "mode", "landscape_id"]),
        ("matched_v10_row_predictions.csv", matched_rows, ["cohort", "mode", "model", "fold_id", "pair_id"]),
    ]
    for name, rows, columns in outputs:
        h.write_csv(out / name, rows, columns)
    h.write_json(out / "sensitivity_scoring_receipt.json", dict(
        design_manifest_sha256=ctx["manifest_sha256"], scorer_sha256=summary["scorer_sha256"],
        source_files_unchanged=True, model_fitted=False, primary_complete=primary_complete,
        matched_complete=matched_complete, all_requested_complete=all_requested_complete,
        output_sha256={name: sha(out / name) for name in ["sensitivity_summary.json", *[x[0] for x in outputs]]}))
    print(json.dumps(dict(status=summary["status"], complete_comparisons=summary["complete_comparisons"],
                          planned_comparisons=len(modes_out), output_dir=str(out)), allow_nan=False))
    return 0 if all_requested_complete else 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=pathlib.Path, required=True, help="Pinned v09 input directory")
    parser.add_argument("--design-dir", type=pathlib.Path, required=True)
    parser.add_argument("--result-dir", type=pathlib.Path, required=True, help="Merged v11 output with fits and merge receipt")
    parser.add_argument("--v10-result-dir", type=pathlib.Path, required=True)
    parser.add_argument("--output-dir", type=pathlib.Path)
    args = parser.parse_args()
    try:
        return run(args)
    except (ValueError, KeyError, TypeError, OSError) as exc:
        out = args.output_dir or args.result_dir
        out.mkdir(parents=True, exist_ok=True)
        failure = dict(status="BLOCKED_INPUT_OR_DESIGN_INTEGRITY", error=str(exc),
                       primary_complete=False, matched_complete=False, all_requested_complete=False,
                       generated_utc=dt.datetime.now(dt.timezone.utc).isoformat())
        (out / "sensitivity_summary.json").write_text(json.dumps(failure, indent=2) + "\n")
        print(json.dumps(failure), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
