#!/usr/bin/env python3
"""Independent posterior and aggregation readback of published v11 results.

No v10/v11 scoring module is imported, no model is fitted, and no bootstrap or
ArviZ diagnostic is rerun. Row likelihoods are reconstructed directly from the
saved eta/rho arrays and original outcomes. Aggregate means use explicit row
weights, independently of the scorer's successive-mean implementation.
"""
from __future__ import annotations

import argparse
import collections
import csv
import datetime as dt
import hashlib
import json
import math
import pathlib
import sys

import numpy as np
from scipy.special import betaln, expit, gammaln, logsumexp

HERE = pathlib.Path(__file__).resolve().parent
MODELS = ("M1", "M2")
MODES = ("leave_landscape", "leave_landscape_and_panel_species", "leave_landscape_and_panel_genera")
TABLES = (
    "sensitivity_row_predictions.csv", "sensitivity_panel_scores.csv",
    "sensitivity_per_landscape_scores.csv", "sensitivity_model_comparison.csv",
    "matched_v10_row_predictions.csv", "matched_v10_per_landscape_scores.csv",
    "matched_v10_comparison.csv", "sensitivity_fold_status.csv",
)
TOL_LOG = 1e-9
TOL_FRACTION = 1e-12


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def id_set(values, label):
    require(isinstance(values, list) and all(isinstance(x, str) and x for x in values), label + ": invalid IDs")
    require(len(values) == len(set(values)), label + ": duplicate IDs")
    return set(values)


def indexed(rows, fields, label):
    result = {tuple(r[f] for f in fields): r for r in rows}
    require(len(result) == len(rows), label + ": duplicate records")
    return result


class Readback:
    def __init__(self, args):
        self.args = args
        self.report = dict(schema_version="BatVerticalDB_v11_numerical_readback_v1", passed=False,
            generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
            code_sha256=sha(pathlib.Path(__file__).resolve()), input_sha256={},
            comparisons_checked=collections.Counter(), max_abs_diff={}, worst_difference_examples={},
            mismatch_count=0, mismatch_examples=[], errors=[], scope_results=[],
            numerical_tolerances=dict(log_predictive_density=TOL_LOG, fractions=TOL_FRACTION),
            independent_method="Direct SciPy log-gamma/log-beta posterior mixture from eta/rho; explicit inverse landscape/panel/row-count weights.",
            existing_scoring_functions_imported=False, model_fitted=False,
            bootstrap_or_arviz_recomputed=False)
        self.cache = {}
        self.used_hashes = []

    def pin(self, path, expected=None, label=None):
        actual = sha(path)
        if expected is not None:
            require(actual == expected, "SHA-256 mismatch: " + str(path))
        self.report["input_sha256"][label or str(path)] = actual
        return actual

    def close(self, computed, published, group, context, fraction=False):
        a, b = float(computed), float(published)
        require(math.isfinite(a) and math.isfinite(b), "nonfinite comparison: " + context)
        diff = abs(a - b)
        self.report["comparisons_checked"][group] += 1
        if diff >= self.report["max_abs_diff"].get(group, -1):
            self.report["max_abs_diff"][group] = diff
            self.report["worst_difference_examples"][group] = dict(context=context, computed=a, published=b)
        if diff > (TOL_FRACTION if fraction else TOL_LOG):
            self.report["mismatch_count"] += 1
            if len(self.report["mismatch_examples"]) < 20:
                self.report["mismatch_examples"].append(dict(group=group, context=context,
                    computed=a, published=b, absolute_difference=diff))

    def load(self):
        a = self.args
        self.design = read_json(a.design_dir / "design_manifest.json")
        dsha = self.pin(a.design_dir / "design_manifest.json", label="v11_design_manifest")
        contract = read_json(HERE / "CONTRACT.json")
        require(contract["design_manifest_sha256"] == dsha, "design differs from frozen v11 contract")
        self.pin(HERE / "CONTRACT.json", label="v11_contract")
        self.pin(HERE / "run_sensitivity_ci.py", contract["adapter_sha256"], "v11_adapter")
        self.pin(HERE / "requirements.txt", contract["requirements_sha256"], "v11_requirements")
        self.pin(HERE.parent / "v10" / "run_models.py", self.design["base_source_code_sha256"], "v10_producer")
        self.pin(HERE.parent / "v10" / "CONTRACT.json", self.design["base_contract_sha256"], "v10_contract")
        for name in ("capture_gedi_core_n5.csv", "fold_membership_and_train_scaling.json", "fold_support.csv"):
            self.pin(a.input_dir / name, self.design["input_pins"][name], "v09/" + name)
        rows = read_csv(a.input_dir / "capture_gedi_core_n5.csv")
        self.core = {r["pair_id"]: r for r in rows}
        require(len(rows) == len(self.core) == 99, "original core99 roster mismatch")
        for row in rows:
            require(row["method"] == "capture", "non-capture record in core99")
            for field in ("upper_count", "lower_count"):
                x = float(row[field])
                require(math.isfinite(x) and x >= 0 and x.is_integer(), "invalid original count")
                row[field] = int(x)
            require(row["upper_count"] + row["lower_count"] >= 5, "unexpected original total")
        self.summary = read_json(a.result_dir / "sensitivity_summary.json")
        receipt = read_json(a.result_dir / "sensitivity_scoring_receipt.json")
        self.pin(a.result_dir / "sensitivity_scoring_receipt.json", label="scoring_receipt")
        require(self.summary["design_manifest_sha256"] == receipt["design_manifest_sha256"] == dsha,
                "published scoring/design identity mismatch")
        self.pin(HERE / "summarize_sensitivity.py", self.summary["scorer_sha256"], "v11_scorer_identity_only")
        require(receipt["scorer_sha256"] == self.summary["scorer_sha256"], "scorer identity differs between receipts")
        self.pin(a.result_dir / "sensitivity_summary.json", receipt["output_sha256"]["sensitivity_summary.json"],
                 "sensitivity_summary")
        self.tables = {}
        for name in TABLES:
            self.pin(a.result_dir / name, receipt["output_sha256"][name], name)
            self.tables[name] = read_csv(a.result_dir / name)
        self.merge = read_json(a.result_dir / "merge_receipt.json")
        self.pin(a.result_dir / "merge_receipt.json", self.summary["merge_integrity"]["receipt_sha256"], "merge_receipt")
        require(self.merge["integrity_complete"] is True and self.merge["all_assigned_completed"] is True
                and self.summary["merge_integrity"]["complete"] is True,
                "merged execution/scoring integrity is not complete")
        pins = dict(design_manifest_sha256=dsha,
                    v11_contract_sha256=self.report["input_sha256"]["v11_contract"],
                    adapter_sha256=contract["adapter_sha256"], requirements_sha256=contract["requirements_sha256"],
                    v10_source_code_sha256=self.design["base_source_code_sha256"],
                    v10_contract_sha256=self.design["base_contract_sha256"])
        for field, expected in pins.items():
            require(self.merge[field] == expected, "merge pin differs: " + field)
        require(self.merge["receipt_count"] == len(MODELS) * self.design["shards_per_model"], "missing shard receipt")
        for name, expected in self.design["v10_reference_pins"].items():
            self.pin(a.v10_result_dir / name, expected, "v10_reference/" + name)
        self.base_execution = read_json(a.v10_result_dir / "execution_receipt.json")
        self.base_hashes = self.base_execution["verified_fit_file_hashes"]
        self.base_jobs = read_json(a.v10_result_dir / "job_manifest.json")["jobs"]
        self.base_folds = {r["fold_id"]: r for r in read_json(a.input_dir / "fold_membership_and_train_scaling.json")}
        self.base_support = {r["fold_id"]: r for r in read_csv(a.input_dir / "fold_support.csv")
                             if r["cohort"] == "capture_gedi_core_n5"}
        self.folds = {r["fold_id"]: r for r in self.design["folds"]}
        self.scopes = indexed(self.summary["comparisons"], ("cohort", "mode"), "summary scopes")
        expected_scopes = {(c["name"], mode) for c in self.design["cohorts"] for mode in MODES}
        require(set(self.scopes) == expected_scopes and len(expected_scopes) == 24, "planned24 scope roster mismatch")
        self.new_pins = {r["fit_key"]: r for r in self.merge["completed_fits"]}
        self.reuse_pins = {r["fit_key"]: r for r in self.merge["reused_fits"]}
        require(len(self.new_pins) == len(self.merge["completed_fits"]), "duplicate NEW owner record")
        require(len(self.reuse_pins) == len(self.merge["reused_fits"]), "duplicate REUSE owner record")
        self.new_jobs, self.base_by_key, self.v11_claims, self.base_claims = {}, {}, {}, {}
        for job in self.design["jobs"]:
            for model in MODELS:
                key = "cv_" + model + "_" + job["tag"]
                storage = "NEW" if job["owner"] == "NEW" else "V10"
                if storage == "NEW":
                    self.new_jobs[key] = job
                else:
                    require(job["reuse_source_fit_keys"][model] == key, "REUSE fit identity changed")
                    for field in ("metadata_sha256", "posterior_npz_sha256"):
                        require(self.reuse_pins[key][field] == job["reuse_source_files"][model][field]
                                == self.base_hashes[key][field], "REUSE owner/source pin mismatch")
                for fid in job["fold_ids"]:
                    require((model, fid) not in self.v11_claims and self.folds[fid]["support_eligible"],
                            "duplicate or unsupported v11 ownership")
                    self.v11_claims[model, fid] = (storage, key, job)
        require(set(self.new_jobs) == set(self.new_pins), "merged NEW ownership differs from frozen design")
        require(set(self.v11_claims) == {(m, f) for m in MODELS for f, r in self.folds.items() if r["support_eligible"]},
                "v11 supported ownership is not complete")
        for job in self.base_jobs:
            for model in MODELS:
                key = "cv_" + model + "_" + job["tag"]
                self.base_by_key[key] = job
                for fid in job["fold_ids"]:
                    require((model, fid) not in self.base_claims, "duplicate v10 counterpart owner")
                    self.base_claims[model, fid] = key
        self.report["diagnostic_failure_states"] = [
            dict(owner=r.get("owner"), fit_key=r.get("fit_key"), score_state=r.get("score_state"),
                 error=r.get("error"), diagnostic_failure_reasons=(r.get("diagnostics") or {}).get("failure_reasons", []))
            for r in self.summary["fit_records"] if r.get("score_state") != "valid"]
        self.report["final_numerical_gate_failed_fit_keys"] = self.merge.get("diagnostic_failed_fit_keys", [])

    def posterior(self, storage, key):
        """One independent calculation per actual file, not merely per basename."""
        identity = storage, key
        if identity in self.cache:
            return self.cache[identity]
        source = self.args.result_dir if storage == "NEW" else self.args.v10_result_dir
        path = source / "fits" / (key + ".json")
        expected = self.new_pins[key] if storage == "NEW" else self.base_hashes[key]
        require(sha(path) == expected["metadata_sha256"], "used metadata digest mismatch: " + str(identity))
        meta = read_json(path)
        require(meta["fit_key"] == key and meta["model"] in MODELS and meta["kind"] == "cv"
                and meta["state"] == "completed" and meta["diagnostics"]["passed"] is True,
                "published score uses a noncompleted or nongated fit: " + str(identity))
        require(meta["source_code_sha256"] == self.design["base_source_code_sha256"]
                and meta["contract_sha256"] == self.design["base_contract_sha256"], "used producer pin mismatch")
        job = self.new_jobs[key] if storage == "NEW" else self.base_by_key[key]
        train = id_set(meta["train_pair_ids"], key + ":train")
        test = id_set(meta["test_pair_ids"], key + ":test")
        require(train == set(job["train_pair_ids"]) and test == set(job["test_pair_ids"])
                and set(meta["fold_ids"]) == set(job["fold_ids"]) and not train.intersection(test),
                "used canonical metadata membership mismatch")
        require(train.issubset(self.core) and test.issubset(self.core), "used fit leaves original99 roster")
        npzname = meta["posterior_npz"]
        require(pathlib.Path(npzname).name == npzname, "invalid posterior path")
        npzpath = path.parent / npzname
        phash = sha(npzpath)
        require(phash == meta["posterior_npz_sha256"] == expected["posterior_npz_sha256"], "used posterior digest mismatch")
        with np.load(npzpath, allow_pickle=False) as z:
            require({"eta", "rho", "p", "test_pair_ids"}.issubset(z.files), "missing posterior arrays")
            order = z["test_pair_ids"].astype(str).tolist()
            eta, rho, p = (np.asarray(z[n], dtype=np.float64) for n in ("eta", "rho", "p"))
        require(order == meta["test_pair_ids"] and len(order) == len(test), "posterior test ordering mismatch")
        require(eta.ndim == 3 and eta.shape == p.shape and eta.shape[-1] == len(order)
                and rho.shape == eta.shape[:2] and all(eta.shape), "posterior array dimensions disagree")
        require(np.isfinite(eta).all() and np.isfinite(rho).all() and np.isfinite(p).all()
                and np.all((rho > 0) & (rho < 1)), "nonfinite posterior or invalid dispersion")
        require(np.all((p >= 0) & (p <= 1)) and np.allclose(p, expit(eta), rtol=1e-10, atol=1e-12),
                "saved probabilities disagree with saved logits")
        eta = eta.reshape(-1, len(order))
        rho = rho.reshape(-1)
        logk = np.log1p(-rho) - np.log(rho)
        alpha = np.exp(-np.logaddexp(0.0, -eta) + logk[:, None])
        beta = np.exp(-np.logaddexp(0.0, eta) + logk[:, None])
        require(np.isfinite(alpha).all() and np.isfinite(beta).all() and np.all(alpha > 0) and np.all(beta > 0),
                "concentration outside positive floating-point range")
        y = np.array([self.core[i]["upper_count"] for i in order], dtype=np.float64)
        n = y + np.array([self.core[i]["lower_count"] for i in order], dtype=np.float64)
        coefficient = gammaln(n + 1.0) - gammaln(y + 1.0) - gammaln(n - y + 1.0)
        conditional_logpmf = coefficient + betaln(y + alpha, n - y + beta) - betaln(alpha, beta)
        require(np.isfinite(conditional_logpmf).all(), "nonfinite independently reconstructed log PMF")
        lps = logsumexp(conditional_logpmf, axis=0) - math.log(eta.shape[0])
        point = expit(eta).mean(axis=0)
        error = np.abs(point - y / n)
        result = dict(meta=meta, rows={pid: dict(lps=float(lps[i]), mean=float(point[i]), mae=float(error[i]),
                      posterior_draws=int(eta.shape[0])) for i, pid in enumerate(order)})
        self.cache[identity] = result
        self.used_hashes.append(dict(storage=storage, fit_key=key, metadata_sha256=expected["metadata_sha256"],
                                    posterior_npz_sha256=phash))
        return result

    def value(self, model, fid, pid, version="v11"):
        fold = self.folds[fid]
        require(pid in fold["test_pair_ids"], "evaluation pair not in canonical test panel")
        if version == "v11":
            storage, key, job = self.v11_claims[model, fid]
            fit = self.posterior(storage, key)
            require(set(fit["meta"]["train_pair_ids"]) == set(fold["train_pair_ids"]), "sensitivity train mismatch")
            require(set(job["test_pair_ids"]).issubset(fit["rows"]), "REUSE prediction coverage is insufficient")
        else:
            cfid = fold["core_fold_id"]
            require(fold["core_fold_support_eligible"] and self.base_support[cfid]["support_eligible"] == "1",
                    "unsupported v10 counterpart was scored")
            require(pid in self.base_folds[cfid]["test_pair_ids"], "v10 reference uses a different evaluated row")
            key = self.base_claims[model, cfid]
            fit = self.posterior("V10", key)
        require(fit["meta"]["model"] == model and pid in fit["rows"], "prediction model/row identity mismatch")
        return fit["rows"][pid], key

    def row_readback(self):
        self.primary_rows = indexed(self.tables["sensitivity_row_predictions.csv"],
                                    ("cohort", "mode", "model", "fold_id", "pair_id"), "primary predictions")
        self.panel_groups = collections.defaultdict(set)
        for (cohort, mode, model, fid, pid), row in self.primary_rows.items():
            fold = self.folds[fid]
            require((cohort, mode) == (fold["cohort"], fold["mode"]) and fold["support_eligible"],
                    "published row is in the wrong or unsupported scope")
            require(row["landscape_id"] == fold["held_landscape"] == self.core[pid]["landscape_id"]
                    and row["panel_id"] == fold["test_panel"] == self.core[pid]["panel_id"], "row panel/landscape mapping mismatch")
            v, key = self.value(model, fid, pid)
            require(row["fit_key"] == key, "published row names the wrong posterior fit")
            require(int(row["upper_count"]) == self.core[pid]["upper_count"]
                    and int(row["lower_count"]) == self.core[pid]["lower_count"], "published outcomes differ from core99")
            require(int(row["posterior_draws"]) == v["posterior_draws"], "published draw count differs")
            context = "/".join([cohort, mode, model, fid, pid])
            self.close(v["lps"], row["log_predictive_density"], "row_lps", context)
            self.close(v["mean"], row["predicted_mean_fraction"], "row_mean_fraction", context, True)
            self.close(v["mae"], row["absolute_fraction_error"], "row_mae", context, True)
            require(int(row["cv_mode_complete"]) == int(self.scopes[cohort, mode]["complete"]), "row release flag differs")
            self.panel_groups[cohort, mode, model, fid].add(pid)
        self.panel_table = indexed(self.tables["sensitivity_panel_scores.csv"], ("cohort", "mode", "model", "fold_id"), "panel scores")
        require(set(self.panel_groups) == set(self.panel_table), "panel table differs from published prediction groups")
        for group, pair_ids in self.panel_groups.items():
            cohort, mode, model, fid = group
            require(pair_ids == set(self.folds[fid]["test_pair_ids"]), "partial test panel was silently published")
            values = [self.value(model, fid, pid)[0] for pid in sorted(pair_ids)]
            panel = self.panel_table[group]
            require(int(panel["pairs"]) == len(pair_ids), "panel row denominator mismatch")
            require(int(panel["comparison_released"]) == int(self.scopes[cohort, mode]["complete"]), "panel release flag differs")
            self.close(math.fsum(v["lps"] for v in values) / len(values), panel["log_predictive_density"], "panel_lps", str(group))
            self.close(math.fsum(v["mae"] for v in values) / len(values), panel["absolute_fraction_error"], "panel_mae", str(group), True)
        fold_status = indexed(self.tables["sensitivity_fold_status.csv"], ("cohort", "mode", "fold_id"), "fold status")
        require(set(fold_status) == {(f["cohort"], f["mode"], fid) for fid, f in self.folds.items()},
                "fold status table omits or adds canonical folds")
        for (cohort, mode, fid), row in fold_status.items():
            require(int(row["support_eligible"]) == int(self.folds[fid]["support_eligible"])
                    and int(row["comparison_released"]) == int(self.scopes[cohort, mode]["complete"]),
                    "fold support or cohort/mode release flag mismatch")
            for model in MODELS:
                require(int(row[model + "_valid"]) == int((cohort, mode, model, fid) in self.panel_groups),
                        "fold valid-model status disagrees with published complete-panel predictions")
        self.matched_rows = indexed(self.tables["matched_v10_row_predictions.csv"],
                                    ("cohort", "mode", "model", "fold_id", "pair_id"), "matched predictions")
        self.matched_groups = collections.defaultdict(set)
        for group, row in self.matched_rows.items():
            cohort, mode, model, fid, pid = group
            require(group in self.primary_rows, "matched row has no identical sensitivity evaluation row")
            require(row["core_fold_id"] == self.folds[fid]["core_fold_id"], "matched canonical v10 fold mismatch")
            require(row["landscape_id"] == self.folds[fid]["held_landscape"], "matched row landscape mismatch")
            for version in ("v10", "v11"):
                v, key = self.value(model, fid, pid, version=version)
                require(row[version + "_fit_key"] == key, "matched row names wrong source fit")
                self.close(v["lps"], row[version + "_log_predictive_density"], "matched_row_lps", version + ":" + str(group))
                self.close(v["mae"], row[version + "_absolute_fraction_error"], "matched_row_mae", version + ":" + str(group), True)
            require(int(row["matched_comparison_complete"]) == int(self.scopes[cohort, mode]["matched_v10_comparison"]["complete"]),
                    "matched row release flag differs")
            self.matched_groups[cohort, mode, model, fid].add(pid)
        for group, pair_ids in self.matched_groups.items():
            require(pair_ids == set(self.folds[group[-1]]["test_pair_ids"]), "partial matched panel was published")

    def explicit_weighted_means(self, model, fids, version="v11"):
        """Use one explicit weight per row, not the scoring implementation."""
        panels_per_forest = collections.Counter(self.folds[f]["held_landscape"] for f in fids)
        require(panels_per_forest, "cannot aggregate an empty support roster")
        terms = {k: [] for k in ("lps", "mae", "mean")}
        forest_terms = {forest: {k: [] for k in terms} for forest in panels_per_forest}
        weights = []
        for fid in fids:
            f = self.folds[fid]
            ids = f["test_pair_ids"]
            forest = f["held_landscape"]
            wf = 1.0 / (panels_per_forest[forest] * len(ids))
            w = wf / len(panels_per_forest)
            for pid in ids:
                values, _ = self.value(model, fid, pid, version)
                weights.append(w)
                for metric in terms:
                    terms[metric].append(w * values[metric])
                    forest_terms[forest][metric].append(wf * values[metric])
        require(math.isclose(math.fsum(weights), 1.0, rel_tol=0, abs_tol=1e-12), "row weights do not sum to one")
        return ({metric: math.fsum(values) for metric, values in terms.items()},
                {forest: {metric: math.fsum(values) for metric, values in metrics.items()}
                 for forest, metrics in forest_terms.items()})

    def aggregate_readback(self):
        primary_table = indexed(self.tables["sensitivity_model_comparison.csv"], ("cohort", "mode"), "primary comparison")
        forests_table = indexed(self.tables["sensitivity_per_landscape_scores.csv"], ("cohort", "mode", "model", "landscape_id"), "forest scores")
        matched_table = indexed(self.tables["matched_v10_comparison.csv"], ("cohort", "mode", "comparison_scope"), "matched comparison")
        matched_forests = indexed(self.tables["matched_v10_per_landscape_scores.csv"], ("cohort", "mode", "landscape_id"), "matched forests")
        used_primary, used_forests, used_matched, used_mforests = set(), set(), set(), set()
        for scope, s in self.scopes.items():
            cohort, mode = scope
            expected = sorted(fid for fid, f in self.folds.items() if f["cohort"] == cohort
                              and f["mode"] == mode and f["support_eligible"])
            require(set(s["expected_supported_fold_ids"]) == set(expected), "changed primary supported denominator")
            common = [fid for fid in expected if self.folds[fid]["core_fold_support_eligible"]]
            ms = s["matched_v10_comparison"]
            require(set(ms["planned_counterpart_fold_ids"]) == set(common)
                    and set(ms["no_supported_v10_counterpart"]) == set(expected) - set(common),
                    "changed matched evaluation denominator or hidden unsupported counterpart")
            record = dict(cohort=cohort, mode=mode, primary_released=bool(s["complete"]),
                          matched_released=bool(ms["complete"]), supported_panels=len(expected),
                          supported_evaluation_rows=sum(len(self.folds[f]["test_pair_ids"]) for f in expected),
                          matched_panels=len(common), matched_evaluation_rows=sum(len(self.folds[f]["test_pair_ids"]) for f in common),
                          counterpart_excluded_panels=len(expected) - len(common))
            if s["complete"]:
                require(scope in primary_table and expected, "released primary scope has no complete comparison table")
                used_primary.add(scope)
                landscape_count = len({self.folds[f]["held_landscape"] for f in expected})
                for field, count in (("landscapes", landscape_count), ("canonical_panel_folds", len(expected)),
                                     ("test_rows", record["supported_evaluation_rows"])):
                    require(int(s[field]) == count and int(primary_table[scope][field]) == count,
                            "published primary evaluation coverage differs from the bound rows")
                all_scores, all_forests = {}, {}
                for model in MODELS:
                    for fid in expected:
                        require(self.panel_groups.get((cohort, mode, model, fid)) == set(self.folds[fid]["test_pair_ids"]),
                                "released primary comparison does not evaluate both models on all same rows")
                    scores, forests = self.explicit_weighted_means(model, expected)
                    all_scores[model], all_forests[model] = scores, forests
                    self.close(scores["lps"], s["model_scores"][model]["log_predictive_density"], "primary_model_lps", str(scope) + model)
                    self.close(scores["mae"], s["model_scores"][model]["absolute_fraction_error"], "primary_model_mae", str(scope) + model, True)
                    for forest, values in forests.items():
                        key = (*scope, model, forest)
                        require(key in forests_table, "released forest score missing")
                        used_forests.add(key)
                        ff = [f for f in expected if self.folds[f]["held_landscape"] == forest]
                        require(int(forests_table[key]["panels"]) == len(ff)
                                and int(forests_table[key]["pairs"]) == sum(len(self.folds[f]["test_pair_ids"]) for f in ff),
                                "published forest row/panel denominator differs")
                        self.close(values["lps"], forests_table[key]["log_predictive_density"], "forest_lps", str(key))
                        self.close(values["mae"], forests_table[key]["absolute_fraction_error"], "forest_mae", str(key), True)
                self.verify_increment(s["comparison"], primary_table[scope], all_scores, "primary", str(scope))
            else:
                require(scope not in primary_table and "model_scores" not in s and "comparison" not in s,
                        "incomplete primary scope contains released success-only mean")
                record["primary_status"] = "NOT_RELEASED_INCOMPLETE" if expected else "UNSUPPORTED"
            if ms["complete"]:
                require(s["complete"] and common, "matched comparison released without complete primary/common roster")
                common_forests = {self.folds[f]["held_landscape"] for f in common}
                require(set(ms["landscapes"]) == common_forests
                        and int(ms["canonical_panel_folds"]) == len(common)
                        and int(ms["test_rows"]) == record["matched_evaluation_rows"],
                        "published matched evaluation coverage differs from the identical rows")
                scores_by_version, forests_by_version = {}, {}
                for version in ("v10", "v11"):
                    scores_by_version[version], forests_by_version[version] = {}, {}
                    for model in MODELS:
                        for fid in common:
                            require(self.matched_groups.get((cohort, mode, model, fid)) == set(self.folds[fid]["test_pair_ids"]),
                                    "released matched models do not use all identical evaluation rows")
                        scores, forests = self.explicit_weighted_means(model, common, version)
                        scores_by_version[version][model], forests_by_version[version][model] = scores, forests
                for version, label, field in (("v10", "v10_restricted", "v10_restricted_increment"),
                                               ("v11", "v11_matched", "v11_matched_increment")):
                    key = (*scope, label)
                    require(key in matched_table, "matched comparison table missing")
                    used_matched.add(key)
                    require(int(matched_table[key]["landscapes"]) == len(common_forests)
                            and int(matched_table[key]["canonical_panel_folds"]) == len(common)
                            and int(matched_table[key]["test_rows"]) == record["matched_evaluation_rows"],
                            "matched table coverage differs")
                    self.verify_increment(ms[field], matched_table[key], scores_by_version[version], "matched", str(key))
                shifts = {}
                for metric, sign in (("lps", 1), ("mae", -1)):
                    shifts[metric] = sign * ((scores_by_version["v11"]["M2"][metric] - scores_by_version["v11"]["M1"][metric])
                                            - (scores_by_version["v10"]["M2"][metric] - scores_by_version["v10"]["M1"][metric]))
                shift_key = (*scope, "v11_minus_v10_increment")
                require(shift_key in matched_table, "matched shift table missing")
                used_matched.add(shift_key)
                require(int(matched_table[shift_key]["landscapes"]) == len(common_forests)
                        and int(matched_table[shift_key]["canonical_panel_folds"]) == len(common)
                        and int(matched_table[shift_key]["test_rows"]) == record["matched_evaluation_rows"],
                        "matched increment-shift coverage differs")
                for metric, field in (("lps", "logscore_gain"), ("mae", "absolute_error_reduction")):
                    self.close(shifts[metric], ms["change_in_M2_minus_M1_increment"][field]["mean"],
                               "matched_increment_shift_" + metric, str(scope), metric == "mae")
                    self.close(shifts[metric], matched_table[shift_key][field + "_mean"],
                               "matched_increment_shift_" + metric, str(shift_key), metric == "mae")
                for forest in forests_by_version["v10"]["M1"]:
                    key = (*scope, forest)
                    require(key in matched_forests, "matched forest missing")
                    used_mforests.add(key)
                    ff = [f for f in common if self.folds[f]["held_landscape"] == forest]
                    require(int(matched_forests[key]["panels"]) == len(ff)
                            and int(matched_forests[key]["pairs"]) == sum(len(self.folds[f]["test_pair_ids"]) for f in ff),
                            "matched forest row/panel denominator differs")
                    delta = {}
                    for version in ("v10", "v11"):
                        values = forests_by_version[version]
                        delta[version] = values["M2"][forest]["lps"] - values["M1"][forest]["lps"]
                        self.close(delta[version], matched_forests[key][version + "_M2_minus_M1_logscore_gain"],
                                   "matched_forest_lps_increment", version + str(key))
                        self.close(values["M1"][forest]["mae"] - values["M2"][forest]["mae"],
                                   matched_forests[key][version + "_M1_minus_M2_absolute_error"],
                                   "matched_forest_mae_reduction", version + str(key), True)
                    self.close(delta["v11"] - delta["v10"], matched_forests[key]["change_in_logscore_increment"],
                               "matched_forest_increment_shift", str(key))
            else:
                require(not any(k[:2] == scope for k in matched_table), "incomplete matched scope contains a released mean")
                require(not any(field in ms for field in ("v10_restricted_increment", "v11_matched_increment", "change_in_M2_minus_M1_increment")),
                        "incomplete matched summary contains success-only mean")
                record["matched_status"] = "NOT_RELEASED_INCOMPLETE" if common else "UNSUPPORTED_NO_COMMON_FOLDS"
            self.report["scope_results"].append(record)
        require(set(primary_table) == used_primary and set(forests_table) == used_forests,
                "unexpected/unreleased primary aggregate rows")
        require(set(matched_table) == used_matched and set(matched_forests) == used_mforests,
                "unexpected/unreleased matched aggregate rows")
        primary_complete = all(s["complete"] or not s["expected_supported_fold_ids"] for s in self.scopes.values())
        matched_complete = all(s["matched_v10_comparison"]["complete"]
                               or not s["matched_v10_comparison"]["planned_counterpart_fold_ids"] for s in self.scopes.values())
        require(self.summary["primary_complete"] is primary_complete and self.summary["matched_complete"] is matched_complete
                and self.summary["all_requested_complete"] is (primary_complete and matched_complete),
                "overall completion hides an unfinished requested comparison")
        self.report.update(primary_complete=primary_complete, matched_complete=matched_complete,
                           all_requested_complete=primary_complete and matched_complete)

    def verify_increment(self, detail, row, models, group, context):
        for metric, field, sign in (("lps", "logscore_gain", 1), ("mae", "absolute_error_reduction", -1)):
            computed = sign * (models["M2"][metric] - models["M1"][metric])
            self.close(computed, detail[field]["mean"], group + "_increment_" + metric, context, metric == "mae")
            self.close(computed, row[field + "_mean"], group + "_increment_" + metric, context, metric == "mae")

    def finish(self):
        used = sorted(self.used_hashes, key=lambda r: (r["storage"], r["fit_key"]))
        digest = hashlib.sha256(json.dumps(used, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
        self.report.update(used_new_posteriors=sum(r["storage"] == "NEW" for r in used),
            used_original_v10_posteriors=sum(r["storage"] == "V10" for r in used),
            used_fit_file_identity_and_hash_list_sha256=digest,
            used_file_digest_definition="SHA256 of compact sorted-key JSON list of {storage,fit_key,metadata_sha256,posterior_npz_sha256}, ordered by storage then fit_key; source digests remain in pinned owner receipts.",
            published_primary_prediction_rows=len(getattr(self, "primary_rows", {})),
            published_matched_prediction_rows=len(getattr(self, "matched_rows", {})),
            passed=not self.report["errors"] and self.report["mismatch_count"] == 0)
        self.report["status"] = ("PASS_INDEPENDENT_NUMERICAL_READBACK" if self.report["passed"] else "FAIL_NUMERICAL_OR_INTEGRITY_READBACK")
        if self.report["passed"] and not self.report.get("all_requested_complete", False):
            self.report["status"] = "PASS_READBACK_WITH_UNRELEASED_ANALYSIS_SCOPES"
        output = self.args.output or self.args.result_dir / "numerical_readback.json"
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(self.report, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
        print(json.dumps({k: self.report[k] for k in ("status", "passed", "used_new_posteriors", "used_original_v10_posteriors", "mismatch_count")}, allow_nan=False))
        return 0 if self.report["passed"] else 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=pathlib.Path, required=True)
    parser.add_argument("--design-dir", type=pathlib.Path, required=True)
    parser.add_argument("--result-dir", type=pathlib.Path, required=True)
    parser.add_argument("--v10-result-dir", type=pathlib.Path, required=True)
    parser.add_argument("--output", type=pathlib.Path)
    args = parser.parse_args()
    audit = Readback(args)
    try:
        audit.load()
        audit.row_readback()
        audit.aggregate_readback()
    except (ValueError, KeyError, TypeError, OSError) as exc:
        audit.report["errors"].append(str(exc))
    return audit.finish()


if __name__ == "__main__":
    raise SystemExit(main())
