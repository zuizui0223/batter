#!/usr/bin/env python3
"""Narrow independent readback of two predetermined CI strict-CV fits.

Uses SciPy's distribution API, not the model/scorer implementation. Never fits,
aggregates model performance, or writes to a result directory.
"""
from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy
from scipy.special import expit, logsumexp
from scipy.stats import betabinom

ROOT = Path(__file__).resolve().parents[2]
INPUTS = ROOT / "work/v09_output_checked"
CODE = ROOT / "work/v10"
ARTIFACT = ROOT / "work/v10_ci_artifacts/bat-vertical-v10-pending-M3-chunk1/payload"
SELECTED = ["cv_M3_92b18d1ec339bbc1", "cv_M3_799f21cce4aceea9"]
TRAITS = ["log_FL", "log_LD3_FL", "log_LD5_FL", "log_AR", "log_PF"]
SOURCE_SHA = "8433726bee1ed4d4df641480243e8a381751636626c76c0d0815bba5e4b58b71"
CONTRACT_SHA = "ff412d9916c6a6bedcef3d251e8ecebf97c375bbbcdb8764d548d6c5a3dd3567"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def require(ok, label):
    if not bool(ok):
        raise RuntimeError(label)


def csvrows(p):
    with p.open(newline="") as f:
        return list(csv.DictReader(f))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--released-result-dir", type=Path)
    a = ap.parse_args()
    require(sha(CODE / "run_models.py") == SOURCE_SHA, "frozen model code hash")
    require(sha(CODE / "CONTRACT.json") == CONTRACT_SHA, "frozen contract hash")
    pins = next(ast.literal_eval(n.value) for n in ast.parse((CODE / "run_models.py").read_text()).body
                if isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "PINS" for t in n.targets))
    input_hashes = {name: sha(INPUTS / name) for name in pins}
    require(input_hashes == pins, "frozen input hashes")
    rows = csvrows(INPUTS / "capture_gedi_core_n5.csv")
    by_id = {r["pair_id"]: r for r in rows}
    folds = {r["fold_id"]: r for r in json.loads((INPUTS / "fold_membership_and_train_scaling.json").read_text())}
    support = {r["fold_id"]: r for r in csvrows(INPUTS / "fold_support.csv")}
    receipts, predictions = [], []
    for key in SELECTED:
        meta_path = ARTIFACT / "fits" / (key + ".json")
        meta = json.loads(meta_path.read_text())
        npz_path = meta_path.with_suffix(".npz")
        require(meta["source_code_sha256"] == SOURCE_SHA and meta["contract_sha256"] == CONTRACT_SHA, key + " source pins")
        require(sha(npz_path) == meta["posterior_npz_sha256"], key + " posterior hash")
        require(len(meta["fold_ids"]) == 1, key + " one canonical test panel")
        fold_id = meta["fold_ids"][0]
        frozen, sup = folds[fold_id], support[fold_id]
        mode = sup["mode"]
        require(mode in ["leave_landscape_and_panel_species", "leave_landscape_and_panel_genera"], key + " strict mode")
        require(sup["support_eligible"] == "1" and frozen["support_eligible"], key + " supported frozen fold")
        require(set(meta["train_pair_ids"]) == set(frozen["train_pair_ids"]), key + " frozen training membership")
        require(set(meta["test_pair_ids"]) == set(frozen["test_pair_ids"]), key + " frozen test membership")
        panel_rows = [r for r in rows if r["panel_id"] == sup["test_panel"]]
        require({r["pair_id"] for r in panel_rows} == set(meta["test_pair_ids"]), key + " entire test panel")
        field = "genus" if mode.endswith("genera") else "taxon_key"
        held_taxa = {r[field] for r in panel_rows}
        purged = [r for r in rows if r["landscape_id"] != sup["held_landscape"] and r[field] not in held_taxa]
        panel_keys = {p: {r["taxon_key"] for r in purged if r["panel_id"] == p} for p in {r["panel_id"] for r in purged}}
        # The frozen v0.9 design reapplies >=2 keys per training panel after each purge.
        expected_train = {r["pair_id"] for r in purged if len(panel_keys[r["panel_id"]]) >= 2}
        require(expected_train == set(meta["train_pair_ids"]), key + " exact whole-panel exclusion")
        train = [by_id[p] for p in meta["train_pair_ids"]]
        keys = sorted({r["taxon_key"] for r in train})
        forests = sorted({r["landscape_id"] for r in train})
        require(not held_taxa.intersection(r[field] for r in train), key + " held taxa absent")
        require(sup["held_landscape"] not in forests, key + " held forest absent")
        # Deduplicate solely within training rows, independently of the fitter.
        x = np.array([[float(next(r for r in train if r["taxon_key"] == k)[t]) for t in TRAITS] for k in keys])
        f = np.array([float(next(r for r in train if r["landscape_id"] == k)["foliage_centroid_m"]) for k in forests])
        calc = {"trait_mean": x.mean(axis=0), "trait_sd": x.std(axis=0, ddof=0),
                "forest_mean": f.mean(), "forest_sd": f.std(ddof=0)}
        errors = {}
        for name, val in calc.items():
            errors[name] = float(np.max(np.abs(np.asarray(val) - np.asarray(meta["scaling"][name]))))
            require(np.allclose(val, meta["scaling"][name], rtol=1e-12, atol=1e-12), key + " training-only " + name)
            require(np.allclose(val, frozen["scaling"][name], rtol=1e-12, atol=1e-12), key + " frozen " + name)
        require(keys == meta["scaling"]["trait_scaling_keys"], key + " scaling taxon roster")
        require(forests == meta["scaling"]["forest_scaling_landscapes"], key + " scaling forest roster")
        with np.load(npz_path, allow_pickle=False) as z:
            test_ids = [str(v) for v in z["test_pair_ids"]]
            eta, rho, saved_p = np.asarray(z["eta"]), np.asarray(z["rho"]), np.asarray(z["p"])
        require(test_ids == meta["test_pair_ids"], key + " posterior test order")
        require(eta.shape[:2] == rho.shape and eta.shape == saved_p.shape and eta.shape[2] == len(test_ids), key + " sample shapes")
        require(all(v.dtype == np.dtype("float64") and np.isfinite(v).all() for v in [eta, rho, saved_p]), key + " finite float64 arrays")
        require(((rho > 0) & (rho < 1)).all(), key + " dispersion support")
        p_error = float(np.max(np.abs(expit(eta) - saved_p)))
        require(p_error < 1e-12, key + " saved probabilities versus logit")
        logk = (np.log1p(-rho) - np.log(rho))[..., None]
        aa = np.exp(logk - np.logaddexp(0., -eta))
        bb = np.exp(logk - np.logaddexp(0., eta))
        y = np.array([int(float(by_id[t]["upper_count"])) for t in test_ids])
        n = y + np.array([int(float(by_id[t]["lower_count"])) for t in test_ids])
        logpmf = betabinom.logpmf(y, n, aa, bb)
        require(np.isfinite(logpmf).all(), key + " finite SciPy log-PMF")
        score = logsumexp(logpmf, axis=(0, 1)) - np.log(rho.size)
        expected = expit(eta).mean(axis=(0, 1))
        for i, t in enumerate(test_ids):
            predictions.append(dict(model=meta["model"], fit_key=key, fold_id=fold_id, mode=mode, pair_id=t,
                                    upper_count=int(y[i]), total_count=int(n[i]), posterior_draws=int(rho.size),
                                    predicted_mean_fraction=float(expected[i]), log_predictive_density=float(score[i]),
                                    absolute_fraction_error=float(abs(expected[i] - y[i] / n[i]))))
        receipts.append(dict(fit_key=key, mode=mode, held_landscape=sup["held_landscape"],
                             train_pairs=len(train), train_keys=len(keys), train_genera=len({r["genus"] for r in train}),
                             train_landscapes=len(forests), test_rows=len(test_ids), exclusion_unit=field,
                             excluded_taxa=sorted(held_taxa), held_taxa_absent=True, held_landscape_absent=True,
                             post_exclusion_singleton_panel_rows_removed=sorted(r["pair_id"] for r in purged if r["pair_id"] not in expected_train),
                             full_panel_membership_verified=True, exact_frozen_membership=True,
                             scaler_max_abs_errors=errors, saved_p_max_abs_error=p_error,
                             ci_versions=meta["versions"], diagnostic_pass_reported=meta["diagnostics"]["passed"],
                             posterior_draws=int(rho.size), npz_path=str(npz_path), npz_sha256=sha(npz_path),
                             metadata_sha256=sha(meta_path)))
    comparison = {"status": "PENDING_FINAL_ROOT_ROW_PREDICTIONS"}
    if a.released_result_dir:
        result = a.released_result_dir
        summary = json.loads((result / "summary.json").read_text())
        for mode in {r["mode"] for r in predictions}:
            require(summary["retrospective_cv"][mode]["complete"] and summary["retrospective_cv"][mode]["aggregate_scores_released"], mode + " release gate")
        released = [r for r in csvrows(result / "row_predictions.csv") if r["kind"] == "cv" and r["fit_key"] in SELECTED]
        lookup = {(r["fit_key"], r["pair_id"]): r for r in released}
        require(len(lookup) == len(released) == len(predictions), "unique matching released rows")
        deltas = {name: [] for name in ["log_predictive_density", "predicted_mean_fraction", "absolute_fraction_error"]}
        for own in predictions:
            ref = lookup[(own["fit_key"], own["pair_id"])]
            for name in deltas:
                deltas[name].append(abs(own[name] - float(ref[name])))
            require(int(ref["upper_count"]) == own["upper_count"] and int(ref["total_count"]) == own["total_count"], "released counts")
        maxima = {k: max(v) for k, v in deltas.items()}
        require(maxima["log_predictive_density"] < 1e-9 and maxima["predicted_mean_fraction"] < 1e-12 and maxima["absolute_fraction_error"] < 1e-12, "independent released score equality")
        comparison = dict(status="PASSED", rows=len(predictions), max_abs_differences=maxima,
                          released_rows_sha256=sha(result / "row_predictions.csv"), released_summary_sha256=sha(result / "summary.json"))
    out = dict(status="PASSED" if comparison["status"] == "PASSED" else "CHECKED_AWAITING_RELEASED_SCORES",
               scope="Two CI fits / 12 held rows only; computational semantics check, no aggregate performance interpretation",
               selection="First filename per strict mode within already available M3 chunk1; chosen without predictive scores",
               source_code_sha256=SOURCE_SHA, contract_sha256=CONTRACT_SHA, input_hashes=input_hashes,
               verifier_sha256=sha(Path(__file__)), verifier_versions={"numpy": np.__version__, "scipy": scipy.__version__},
               method="SciPy stats.betabinom.logpmf; stable beta shapes from saved eta/rho; logmeanexp over all chain draws",
               limitation="CV archives retain eta but not all latent z effects; predictor provenance is checked from frozen code, membership and independent scaling, not a second reconstruction of latent eta",
               verifier_development_note="First checker run omitted the frozen >=2 training keys per panel filter after taxon exclusion. Diagnosed against prepare.py and corrected only this independent checker; frozen fit membership already matched exactly. No model, input or scorer change.",
               fits=receipts, final_score_comparison=comparison)
    (CODE / "strict_ci_numerical_readback.json").write_text(json.dumps(out, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    with (CODE / "strict_ci_independent_row_predictions.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(predictions[0])); w.writeheader(); w.writerows(predictions)
    print(json.dumps({"status": out["status"], "fits": len(receipts), "held_rows": len(predictions), "comparison": comparison}, ensure_ascii=False))


if __name__ == "__main__":
    main()
