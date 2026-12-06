"""Recalculate FG5 numerical diagnostics from saved coefficients; never refit."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd

MAIN_SHA = "22c3e3ea42838340969c3b140eb98f85b5ffb57f4b948088d5bab22f459d5faf"
REF_SHA = "02db0819bd0a3b948bef772e90b6366a38a8b5cf8ce1d56afe5243e1f50c0dc7"
FG4_ZIP_SHA = "e7a02e36ed0403221c2caf20cdbcc74b17a59801fe953f2f7212382e5078352a"
BASE = ["bio1", "bio4", "bio5", "bio6", "bio12", "bio15", "within_entropy",
        "between_js", "horizontal_entropy", "RH98", "npp", "x", "y"]
EXTRA = {"CF": [], "CF_BG": ["background_resource"],
         "CF_BG_OWN": ["background_resource", "own_resource"],
         "CF_BG_OPP": ["background_resource", "opposing_resource"],
         "CF_BG_SAME": ["background_resource", "same_resource"],
         "CF_BG_OWN_OPP": ["background_resource", "own_resource", "opposing_resource"],
         "CF_BG_OWN_HALF": ["background_resource", "own_resource", "rel_half"]}


def shasum(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def require(value, message):
    if not bool(value):
        raise ValueError(message)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, default=Path("fg5_work"))
    p.add_argument("--fg4-zip", type=Path, default=Path("fg4_work/inputs/fg4_verified.zip"))
    args = p.parse_args()
    root, out = args.root, args.root / "review"
    rdir = root / "fg5_results"
    require(shasum(root / "fg5_bounded_response.py") == MAIN_SHA, "audited production source unchanged")
    require(shasum(root / "fg5_independent_solver.py") == REF_SHA, "audited reference source unchanged")
    require(shasum(args.fg4_zip) == FG4_ZIP_SHA, "frozen FG4 archive")
    manifest = json.loads((rdir / "manifest.json").read_text())
    require(manifest["code_sha256"] == MAIN_SHA and manifest["reference_solver_sha256"] == REF_SHA,
            "run used the pre-fit audited solvers")
    for name, m in manifest["files"].items():
        require(shasum(rdir / name) == m["sha256"], "saved member hash " + name)
    with zipfile.ZipFile(args.fg4_zip) as z:
        require(z.testzip() is None, "frozen FG4 CRC")
        Y = pd.read_csv(io.BytesIO(z.read("species_area_mapped_fraction.csv")), index_col=0)
    design = pd.read_csv(rdir / "frozen_design_replay.csv", dtype={"held_level2": str, "area_level2": str})
    diag = pd.read_csv(rdir / "fit_diagnostics.csv", dtype={"level2": str})
    pred = pd.read_csv(rdir / "fractional_logit_predictions.csv", dtype={"level2": str})
    param = json.loads((rdir / "fitted_parameters.json").read_text())
    keys = ["frame", "guild", "bat", "level2", "model"]
    require(len(diag) == len(param) == 462 and not diag.duplicated(keys).any(), "complete diagnostics")
    require(len(pred) == 318 and not pred.duplicated(keys[:-1] + ["area"]).any(), "complete saved predictions")
    dindex = diag.set_index(keys)
    rows = []
    for z in param:
        key = tuple(z[k] for k in keys)
        d = dindex.loc[key]
        q = design[design.frame.eq(z["frame"]) & design.held_level2.eq(z["level2"])
                   & design.bat.eq(z["bat"])].sort_values("area")
        train = q.role.eq("train").to_numpy()
        test = ~train
        cols = BASE + EXTRA[z["model"]]
        X = q[cols].to_numpy(float)
        y = Y.loc[q.area, z["bat"]].to_numpy(float)
        mu, sd = np.array(z["mean"]), np.array(z["sd"])
        keep, beta = np.array(z["keep"], dtype=bool), np.array(z["beta"])
        actual_mu, actual_sd = X[train].mean(0), X[train].std(0)
        mu_error = float(np.max(abs(mu-actual_mu)/(1+abs(actual_mu))))
        sd_error = float(np.max(abs(sd-actual_sd)/(1+abs(actual_sd))))
        require(mu_error <= 1e-12 and sd_error <= 1e-12, "training-only scaling replay")
        require(np.array_equal(keep, actual_sd > 1e-12), "train-constant admission replay")
        A = np.c_[np.ones(len(X)), (X[:, keep]-mu[keep])/sd[keep]]
        require(len(beta) == A.shape[1], "coefficient dimensionality")
        eta = A @ beta
        # Independent stable algebraic form of the sigmoid; no fitting library.
        prob = np.exp(-np.logaddexp(0., -eta))
        penalty = np.r_[0., np.full(len(beta)-1, .05)]
        gradient = A[train].T @ (prob[train]-y[train]) / int(train.sum()) + penalty*beta
        norm = float(np.max(abs(gradient)))
        objective = float(np.mean(np.logaddexp(0., eta[train])-y[train]*eta[train])
                          + .5*np.dot(penalty*beta, beta))
        W = prob[train]*(1-prob[train])
        H = A[train].T @ (W[:, None]*A[train]) / int(train.sum()) + np.diag(penalty)
        eigenvalue = float(np.linalg.eigvalsh(H).min())
        pp = pred[pred.frame.eq(z["frame"]) & pred.level2.eq(z["level2"])
                  & pred.bat.eq(z["bat"])].set_index("area").loc[q.loc[test, "area"]]
        error_p = float(np.max(abs(prob[test]-pp[z["model"]].to_numpy())))
        error_eta = float(np.max(abs(eta[test]-pp["eta_"+z["model"]].to_numpy())))
        require(norm <= 1e-10, "saved Newton coefficients satisfy the original score gate")
        require(abs(objective-d.objective) <= 1e-12, "saved objective replay")
        require(abs(norm-d.newton_gradient_inf) <= 1e-12, "saved score replay")
        require(error_p <= 1e-12 and error_eta <= 1e-12, "saved held prediction/logit replay")
        require(np.isfinite(eta).all() and np.isfinite(prob).all() and prob.min() >= 0 and prob.max() <= 1,
                "finite bounded fitted and held predictions")
        require(eigenvalue > 0, "positive curvature at saved finite solution")
        rows.append({**{k: z[k] for k in keys}, "recomputed_objective": objective,
                     "recomputed_gradient_inf": norm, "objective_replay_error": abs(objective-d.objective),
                     "gradient_replay_error": abs(norm-d.newton_gradient_inf),
                     "held_probability_replay_error": error_p, "held_eta_replay_error": error_eta,
                     "train_mean_normalized_error": mu_error, "train_sd_normalized_error": sd_error,
                     "minimum_hessian_eigenvalue": eigenvalue})
    checks = pd.DataFrame(rows)
    require(len(checks) == 462 and not checks.duplicated(keys).any(), "all coefficients reviewed")
    require(diag.reference_optimizer_success.eq(False).all(), "explicit all-false BFGS success flags")
    require(diag.reference_optimizer_status.eq(2).all(), "explicit BFGS precision-loss status")
    require(diag.reference_optimizer_message.str.contains("precision loss", case=False).all(), "reference termination message")
    gate = ((diag.reference_gradient_inf <= 1e-8) & (diag.objective_difference <= 1e-10)
            & (diag.prediction_difference <= 1e-6) & (diag.beta_difference <= 1e-6))
    require(gate.all(), "all predeclared reference certification gates")
    require(np.isfinite(diag[["reference_gradient_inf", "objective_difference", "prediction_difference", "beta_difference"]]).all().all(),
            "finite reported reference certification diagnostics")
    checks.to_csv(out / "actual_numerical_reconstruction.csv", index=False)
    result = {"status": "PASS", "new_fits_performed": 0, "production_parameters_reviewed": len(checks),
              "source_hashes_match_pre_fit_audit": True, "production_sha256": MAIN_SHA, "reference_sha256": REF_SHA,
              "newton_gradient_threshold_unchanged": 1e-10,
              "recomputed_newton_max_gradient_inf": float(checks.recomputed_gradient_inf.max()),
              "reported_reference_max_gradient_inf": float(diag.reference_gradient_inf.max()),
              "reported_cross_solver_max_objective_difference": float(diag.objective_difference.max()),
              "reported_cross_solver_max_prediction_difference": float(diag.prediction_difference.max()),
              "reported_cross_solver_max_beta_difference": float(diag.beta_difference.max()),
              "BFGS_success_false_count": int(diag.reference_optimizer_success.eq(False).sum()),
              "BFGS_status2_precision_loss_count": int(diag.reference_optimizer_status.eq(2).sum()),
              "BFGS_predeclared_certification_pass_count": int(gate.sum()),
              "BFGS_reference_parameters_resaved": False,
              "reference_check_scope": "Audits saved certification diagnostics and unchanged pre-fit checked source. Reference coefficients are not persisted; their score cannot be separately recalculated from the saved primary parameters.",
              "newton_iteration_range": [int(diag.newton_iterations.min()), int(diag.newton_iterations.max())],
              "newton_backtrack_total": int(diag.newton_backtracks.sum()),
              "newton_roundoff_acceptance_total": int(diag.newton_roundoff_acceptances.sum()),
              "newton_fits_using_roundoff_guard": int(diag.newton_roundoff_acceptances.gt(0).sum()),
              "minimum_saved_solution_hessian_eigenvalue": float(checks.minimum_hessian_eigenvalue.min()),
              "reconstruction_max_errors": {c: float(checks[c].max()) for c in checks if c.endswith("error")},
              "input_manifest_sha256": shasum(rdir / "manifest.json"),
              "audit_script_sha256": shasum(__file__)}
    (out / "ACTUAL_NUMERICAL_REVIEW.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
