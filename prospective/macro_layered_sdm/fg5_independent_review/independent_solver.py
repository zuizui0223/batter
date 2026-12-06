"""Independent SciPy BFGS reference for FG5 fractional logistic fits.

This module does not read ecological data.  Running it as a script verifies the
optimizer on deterministic synthetic data only.  It is intentionally separate
from the production damped-Newton implementation.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import minimize
from scipy.special import expit


PENALTY = 0.05
TRAIN_SD_TOL = 1e-12
OPTIMIZER_GTOL = 2e-11
CERTIFICATION_GRAD_TOL = 1e-8
MAX_ITERATIONS = 1000


def _require(value, message):
    if not bool(value):
        raise ValueError(message)


def fractional_objective(beta, design, response, penalty=PENALTY):
    """Return objective and analytic score; beta[0] is unpenalized."""
    eta = design @ beta
    p = expit(eta)
    objective = float(np.mean(np.logaddexp(0.0, eta) - response * eta)
                      + 0.5 * penalty * np.dot(beta[1:], beta[1:]))
    gradient = design.T @ (p - response) / len(response)
    gradient[1:] += penalty * beta[1:]
    return objective, gradient


def fit_fractional_logit(train_x, train_y, test_x, penalty=PENALTY,
                         initial_beta=None):
    """Fit the frozen fractional Bernoulli loss using independent BFGS.

    Endpoints 0 and 1 are accepted as responses without transformation.  All-0
    or all-1 training responses are rejected: an unpenalized intercept then has
    no finite minimizer.  A constant response strictly inside (0, 1) is valid.

    The function returns the solver flag separately from numerical
    certification.  SciPy can report precision loss at a certified stationary
    point; certification requires finite outputs and max(abs(score)) <= 1e-8.
    A caller comparing independent implementations should additionally compare
    objective values and predictions, rather than trusting a status flag.
    """
    X = np.asarray(train_x, dtype=float)
    y = np.asarray(train_y, dtype=float)
    T = np.asarray(test_x, dtype=float)
    _require(X.ndim == T.ndim == 2 and X.shape[1] == T.shape[1],
             "train and test must be two-dimensional with identical columns")
    _require(y.ndim == 1 and len(X) == len(y) and len(y) > 0,
             "response length must match nonempty training data")
    _require(np.isfinite(X).all() and np.isfinite(y).all()
             and np.isfinite(T).all(), "all inputs must be finite")
    _require(np.min(y) >= 0 and np.max(y) <= 1, "responses must lie in [0, 1]")
    _require(np.isfinite(penalty) and penalty > 0, "positive finite penalty required")
    ybar = float(y.mean())
    _require(0 < ybar < 1,
             "unpenalized intercept has no finite optimum for all-0 or all-1 responses")

    # No test-data statistic enters feature admission or standardization.
    mu = X.mean(axis=0)
    sd = X.std(axis=0, ddof=0)
    keep = sd > TRAIN_SD_TOL
    A = np.column_stack([np.ones(len(X)), (X[:, keep] - mu[keep]) / sd[keep]])
    B = np.column_stack([np.ones(len(T)), (T[:, keep] - mu[keep]) / sd[keep]])
    b0 = np.zeros(A.shape[1])
    b0[0] = np.log(ybar) - np.log1p(-ybar)
    if initial_beta is not None:
        b0 = np.asarray(initial_beta, dtype=float)
        _require(b0.shape == (A.shape[1],) and np.isfinite(b0).all(),
                 "initial coefficient dimensions")

    result = minimize(fractional_objective, b0, args=(A, y, penalty),
                      method="BFGS", jac=True,
                      options={"gtol": OPTIMIZER_GTOL, "maxiter": MAX_ITERATIONS})
    objective, gradient = fractional_objective(result.x, A, y, penalty)
    eta = B @ result.x
    p = expit(eta)
    score_inf = float(np.max(np.abs(gradient)))
    finite = (np.isfinite(result.x).all() and np.isfinite(eta).all()
              and np.isfinite(p).all() and np.isfinite(objective)
              and np.isfinite(gradient).all())
    certified = bool(finite and score_inf <= CERTIFICATION_GRAD_TOL)
    _require(certified, f"BFGS solution uncertified: score infinity norm={score_inf:.3g}; {result.message}")
    _require(np.min(p) >= 0 and np.max(p) <= 1, "held predictions not bounded")
    train_p = expit(A @ result.x)
    W = train_p * (1 - train_p)
    H = A.T @ (W[:, None] * A) / len(y)
    H[1:, 1:] += penalty * np.eye(len(result.x) - 1)
    return {
        "probability": p, "eta": eta, "beta": result.x,
        "mu": mu, "sd": sd, "keep": keep,
        "objective": objective, "gradient_inf_norm": score_inf,
        "intercept_score": float(gradient[0]),
        "minimum_hessian_eigenvalue": float(np.linalg.eigvalsh(H).min()),
        "train_response_constant": bool(np.ptp(y) == 0),
        "iterations": int(result.nit), "optimizer_success": bool(result.success),
        "optimizer_status": int(result.status), "optimizer_message": str(result.message),
        "certified": certified,
    }


def synthetic_checks():
    """Meaningful numerical and leakage checks, never real ecological fits."""
    rng = np.random.default_rng(20261206)
    cases = {}

    X = rng.normal(size=(81, 5))
    y = np.clip(expit(-0.4 + X @ np.array([0.6, -0.7, 0.3, 0, 0.1]))
                + rng.normal(scale=.14, size=81), 0, 1)
    y[:3] = 0.0
    y[-3:] = 1.0
    T = rng.normal(scale=3, size=(17, 5))
    T[0] = np.array([1000, -1000, 300, 0, 50])
    T[1] = -T[0]
    cases["fractional_endpoints_and_extreme_held_extrapolation"] = (X, y, T)

    t = np.linspace(-2.7, 2.7, 80)
    X = np.column_stack([t, rng.normal(size=80), rng.normal(size=80)])
    y = (t > 0).astype(float)
    T = np.array([[-1000, 0, 0], [1000, 0, 0], [0, 0, 0]])
    cases["separated_binary_endpoints"] = (X, y, T)

    t = rng.normal(size=90)
    X = np.column_stack([t, 2*t, rng.normal(size=90), np.full(90, 7.)])
    y = expit(.3 + .8*t - .5*X[:, 2])
    T = np.column_stack([[-20., 0., 20.], [-40., 0., 40.], [3., 0., -3.],
                         [-1e8, 4e8, 9e8]])
    cases["rank_deficient_and_train_constant_held_variable"] = (X, y, T)

    X = rng.normal(size=(30, 3))
    y = np.full(30, .37)
    T = rng.normal(scale=30, size=(9, 3))
    cases["constant_interior_response"] = (X, y, T)

    report = {}
    for name, (X, y, T) in cases.items():
        fitted = fit_fractional_logit(X, y, T)
        A = np.column_stack([np.ones(len(X)),
                             (X[:, fitted["keep"]] - fitted["mu"][fitted["keep"]])
                             / fitted["sd"][fitted["keep"]]])
        beta_probe = rng.normal(scale=.3, size=A.shape[1])
        _, analytic = fractional_objective(beta_probe, A, y)
        finite_difference = np.zeros_like(analytic)
        step = 1e-6
        for j in range(len(beta_probe)):
            delta = np.zeros_like(beta_probe)
            delta[j] = step
            finite_difference[j] = (fractional_objective(beta_probe+delta, A, y)[0]
                                    - fractional_objective(beta_probe-delta, A, y)[0]) / (2*step)
        fd_error = float(np.max(np.abs(analytic-finite_difference)))
        _require(fd_error < 1e-8, "independent central-difference score check")
        # Convex objective: independently initialized BFGS runs should agree.
        other = fit_fractional_logit(X, y, T,
                                      initial_beta=rng.normal(scale=.8, size=A.shape[1]))
        objective_error = abs(fitted["objective"] - other["objective"])
        beta_error = float(np.max(np.abs(fitted["beta"] - other["beta"])))
        pred_error = float(np.max(np.abs(fitted["probability"] - other["probability"])))
        _require(objective_error <= 1e-10 and beta_error <= 1e-6 and pred_error <= 1e-6,
                 "convex multiple-start agreement")
        # The eta formulation remains finite even when expit rounds to 0 or 1.
        test_y = np.linspace(0., 1., len(T))
        ce = np.logaddexp(0.0, fitted["eta"]) - test_y*fitted["eta"]
        _require(np.isfinite(ce).all() and np.min(ce) >= -1e-12,
                 "stable held cross-entropy under extreme extrapolation")
        report[name] = {"train_rows": len(X), "held_rows": len(T),
                        "response_zero_count": int(np.sum(y == 0)),
                        "response_one_count": int(np.sum(y == 1)),
                        "kept_columns": int(fitted["keep"].sum()),
                        "dropped_columns": np.flatnonzero(~fitted["keep"]).tolist(),
                        "finite_difference_gradient_max_error": fd_error,
                        "multiple_start_objective_difference": objective_error,
                        "multiple_start_beta_max_difference": beta_error,
                        "multiple_start_prediction_max_difference": pred_error,
                        "prediction_min": float(fitted["probability"].min()),
                        "prediction_max": float(fitted["probability"].max()),
                        **{k: fitted[k] for k in ["objective", "gradient_inf_norm", "intercept_score",
                           "minimum_hessian_eigenvalue", "iterations", "optimizer_success",
                           "optimizer_status", "optimizer_message", "certified"]}}

    X, y, T = cases["rank_deficient_and_train_constant_held_variable"]
    a = fit_fractional_logit(X, y, T)
    b = fit_fractional_logit(X[:, :3], y, T[:, :3])
    _require(np.allclose(a["probability"], b["probability"], rtol=0, atol=1e-12),
             "held variation in train-constant column must not alter fit")
    _require(abs(a["beta"][1]-a["beta"][2]) < 1e-8,
             "standardized duplicate slopes must share the penalty symmetrically")
    constant = fit_fractional_logit(*cases["constant_interior_response"])
    _require(np.allclose(constant["probability"], .37, rtol=0, atol=1e-10),
             "interior constant response must recover intercept mean")
    rejected = []
    for value in [0., 1.]:
        try:
            fit_fractional_logit(np.zeros((10, 2)), np.full(10, value), np.zeros((2, 2)))
        except ValueError as e:
            _require("no finite optimum" in str(e), "expected finite-intercept gate")
            rejected.append(value)
        else:
            raise ValueError("all-endpoint response incorrectly accepted")
    return {"status": "PASS", "ecological_data_read": False,
            "penalty": PENALTY, "optimizer": "scipy.optimize.minimize BFGS, analytic gradient, no supplied Hessian",
            "optimizer_gtol": OPTIMIZER_GTOL, "certification_gradient_inf_tolerance": CERTIFICATION_GRAD_TOL,
            "maximum_iterations": MAX_ITERATIONS, "multiple_start_objective_tolerance": 1e-10,
            "multiple_start_beta_and_prediction_tolerance": 1e-6,
            "finite_difference_gradient_tolerance": 1e-8,
            "constant_column_held_variation_invariance": True,
            "duplicate_standardized_slope_symmetry": True,
            "all_endpoint_response_rejected": rejected, "cases": report,
            "runtime": {"numpy": np.__version__, "scipy": scipy.__version__}}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--synthetic", action="store_true", help="explicitly label the synthetic-only run")
    parser.add_argument("--out", type=Path,
                        default=Path(__file__).with_name("synthetic_solver_check.json"))
    args = parser.parse_args()
    result = synthetic_checks()
    result["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"status": result["status"], "ecological_data_read": False,
                      "cases": len(result["cases"]), "output": str(args.out),
                      "maximum_score_inf_norm": max(x["gradient_inf_norm"] for x in result["cases"].values()),
                      "maximum_fd_score_difference": max(x["finite_difference_gradient_max_error"] for x in result["cases"].values())},
                     indent=2))


if __name__ == "__main__":
    main()
