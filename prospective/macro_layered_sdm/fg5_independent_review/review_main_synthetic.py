"""Compare FG5 Newton and independent BFGS on the same 40 synthetic cases.

Imports model definitions, but does not call prepare/score or open ecological
inputs.  The seed and generator reproduce the pre-commit Armijo stall in case13.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import expit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE))
from fg5_bounded_response import newton_fit
from independent_solver import fit_fractional_logit


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path,
                        default=HERE / "main_synthetic_numerical_review_after_guard.json")
    args = parser.parse_args()
    rows, failures = [], []
    rng = np.random.default_rng(17021)
    for j in range(40):
        n = [15, 20, 25, 30][j % 4]
        d = [3, 13, 16, 18][j % 4]
        X = rng.normal(size=(n, d))
        T = rng.normal(scale=5, size=(5, d))
        if j % 3 == 0 and d >= 3:
            X[:, -1] = 7
            T[:, -1] = 1e6
        if j % 5 == 0 and d >= 3:
            X[:, 1] = 2*X[:, 0]
            T[:, 1] = 2*T[:, 0]
        coef = rng.normal(scale=.7, size=d)
        eta = -.3 + X @ coef
        y = np.clip(expit(eta) + rng.normal(scale=.15, size=n), 0, 1)
        if j % 4 == 0:
            y[:2] = 0
            y[-2:] = 1
        if j % 7 == 0:
            y = np.linspace(0, .01, n)
        a = b = None
        try:
            a = newton_fit(X, y, T)
        except Exception as e:
            failures.append({"case": j, "solver": "Newton", "error": str(e)})
        try:
            b = fit_fractional_logit(X, y, T)
        except Exception as e:
            failures.append({"case": j, "solver": "BFGS", "error": str(e)})
        if a is not None and b is not None:
            row = {"case": j, "objective_difference": abs(a["objective"]-b["objective"]),
                   "prediction_difference": float(np.max(abs(a["probability"]-b["probability"]))),
                   "beta_difference": float(np.max(abs(a["beta"]-b["beta"]))),
                   "newton_score": a["gradient_inf_norm"], "reference_score": b["gradient_inf_norm"],
                   "iterations": a["iterations"], "backtracks": a["backtracks"],
                   "roundoff_acceptances": a.get("roundoff_acceptances", a.get("roundoff_steps", None))}
            rows.append(row)
            if not (row["objective_difference"] <= 1e-10
                    and row["prediction_difference"] <= 1e-6
                    and row["beta_difference"] <= 1e-6
                    and row["newton_score"] <= 1e-10
                    and row["reference_score"] <= 1e-8):
                failures.append({"case": j, "solver": "comparison", "error": "fixed numerical tolerance exceeded"})
    out = {"status": "PASS" if len(rows) == 40 and not failures else "FAIL",
           "ecological_data_read": False, "seed": 17021, "synthetic_cases": 40,
           "successful_comparisons": len(rows), "failures": failures, "comparisons": rows,
           "main_code_sha256": hashlib.sha256((HERE.parent / "fg5_bounded_response.py").read_bytes()).hexdigest(),
           "reference_code_sha256": hashlib.sha256((HERE / "independent_solver.py").read_bytes()).hexdigest(),
           "audit_script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    args.out.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"status": out["status"], "cases": 40, "successes": len(rows), "failures": failures,
                      "maxima": {k: max(r[k] for r in rows) for k in ["objective_difference", "prediction_difference",
                                   "beta_difference", "newton_score", "reference_score", "backtracks"]},
                      "output": str(args.out)}, indent=2))
    if out["status"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
