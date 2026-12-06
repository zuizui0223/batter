"""Independent numerical checks for the frozen trait-depth analysis.

The default run uses synthetic trees and synthetic captures only.  ``--inputs``
also checks source hashes and the empirical *height fit*, but never computes an
empirical depth statistic.  Thus it is safe to run before the first depth result.
The calculations below deliberately use independent linear algebra and explicit
small-tree formulae rather than the fitting/reconstruction implementation.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import null_space


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SEED = 6172306


def assert_close(actual, expected, label, atol=2e-9, rtol=2e-8):
    np.testing.assert_allclose(actual, expected, atol=atol, rtol=rtol,
                               err_msg=label)


def random_age_matrix(n, rng):
    """Generate an ultrametric tree without clustering or PIC calculations."""
    ages = np.zeros((n, n), dtype=float)
    active = [tuple([i]) for i in range(n)]
    current = 0.0
    while len(active) > 1:
        chosen = sorted(rng.choice(len(active), 2, replace=False), reverse=True)
        first, second = [active.pop(int(i)) for i in chosen]
        current += float(rng.uniform(0.2, 2.0))
        ages[np.ix_(first, second)] = current
        ages[np.ix_(second, first)] = current
        active.append(tuple(sorted(first + second)))
    return ages


def linkage_age_matrix(linkage, n):
    """Recover pairwise MRCA ages using only the returned linkage topology."""
    output = np.zeros((n, n), dtype=float)
    tips = {i: (i,) for i in range(n)}
    for j, row in enumerate(np.asarray(linkage)):
        left, right = tips[int(row[0])], tips[int(row[1])]
        output[np.ix_(left, right)] = float(row[2]) / 2.0
        output[np.ix_(right, left)] = float(row[2]) / 2.0
        tips[n + j] = tuple(sorted(left + right))
        assert int(row[3]) == len(tips[n + j]), "Wrong linkage descendant count"
    return output


def check_layout(tree_layout, ages):
    obj = tree_layout(ages)
    n = len(ages)
    c = np.asarray(obj["C"], dtype=float)
    node_ages = np.asarray(obj["ages"], dtype=float)
    root_age = float(obj["root_age"])
    assert c.shape == (n - 1, n)
    assert node_ages.shape == (n - 1,)
    assert_close(root_age, np.max(ages), "Root age")
    k = root_age - ages
    assert_close(obj["K"], k, "BM covariance from pairwise MRCA ages")
    assert_close(c @ np.ones(n), np.zeros(n - 1), "PIC removes a constant")
    assert_close(c @ k @ c.T, np.eye(n - 1), "PIC covariance whitening")
    assert_close(linkage_age_matrix(obj["linkage"], n), ages,
                 "Linkage reconstructs the input MRCA matrix")
    assert_close(np.asarray(obj["linkage"])[:, 2] / 2.0, node_ages,
                 "PIC age / linkage order")
    assert len(obj["descendants"]) == n - 1
    for row, descendants in zip(c, obj["descendants"]):
        mask = np.ones(n, dtype=bool)
        mask[list(descendants)] = False
        assert_close(row[mask], np.zeros(mask.sum()), "PIC support")
    return obj


def synthetic_tree_checks(tree_layout, depth):
    rng = np.random.default_rng(SEED)
    known = np.array([[0., 1., 5., 5.],
                      [1., 0., 5., 5.],
                      [5., 5., 0., 2.],
                      [5., 5., 2., 0.]])
    obj = check_layout(tree_layout, known)
    explicit = {
        (0, 1): np.array([1., -1., 0., 0.]) / np.sqrt(2.),
        (2, 3): np.array([0., 0., 1., -1.]) / 2.,
        # Effective child-to-root lengths are 4 + 1/2 and 3 + 2/2.
        (0, 1, 2, 3): np.array([.5, .5, -.5, -.5]) / np.sqrt(8.5),
    }
    for row, descendants in zip(obj["C"], obj["descendants"]):
        expected = explicit[tuple(sorted(descendants))]
        assert min(np.max(np.abs(row - expected)),
                   np.max(np.abs(row + expected))) < 2e-9, "Known-tree PIC"

    maximum_whitening_error = 0.0
    checked = 1
    for n in (3, 5, 12, 25):
        for _ in range(3):
            ages = random_age_matrix(n, rng)
            # Permuting tip labels checks that sort order does not carry signal.
            perm = rng.permutation(n)
            ages = ages[np.ix_(perm, perm)]
            trial = check_layout(tree_layout, ages)
            err = np.max(np.abs(trial["C"] @ trial["K"] @ trial["C"].T
                                - np.eye(n - 1)))
            maximum_whitening_error = max(maximum_whitening_error, float(err))
            checked += 1

    # BM simulations are generated at tips using independently defined K.
    c = np.asarray(obj["C"])
    k = 5.0 - known
    nrep = 30000
    tip_draws = rng.normal(size=(nrep, 4)) @ np.linalg.cholesky(k).T
    pic = tip_draws @ c.T
    assert_close(np.cov(pic, rowvar=False), np.eye(3),
                 "Simulated BM PIC covariance", atol=0.04, rtol=0.)
    age_weights = np.array(obj["ages"]) / obj["root_age"]
    energy = pic ** 2
    d = energy @ age_weights / energy.sum(axis=1)
    assert_close(depth(pic.T, obj["ages"], obj["root_age"]), d,
                 "Implemented depth statistic against explicit formula")
    # Squared independent standard normals / their sum follow Dirichlet(1/2).
    expected_mean = float(age_weights.mean())
    exact_variance = 2.0 * np.var(age_weights) / (len(age_weights) + 2.0)
    tolerance = 6.0 * np.sqrt(exact_variance / nrep)
    assert abs(float(d.mean()) - expected_mean) < tolerance, "BM expected D"
    assert np.all(d >= age_weights.min()) and np.all(d <= age_weights.max())
    transformed_pic = (tip_draws * 17.0 + 93.0) @ c.T
    transformed_energy = transformed_pic ** 2
    transformed_d = (transformed_energy @ age_weights /
                     transformed_energy.sum(axis=1))
    assert_close(transformed_d, d, "D invariance to units and intercept")

    # Full non-diagonal observation covariance must survive PIC transformation.
    error_factor = np.array([[.40, .00, .00, .00],
                             [.15, .30, .00, .00],
                             [-.05, .10, .20, .00],
                             [.10, -.05, .15, .25]])
    v = error_factor @ error_factor.T
    expected_m = c @ v @ c.T
    assert np.linalg.eigvalsh(expected_m).min() >= -1e-12
    zero_m = c @ np.zeros((4, 4)) @ c.T
    assert_close(zero_m, np.zeros((3, 3)), "Zero measurement covariance")
    noisy_tips = tip_draws + rng.normal(size=(nrep, 4)) @ error_factor.T
    noisy_pic = noisy_tips @ c.T
    assert_close(np.cov(noisy_pic, rowvar=False), np.eye(3) + expected_m,
                 "BM plus full correlated measurement error",
                 atol=0.045, rtol=0.)
    return {
        "trees_checked": checked,
        "maximum_whitening_error": maximum_whitening_error,
        "synthetic_BM_replicates": nrep,
        "synthetic_D_mean": float(d.mean()),
        "synthetic_D_expected_mean": expected_mean,
        "synthetic_D_mean_tolerance": float(tolerance),
        "measurement_covariance_checked": "zero and non-diagonal positive definite",
    }


def synthetic_captures():
    """Connected captures with known predictors; no empirical trait inputs."""
    rng = np.random.default_rng(SEED + 1)
    species = [f"synthetic_species_{i}" for i in range(5)]
    species_effect = np.array([-.8, -.3, .0, .4, .7])
    rows = []
    for panel_index in range(7):
        for i, name in enumerate(species):
            # Different efforts and residual heterogeneity exercise all inputs.
            effort = float(np.exp(rng.uniform(-.8, .8)))
            eta = (-.4 + panel_index / 8.0 + species_effect[i] +
                   np.log(effort) + rng.normal(scale=.35))
            size = int(rng.integers(30, 130))
            high = int(rng.binomial(size, 1. / (1. + np.exp(-eta))))
            rows.append({"species": name, "panel": f"p{panel_index}",
                         "forest": f"f{panel_index}", "condition": "pooled",
                         "low": size - high, "high": high,
                         "records": size, "effort_ratio": effort})
    return pd.DataFrame(rows), pd.DataFrame({"species": species})


def independent_height_solution(panel, roster, total_variance):
    """Constrained WLS in a redundant dummy design, solved using a null basis."""
    species = roster["species"].tolist()
    panels = sorted(panel["panel"].unique())
    design = np.column_stack(
        [(panel["panel"].to_numpy() == p).astype(float) for p in panels] +
        [(panel["species"].to_numpy() == s).astype(float) for s in species])
    constraint = np.zeros((1, len(panels) + len(species)))
    constraint[0, len(panels):] = 1.0
    basis = null_space(constraint)
    reduced = design @ basis
    y = (np.log((panel.high.to_numpy() + .5) /
                (panel.low.to_numpy() + .5)) -
         np.log(panel.effort_ratio.to_numpy()))
    a = reduced / np.sqrt(total_variance)[:, None]
    b = y / np.sqrt(total_variance)
    beta, _, rank, _ = np.linalg.lstsq(a, b, rcond=None)
    assert rank == reduced.shape[1], "Independent constrained design is rank deficient"
    _, singular, vt = np.linalg.svd(a, full_matrices=False)
    covariance = (vt.T / singular ** 2) @ vt
    coefficients = basis @ beta
    covariance = basis @ covariance @ basis.T
    return coefficients[len(panels):], covariance[len(panels):, len(panels):]


def check_height_fit(fit_height, panel, roster):
    means, covariance, diagnostics, details = fit_height(panel, roster)
    means = np.asarray(means, dtype=float)
    covariance = np.asarray(covariance, dtype=float)
    x = np.asarray(details["X"], dtype=float)
    y = np.asarray(details["y"], dtype=float)
    variance = np.asarray(details["variance"], dtype=float)
    coefficients = np.asarray(details["coefficients"], dtype=float)
    coefficient_covariance = np.asarray(details["coefficient_covariance"], dtype=float)
    tau2 = float(details["tau2"])
    expected_y = (np.log((panel.high.to_numpy() + .5) /
                        (panel.low.to_numpy() + .5)) -
                  np.log(panel.effort_ratio.to_numpy()))
    sampling_variance = (1. / (panel.high.to_numpy() + .5) +
                         1. / (panel.low.to_numpy() + .5))
    assert_close(y, expected_y, "Height response with effort offset")
    assert 0. <= tau2 < 100., "REML tau-squared outside the protocol support"
    assert_close(variance, sampling_variance + tau2, "Total working variance")
    aw = x / np.sqrt(variance)[:, None]
    bw = y / np.sqrt(variance)
    reference_beta, _, rank, _ = np.linalg.lstsq(aw, bw, rcond=None)
    assert rank == x.shape[1], "Height design is rank deficient"
    assert len(y) > rank, "Height REML has no residual degrees of freedom"
    _, singular, vt = np.linalg.svd(aw, full_matrices=False)
    reference_cov = (vt.T / singular ** 2) @ vt
    assert_close(coefficients, reference_beta, "Independent coefficient least squares")
    assert_close(coefficient_covariance, reference_cov,
                 "Independent coefficient covariance by SVD")
    independent_means, independent_cov = independent_height_solution(panel, roster, variance)
    assert_close(means, independent_means, "Species effects from independent constraints")
    assert_close(covariance, independent_cov, "Species covariance from independent constraints")
    assert_close(means.sum(), 0., "Sum-zero species effects")
    assert_close(covariance @ np.ones(len(roster)), np.zeros(len(roster)),
                 "Sum-zero covariance constraint")
    assert_close(covariance, covariance.T, "Symmetric species covariance")
    assert np.linalg.eigvalsh(covariance).min() > -2e-9

    # REML normal equations and objective are recomputed independently.
    def reml_objective(t):
        v = sampling_variance + t
        weighted_design = x / np.sqrt(v)[:, None]
        weighted_response = y / np.sqrt(v)
        b, _, _, singular_values = np.linalg.lstsq(weighted_design,
                                                   weighted_response, rcond=None)
        residual = weighted_response - weighted_design @ b
        return .5 * (np.log(v).sum() + 2. * np.log(singular_values).sum() +
                     residual @ residual)

    fitted_objective = float(reml_objective(tau2))
    objective_grid = np.r_[0., np.geomspace(1e-8, 100., 150)]
    best_grid = min(reml_objective(t) for t in objective_grid)
    assert fitted_objective <= best_grid + 2e-6, "REML fit worse than independent grid"
    residual = y - x @ coefficients
    normal_residual = x.T @ (residual / variance)
    assert_close(normal_residual, np.zeros(x.shape[1]), "Height normal equations",
                 atol=5e-7, rtol=0.)
    return {
        "rows": int(len(panel)), "species": int(len(roster)),
        "design_columns": int(x.shape[1]), "design_rank": int(rank),
        "tau2": tau2, "independent_REML_objective": fitted_objective,
        "maximum_species_mean_difference": float(np.max(np.abs(means - independent_means))),
        "maximum_species_covariance_difference": float(np.max(np.abs(covariance - independent_cov))),
        "empirical_depth_statistic_computed": False,
    }


def check_input_hashes():
    lock = json.loads((HERE / "inputs/source_lock.json").read_text())
    checked = []
    for name, entry in lock["sources"].items():
        path = ROOT / entry["path"]
        checksum = hashlib.sha256(path.read_bytes()).hexdigest()
        assert checksum == entry["sha256"], f"Locked source changed: {name}"
        checked.append(name)
    return checked


def check_bm_gradient(bm_objective):
    """Check analytic derivatives against central differences for three errors."""
    rng = np.random.default_rng(SEED + 2)
    m = 8
    z = rng.normal(size=(m, 3))
    theta = np.array([.2, -.15, .05, .12, -.08, -.2])
    zero = [np.zeros((m, m)) for _ in range(3)]
    diagonal = [np.diag(rng.uniform(.01, .4, size=m)) for _ in range(3)]
    correlated = []
    for _ in range(3):
        factor = rng.normal(size=(m, m)) / 8.0
        correlated.append(factor @ factor.T)
    errors = {}
    likelihood_errors = {}
    for name, mats in (("zero", zero), ("diagonal", diagonal),
                       ("correlated", correlated)):
        objective, gradient = bm_objective(theta.copy(), z.copy(), mats)
        gradient = np.asarray(gradient, dtype=float)
        assert np.isfinite(objective) and gradient.shape == theta.shape
        assert np.isfinite(gradient).all()
        # Independent dense construction, explicit trait/node indexing, and
        # slogdet/solve instead of the objective's Cholesky implementation.
        lower = np.array([[np.exp(theta[0]), 0., 0.],
                          [theta[1], np.exp(theta[2]), 0.],
                          [theta[3], theta[4], np.exp(theta[5])]])
        rate = lower @ lower.T
        full = np.zeros((3 * m, 3 * m))
        for a in range(3 * m):
            ta, na = divmod(a, m)
            for b in range(3 * m):
                tb, nb = divmod(b, m)
                full[a, b] = (rate[ta, tb] if na == nb else 0.)
                if ta == tb:
                    full[a, b] += mats[ta][na, nb]
        values = np.concatenate([z[:, k] for k in range(3)])
        sign, logdet = np.linalg.slogdet(full)
        assert sign > 0
        independent_objective = .5 * (logdet + values @ np.linalg.solve(full, values)
                                      + len(values) * np.log(2. * np.pi))
        assert_close(objective, independent_objective,
                     f"Joint BM independent likelihood: {name}", atol=1e-10, rtol=1e-11)
        likelihood_errors[name] = float(abs(objective - independent_objective))
        numerical = np.zeros_like(theta)
        for j in range(len(theta)):
            step = 1e-5 * max(1., abs(theta[j]))
            high = theta.copy(); high[j] += step
            low = theta.copy(); low[j] -= step
            numerical[j] = (bm_objective(high, z, mats)[0] -
                            bm_objective(low, z, mats)[0]) / (2. * step)
        assert_close(gradient, numerical, f"Joint BM gradient: {name}",
                     atol=2e-6, rtol=2e-5)
        errors[name] = float(np.max(np.abs(gradient - numerical)))
    return {"central_difference_maximum_absolute_errors": errors,
            "independent_likelihood_absolute_errors": likelihood_errors}


def check_bm_closed_form(fit_bm):
    """Known ML covariance when each node has the same measurement errors."""
    rng = np.random.default_rng(SEED + 3)
    m = 24
    q, _ = np.linalg.qr(rng.normal(size=(m, 3)))
    latent = np.array([[1.2, .3, -.1], [.3, .8, .2], [-.1, .2, 1.]])
    reports = {}
    for name, err in (("zero", np.zeros(3)),
                      ("known_homoscedastic", np.array([.1, .2, .4]))):
        observed = latent + np.diag(err)
        z = np.sqrt(m) * q @ np.linalg.cholesky(observed).T
        mats = [np.eye(m) * value for value in err]
        fitted, diagnostics = fit_bm(z, mats)
        # Direct known solution: total sample covariance minus error covariance.
        expected = z.T @ z / m - np.diag(err)
        assert_close(fitted, expected, f"Joint BM closed-form MLE: {name}",
                     atol=2e-6, rtol=2e-6)
        reports[name] = {
            "maximum_rate_error": float(np.max(np.abs(fitted - expected))),
            "max_projected_gradient": float(diagnostics["max_projected_gradient"]),
        }
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", "--height-inputs", action="store_true",
                        help="Also check source hashes and empirical height fitting; never computes empirical D.")
    parser.add_argument("--output", type=Path,
                        help="Optional JSON verification report path; otherwise print only.")
    args = parser.parse_args()
    from model import tree_layout, fit_height, bm_objective, fit_bm, depth

    panel, roster = synthetic_captures()
    report = {
        "status": "PASS",
        "seed": SEED,
        "synthetic_trees": synthetic_tree_checks(tree_layout, depth),
        "synthetic_height": check_height_fit(fit_height, panel, roster),
        "joint_BM_gradient": check_bm_gradient(bm_objective),
        "joint_BM_closed_form": check_bm_closed_form(fit_bm),
        "empirical_depth_statistic_computed": False,
    }
    if args.inputs:
        report["locked_sources_checked"] = check_input_hashes()
        report["empirical_height"] = check_height_fit(
            fit_height, pd.read_csv(HERE / "inputs/capture_panel.csv"),
            pd.read_csv(HERE / "inputs/species_roster.csv"))
    output = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(output)
    print(output, end="")


if __name__ == "__main__":
    main()
