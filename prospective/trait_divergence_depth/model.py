"""Numerical core for the frozen matched-species trait-depth analysis."""
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, cophenet
from scipy.spatial.distance import squareform
from scipy.linalg import helmert, cho_factor, cho_solve, block_diag
from scipy.optimize import minimize, minimize_scalar

TRAITS = ("height", "wing", "voice")


def tree_layout(age_matrix):
    age = np.asarray(age_matrix, float)
    n = len(age)
    assert age.shape == (n, n) and n >= 2
    np.testing.assert_allclose(age, age.T, atol=1e-9)
    np.testing.assert_allclose(np.diag(age), 0, atol=1e-10)
    assert np.isfinite(age).all() and age.min() >= 0
    z = linkage(squareform(2 * age, checks=True), method="single")
    np.testing.assert_allclose(squareform(cophenet(z)), 2 * age, atol=1e-7, rtol=1e-10)
    height = [0.] * n
    carried = [0.] * n
    weights = list(np.eye(n))
    descendants = [tuple([i]) for i in range(n)]
    contrasts, node_ages, node_desc = [], [], []
    for a0, b0, distance, _ in z:
        a, b = int(a0), int(b0)
        h = float(distance / 2)
        assert h >= height[a] - 1e-8 and h >= height[b] - 1e-8
        va = max(0., h - height[a]) + carried[a]
        vb = max(0., h - height[b]) + carried[b]
        assert va + vb > 1e-12, "Zero-length contrast is unidentified"
        contrasts.append((weights[a] - weights[b]) / np.sqrt(va + vb))
        weights.append((vb * weights[a] + va * weights[b]) / (va + vb))
        carried.append(va * vb / (va + vb))
        height.append(h)
        desc = tuple(sorted(descendants[a] + descendants[b]))
        descendants.append(desc); node_desc.append(desc); node_ages.append(h)
    C = np.asarray(contrasts)
    K = float(max(node_ages)) - age
    np.testing.assert_allclose(C @ np.ones(n), 0, atol=1e-9)
    np.testing.assert_allclose(C @ K @ C.T, np.eye(n - 1), atol=1e-7)
    return dict(C=C, ages=np.array(node_ages), root_age=max(node_ages),
                descendants=node_desc, linkage=z, K=K)


def fit_height(panel, roster):
    """Unpenalized species allocation, with panel intercepts and REML row variance."""
    names = roster.species.tolist()
    d = panel[panel.species.isin(names)].copy()
    if "panel" not in d:
        d["panel"] = d.forest + "@" + d.condition
    names_p = sorted(d.panel.unique())
    sp = d.species.map({s: i for i, s in enumerate(names)}).to_numpy(int)
    pa = d.panel.map({s: i for i, s in enumerate(names_p)}).to_numpy(int)
    H = helmert(len(names), full=False).T
    X = np.column_stack([np.eye(len(names_p))[pa], H[sp]])
    rank = np.linalg.matrix_rank(X)
    if rank != X.shape[1]:
        raise ValueError(f"Unidentified panel/species effects: rank {rank}/{X.shape[1]}")
    if len(d) <= X.shape[1]:
        raise ValueError("No residual degrees of freedom for height uncertainty")
    y = np.log((d.high.to_numpy() + .5) / (d.low.to_numpy() + .5)) - np.log(d.effort_ratio.to_numpy())
    sampling = 1 / (d.high.to_numpy() + .5) + 1 / (d.low.to_numpy() + .5)
    def calc(tau2, details=False):
        variance = sampling + tau2
        w = 1 / variance
        normal = (X.T * w) @ X
        factor = cho_factor(normal, lower=True)
        coefficient = cho_solve(factor, X.T @ (y * w))
        residual = y - X @ coefficient
        nll = .5 * (np.log(variance).sum() + 2 * np.log(np.diag(factor[0])).sum()
                    + (w * residual**2).sum())
        if details:
            return coefficient, cho_solve(factor, np.eye(len(coefficient))), variance, residual, normal
        return nll
    opt = minimize_scalar(calc, bounds=(0., 100.), method="bounded",
                          options={"xatol": 1e-10, "maxiter": 500})
    assert opt.success
    tau2 = min([0., float(opt.x), 100.], key=calc)
    if tau2 > 99.999:
        raise ValueError("Height heterogeneity reached frozen upper bound")
    coefficient, cov, variance, residual, normal = calc(tau2, True)
    offset = len(names_p)
    means = H @ coefficient[offset:]
    full_covariance = H @ cov[offset:, offset:] @ H.T
    full_covariance = (full_covariance + full_covariance.T) / 2
    diagnostics = dict(rows=len(d), species=len(names), panels=len(names_p),
        forests=d.forest.nunique(), captures=float(d.records.sum()), rank=int(rank),
        columns=X.shape[1], residual_df=len(d) - X.shape[1], tau2=tau2,
        restricted_nll=float(calc(tau2)), normal_condition=float(np.linalg.cond(normal)),
        max_normal_equation_residual=float(np.max(np.abs(X.T @ (residual / variance)))),
        species_cov_min_eigenvalue=float(np.linalg.eigvalsh(full_covariance).min()),
        inference="Gaussian working approximation; covariance conditional on REML tau2")
    details = dict(X=X, y=y, variance=variance, coefficients=coefficient,
        coefficient_covariance=cov, tau2=tau2, H=H, species_index=sp,
        panel_names=names_p, panel_rows=d.source_row.to_numpy() if "source_row" in d else d.index.to_numpy())
    return means, full_covariance, diagnostics, details


def psd_factor(matrix):
    matrix = (matrix + matrix.T) / 2
    eig, vectors = np.linalg.eigh(matrix)
    scale = max(1., float(np.max(np.abs(eig))))
    if eig.min() < -1e-8 * scale:
        raise ValueError(f"Covariance is not PSD: min eigenvalue {eig.min()}")
    return vectors * np.sqrt(np.maximum(eig, 0))


def unpack(theta):
    L = np.array([[np.exp(theta[0]), 0, 0],
                  [theta[1], np.exp(theta[2]), 0],
                  [theta[3], theta[4], np.exp(theta[5])]])
    return L


def pack(L):
    return np.array([np.log(L[0, 0]), L[1, 0], np.log(L[1, 1]),
                     L[2, 0], L[2, 1], np.log(L[2, 2])])


def bm_objective(theta, z, mats):
    """Joint Gaussian PIC likelihood with full per-trait error covariance."""
    m = len(z)
    L = unpack(theta)
    covariance = np.kron(L @ L.T, np.eye(m)) + block_diag(*mats)
    try:
        factor = cho_factor(covariance, lower=True)
    except np.linalg.LinAlgError:
        return 1e100, np.zeros(6)
    value = z.T.ravel()
    alpha = cho_solve(factor, value)
    nll = .5 * (2 * np.log(np.diag(factor[0])).sum() + value @ alpha + len(value) * np.log(2 * np.pi))
    W = cho_solve(factor, np.eye(3 * m)) - np.outer(alpha, alpha)
    G = np.array([[.5 * np.trace(W[i*m:(i+1)*m, j*m:(j+1)*m])
                   for j in range(3)] for i in range(3)])
    gradL = 2 * G @ L
    grad = np.array([gradL[0, 0] * L[0, 0], gradL[1, 0],
                     gradL[1, 1] * L[1, 1], gradL[2, 0], gradL[2, 1],
                     gradL[2, 2] * L[2, 2]])
    return float(nll), grad


def fit_bm(z, mats):
    """Fit a PSD evolutionary rate matrix jointly, including observation error."""
    scales = np.sqrt(np.mean(z**2, axis=0))
    if np.any(scales <= 1e-12):
        raise ValueError("A trait has no resolvable contrast variation")
    zs = z / scales
    ms = [m / scales[k]**2 for k, m in enumerate(mats)]
    moment = zs.T @ zs / len(z) - np.diag([np.trace(m)/len(m) for m in ms])
    eig, vec = np.linalg.eigh(moment)
    start = (vec * np.maximum(eig, 1e-3)) @ vec.T
    starts = [np.linalg.cholesky(start), np.diag(np.sqrt(np.maximum(np.diag(moment), .05)))]
    bounds = [(-12., 3.), (-10., 10.), (-12., 3.), (-10., 10.), (-10., 10.), (-12., 3.)]
    fits = []
    for initial in starts:
        opt = minimize(bm_objective, pack(initial), args=(zs, ms), jac=True,
                       method="L-BFGS-B", bounds=bounds,
                       options={"ftol": 1e-12, "gtol": 1e-7, "maxiter": 1500, "maxls": 40})
        if not np.isfinite(opt.fun):
            raise ValueError("Nonfinite joint BM likelihood")
        fits.append(opt)
    best = min(fits, key=lambda x: x.fun)
    # A stricter retry uses the same model, data, and start at the fitted parameters.
    gradient = best.jac.copy()
    for i, (low, high) in enumerate(bounds):
        if best.x[i] < low + 1e-7 and gradient[i] > 0: gradient[i] = 0
        if best.x[i] > high - 1e-7 and gradient[i] < 0: gradient[i] = 0
    if np.max(np.abs(gradient)) > 2e-4:
        opt = minimize(bm_objective, best.x, args=(zs, ms), jac=True,
                       method="L-BFGS-B", bounds=bounds,
                       options={"ftol": 1e-15, "gtol": 1e-8, "maxiter": 3000, "maxls": 60})
        fits.append(opt)
        if opt.fun <= best.fun + 1e-8: best = opt
        gradient = best.jac.copy()
        for i, (low, high) in enumerate(bounds):
            if best.x[i] < low + 1e-7 and gradient[i] > 0: gradient[i] = 0
            if best.x[i] > high - 1e-7 and gradient[i] < 0: gradient[i] = 0
    L = unpack(best.x)
    rate = (L @ L.T) * np.outer(scales, scales)
    eigenvalues = np.linalg.eigvalsh(L @ L.T)
    diagnostics = dict(nll_standardized=float(best.fun),
        success=bool(best.success), max_projected_gradient=float(np.max(np.abs(gradient))),
        eigen_min_standardized=float(eigenvalues.min()),
        near_singular_rate=bool(eigenvalues.min() < 1e-6),
        scaled_rates=np.diag(L @ L.T).tolist(), rates=np.diag(rate).tolist(),
        starts=[dict(nll=float(r.fun), success=bool(r.success), iterations=int(r.nit)) for r in fits],
        rate_correlation=(rate / np.sqrt(np.outer(np.diag(rate), np.diag(rate)))).tolist())
    if diagnostics["max_projected_gradient"] > 2e-4:
        raise ValueError(f"Joint BM rate fit failed stationarity gate: {diagnostics}")
    return rate, diagnostics


def depth(z, ages, root_age):
    energy = z**2
    return np.sum(energy * (ages / root_age).reshape((-1,) + (1,) * (energy.ndim - 1)), axis=0) / np.sum(energy, axis=0)


def holm(values):
    p = np.asarray(values, float)
    order = np.argsort(p)
    adjusted = np.minimum(1., np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)))
    result = np.empty_like(adjusted); result[order] = adjusted
    return result
