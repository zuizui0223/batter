"""Descriptive phylogenetic REML variance partition of layer-record log odds.

Input snapshot: 56fada319f56eb500e05440c9351564d7fceee5e.
Field panels are not necessarily independent published studies. Capture and
acoustic activity are fitted separately. This is not a detection-corrected
occupancy model or a confirmatory systematic-review meta-analysis.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import minimize
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
COMPONENTS = ["phylogeny", "species_independent", "forest", "forest_species"]
STARTS = [np.array([1., .5, .5, .6]), np.array([.4, 1., 1., .4])]
SNAPSHOT = "56fada319f56eb500e05440c9351564d7fceee5e"

def load():
    data = pd.read_csv(HERE / "field_inventory.csv")
    with np.load(HERE / "node_ages.npz", allow_pickle=False) as raw:
        ages = raw["ages_ma"].astype(float)
        names = raw["names"].tolist()
    K = (1. - ages / ages.max(axis=(1, 2), keepdims=True)).mean(axis=0)
    assert ages.shape == (20, len(names), len(names))
    assert np.allclose(K, K.T) and np.allclose(np.diag(K), 1.)
    assert np.linalg.eigvalsh(K).min() > -1e-8
    data["tip"] = data.species.map({name: i for i, name in enumerate(names)})
    assert not data.duplicated(["method", "forest", "condition", "species"]).any()
    return data, K, names

def panel(data, method, minimum, cap):
    a = data.loc[
        data.method.eq(method) & data.records.ge(minimum)
        & data.tip.notna() & data.forest.ne("PedrasGrandes")
    ].dropna(subset=["low", "high", "effort_ratio"]).copy()
    assert (a.effort_ratio > 0).all()
    assert np.allclose(a.records, a.low + a.high)
    a = a.loc[a.groupby(["forest", "condition"]).forest.transform("size").ge(2)].copy()
    a["tip"] = a.tip.astype(int)
    effective_n = a.records if cap is None else a.records.clip(upper=cap)
    h = effective_n * a.high / a.records + .5
    l = effective_n * a.low / a.records + .5
    a["y"] = np.log(h / l / a.effort_ratio)
    a["v"] = 1. / h + 1. / l
    return a

def fit(a, K):
    n = len(a)
    y, v = a.y.to_numpy(), a.v.to_numpy()
    tips = a.tip.to_numpy()
    fo = a.forest.to_numpy()
    same_tip = (tips[:, None] == tips[None, :]).astype(float)
    same_fo = (fo[:, None] == fo[None, :]).astype(float)
    kernels = np.array([K[np.ix_(tips, tips)], same_tip, same_fo, same_tip * same_fo])
    ones = np.ones(n)
    diag = np.diag(v)

    def objective(z, detail=False):
        theta = z ** 2
        C = diag + np.einsum("i,ijk->jk", theta, kernels)
        try:
            L = cholesky(C, lower=True, check_finite=False)
        except np.linalg.LinAlgError:
            return np.inf
        ly = solve_triangular(L, y, lower=True, check_finite=False)
        lx = solve_triangular(L, ones, lower=True, check_finite=False)
        xx = lx @ lx
        beta = (lx @ ly) / xx
        score = (2 * np.log(np.diag(L)).sum() + np.log(xx)
                 + np.sum((ly - beta * lx) ** 2)) / 2
        return (score, beta, 1 / np.sqrt(xx)) if detail else score

    fits = []
    for start in STARTS:
        simplex = np.vstack([start, start + .45 * np.eye(len(start))])
        res = minimize(objective, start, method="Nelder-Mead",
                       options={"initial_simplex": simplex, "maxiter": 1000,
                                "xatol": 1e-4, "fatol": 1e-8})
        assert res.success, str(res.message)
        fits.append(res)
    best = min(fits, key=lambda x: x.fun)
    assert abs(fits[0].fun - fits[1].fun) < 1e-5
    theta = best.x ** 2
    total = theta.sum()
    w = 1. / v
    typical_v = (n - 1) / (w.sum() - (w @ w) / w.sum())
    score, beta, se = objective(best.x, detail=True)
    return {
        "n": n, "species": int(a.species.nunique()), "forests": int(a.forest.nunique()),
        "theta": dict(zip(COMPONENTS, map(float, theta))),
        "typical_v": float(typical_v),
        "I2_approx": dict(zip(COMPONENTS, map(float, theta / (total + typical_v)))),
        "latent_fraction": dict(zip(COMPONENTS, map(float, theta / total))),
        "objective": float(score), "intercept": float(beta), "intercept_se": float(se),
        "objective_initialization_difference": float(abs(fits[0].fun - fits[1].fun)),
    }

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--check-recorded", action="store_true")
    args = parser.parse_args()
    data, K, names = load()
    output = {"snapshot": SNAPSHOT, "rows": len(data), "raw_species": int(data.species.nunique()),
              "raw_forests": int(data.forest.nunique()), "tree_count": 20, "tree_tips": len(names),
              "fits": []}
    with threadpool_limits(limits=1):
        for method in ("capture", "acoustic"):
            for minimum, cap in ((5, 30), (10, 30), (5, None)):
                output["fits"].append({"method": method, "minimum": minimum, "cap": cap,
                                       **fit(panel(data, method, minimum, cap), K)})
    if args.check_recorded:
        recorded = json.loads((HERE / "META_VARIANCE_20261207.json").read_text())
        for a, b in zip(output["fits"], recorded["fits"], strict=True):
            assert (a["method"], a["minimum"], a["cap"], a["n"]) == (
                b["method"], b["minimum"], b["cap"], b["n"])
            assert np.allclose(list(a["theta"].values()), list(b["theta"].values()), atol=3e-4)
            assert abs(a["objective"] - b["objective"]) < 1e-5
    payload = json.dumps(output, indent=2) + "\n"
    if args.output:
        args.output.write_text(payload)
    else:
        print(payload, end="")

if __name__ == "__main__":
    main()
