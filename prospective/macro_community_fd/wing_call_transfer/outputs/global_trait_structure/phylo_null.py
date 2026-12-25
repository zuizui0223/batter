from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import null_space, solve_triangular
from scipy.stats import rankdata

out = Path(__file__).resolve().parent
source = out.parents[1] / "work/v55b_global"
forest = pd.read_csv(source / "macro_fd_v55b_predictions.csv").query("design=='primary24' and cohort=='full'")
tree = np.load(source / "macro_fd_v55b_phylo.npz")
phylo = pd.DataFrame(tree["cov"], index=tree["names"], columns=tree["names"])
species = forest.drop_duplicates("species").set_index("species")
pairs = pd.read_csv(out / "pairs.csv").query("shared >= 1").copy()
cover = forest.set_index(["region", "species"]).delta_cover
pairs["cover"] = [abs(cover[r, a] - cover[r, b]) for r, a, b in pairs[["region", "a", "b"]].itertuples(index=False, name=None)]
a, b = (species.index.get_indexer(pairs[k]) for k in ["a","b"])
assert min(a.min(), b.min()) >= 0
weights = 1 / (pairs.groupby(["region", "genus"]).a.transform("size") * pairs.groupby("region").genus.transform("nunique"))
w = np.sqrt(weights.to_numpy() / weights.sum())
controls = np.column_stack([pd.get_dummies(pairs.region, dtype=float), rankdata(pairs.jaccard)])
q = np.linalg.qr(w[:, None] * controls)[0]


def ranks(values):
    u = rankdata(values, axis=0) * w[:, None]
    u -= q @ (q.T @ u)
    return u / np.linalg.norm(u, axis=0)


endpoints = ["cover", "height", "profile"]
habitat = ranks(pairs[endpoints])
traits = species[["log_AR","log_WL","log_PF","log_duration","log_band"]]
observed = ((traits - traits.mean()) / traits.std()).to_numpy()


def scores(values):
    distances = (values[a] - values[b])**2
    return ranks(np.column_stack([distances[:, :2].mean(axis=1), distances[:, 2:].mean(axis=1)])).T @ habitat


stat = scores(observed)
rows = []
draws = 9999
for lam in [1, 0.5]:
    c = phylo.loc[species.index, species.index].to_numpy()
    lower = np.linalg.cholesky(lam*c + (1-lam)*np.eye(len(c)))
    design = np.column_stack([np.ones(len(c)), species.log_BM])
    x = solve_triangular(lower, design, lower=True)
    y = solve_triangular(lower, observed, lower=True)
    basis = null_space(x.T)
    residual = basis.T @ y
    transform = lower @ basis
    fitted = design @ np.linalg.lstsq(x, y, rcond=None)[0]
    assert np.allclose(fitted + transform @ residual, observed)
    rng = np.random.default_rng(20261201)
    simulated = np.empty((draws, 2, 3))
    for k in range(draws):
        perm = residual[rng.permutation(len(residual))]
        signs = rng.choice([-1, 1], size=(len(perm), 1))
        simulated[k] = scores(fitted + transform @ (perm * signs))
    p = (1 + (simulated >= stat).sum(axis=0)) / (draws+1)
    flat = p.ravel()
    order = np.argsort(flat)
    adjusted = np.empty_like(flat)
    adjusted[order] = np.minimum(1, np.maximum.accumulate(flat[order]*np.arange(len(flat),0,-1)))
    for i, domain in enumerate(["wing","call"]):
        for j, endpoint in enumerate(endpoints):
            rows.append([lam, domain, endpoint, stat[i,j], np.median(simulated[:,i,j]), p[i,j], adjusted.reshape(p.shape)[i,j]])
result = pd.DataFrame(rows, columns=["lambda","trait","forest","observed_r","null_median","p_positive","p_holm"])
result.to_csv(out / "phylo_null_results.csv", index=False)
print(result.round(4).to_string(index=False))
