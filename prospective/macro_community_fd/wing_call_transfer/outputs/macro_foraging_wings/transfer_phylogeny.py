"""Species-level phylogenetic sensitivity and out-of-region, out-of-genus prediction."""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cholesky, solve_triangular, cho_factor, cho_solve
from scipy.stats import t

out = Path(__file__).resolve().parent
source = out.parents[1] / "work" / "v55b_global"
tree = np.load(source / "macro_fd_v55b_phylo.npz")
cov = pd.DataFrame(tree["cov"], index=tree["names"], columns=tree["names"])
species = pd.read_csv(out / "species.csv")
sample = species[species.dphy_invertebrate.eq(100) & species.id.isin(cov.index)]
matrix = cov.loc[sample.id, sample.id].to_numpy()
design = np.column_stack([np.ones(len(sample)), sample.aerial, np.log(sample.mass_g_physical)])
rows = []
for trait in ["AR", "WL_N_m2"]:
    y = np.log(sample[trait])
    for lam in [0, 0.5, 1]:
        lower = cholesky(lam * matrix + (1 - lam) * np.eye(len(y)), lower=True)
        x = solve_triangular(lower, design, lower=True)
        z = solve_triangular(lower, y, lower=True)
        beta = np.linalg.lstsq(x, z, rcond=None)[0]
        df = len(y) - x.shape[1]
        variance = np.sum((z - x @ beta) ** 2) / df
        margin = t.ppf(.975, df) * np.sqrt(variance * np.linalg.inv(x.T @ x)[1, 1])
        rows.append([trait, lam, * (100 * np.expm1([beta[1], beta[1]-margin, beta[1]+margin]))])
wing = pd.DataFrame(rows, columns=["trait", "lambda", "percent", "lower", "upper"])
wing.to_csv(out / "phylo_wing.csv", index=False)
print(len(sample), sample.aerial.sum(), wing.round(2), sep="\n")

data = pd.read_csv(source / "macro_fd_v55b_predictions.csv").query("design=='primary24' and cohort=='full'").copy()
assert not data.duplicated(["species", "region"]).any()
base = [col for col in data if col.startswith("delta_")] + ["log_BM", "log_global_range_area_km2", "in_range_fraction"]
wings = ["log_AR", "log_WL"]
calls = ["log_PF", "log_duration", "log_band"]
targets = ["log1p_RH98", "bottom_half_PAVD"]
rows = []
for (region, genus), test in data.groupby(["region", "genus"]):
    if len(test) < 2:
        continue
    for holdout in ["genus", "region_and_genus"]:
        train = data[(data.region.ne(region) | (holdout == "genus")) & data.genus.ne(genus)]
        assert set(train.species).isdisjoint(test.species)
        y = train[targets].to_numpy()
        for model, features in [("B", base), ("W", base+wings), ("AW", base+wings+calls)]:
            mean = train[features].mean()
            sd = train[features].std().replace(0, 1)
            x = ((train[features]-mean)/sd).to_numpy()
            v = ((test[features]-mean)/sd).to_numpy()
            kernel = x @ x.T + cov.loc[train.species, train.species].to_numpy()
            cross = v @ x.T + cov.loc[test.species, train.species].to_numpy()
            for ridge in [0.1, 1, 10]:
                alpha = cho_solve(cho_factor(kernel + ridge*np.eye(len(x))), y-y.mean(axis=0))
                pred = cross @ alpha + y.mean(axis=0)
                residual = test[targets].to_numpy() - pred
                errors = [(residual[i]-residual[j])**2 for i,j in combinations(range(len(test)),2)]
                rows.append([holdout, region, genus, len(errors), model, ridge, *np.mean(errors, axis=0)])
scores = pd.DataFrame(rows, columns=["holdout","region","genus","pairs","model","ridge",*targets])
scores.to_csv(out / "double_holdout_errors.csv", index=False)
for mode, table in scores.groupby("holdout"):
    print(mode)
    regional = table.groupby(["ridge","model","region"])[targets].mean()
    overall = regional.groupby(["ridge","model"]).mean().unstack("model")
    for target in targets:
        s = overall[target]
        print(target, (100*(1-s.AW/s.B)).round(2), (100*(1-s.AW/s.W)).round(2))
        s = regional.loc[1][target].unstack("model")
        print((100*(1-s.AW/s.B)).round(2))
