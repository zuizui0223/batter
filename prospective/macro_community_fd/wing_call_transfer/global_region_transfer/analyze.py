"""Global region/species holdout. Responses describe forest inside mapped ranges."""
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "work/v55b_global"
KEYS = ["design", "purge", "baseline", "model", "endpoint"]
Y = ["log1p_RH98", "bottom_half_PAVD"]
MASS = ["log_BM"]
ENV = ["log_global_range_area_km2", "in_range_fraction",
       *[f"delta_bio{i}" for i in (1, 4, 5, 6, 12, 15)],
       "delta_cover", "delta_log1p_PAI", "delta_abs_lat"]
WING = ["log_AR", "log_WL"]
CALLS = ["log_PF", "log_duration", "log_band"]
DIET = ["dphy_plant", "dphy_invertebrate"]


def verify(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected input file: {path.name}")


def fit_predict(train, test, cov, columns):
    features = train[columns]
    mu = features.mean()
    sd = features.std(ddof=0).replace(0., 1.)
    z = ((features - mu) / sd).to_numpy()
    zs = ((test[columns] - mu) / sd).to_numpy()
    regions = pd.get_dummies(train.region, dtype=float).to_numpy()
    # A linear kernel with unit variance for standardized fixed predictors gives
    # exactly the unit-ridge fit. The phylogenetic term shares effects across species.
    kernel = cov.loc[train.species, train.species].to_numpy() + z @ z.T
    v = kernel + np.eye(len(train))
    xy = np.linalg.solve(v, np.column_stack([regions, train[Y]]))
    nreg = regions.shape[1]
    intercept = np.linalg.solve(regions.T @ xy[:, :nreg], regions.T @ xy[:, nreg:])
    weights = xy[:, nreg:] - xy[:, :nreg] @ intercept
    return (cov.loc[test.species, train.species].to_numpy() + zs @ z.T) @ weights


def evaluate(data, cov):
    region_rows, genus_rows = [], []
    for design, frame in data.groupby("design"):
        for region, test in frame.groupby("region"):
            test = test.reset_index(drop=True)
            pairs = {g: np.array(list(combinations(group.index, 2))).T
                     for g, group in test.groupby("genus") if len(group) >= 2}
            for purge in ["species", "genus"]:
                train = frame[(frame.region != region) & ~frame[purge].isin(test[purge])]
                assert region not in set(train.region) and set(train[purge]).isdisjoint(test[purge])
                for baseline, controls in [("phylo_mass", MASS), ("adjusted", MASS + ENV)]:
                    for model, extra in [("B", []), ("W", WING), ("WA", WING + CALLS),
                                         ("WAD", WING + CALLS + DIET)]:
                        err = test[Y].to_numpy() - fit_predict(train, test, cov, controls + extra)
                        genus_mse = []
                        for genus, (i, j) in pairs.items():
                            mse = np.mean((err[i] - err[j])**2, axis=0)
                            genus_mse.append(mse)
                            for endpoint, value in zip(Y, mse):
                                genus_rows.append((design, purge, baseline, model, endpoint,
                                                   region, genus, len(i), value))
                        for endpoint, value in zip(Y, np.mean(genus_mse, axis=0)):
                            region_rows.append((design, purge, baseline, model, endpoint, region,
                                                train.species.nunique(), test.species.nunique(), len(pairs), value))
    by_genus = pd.DataFrame(genus_rows, columns=KEYS + ["region", "genus", "pairs", "mse"])
    by_region = pd.DataFrame(region_rows, columns=KEYS + ["region", "train_species", "test_species", "scored_genera", "mse"])
    return by_genus, by_region


def run():
    path = INPUT / "macro_fd_v55b_predictions.csv"
    tree = INPUT / "macro_fd_v55b_phylo.npz"
    verify(path, "f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf")
    verify(tree, "d969cb8a3230db2abe8cf9ba700bbd89f5da3000870c35472e5787848d05be69")
    data = pd.read_csv(path).query("cohort == 'full' and design in ['primary24', 'sensitivity_block']").copy()
    if len(sys.argv) == 2:
        diet_source = Path(sys.argv[1])
        verify(diet_source, "14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92")
        d = pd.read_csv(diet_source).query("order == 'Chiroptera'").copy()
        d["species"] = d.iucn2020_binomial.str.lower().str.replace(" ", "_")
        d[d.species.isin(data.species)][["species"] + DIET].sort_values("species").to_csv(HERE / "diet.csv", index=False)
    data = data.merge(pd.read_csv(HERE / "diet.csv"), on="species", how="left", validate="many_to_one")
    assert not data.duplicated(["design","region","species"]).any()
    assert np.isfinite(data[Y + MASS + ENV + WING + CALLS + DIET]).all().all()
    assert data.groupby("design").species.nunique().eq(122).all()
    with np.load(tree) as arch:
        cov = pd.DataFrame(arch["cov"], index=arch["names"], columns=arch["names"])
    genera, regions = evaluate(data, cov)
    genera.to_csv(HERE / "genus_scores.csv", index=False)
    regions.to_csv(HERE / "region_scores.csv", index=False)
    means = regions.groupby(KEYS).mse.mean().unstack("model")
    for new, old in [("W","B"),("WA","W"),("WAD","WA"),("WAD","B")]:
        means[f"{new}_vs_{old}_pct"] = 100 * (1 - means[new] / means[old])
    means.to_csv(HERE / "global_scores.csv")
    print(means.filter(like="pct").round(2).to_string())


if __name__ == "__main__":
    run()
