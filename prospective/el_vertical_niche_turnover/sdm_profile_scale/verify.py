"""Independent feature-space replay of the primary joint-profile and null predictions."""

import io
import sqlite3
from contextlib import closing

import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from scipy.special import expit

from inputs import DATABASE, HERE, PRIOR, inputs


def replay(records, tests, cov, traits, profile, full):
    f1, f2 = tests[["f1", "f2"]].iloc[0]
    train = records[~records.forest.isin([f1, f2])]
    keys = sorted({(f, s) for f in (f1, f2) for s in set(tests.a) | set(tests.b)})
    held = pd.DataFrame(keys, columns=["forest", "species"])
    frame = pd.concat([train[["forest", "species"]], held], ignore_index=True)
    n = len(train)
    active = train.species.unique()
    t = (traits.loc[frame.species].to_numpy() - traits.loc[active].mean().to_numpy()) / traits.loc[
        active
    ].std(ddof=0).replace(0, 1).to_numpy()
    names = sorted(frame.species.unique())
    tree = np.linalg.cholesky(cov.loc[names, names].to_numpy())[[names.index(s) for s in frame.species]]
    mass = t[:, 0:1]
    stack = np.column_stack((np.ones(len(frame)), tree, mass))
    pieces = [np.full((len(frame), 1), 3), np.sqrt(1.5) * tree, mass]
    if records.method.iloc[0] == "capture":
        canopy = records.drop_duplicates("forest").set_index("forest").canopy
        pieces.append(0.5 * stack * ((frame.forest.map(canopy).to_numpy() - 25) / 5)[:, None])
    if full:
        pieces.append(0.5 * t[:, 1:])
    ref = profile.loc[sorted(train.forest.unique())]
    scale = np.sqrt(np.square(ref - ref.mean()).sum(axis=1).mean())
    p = (profile.loc[frame.forest].to_numpy() - ref.mean().to_numpy()) / scale
    slopes = np.column_stack((stack, t[:, 1:])) if full else stack
    pieces.append(0.5 * np.einsum("ij,ik->ijk", slopes, p).reshape(len(frame), -1))
    X = np.column_stack(pieces)
    # Survey effects are nuisance features with zero scores in a new forest.
    group = pd.get_dummies(train.forest, dtype=float).values
    group_species = pd.get_dummies(train.forest + "|" + train.species, dtype=float).values
    R = group @ group.T + 0.5 * group_species @ group_species.T + np.diag(train.v)
    L = np.linalg.cholesky(R)
    Xw = solve_triangular(L, X[:n], lower=True)
    yw = solve_triangular(L, train.y, lower=True)
    U, s, V = np.linalg.svd(Xw, full_matrices=False)
    coef = V.T @ ((s / (1 + s**2)) * (U.T @ yw))
    pred = dict(zip(keys, 100 * expit(X[n:] @ coef)))
    p1 = [pred[f1, r.b] - pred[f1, r.a] for r in tests.itertuples()]
    p2 = [pred[f2, r.b] - pred[f2, r.a] for r in tests.itertuples()]
    return np.max(np.abs(np.array([p1, p2]) - tests[["p1", "p2"]].values.T))


def verify():
    _, obs, _, _, traits, _, _, profiles = inputs()
    with closing(sqlite3.connect(DATABASE.as_uri() + "?mode=ro", uri=True)) as db:
        raw = db.execute("select npz from phylo_draw_archive where tree_set='tree126'").fetchone()[0]
    with np.load(io.BytesIO(raw), allow_pickle=False) as f:
        names = f["names"]
        v = f["ages_ma"]
        cov = pd.DataFrame(
            1 - (v / v.max(axis=(1, 2))[:, None, None]).mean(axis=0), index=names, columns=names
        )
    d = pd.read_csv(HERE / "transition_predictions.csv")
    d = d[(d.setting == "primary") & d.model.isin(["local_full", "local_null", "coarse_full", "coarse_null"])]
    maximum = 0
    for (method, model, _, _), g in d.groupby(["method", "model", "f1", "f2"]):
        err = replay(
            obs[obs.method == method],
            g,
            cov,
            traits,
            profiles["p12" if model.startswith("local") else "p96"],
            model.endswith("full"),
        )
        maximum = max(maximum, err)
    assert maximum < 1e-7, maximum
    q = (
        pd.read_csv(HERE / "environment_decomposition.csv")
        .query("outcome=='signed'")
        .merge(
            d.query("model=='local_full' and mapped"),
            on=["method", "f1", "f2", "a", "b"],
            validate="one_to_one",
        )
    )
    assert len(q) == 100
    np.testing.assert_allclose(q.p2_y - q.p1_y, q.profile_contribution + q.canopy_contribution, atol=1e-7)
    old = pd.read_csv(PRIOR / "map_ranges.csv").query("setting=='primary'")
    new = pd.read_csv(HERE / "map_decomposition.csv")
    join = old.merge(new, on=["a", "b"], validate="one_to_one")
    assert len(join) == len(new) == len(old) == 11
    np.testing.assert_allclose(join.map_span_x, join.map_span_y, atol=1e-5)
    np.testing.assert_allclose(join.obs_span, join.observed_span, atol=1e-7)
    print(
        f"Independent spectral solution: {2 * len(d)} endpoints, maximum difference {maximum:.3g} pp; 11 ranges and 100 decompositions agree."
    )


if __name__ == "__main__":
    verify()
