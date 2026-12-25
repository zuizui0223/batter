"""Independent primary prediction check using Brownian Gram matrices and the dual ridge solution."""

import io
import sqlite3
from contextlib import closing

import numpy as np
import pandas as pd

from data import DATABASE, HERE, KEY, PREVIOUS, contrasts, read, recurring


def dual(train, target, cov, traits, task, model, absolute):
    full = pd.concat([train, target], ignore_index=True)
    active = sorted(set(train.a) | set(train.b))
    names = cov.index
    a, b = (names.get_indexer(full[k]) for k in ["a", "b"])
    k = cov.to_numpy()
    cross = lambda i, j: k[np.ix_(i, j)]
    if absolute:
        G = (cross(a, a) + cross(b, b) + cross(a, b) + cross(b, a)) / 4 + 1
        dist = np.sqrt(np.maximum(0, 2 - 2 * k[a, b]))
        G += np.outer(dist, dist)
    else:
        G = cross(a, a) + cross(b, b) - cross(a, b) - cross(b, a)
    d = (traits.loc[full.b].values - traits.loc[full.a].values) / traits.loc[active].values.std(axis=0)
    if absolute:
        d = abs(d)
    cols = {
        "history": [],
        "main_BM": [0],
        "BM_mass": [0],
        "main_traits": [0, 1, 2],
        "wing_voice": [0, 1, 2],
        "wing": [0, 1],
        "voice": [0, 2],
    }[model]
    if cols:
        G += d[:, cols] @ d[:, cols].T
    n = len(train)
    w = 1 / train.groupby("forest").a.transform("size").to_numpy()
    y = train.delta.to_numpy().copy()
    if absolute:
        y = abs(y)
    sd = train.drop_duplicates("forest").structure.std(ddof=0)
    if task == "known_pair":
        idx = (train.a.eq(target.a.iloc[0]) & train.b.eq(target.b.iloc[0])).to_numpy()
        offset = y[idx].mean()
        if model == "history":
            return offset
        z = full.structure.to_numpy().copy()
        for pos in train.groupby(["a", "b"]).indices.values():
            y[pos] -= np.average(y[pos], weights=w[pos])
            z[pos] -= np.average(z[pos], weights=w[pos])
        z[n] -= train.structure.to_numpy()[idx].mean()
        G *= np.outer(z, z) / sd**2
    else:
        offset = 0
        if not model.startswith("main"):
            z = (full.structure.to_numpy() - train.drop_duplicates("forest").structure.mean()) / sd
            G *= 1 + np.outer(z, z)
    alpha = np.linalg.solve(G[:n, :n] + np.diag(1 / w), y)
    return np.clip(offset + G[n, :n] @ alpha, 0 if absolute else -100, 100)


def check():
    field, traits, _, _, _ = read()
    with closing(sqlite3.connect(DATABASE.as_uri() + "?mode=ro", uri=True)) as db:
        raw = db.execute("select npz from phylo_draw_archive where tree_set='tree126'").fetchone()[0]
    with np.load(io.BytesIO(raw), allow_pickle=False) as src:
        names = src["names"]
        ages = src["ages_ma"]
        cov = pd.DataFrame(
            1 - (ages / ages.max(axis=(1, 2))[:, None, None]).mean(axis=0), index=names, columns=names
        )
    data, _ = contrasts(field)
    available = traits.index.intersection(cov.index)
    pool = data[data.a.isin(available) & data.b.isin(available)].dropna(subset=["structure"])
    eligible = recurring(pool)
    table = pd.read_csv(HERE / "predictions.csv").query("setting=='primary'")
    assert not table.duplicated(["task", "model", *KEY]).any()
    old = pd.read_csv(PREVIOUS / "forest_differences.csv")
    joined = eligible.merge(old, on=KEY, validate="one_to_one")
    assert len(joined) == len(eligible) == 120 and np.max(abs(joined.delta_x - joined.delta_y)) < 1e-7
    worst = 0
    for (task, method, forest, a, b), batch in table.groupby(["task", "method", "forest", "a", "b"]):
        target = eligible[
            (eligible.method == method) & (eligible.forest == forest) & (eligible.a == a) & (eligible.b == b)
        ]
        source = eligible if task == "known_pair" else pool
        train = source[(source.method == method) & (source.forest != forest)]
        if task == "new_species":
            train = train[~train.a.isin([a, b]) & ~train.b.isin([a, b])]
        for r in batch.itertuples():
            p = dual(train, target, cov, traits, task, r.model, False)
            gap = dual(train, target, cov, traits, task, r.model, True) if task == "known_pair" else abs(p)
            worst = max(worst, abs(p - r.pred), abs(gap - r.gap_pred))
    assert worst < 1e-7, worst
    maps = pd.read_csv(HERE / "map_at_sites.csv")
    prior = pd.read_csv(PREVIOUS / "map_at_forests.csv")
    q = maps.merge(prior, on=["forest", "a", "b"], validate="one_to_one")
    assert len(q) == len(maps) == 90 and q.map_delta_x.isna().equals(q.map_delta_y.isna())
    assert (q.map_delta_x - q.map_delta_y).abs().max() < 1e-7
    r = pd.read_csv(HERE / "map_ranges.csv").query("setting=='primary'")
    assert len(r) == 11 and r.sites.sum() == 49 and r.obs_reversal.sum() == 8 and r.map_reversal.sum() == 0
    print(f"{len(table)} primary model rows checked, max error {worst:.3g} pp; 90 SDM joins checked.")


if __name__ == "__main__":
    check()
