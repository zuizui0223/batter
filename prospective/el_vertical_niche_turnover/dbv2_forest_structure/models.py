"""Fit between-species contrasts and within-pair structural responses without target-forest outcomes."""

import numpy as np
import pandas as pd

from data import recurring

MODELS = {"BM_mass": [], "wing": [1], "voice": [2], "wing_voice": [1, 2]}


def weights(g):
    return 1 / g.groupby("forest").a.transform("size").to_numpy()


def pair_center(value, group, w):
    avg = np.bincount(group, weights=w * value) / np.bincount(group, weights=w)
    return value - avg[group]


def ridge(x, y, w, penalty):
    return np.linalg.solve(x.T @ (w[:, None] * x) + np.eye(x.shape[1]) * penalty, x.T @ (w * y))


def scale_structure(train, field):
    z = train.drop_duplicates("forest")[field].to_numpy()
    return z.mean(), z.std()


class Features:
    def __init__(self, train, test, traits, cov):
        active = sorted(set(train.a) | set(train.b))
        names = sorted(set(active) | set(test.a) | set(test.b))
        self.names = names
        self.traits = traits.loc[names].to_numpy()
        self.scale = traits.loc[active].std(ddof=0).to_numpy()
        self.cov = cov.loc[names, names].to_numpy()
        self.basis = np.linalg.cholesky(self.cov)
        self.idx = {s: i for i, s in enumerate(names)}

    def components(self, g, absolute=False, trait_values=None):
        a, b = (g[k].map(self.idx).to_numpy(dtype=int) for k in ["a", "b"])
        vals = self.traits if trait_values is None else trait_values
        scales = self.scale if trait_values is None else vals.std(axis=0)
        diff = (vals[b] - vals[a]) / np.where(scales > 1e-12, scales, 1.0)
        if absolute:
            phy = np.column_stack(
                (
                    np.ones(len(g)),
                    (self.basis[b] + self.basis[a]) / 2,
                    np.sqrt(np.maximum(0, 2 - 2 * self.cov[a, b])),
                )
            )
            diff = abs(diff)
        else:
            phy = self.basis[b] - self.basis[a]
        return np.column_stack((phy, diff[:, 0])), diff[:, 1:]


def design(base, traits, columns):
    return np.column_stack((base, traits[:, [i - 1 for i in columns]]))


def predictions(setting, method, data, traits, cov, field, penalty):
    eligible = recurring(data)
    out, miss = [], []
    model_names = {"main_BM": [], "main_traits": [1, 2], **MODELS}

    def append(g, task, model, pred, gap, train):
        for row, yp, ap in zip(g.itertuples(), pred, gap):
            out.append(
                {
                    "setting": setting,
                    "task": task,
                    "method": method,
                    "forest": row.forest,
                    "a": row.a,
                    "b": row.b,
                    "model": model,
                    "delta": row.delta,
                    "pred": float(np.clip(yp, -100, 100)),
                    "gap_pred": float(np.clip(ap, 0, 100)),
                    "training_forests": train.forest.nunique(),
                    "extrapolated": not (train[field].min() <= getattr(row, field) <= train[field].max()),
                }
            )

    for forest, test in eligible.groupby("forest"):
        train = eligible[eligible.forest != forest]
        # Familiar identities, held forest: learn slopes after removing pair means.
        env_mean, env_sd = scale_structure(train, field)
        observed = train.groupby(["a", "b"]).agg(
            yd=("delta", "mean"), yg=("delta", lambda x: abs(x).mean()), z=(field, "mean")
        )
        anchors = observed.loc[pd.MultiIndex.from_frame(test[["a", "b"]])]
        append(test, "known_pair", "history", anchors.yd, anchors.yg, train)
        if env_sd <= 1e-10:
            miss.extend(
                (setting, "known_pair", method, forest, r.a, r.b, "constant training structure")
                for r in test.itertuples()
            )
        else:
            group = train.groupby(["a", "b"]).ngroup().to_numpy()
            w = weights(train)
            train_z = pair_center(train[field].to_numpy(), group, w) / env_sd
            test_z = (test[field].to_numpy() - anchors.z.to_numpy()) / env_sd
            feat = Features(train, test, traits, cov)
            fits = {}
            for absolute in [False, True]:
                y = abs(train.delta.to_numpy()) if absolute else train.delta.to_numpy()
                y = pair_center(y, group, w)
                train_x = feat.components(train, absolute)
                test_x = feat.components(test, absolute)
                anchor = anchors.yg if absolute else anchors.yd
                for model, cols in MODELS.items():
                    x = design(*train_x, cols) * train_z[:, None]
                    beta = ridge(x, y, w, penalty)
                    fits[model, absolute] = anchor.to_numpy() + test_z * (design(*test_x, cols) @ beta)
            for model in MODELS:
                append(test, "known_pair", model, fits[model, False], fits[model, True], train)
        # Predict species absent from training as well as the held forest.
        other = data[data.forest != forest]
        for index, r in test.iterrows():
            one = test.loc[[index]]
            keep = ~other.a.isin([r.a, r.b]) & ~other.b.isin([r.a, r.b])
            train = other[keep]
            if train.forest.nunique() < 2 or train[field].nunique() < 2:
                miss.append(
                    (
                        setting,
                        "new_species",
                        method,
                        forest,
                        r.a,
                        r.b,
                        "fewer than two training forest profiles",
                    )
                )
                continue
            feat = Features(train, one, traits, cov)
            if min(feat.scale) <= 1e-12:
                miss.append((setting, "new_species", method, forest, r.a, r.b, "constant training trait"))
                continue
            assert forest not in set(train.forest) and {r.a, r.b}.isdisjoint(set(train.a) | set(train.b))
            env_mean, env_sd = scale_structure(train, field)
            z = (train[field].to_numpy() - env_mean) / env_sd
            ztarget = (r[field] - env_mean) / env_sd
            train_x = feat.components(train)
            test_x = feat.components(one)
            w = weights(train)
            for model, cols in model_names.items():
                x = design(*train_x, cols)
                xt = design(*test_x, cols)
                if not model.startswith("main"):
                    x = np.column_stack((x, x * z[:, None]))
                    xt = np.column_stack((xt, xt * ztarget))
                pred = xt @ ridge(x, train.delta.to_numpy(), w, penalty)
                append(one, "new_species", model, pred, abs(pred), train)
    return out, miss


def scores(pred):
    g = pred.copy()
    g["rank_agreement"] = np.where(
        (abs(g.pred) < 1e-9) | (abs(g.delta) < 1e-9), 0.5, (g.pred * g.delta > 0).astype(float)
    )
    g["signed_mae"] = abs(g.pred - g.delta)
    g["gap_mae"] = abs(g.gap_pred - abs(g.delta))
    keys = ["setting", "method", "task", "model"]
    metrics = ["rank_agreement", "signed_mae", "gap_mae"]
    forests = g.groupby(keys + ["forest"], as_index=False)[metrics].mean()
    summary = forests.groupby(keys, as_index=False)[metrics].mean()
    counts = (
        g.assign(pair=list(zip(g.a, g.b)))
        .groupby(keys, as_index=False)
        .agg(
            forests=("forest", "nunique"),
            pairs=("pair", "nunique"),
            cells=("forest", "size"),
            outside_training=("extrapolated", "sum"),
        )
    )
    return summary.merge(counts, on=keys), forests


def within_association(method, g, traits, cov):
    feat = Features(g, g, traits, cov)
    w = weights(g)
    group = g.groupby(["a", "b"]).ngroup().to_numpy()
    z = pair_center(g.structure.to_numpy(), group, w) / scale_structure(g, "structure")[1]
    tags = pd.concat(
        [g[[k, "strategy"]].rename(columns={k: "species"}) for k in ["a", "b"]]
    ).drop_duplicates()
    assert tags.species.is_unique
    indicators = pd.get_dummies(tags.set_index("species").loc[feat.names, "strategy"], dtype=float).values
    L = feat.basis
    mass = feat.traits[:, 0]
    fixed = np.linalg.solve(L, np.column_stack((indicators, mass)))
    u, _, _ = np.linalg.svd(fixed, full_matrices=True)
    rank = np.linalg.matrix_rank(fixed)
    fitted, residual = u[:, :rank], u[:, rank:]
    ytraits = np.linalg.solve(L, feat.traits[:, 1:])
    mean = fitted @ (fitted.T @ ytraits)
    errors = residual.T @ ytraits
    df = residual.shape[1]
    rng = np.random.default_rng(104)
    if df == 0:
        raise ValueError("No residual dimensions in conditional trait null")

    def simulations():
        if df == 1:
            yield -np.eye(1)
            return
        for _ in range(999):
            q, r = np.linalg.qr(rng.normal(size=(df, df)))
            yield q * np.where(np.diag(r) >= 0, 1, -1)

    prepared = {}
    for absolute in [False, True]:
        y = pair_center(np.abs(g.delta.to_numpy()) if absolute else g.delta.to_numpy(), group, w)
        bx, _tx = feat.components(g, absolute)
        bx = bx * z[:, None]
        y0 = bx @ ridge(bx, y, w, 1)
        prepared[absolute] = (y, bx, w @ ((y - y0) ** 2), w @ (y**2))

    def increment(vals, absolute):
        y, x, s0, total = prepared[absolute]
        _, tx = feat.components(g, absolute, vals)
        x = np.column_stack((x, tx * z[:, None]))
        pred = x @ ridge(x, y, w, 1)
        return (s0 - w @ ((y - pred) ** 2)) / total

    observed = [increment(feat.traits, a) for a in [False, True]]
    sims = []
    for q in simulations():
        vals = np.column_stack((mass, L @ (mean + residual @ q @ errors)))
        sims.append([increment(vals, a) for a in [False, True]])
    return [
        {
            "method": method,
            "outcome": ["signed", "absolute"][a],
            "null_r2": 1 - prepared[a][2] / prepared[a][3],
            "added_r2": observed[a],
            "upper_rank": (1 + sum(v[a] >= observed[a] - 1e-12 for v in sims)) / (1 + len(sims)),
            "rotations": len(sims),
            "residual_df": df,
        }
        for a in [0, 1]
    ]
