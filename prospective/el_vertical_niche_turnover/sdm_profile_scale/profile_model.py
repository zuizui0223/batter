"""Species-panel Gaussian working model; both forests of a transition are held out together."""

from itertools import combinations

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from scipy.special import expit

MODELS = {
    "canopy_null": (None, [], False),
    "canopy_static": (None, [1, 2], False),
    "coarse_null": ("p96", [], False),
    "coarse_full": ("p96", [1, 2], True),
    "local_null": ("p12", [], False),
    "local_static": ("p12", [1, 2], False),
    "local_wing": ("p12", [1], True),
    "local_voice": ("p12", [2], True),
    "local_full": ("p12", [1, 2], True),
}


def transitions(dyads, mapped):
    rows = []
    mkeys = set(zip(mapped.a, mapped.b, mapped.forest))
    for (method, a, b), g in dyads.groupby(["method", "a", "b"]):
        for u, v in combinations(g.sort_values("forest").itertuples(), 2):
            rows.append(
                (
                    method,
                    a,
                    b,
                    u.forest,
                    v.forest,
                    u.delta,
                    v.delta,
                    method == "capture" and (a, b, u.forest) in mkeys and (a, b, v.forest) in mkeys,
                )
            )
    return pd.DataFrame(rows, columns=["method", "a", "b", "f1", "f2", "d1", "d2", "mapped"])


class Fold:
    def __init__(self, obs, tests, species, covariance, profiles):
        self.tests = tests.reset_index(drop=True)
        f1, f2 = tests[["f1", "f2"]].iloc[0]
        train = obs[~obs.forest.isin([f1, f2])].copy()
        assert f1 != f2 and not train.forest.isin([f1, f2]).any()
        self.nforests = train.forest.nunique()
        if self.nforests < 2:
            raise ValueError("Fewer than two training forests")
        keys = [
            (f, s)
            for r in tests.itertuples()
            for f, s in ((r.f1, r.a), (r.f1, r.b), (r.f2, r.a), (r.f2, r.b))
        ]
        held = pd.DataFrame(sorted(set(keys)), columns=["forest", "species"])
        where = {k: i for i, k in enumerate(held.itertuples(index=False, name=None))}
        self.slots = np.array([where[k] for k in keys]).reshape(-1, 4)
        full = pd.concat([train[["forest", "species"]], held], ignore_index=True)
        self.n = len(train)
        self.y = train.y.to_numpy()
        self.i = species.get_indexer(full.species)
        assert np.min(self.i) >= 0
        self.active = np.unique(self.i[: self.n])
        self.q = covariance[np.ix_(self.i, self.i)]
        self.base = 9 + 1.5 * self.q
        if obs.method.iloc[0] == "capture":
            canopy = obs.drop_duplicates("forest").set_index("forest").canopy
            z = (full.forest.map(canopy).to_numpy() - 25) / 5
            self.canopy = np.outer(z, z)
        else:
            self.canopy = np.zeros_like(self.q)
        f = train.forest.to_numpy()
        i = self.i[: self.n]
        same = f[:, None] == f
        self.noise = same.astype(float) + 0.5 * (same & (i[:, None] == i)) + np.diag(train.v)
        self.profile = {}
        for grain, profile in profiles.items():
            ref = profile.loc[sorted(set(f))].to_numpy()
            scale = np.sqrt(np.mean(np.sum((ref - ref.mean(axis=0)) ** 2, axis=1)))
            if scale < 1e-10:
                raise ValueError("No training variation in " + grain)
            z = (profile.loc[full.forest].to_numpy() - ref.mean(axis=0)) / scale
            self.profile[grain] = z @ z.T

    def predict(self, values, model):
        grain, cols, interact = MODELS[model]
        ref = values[self.active]
        z = (values[self.i] - ref.mean(axis=0)) / np.where(ref.std(axis=0) > 1e-12, ref.std(axis=0), 1)
        mass = np.outer(z[:, 0], z[:, 0])
        baseline = 1 + self.q + mass
        k = self.base + mass + 0.25 * baseline * self.canopy
        if cols:
            t = z[:, cols] @ z[:, cols].T
            k += 0.25 * t
        if grain:
            k += 0.25 * self.profile[grain] * (baseline + t if interact else baseline)
        n = self.n
        alpha = cho_solve(
            cho_factor(k[:n, :n] + self.noise, lower=True, check_finite=False), self.y, check_finite=False
        )
        upper = 100 * expit(k[n:, :n] @ alpha)
        a, b, c, d = upper[self.slots].T
        return b - a, d - c


def ternary(v, band=5):
    return (v > band + 1e-9).astype(int) - (v < -band - 1e-9).astype(int)


def outcomes(g):
    h = g.copy()
    y1, y2, p1, p2 = (h[k].to_numpy() for k in ["d1", "d2", "p1", "p2"])
    change = abs(y2) - abs(y1)
    pred = abs(p2) - abs(p1)
    h["gap_change"] = change
    h["pred_gap_change"] = pred
    h["gap_change_error"] = abs(change - pred)
    h["signed_change_error"] = abs((y2 - y1) - (p2 - p1))
    h["gap_direction_hit"] = np.where(ternary(change) != 0, ternary(change) == ternary(pred), np.nan)
    h["obs_reversal"] = ternary(y1) * ternary(y2) == -1
    h["pred_reversal"] = ternary(p1) * ternary(p2) == -1
    h["hit_reversal"] = h.obs_reversal & h.pred_reversal
    h["false_reversal"] = ~h.obs_reversal & h.pred_reversal
    h["endpoint_mae"] = (abs(y1 - p1) + abs(y2 - p2)) / 2
    return h


def rotated(values, cov, strategies, rng):
    L = np.linalg.cholesky(cov)
    fixed = np.linalg.solve(L, np.column_stack((pd.get_dummies(strategies, dtype=float), values[:, 0])))
    u = np.linalg.svd(fixed, full_matrices=True)[0]
    rank = np.linalg.matrix_rank(fixed)
    basis, resid = u[:, :rank], u[:, rank:]
    y = np.linalg.solve(L, values[:, 1:])
    fit = basis @ (basis.T @ y)
    err = resid.T @ y
    if resid.shape[1] < 2:
        raise ValueError("Insufficient residual dimensions for joint rotations")
    while True:
        q, r = np.linalg.qr(rng.normal(size=(resid.shape[1], resid.shape[1])))
        q *= np.where(np.diag(r) >= 0, 1, -1)
        yield np.column_stack((values[:, 0], L @ (fit + resid @ q @ err))), resid.shape[1]


def fit(obs, dyads, mapped, traits, cov, profiles, setting):
    tables = []
    reference = []
    missing = []
    for method, tests in transitions(dyads, mapped).groupby("method"):
        records = obs[obs.method.eq(method)]
        species = pd.Index(sorted(records.species.unique()))
        values = traits.loc[species].to_numpy()
        K = cov.loc[species, species].to_numpy()
        tags = records[["species", "strategy"]].drop_duplicates().set_index("species")
        assert tags.index.is_unique
        folds = []
        for (f1, f2), g in tests.groupby(["f1", "f2"]):
            try:
                fold = Fold(records, g, species, K, profiles)
            except ValueError as exc:
                missing.append((setting, method, f1, f2, len(g), str(exc)))
                continue
            folds.append(fold)
            for model in MODELS:
                p1, p2 = fold.predict(values, model)
                tables.append(
                    fold.tests.assign(setting=setting, model=model, p1=p1, p2=p2, train_forests=fold.nforests)
                )
        if setting != "primary" or not folds:
            continue
        evaluation = pd.concat([f.tests for f in folds], ignore_index=True)
        use = evaluation.mapped if method == "capture" else np.ones(len(evaluation), dtype=bool)
        g = evaluation.loc[use]
        w = 1 / g.groupby(["a", "b"]).a.transform("size").to_numpy()
        w = w / w.sum()
        y = abs(g.d2.to_numpy()) - abs(g.d1.to_numpy())

        def score(traits_draw, model, folds=folds, use=use, w=w, y=y):
            preds = [f.predict(traits_draw, model) for f in folds]
            change = np.concatenate([abs(p2) - abs(p1) for p1, p2 in preds])[np.asarray(use)]
            return w @ abs(y - change)

        null = score(values, "local_null")
        observed = null - score(values, "local_full")
        generator = rotated(values, K, tags.loc[species, "strategy"], np.random.default_rng(7104))
        ref = []
        for _ in range(499):
            sim, df = next(generator)
            ref.append(null - score(sim, "local_full"))
        reference.append(
            {
                "method": method,
                "scope": "mapped" if method == "capture" else "field",
                "null_mae": null,
                "observed_gain": observed,
                "rotations": len(ref),
                "residual_df": df,
                "upper_rank": (1 + np.sum(np.array(ref) >= observed - 1e-10)) / (len(ref) + 1),
                "reference_median": np.median(ref),
            }
        )
    return pd.concat(tables, ignore_index=True), reference, missing
