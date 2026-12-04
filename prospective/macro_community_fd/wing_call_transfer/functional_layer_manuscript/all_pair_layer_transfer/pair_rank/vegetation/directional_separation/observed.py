"""Test the sign of observed changes by forest permutation and conditional BM rotation."""
from itertools import permutations, product
from math import factorial, prod

import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from scipy.special import softmax
from threadpoolctl import threadpool_limits

from separation import ATLANTIC, DIET, EXTERNAL, KEY, VEGETATION, inputs, table, weights, write


def observations(panel):
    old = pd.read_csv(VEGETATION / "layer_overlap/stable_tables.csv.gz")
    indexed = panel.set_index(["forest", "condition", "species"])
    rows = []
    for r in old[old.state == "stable"].itertuples():
        counts = [indexed.loc[site, cond, sp] for site, cond in [(r.s1, r.c1), (r.s2, r.c2)] for sp in (r.a, r.b)]
        a, b, c, d = counts
        t, delta, keep, sign = table(counts)
        assert keep[t.observation] and np.isclose(abs(delta[t.observation]), r.abs_change)
        if np.ptp(delta[keep]) < 1e-12:
            continue
        p = softmax(t.log_coef[keep])
        actual = delta[t.observation]
        null = p @ delta[keep]
        sd = np.sqrt(p @ (delta[keep] - null) ** 2)
        row = dict(cutoff=r.cutoff, **{k: getattr(r, k) for k in KEY}, sign=sign,
                   observed=actual, null=null, residual=actual-null, z=(actual-null)/sd,
                   pf=b.log_PF-a.log_PF, wing=b.log_AR-a.log_AR, plant=b.plant-a.plant,
                   equal_effort=np.isclose(a.effort_ratio, 1) and np.isclose(c.effort_ratio, 1),
                   same_strategy=a[DIET].notna().all() and b[DIET].notna().all() and a[DIET].equals(b[DIET]))
        for col in ["profile", "alternative", "neighborhood"]:
            row[col] = c[col] - a[col]
        rows.append(row)
    return pd.DataFrame(rows)


def association(g, field, trait="pf"):
    w = weights(g)
    direction = -g.sign * g[trait] * g[field]
    return dict(forests=len(set(g.s1) | set(g.s2)), forest_pairs=len(g[["s1","s2"]].drop_duplicates()),
                species=len(set(g.a) | set(g.b)), dyads=len(g[["a","b"]].drop_duplicates()), tables=len(g),
                statistic=w @ (g.z * direction), aligned_excess=w @ (np.sign(direction) * g.residual),
                weight_zero_direction=w @ (direction == 0))


def permutation(g, sites, field):
    names = sorted(set(g.s1) | set(g.s2))
    coefs = np.zeros(len(names))
    w = -weights(g) * g.sign * g.pf * g.z
    for col, sign in [("s1", -1), ("s2", 1)]:
        np.add.at(coefs, [names.index(s) for s in g[col]], sign * w)
    values = sites.loc[names, field].to_numpy()
    obs = coefs @ values
    assert np.isclose(obs, association(g, field)["statistic"])
    blocks = [[i for i, s in enumerate(names) if (s in ATLANTIC) == member] for member in [True, False]]
    total = prod(factorial(len(b)) for b in blocks)
    rng = np.random.default_rng(104)
    exact = total <= 10000
    patterns = product(*(permutations(b) for b in blocks)) if exact else (
        [rng.permutation(b) for b in blocks] for _ in range(9999))
    sims = []
    for ix in patterns:
        perm = values.copy()
        for block, indices in zip(blocks, ix):
            perm[block] = values[list(indices)]
        sims.append(coefs @ perm)
    p = (np.sum(np.asarray(sims) >= obs - 1e-12) + int(not exact)) / (len(sims) + int(not exact))
    return dict(p_forest=p, permutations=len(sims), exact=exact, perm_mean=np.mean(sims))


def rotation(g, traits, kernel):
    names = sorted(set(g.a) | set(g.b))
    species = traits.loc[names]
    tip = species.tip.to_numpy()
    covariance = kernel[np.ix_(tip, tip)]
    lower = np.linalg.cholesky(covariance)
    design = np.column_stack((np.ones(len(names)), species.log_AR, species.plant))
    whiten = lambda x: solve_triangular(lower, x, lower=True)
    X, y = whiten(design), whiten(species.log_PF)
    rank = np.linalg.matrix_rank(X)
    # SVD also handles constant plant fraction in a restricted sample.
    U = np.linalg.svd(X, full_matrices=True)[0]
    fitted = U[:, :rank] @ (U[:, :rank].T @ y)
    residual_space = U[:, rank:]
    residual = y - fitted
    rng = np.random.default_rng(104)
    draws = rng.normal(size=(len(names)-rank, 9999))
    draws *= np.linalg.norm(residual) / np.linalg.norm(draws, axis=0)
    coefficients = np.zeros(len(names))
    w = -weights(g) * g.sign * g.profile * g.z
    for col, sign in [("a", -1), ("b", 1)]:
        np.add.at(coefficients, [names.index(s) for s in g[col]], sign * w)
    obs = coefficients @ species.log_PF
    assert np.isclose(obs, association(g, "profile")["statistic"])
    sims = (coefficients @ lower @ fitted) + (coefficients @ lower @ residual_space) @ draws
    return dict(statistic=obs, expected_bm=coefficients @ lower @ fitted,
                p_bm=(1 + (sims >= obs - 1e-12).sum()) / (1 + len(sims)), rotations=len(sims),
                species=len(names), tables=len(g), residual_df=len(names)-rank)


def main():
    panel, k = inputs()
    sites = panel.drop_duplicates("forest").set_index("forest")
    traits = panel.drop_duplicates("species").set_index("species")
    data = observations(panel)
    write(data, "observations.csv.gz")
    results, influence, rotations = [], [], []
    for cutoff, g in data.groupby("cutoff"):
        base = g if cutoff == 5 else g.iloc[0:0]
        cases = [("all", g, "profile"), ("additional_five", g[g.s1.isin(EXTERNAL) & g.s2.isin(EXTERNAL)], "profile")]
        if len(base):
            cases += [("equal_effort", g[g.equal_effort], "profile"), ("same_strategy", g[g.same_strategy], "profile"),
                      ("same_genus", g[g.a.str.split("_").str[0] == g.b.str.split("_").str[0]], "profile"),
                      ("alternate_height", g, "alternative"), ("neighborhood", g, "neighborhood"),
                      ("diet_measured",g.dropna(subset=["plant"]), "profile")]
        for label, sub, col in cases:
            if len(sub):
                results.append(dict(cutoff=cutoff, scope=label, field=col, **association(sub,col), **permutation(sub,sites,col)))
        matched = g.dropna(subset=["plant"])
        rotations.append(dict(cutoff=cutoff, **rotation(matched, traits, k)))
        for kind in ["forest", "genus"]:
            x, y = (g.s1,g.s2) if kind=="forest" else (g.a.str.split("_").str[0],g.b.str.split("_").str[0])
            for omitted in sorted(set(x)|set(y)):
                sub = g[(x!=omitted)&(y!=omitted)]
                influence.append(dict(cutoff=cutoff, kind=kind, omitted=omitted, **association(sub,"profile")))
    write(pd.DataFrame(results), "observed_tests.csv")
    write(pd.DataFrame(rotations), "phylogeny_tests.csv")
    write(pd.DataFrame(influence), "influence.csv")


if __name__ == "__main__":
    with threadpool_limits(1):
        main()
