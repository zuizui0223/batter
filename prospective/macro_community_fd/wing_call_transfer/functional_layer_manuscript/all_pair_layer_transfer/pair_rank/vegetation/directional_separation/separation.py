"""Directional, effort-standardized layer separation at fixed capture margins."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
VEGETATION = HERE.parent
sys.path.insert(0, str(VEGETATION / "paired_forests"))
sys.path.insert(0, str(VEGETATION))
from paired_change import MatchedTable, contrasts, normal_grid
from structure_sdm import training
from validate_profiles import EXTERNAL, make_predictor, reference_orders, sample
from followup import DIET
from profiles import BASE

ATLANTIC = {"Paranapiacaba", "RioDoce", "SaltoMorato"}
KEY = ["s1", "s2", "c1", "c2", "a", "b"]


def write(data, name):
    compression = {"method": "gzip", "mtime": 0} if name.endswith(".gz") else None
    data.to_csv(HERE / name, index=False, float_format="%.12g", lineterminator="\n", compression=compression)


def inputs():
    panel, kernel = training()
    diet = pd.read_csv(BASE.parent / "global_strategy_layers/observed_species_strategy.csv")
    panel = panel.merge(diet[["species", *DIET]], on="species", how="left", validate="many_to_one")
    panel["plant"] = panel.dphy_plant / 100
    return panel, kernel


def table(counts):
    tab = MatchedTable(counts)
    a, b, c, d = counts
    x = tab.x
    other = int(b.high + d.high) - x
    gaps, signs = [], []
    for first, second, upper in [(a, b, other), (c, d, x)]:
        assert first.effort_ratio == second.effort_ratio
        h = int(first.high + second.high)
        def q(k, sp):
            return k / (k + sp.effort_ratio * (sp.records - k))
        gaps.append(q(upper, second) - q(h - upper, first))
        signs.append(np.sign(upper * int(first.records + second.records) - h * int(second.records)))
    delta = abs(gaps[1]) - abs(gaps[0])
    index = tab.observation
    sign = int(signs[0][index])
    stable = (signs[0] == sign) & (signs[1] == sign) if sign and signs[1][index] == sign else np.zeros(len(x), bool)
    return tab, delta, stable, sign


def weights(g):
    # Each endpoint gives each partner equal weight, each edge gives each dyad equal weight.
    e = g[["s1", "s2"]].drop_duplicates()
    degree = pd.concat([e.s1, e.s2]).value_counts()
    d = g[["s1", "s2", "a", "b"]].drop_duplicates()
    n = d.groupby(["s1", "s2"]).size().reindex(pd.MultiIndex.from_frame(g[["s1", "s2"]])).to_numpy()
    conditions = g.groupby(["s1", "s2", "a", "b"]).a.transform("size")
    w = (1 / g.s1.map(degree) + 1 / g.s2.map(degree)) / len(degree) / n / conditions
    assert np.isclose(w.sum(), 1)
    return w.to_numpy()


def probability(tab, mean, sd, nodes, quadrature):
    lp = tab.log_coef[:, None] + (tab.x - tab.x.min())[:, None] * (mean + sd * nodes)
    return np.exp(lp - logsumexp(lp, axis=0)) @ quadrature


def scores(delta, mask, index, probabilities):
    p = probabilities[mask]
    p = p / p.sum()
    y = delta[mask]
    obs = delta[index]
    order = np.argsort(y)
    ordered = y[order]
    # Integral of the squared difference of model and observed CDF.
    crps = np.dot((np.cumsum(p[order])[:-1] - (ordered[:-1] >= obs)) ** 2, np.diff(ordered))
    categories = 1 + (y > 1e-12).astype(int) - (y < -1e-12).astype(int)
    brier = np.nan
    if np.unique(categories).size > 1:
        probs = np.bincount(categories, weights=p, minlength=3)
        category = 1 + int(obs > 1e-12) - int(obs < -1e-12)
        brier = np.sum((probs - np.eye(3)[category]) ** 2)
    return crps, brier
