"""Score predictive rank probabilities on the same held forests as the two-layer SDM."""
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import gammaln, logsumexp, ndtr, roots_legendre
from threadpoolctl import threadpool_limits

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent))
from analysis import counted
from layer_sdm import EXTERNAL, make_predictor

BASE = OUT.parent
GROUP = ["cutoff", "holdout", "model"]


def write(frame, name):
    compression = {"method": "gzip", "mtime": 0} if name.endswith(".gz") else None
    frame.to_csv(OUT / name, index=False, float_format="%.10g", lineterminator="\n", compression=compression)


def inputs():
    with np.load(BASE / "node_ages.npz") as archive:
        names = list(archive["names"])
        ages = archive["ages_ma"]
    kernel = (1 - ages / ages.max(axis=(1, 2), keepdims=True)).mean(axis=0)
    field = pd.read_csv(BASE / "field_inventory.csv").query("method == 'capture' and tree_match")
    field = field.merge(pd.read_csv(BASE / "sdm_forest_inputs.csv"), on="forest", validate="many_to_one")
    field["tip"] = field.species.map(dict(zip(names, range(len(names)))))
    assert field.tip.notna().all() and not field.duplicated(["forest", "condition", "species"]).any()
    return field, kernel


def sample(field, cutoff):
    valid = field[field.records >= cutoff]
    return counted(valid[valid.groupby(["forest", "condition"]).species.transform("size") >= 2])


def reference_orders(train):
    rows = []
    for (forest, _), group in train.groupby(["forest", "condition"]):
        assert group.effort_ratio.nunique() == 1
        rate = (group.high / (group.high + group.low * group.effort_ratio)).to_numpy()
        for i, j in combinations(range(len(group)), 2):
            rows.append((forest, group.species.iat[i], group.species.iat[j], rate[j] - rate[i]))
    ref = pd.DataFrame(rows, columns=["forest", "a", "b", "gap"])
    sites = ref.groupby(["a", "b", "forest"]).gap.mean()
    return sites.groupby(["a", "b"]).agg(["size", "mean"])


def normal_grid(order=10):
    nodes, weights = roots_legendre(order)
    z = (np.arange(-9, 9)[:, None] + (nodes + 1) / 2).ravel()
    w = np.tile(weights / 2, 18) * np.exp(-z**2 / 2) / np.sqrt(2 * np.pi)
    assert np.isclose(w.sum(), 1., atol=1e-12, rtol=0)
    return z, w / w.sum()


class ConditionalTable:
    def __init__(self, na, nb, upper, upper_b):
        self.x = np.arange(max(0, upper - na), min(nb, upper) + 1)
        self.observation = upper_b - self.x[0]
        self.sign = np.sign(self.x * (na + nb) - nb * upper).astype(int)
        self.observed_sign = self.sign[self.observation]
        self.log_coef = -(gammaln(self.x + 1) + gammaln(nb - self.x + 1)
                          + gammaln(upper - self.x + 1) + gammaln(na - upper + self.x + 1))
        self.neutral = self.log_coef[self.observation] - logsumexp(self.log_coef)
        self.total = na + nb

    def predict(self, mean, sd, nodes, weights):
        effects, w = (mean + sd * nodes, weights) if sd else (np.array([mean]), np.ones(1))
        logp = self.log_coef[:, None] + self.x[:, None] * effects
        logp -= logsumexp(logp, axis=0)
        prob = np.exp(logp) @ w
        categories = np.bincount(self.sign + 1, weights=prob, minlength=3)
        assert np.isclose(categories.sum(), 1.)
        target = np.eye(3)[self.observed_sign + 1]
        brier = np.sum((categories - target)**2)
        gain = (logsumexp(logp[self.observation] + np.log(w)) - self.neutral) / self.total
        return categories, brier, gain


def contrast(mean, covariance, i, j):
    var = covariance[i, i] + covariance[j, j] - 2 * covariance[i, j]
    # Two independent residuals, each of variance 0.5, remain in a new forest.
    assert np.min(var) >= 1 - 1e-8
    return mean[j] - mean[i], np.sqrt(np.maximum(var, 1.))


def validate(panel, kernel, cutoff):
    rows = []
    nodes, weights = normal_grid()
    for split in ["one_forest", "five_together"]:
        forests = sorted(set(panel.forest) if split == "one_forest" else set(panel.forest) & EXTERNAL)
        for forest in forests:
            excluded = {forest} if split == "one_forest" else EXTERNAL
            train = panel[~panel.forest.isin(excluded)]
            ref = reference_orders(train)
            fits = {m: make_predictor(train, kernel, m) for m in ["BM", "canopy_BM"]}
            for condition, g in panel[panel.forest == forest].groupby("condition"):
                assert g.effort_ratio.nunique() == 1 and g.species.is_monotonic_increasing
                posterior = {m: fit(g, joint=True) for m, fit in fits.items()}
                for i, j in combinations(range(len(g)), 2):
                    a, b = g.iloc[i], g.iloc[j]
                    tab = ConditionalTable(int(a.records), int(b.records), int(a.high+b.high), int(b.high))
                    if len(tab.x) < 2:
                        continue
                    pair = (a.species, b.species)
                    nref, direction = 0, 0
                    if pair in ref.index:
                        nref, gap = ref.loc[pair]
                        direction = int(np.sign(gap)) if abs(gap) > 1e-12 else 0
                    variants = [("flat", 0., 0.)]
                    for m, (eta, cov) in posterior.items():
                        mean, sd = contrast(eta, cov, i, j)
                        variants.extend([(m+"_point", mean, 0.), (m+"_forest", mean, sd)])
                        if m == "BM":
                            variants.append(("BM_estimation", mean, np.sqrt(max(0., sd*sd-1))))
                    for model, mean, sd in variants:
                        cp, loss, gain = tab.predict(mean, sd, nodes, weights)
                        high = ndtr(mean/sd) if sd else float(mean > 0)
                        low = ndtr(-mean/sd) if sd else float(mean < 0)
                        rows.append((cutoff, split, forest, condition, *pair, model,
                                     nref, direction, tab.observed_sign, mean, sd, high, *cp, loss, gain,
                                     cp[1-direction] if direction else np.nan,
                                     (high if direction<0 else low) if direction else np.nan))
    cols = ("cutoff holdout forest condition a b model donor_forests donor_sign observed_sign "
            "log_odds_b_minus_a sd p_latent_b_upper p_record_a_upper p_record_tie p_record_b_upper "
            "brier table_gain p_record_reverse p_latent_reverse").split()
    return pd.DataFrame(rows, columns=cols)


def scores(d):
    d = d.copy()
    have_ref = d.donor_sign.ne(0)
    d["reversed"] = np.where(have_ref, d.observed_sign == -d.donor_sign, np.nan)
    d["reverse_brier"] = (d.p_record_reverse - d.reversed)**2
    d["b_was_upper"] = d.observed_sign.gt(0)
    metrics = ["brier", "table_gain", "p_record_reverse", "reversed", "reverse_brier",
               "p_record_b_upper", "b_was_upper"]
    pairs = d.groupby(GROUP + ["forest", "a", "b"])[metrics].mean()
    by_site = pairs.groupby(GROUP + ["forest"])[metrics].mean()
    by_site["pairs"] = pairs.groupby(GROUP + ["forest"]).size()
    by_site["pairs_with_reference"] = pairs.reverse_brier.groupby(GROUP + ["forest"]).count()
    by_site = by_site.reset_index()
    baseline = by_site[by_site.model == "BM_point"][["cutoff", "holdout", "forest", "brier"]]
    by_site = by_site.merge(baseline.rename(columns={"brier":"point_brier"}), on=["cutoff", "holdout", "forest"])
    by_site["gain_vs_BM_point"] = by_site.point_brier - by_site.brier
    summary = by_site.groupby(GROUP)[metrics+["gain_vs_BM_point"]].mean()
    grouped = by_site.groupby(GROUP)
    summary["forests"] = grouped.size()
    summary["better_forests"] = grouped.gain_vs_BM_point.agg(lambda x: (x > 1e-12).sum())
    summary["reversal_forests"] = grouped.reverse_brier.count()
    summary["pair_forests"] = grouped.pairs.sum()
    summary["reversal_pair_forests"] = grouped.pairs_with_reference.sum()
    return by_site, summary.reset_index()


def replay_baseline(forests):
    archive = pd.read_csv(BASE/"sdm_held_forests.csv").query("roster == 'all'")
    actual = forests.query("cutoff == 5 and model in ['BM_point','canopy_BM_point']").copy()
    actual["model"] = actual.model.str.removesuffix("_point")
    joined = actual.merge(archive, on=["holdout","model","forest"], validate="one_to_one")
    assert len(archive) == len(joined) == len(actual)
    assert (joined.pairs_x == joined.pairs_y).all() and np.allclose(joined.table_gain, joined.gain, atol=1e-8)


def reversal_calibration(predictions):
    # Forest/pair/condition weighting is defined over the eligible sample before binning.
    d = predictions.query("cutoff == 5 and model == 'BM_forest' and donor_sign != 0").copy()
    d["reversed"] = (d.observed_sign == -d.donor_sign).astype(int)
    counts = d.groupby(["holdout","forest","a","b"]).forest.transform("size")
    dyads = d.drop_duplicates(["holdout","forest","a","b"]).groupby(["holdout","forest"]).size()
    d["weight"] = 1 / (counts * dyads.reindex(pd.MultiIndex.from_frame(d[["holdout","forest"]])).to_numpy())
    d["bin"] = pd.cut(d.p_record_reverse, [0,.2,.4,.6,.8,1], labels=False, include_lowest=True)
    rows = []
    for (split, band), g in d.groupby(["holdout","bin"]):
        rows.append((split, band*.2, (band+1)*.2, len(g), g.forest.nunique(),
                     np.average(g.p_record_reverse, weights=g.weight), np.average(g.reversed, weights=g.weight)))
    return pd.DataFrame(rows, columns="holdout low high tables forests forecast observed".split())


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        field, kernel = inputs()
        predictions = pd.concat([validate(sample(field, n), kernel, n) for n in [5, 10]], ignore_index=True)
        forests, summary = scores(predictions)
        replay_baseline(forests)
        write(predictions, "held_predictions.csv.gz")
        write(forests, "held_forests.csv")
        write(summary, "scores.csv")
        write(reversal_calibration(predictions), "reversal_calibration.csv")
