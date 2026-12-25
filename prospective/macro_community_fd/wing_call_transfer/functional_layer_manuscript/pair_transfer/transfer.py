"""Out-of-forest prediction of recorded vertical rank and separation for recurring bat pairs."""
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.special import expit
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "niche_complementarity"))
from complementarity import N_SIM, bm_draws, field_roster, holm, kernels, measurements

FOCAL = {("artibeus_lituratus", "artibeus_obscurus"),
         ("phyllostomus_elongatus", "phyllostomus_hastatus"),
         ("myotis_riparius", "saccopteryx_bilineata")}


def comparisons(panel, exclude_focal):
    rows = []
    for forest, group in panel.groupby("forest"):
        for i, j in combinations(group.index, 2):
            a, b = panel.species[i], panel.species[j]
            assert a < b
            rows.append((forest, a, b, i, j))
    pairs = pd.DataFrame(rows, columns=["forest", "a", "b", "i", "j"])
    targets, donors = [], []
    for key, repeated in pairs.groupby(["a", "b"], sort=False):
        if len(repeated) < 2 or (exclude_focal and key in FOCAL):
            continue
        for i in repeated.index:
            targets.append(i)
            donors.append(repeated.index[repeated.index != i].to_numpy())
    return pairs, np.array(targets, dtype=int), donors


def donor_matrix(donors, n):
    lengths = np.array([len(indices) for indices in donors], dtype=int)
    indices = np.concatenate(donors)
    return csr_matrix((np.repeat(1 / np.maximum(1, lengths), lengths), indices,
                       np.r_[0, lengths.cumsum()]), shape=(len(donors), n))


def rank_score(observed, predicted):
    ties = (abs(observed) <= 1e-12) | (abs(predicted) <= 1e-12)
    return np.where(ties, .5, np.sign(observed) == np.sign(predicted))


def evaluate(panel, exclude_focal=False, draws=None):
    pairs, targets, donors = comparisons(panel, exclude_focal)
    if not len(targets):
        return pd.DataFrame(), {}
    train = donor_matrix(donors, len(pairs))
    q = expit(measurements(panel, 30)[0])
    left, right = pairs.i.to_numpy(), pairs.j.to_numpy()
    gaps = q[left] - q[right]
    observed = gaps[targets]
    predicted = train @ gaps
    detail = pairs.iloc[targets][["forest", "a", "b"]].reset_index(drop=True)
    detail["donor_forests"] = ["|".join(pairs.forest.iloc[ids]) for ids in donors]
    detail["observed"] = observed
    detail["predicted"] = predicted
    detail["rank_score"] = rank_score(observed, predicted)
    detail["signed_gain_pp"] = 100 * (abs(observed) - abs(observed - predicted))

    # A donor forest with only this pair cannot supply a comparator for unsigned separation.
    group = pd.Series(abs(gaps)).groupby(pairs.forest)
    counts = group.transform("size").to_numpy()
    alternative = (group.transform("sum").to_numpy() - abs(gaps)) / np.maximum(1, counts - 1)
    width_donors = [ids[counts[ids] > 1] for ids in donors]
    width_train = donor_matrix(width_donors, len(pairs))
    detail["width_donor_forests"] = ["|".join(pairs.forest.iloc[ids]) for ids in width_donors]
    width_forecast = width_train @ abs(gaps)
    other_forecast = width_train @ alternative
    detail["width_predicted"] = width_forecast
    detail["width_other_pairs"] = other_forecast
    detail["width_gain_pp"] = 100 * (abs(abs(observed) - other_forecast)
                                    - abs(abs(observed) - width_forecast))
    detail.loc[detail.width_donor_forests == "", ["width_predicted", "width_other_pairs", "width_gain_pp"]] = np.nan

    null = {}
    if draws is not None:
        # Use the same generated species/forest observation in every comparison that shares it.
        weights = 1 / detail.groupby("forest").forest.transform("size").to_numpy() / detail.forest.nunique()
        rank, signed = [], []
        for batch in np.array_split(draws, 25, axis=1):
            gaps_b = batch[left] - batch[right]
            obs, pred = gaps_b[targets], train @ gaps_b
            rank.extend(100 * (weights @ rank_score(obs, pred)))
            signed.extend(100 * (weights @ (abs(obs) - abs(obs - pred))))
        null = {"rank_pct": np.array(rank), "signed_gain_pp": np.array(signed)}
    return detail, null


def summarize(detail):
    if detail.empty:
        return dict(forests=0, species=0, pairs=0, pair_forests=0, width_pair_forests=0)
    metrics = detail.assign(rank_pct=100 * detail.rank_score,
                            signed_mae_pp=100 * abs(detail.observed - detail.predicted),
                            zero_mae_pp=100 * abs(detail.observed),
                            width_mae_pp=100 * abs(abs(detail.observed) - detail.width_predicted),
                            other_width_mae_pp=100 * abs(abs(detail.observed) - detail.width_other_pairs))
    columns = ["rank_pct", "signed_gain_pp", "signed_mae_pp", "zero_mae_pp", "width_gain_pp",
               "width_mae_pp", "other_width_mae_pp"]
    avg = metrics.groupby("forest")[columns].mean().mean()
    return dict(forests=detail.forest.nunique(), species=len(set(detail.a) | set(detail.b)),
                pairs=len(detail[["a", "b"]].drop_duplicates()), pair_forests=len(detail),
                ties=(detail.rank_score == .5).sum(), width_pair_forests=detail.width_gain_pp.count(), **avg)


def main():
    field, ages = field_roster()
    bm = kernels(ages)[0]
    scores, tests, details, by_forest = [], [], [], []
    for method, original in field.groupby("method"):
        panel = original.reset_index(drop=True)
        settings = {"primary": panel, "minimum10": panel[panel.low + panel.high >= 10],
                    "exclude_focal": panel}
        settings.update({"omit_" + site: panel[panel.forest != site] for site in panel.forest.unique()})
        for setting, data in settings.items():
            draws = bm_draws(panel, bm, method) if setting == "primary" else None
            detail, null = evaluate(data.reset_index(drop=True), setting == "exclude_focal", draws)
            score = summarize(detail)
            scores.append(dict(method=method, setting=setting, **score))
            if setting != "primary":
                continue
            details.append(detail.assign(method=method))
            for forest, group in detail.groupby("forest"):
                by_forest.append(dict(method=method, forest=forest, **summarize(group)))
            for metric, sims in null.items():
                assert len(sims) == N_SIM and np.isfinite(sims).all()
                lo, hi = np.quantile(sims, [.025, .975])
                tests.append(dict(method=method, metric=metric, observed=score[metric],
                                  bm_mean=sims.mean(), bm_lower=lo, bm_upper=hi,
                                  p_upper=(1 + (sims >= score[metric] - 1e-12).sum()) / (1 + N_SIM)))
    tests = pd.DataFrame(tests)
    tests["p_holm"] = holm(tests.p_upper)
    for name, table in [("predictions", pd.concat(details)), ("by_forest", pd.DataFrame(by_forest)),
                        ("scores", pd.DataFrame(scores)), ("bm_comparison", tests)]:
        table.to_csv(HERE / (name + ".csv"), index=False, float_format="%.12g")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
