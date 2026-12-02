"""Estimate chronological and cross-landscape predictive gains from prior heterospecific activity."""
from math import floor
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit

HERE = Path(__file__).resolve().parent
WINDOW = ["landscape", "station", "time"]
FACTORS = ["species", "station", "layer"]


def make_lags(panel, hours):
    panel = panel.copy()
    hourly = panel.hour.ge(0)
    offsets = panel.hour.clip(lower=0) + 24 * (hourly & panel.hour.lt(12)).astype(int)
    panel["time"] = panel.date + pd.to_timedelta(offsets, unit="h")
    keys = WINDOW + ["species"]
    previous = panel[keys + ["date", "low", "high"]].copy()
    layers = ["low", "high"]
    others = previous.groupby(WINDOW)[layers].transform("sum") - previous[layers]
    previous["self_contrast"] = np.log1p(previous.high) - np.log1p(previous.low)
    previous["other_contrast"] = np.log1p(others.high) - np.log1p(others.low)
    previous["self_total"] = np.log1p(previous.high + previous.low)
    previous["other_total"] = np.log1p(others.high + others.low)
    previous["time"] += pd.Timedelta(hours=hours)
    matched = panel.merge(previous.drop(columns=layers).rename(columns={"date":"prior_night"}),
                          on=keys, validate="one_to_one")
    delta_days = (matched.date - matched.prior_night).dt.days
    return matched.loc[delta_days.eq(hours // 24)].copy()


def endpoint_rows(lags, endpoint, threshold):
    if endpoint == "upper_fraction":
        rows = lags.assign(n=lags.high + lags.low, y_count=lags.high, layer="paired")
    else:
        frames = []
        for layer, sign in [("low", -1), ("high", 1)]:
            frames.append(lags.assign(n=lags[layer], y_count=lags["buzz_" + layer], layer=layer,
                                      other_contrast=sign * lags.other_contrast,
                                      self_contrast=sign * lags.self_contrast))
        rows = pd.concat(frames, ignore_index=True)
    rows = rows[rows.n.ge(threshold)].copy()
    rows["y"] = rows.y_count / rows.n
    assert rows.y.between(0, 1).all()
    return rows


def support(rows, dates, tree_names):
    n_train = floor(2 * len(dates) / 3)
    past = rows.date.isin(dates[:n_train])
    census = rows[past].groupby(FACTORS).agg(n_train=("date","size"), train_nights=("date","nunique"))
    census = census.join(rows[~past].groupby(FACTORS).size().rename("n_test"), how="outer").fillna(0)
    census = census.reset_index()
    census["admit_train"] = (census.n_train.ge(5) & census.train_nights.ge(3) &
                             census.species.isin(tree_names))
    # Training uses all supported past species even if none occur in the holdout.
    allowed = pd.MultiIndex.from_frame(census.loc[census.admit_train, FACTORS])
    keep = pd.MultiIndex.from_frame(rows[FACTORS]).isin(allowed)
    return rows[keep & past], rows[keep & ~past], census


def design(train, test, tree):
    together = pd.concat([train, test], ignore_index=True)
    species = sorted(train.species.unique())
    indices = [list(tree["names"]).index(s) for s in species]
    cov = tree["cov"][np.ix_(indices, indices)]
    phy = pd.get_dummies(together.species, dtype=float)[species].to_numpy() @ np.linalg.cholesky(cov)
    # Column order (including reference categories) is identical for training and test.
    cols = [np.ones((len(together), 1)), phy]
    station_layer = together.station + "/" + together.layer
    cols.append(pd.get_dummies(station_layer, dtype=float).to_numpy())
    if together.layer.nunique() > 1:
        cols.append(pd.get_dummies(together.species + "/" + together.layer, dtype=float).to_numpy())
    cols.append(together[["self_contrast", "self_total", "other_total"]].to_numpy())
    region = train.landscape.iat[0]
    if region == "Nouragues":
        angle = 2 * np.pi * together.hour / 24
    elif region == "Greensboro":
        angle = 2 * np.pi * together.date.dt.dayofyear / 365.25
    else:
        angle = None
    if angle is not None:
        cols.extend([np.sin(angle).to_numpy()[:, None], np.cos(angle).to_numpy()[:, None]])
    x = np.column_stack(cols)
    return x[:len(train)], x[len(train):]


def fit(x, y, w, offset):
    def objective(b):
        eta = x @ b + offset
        loss = w @ (np.logaddexp(0, eta) - y * eta) + 0.5 * (b[1:] @ b[1:])
        grad = x.T @ (w * (expit(eta) - y))
        grad[1:] += b[1:]
        return loss, grad
    result = minimize(objective, np.zeros(x.shape[1]), method="L-BFGS-B", jac=True,
                      options={"ftol":1e-14, "gtol":1e-8, "maxiter":2000})
    assert result.success and np.max(np.abs(result.jac)) < 1e-3, result.message
    return result.x


def score(train, test, tree, mode, slope=None):
    x, xt = design(train, test, tree)
    h, ht = train.other_contrast.to_numpy(), test.other_contrast.to_numpy()
    offset = 0 if slope is None else slope
    if mode == "local":
        x, xt = np.column_stack([x, h]), np.column_stack([xt, ht])
    weights = 1 / train.groupby("species").species.transform("size").to_numpy()
    weights *= len(train) / weights.sum()
    b = fit(x, train.y.to_numpy(), weights, offset * h)
    eta = xt @ b + offset * ht
    loss = np.logaddexp(0, eta) - test.y.to_numpy() * eta
    return loss, (b[-1] if mode == "local" else offset)


def main(folder):
    panel = pd.read_csv(folder / "paired_windows.csv.gz", parse_dates=["date"])
    tree = np.load(HERE.parent / "phylogeny.npz", allow_pickle=False)
    cells, census_rows, results, by_species, by_date = {}, [], [], [], []
    for landscape, frame in panel.groupby("landscape"):
        for hours in ([24, 1] if landscape == "Nouragues" else [24]):
            lags = make_lags(frame, hours)
            dates = sorted(lags.date.unique())
            for endpoint in (["upper_fraction", "buzz_fraction"] if hours == 1 else ["upper_fraction"]):
                for cutoff in [1, 5]:
                    rows = endpoint_rows(lags, endpoint, cutoff)
                    train, test, census = support(rows, dates, tree["names"])
                    key = (landscape, hours, endpoint, cutoff)
                    tag = dict(zip(["landscape", "lag_hours", "endpoint", "cutoff"], key))
                    census_rows.append(census.assign(**tag))
                    n0 = floor(2 * len(dates) / 3)
                    tag.update(paired_lag_windows=lags[WINDOW].drop_duplicates().shape[0], eligible_nights=len(dates),
                               first_holdout_night=str(pd.Timestamp(dates[n0]).date()), train_n=len(train), test_n=len(test),
                               train_dates=train.date.nunique(), test_dates=test.date.nunique(), test_species=test.species.nunique(),
                               test_detections=int(test.n.sum()))
                    if train.empty or test.empty:
                        results.append(dict(**tag, mode="unsupported"))
                        continue
                    base, _ = score(train, test, tree, "baseline")
                    local, beta = score(train, test, tree, "local")
                    cells[key] = (train, test, base, local, beta, tag)

    for (landscape, hours, endpoint, cutoff), (train, test, base, local, beta, tag) in cells.items():
        models = [("local", local, beta)]
        if hours == 24 and endpoint == "upper_fraction":
            for (other, h, e, c), (_, _, _, _, source_beta, _) in cells.items():
                if (h, e, c) == (hours, endpoint, cutoff) and other != landscape:
                    loss, _ = score(train, test, tree, "external", source_beta)
                    models.append(("slope_from_" + other, loss, source_beta))
        for mode, loss, coef in models:
            scores = test[["species", "station", "layer", "date"]].assign(baseline_loss=base, model_loss=loss,
                                                                            gain=base-loss)
            per_sp = scores.groupby("species")[["baseline_loss", "model_loss", "gain"]].mean()
            # Dates summarize temporal sensitivity; species may differ by date.
            per_day = scores.groupby(["date", "species"]).gain.mean().groupby(level="date").mean()
            results.append(dict(**tag, mode=mode, slope=coef, baseline_loss=per_sp.baseline_loss.mean(),
                                model_loss=per_sp.model_loss.mean(), gain=per_sp.gain.mean(),
                                positive_species=int(per_sp.gain.gt(0).sum()),
                                positive_dates=int(per_day.gt(0).sum())))
            by_species.append(per_sp.assign(n=scores.groupby("species").size()).reset_index().assign(**tag, mode=mode))
            by_date.append(per_day.rename("gain").reset_index().assign(**tag, mode=mode))
    for name, frame in [("scores", pd.DataFrame(results)), ("support", pd.concat(census_rows)),
                        ("species_scores", pd.concat(by_species)), ("date_scores", pd.concat(by_date))]:
        frame.to_csv(folder / (name + ".csv"), index=False, float_format="%.12g")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=HERE)
    main(parser.parse_args().folder)
