"""Prospectively specified held-landscape, held-night and held-tower tests."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from threadpoolctl import threadpool_limits

OUT = Path(__file__).resolve().parent
BASE = ["all_files", "own", "others", "elapsed"]


def matrix(frame, exposure, controls=None):
    columns = (BASE if controls is None else controls) + [exposure]
    x = frame[columns].to_numpy(float, copy=True)
    for j, column in enumerate(columns):
        if column != "elapsed":
            x[:, j] = np.log1p(x[:, j])
    return x


def fit(x, y, w, absolute=False):
    """Return coefficients and intercept on the original transformed scale."""
    center = w @ x if absolute else np.zeros(x.shape[1])
    z = x - center
    scale = np.sqrt(w @ (z ** 2))
    constant = scale < 1e-10
    scale[constant] = 1
    z = z / scale
    z[:, constant] = 0
    penalty = np.full(z.shape[1], 0.02)
    if absolute:
        z = np.column_stack([z, np.ones(len(z))])
        penalty = np.append(penalty, 0)

    def objective(b):
        score = z @ b
        loss = w @ np.logaddexp(0, (1 - 2 * y) * score)
        return loss + 0.5 * penalty @ (b*b), z.T @ (w * (expit(score)-y)) + penalty*b

    result = minimize(objective, np.zeros(z.shape[1]), jac=True, method="L-BFGS-B",
                      options={"ftol": 1e-14, "gtol": 1e-9, "maxiter": 250})
    if not result.success and np.max(np.abs(result.jac)) > 1e-7:
        raise RuntimeError(result.message)
    b = result.x[:x.shape[1]] / scale
    return b, float(result.x[-1] - center @ b) if absolute else 0.


class Matched:
    def __init__(self, frame, exposure, controls=None):
        differences, sets = [], []
        for (_, species), d in frame.groupby(["block", "species"], sort=False):
            if d.buzz.nunique() != 2:
                continue
            x = matrix(d, exposure, controls)
            pos = d.buzz.to_numpy() == 1
            diff = (x[pos, None, :] - x[None, ~pos, :]).reshape(-1, x.shape[1])
            differences.append(diff)
            first = d.iloc[0]
            sets.append(dict(night=first.night, layer=first.layer, site=first.site,
                             species=species, block=first.block, cases=pos.sum(), events=len(d),
                             pairs=len(diff), varying=np.max(np.abs(diff[:, -1])) > 1e-9))
        self.sets = pd.DataFrame(sets)
        self.diff = np.vstack(differences)
        self.group = np.repeat(np.arange(len(sets)), self.sets.pairs)

    def select(self, take=None):
        sets = self.sets if take is None else self.sets.loc[take]
        if sets.empty:
            return None
        # Each matched species-block contributes equally within its night.
        weights = 1 / (sets.night.nunique() * sets.groupby("night").night.transform("size") * sets.pairs)
        row_weights = weights.reindex(np.arange(len(self.sets)), fill_value=0).to_numpy()[self.group]
        selected = row_weights > 0
        assert np.isclose(row_weights.sum(), 1)
        return self.diff[selected], np.ones(selected.sum()), row_weights[selected], sets


def train(data, absolute=False):
    x, y, w = data[:3]
    return fit(x[:, :-1], y, w, absolute), fit(x, y, w, absolute)


def predict(data, models):
    x, y, w = data[:3]
    (b0, a0), (b1, a1) = models
    baseline = a0 + x[:, :-1] @ b0
    full = a1 + x @ b1
    ablated = a1 + x[:, :-1] @ b1[:-1]

    def loss(eta):
        return w @ np.logaddexp(0, (1 - 2 * y) * eta)

    return dict(base=loss(baseline), extended=loss(full),
                gain=loss(baseline)-loss(full), exposure_contribution=loss(ablated)-loss(full),
                exposure_coefficient=b1[-1])


def describe(sets):
    return dict(sets=len(sets), varying_sets=int(sets.varying.sum()),
                nights=sets.night.nunique(), taxa=sets.species.nunique(),
                sites=sets.site.nunique(), events=int(sets.events.sum()), buzz=int(sets.cases.sum()),
                pairs=int(sets.pairs.sum()))


def absolute_data(df, exposure, balanced=False):
    weights = (1 / df.groupby("species").species.transform("size").to_numpy() if balanced
               else np.ones(len(df)))
    return matrix(df, exposure), df.buzz.to_numpy(), weights/weights.sum()


def evaluate(frames, scenario, exposure, matched, absolute, coverage, influence):
    panels = {place: Matched(f, exposure) for place, f in frames.items()}
    for place, panel in panels.items():
        other = next(s for s in panels if s != place)
        donor = panel.select()
        models = train(donor)
        target = panels[other].select()
        matched.append(dict(scenario=scenario, validation="other_landscape", train=place,
                            target=other, **describe(target[3]), **predict(target, models)))
        f, t = frames[place], frames[other]
        for species in [False, True]:
            ad = absolute_data(f, exposure)
            at = absolute_data(t, exposure, species)
            absolute.append(dict(scenario=scenario, train=place, target=other,
                                 weighting="species" if species else "records", events=len(t),
                                 buzz=t.buzz.sum(), taxa=t.species.nunique(), nights=t.night.nunique(),
                                 exposure_positive=t[exposure].gt(1e-9).sum(),
                                 **predict(at, train(ad, True))))
        for layer, g in panel.sets.groupby("layer"):
            coverage.append(dict(scenario=scenario, landscape=place, layer=layer, **describe(g)))
        if scenario != "exact_60_overlap":
            continue
        for level in (["night", "site"] if place == "Nouragues" else ["night"]):
            for unit in panel.sets[level].unique():
                held = panel.sets[level] == unit
                fit_set, test_set = panel.select(~held), panel.select(held)
                if fit_set is None or test_set is None:
                    continue
                model = train(fit_set)
                matched.append(dict(scenario=scenario, validation="held_"+level, train=place,
                                    target=unit, **describe(test_set[3]), **predict(test_set, model)))
        if place == "Nouragues":
            for layer in panel.sets.layer.unique():
                held = panel.sets.layer == layer
                for unit in panel.sets.loc[held, "night"].unique():
                    same_night = panel.sets.night == unit
                    fit_set, test_set = panel.select(held & ~same_night), panel.select(held & same_night)
                    matched.append(dict(scenario=scenario, validation="held_night_"+layer,
                                        train=place, target=unit, **describe(test_set[3]),
                                        **predict(test_set, train(fit_set))))
        for value in ["all"] + sorted(panel.sets.layer.unique().tolist()):
            subset = donor if value == "all" else panel.select(panel.sets.layer == value)
            m = train(subset)
            influence.append(dict(landscape=place, layer=value, **describe(subset[3]),
                                  **predict(subset, m)))


def main():
    f = pd.read_csv(OUT/"pass_features.csv.gz", dtype={"file": str})
    matched, absolute, coverage, influence = [], [], [], []
    cases = [(n, "exact", "overlap") for n in (60, 30, 120)]
    cases += [(60, "exact", "proximity")]
    cases += [(60, r, "overlap") for r in ("with_complex", "exact_FMQCF", "complex_FMQCF")]
    for seconds, roster, exposure in cases:
        frames = {}
        for place in ["Nouragues", "Sabah"]:
            choice = "exact" if place == "Nouragues" else roster
            frames[place] = f[(f.landscape == place) & (f.seconds == seconds) & (f.roster == choice)]
        evaluate(frames, f"{roster}_{seconds}_{exposure}", exposure, matched, absolute, coverage, influence)
    for name, rows in [("matched_scores", matched), ("pass_scores", absolute),
                       ("matched_coverage", coverage), ("local_fits", influence)]:
        pd.DataFrame(rows).to_csv(OUT/(name+".csv"), index=False, float_format="%.10g")


if __name__ == "__main__":
    with threadpool_limits(1):
        main()
