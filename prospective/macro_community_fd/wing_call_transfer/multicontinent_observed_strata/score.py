"""Predict between-species differences in stratum use on a held-out continent."""
from pathlib import Path
from itertools import combinations

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
MASS = ["mass_g_physical"]
WING = MASS + ["WL_N_m2", "AR"]
DIET = WING + ["dphy_plant", "dphy_invertebrate"]
ALL = DIET + ["PF", "duration", "Band"]
MODELS = {"base": MASS, "wing": WING, "wing_diet": DIET, "wing_diet_call": ALL}
GROUP = ["threshold", "method", "roster", "continent"]
tree = np.load(ROOT / "phylogeny.npz", allow_pickle=False)
tip = {name: i for i, name in enumerate(tree["names"])}
cov = tree["cov"]


def read_records():
    data = pd.read_csv(ROOT / "records.csv").merge(
        pd.read_csv(ROOT / "traits.csv"), on="species", validate="many_to_one")
    data["panel"] = data.study + "/" + data.context
    data["tip"] = data.species.map(tip)
    is_rate = data.unit.eq("calls_per_night")
    assert (data.loc[is_rate, ["upper", "lower"]] > 0).all().all()
    offset = (~is_rate).astype(float) * 0.5
    data["log_ratio"] = np.log((data.upper + offset) / (data.lower + offset))
    for col in WING + ["PF", "duration", "Band"]:
        assert (data[col].dropna() > 0).all()
        data[col] = np.log(data[col])
    return data


def predict(train, test, features):
    # Panel intercepts absorb the common effort ratio in each training panel.
    unique = train.drop_duplicates("species")[features]
    center, scale = unique.mean(), unique.std(ddof=0).replace(0, 1)
    z = ((train[features] - center) / scale).to_numpy()
    znew = ((test[features] - center) / scale).to_numpy()
    panels = pd.get_dummies(train.panel, dtype=float).to_numpy()
    ids, new = train.tip.to_numpy(int), test.tip.to_numpy(int)
    x = np.column_stack((panels, z))
    v = cov[np.ix_(ids, ids)] + np.eye(len(train))
    vi_x = np.linalg.solve(v, x)
    y = train.log_ratio.to_numpy()
    penalty = np.diag([0.] * panels.shape[1] + [1.] * len(features))
    coef = np.linalg.solve(x.T @ vi_x + penalty, vi_x.T @ y)
    species_residual = np.linalg.solve(v, y - x @ coef)
    return znew @ coef[-len(features):] + cov[np.ix_(new, ids)] @ species_residual


def run(inside_acoustic=False):
    data = read_records()
    if inside_acoustic:
        data = data[data.method.eq("acoustic") & ~data.above_canopy]
    panels, predictions, coverage = [], [], []
    for threshold in [5, 10]:
        eligible = (data.lower + data.upper >= threshold) | data.unit.eq("calls_per_night")
        for method, raw in data[eligible].groupby("method"):
            for roster, features in [("wing_diet", DIET), ("with_call", ALL)]:
                full = raw.dropna(subset=features + ["tip"])
                for continent in sorted(raw.continent.unique()):
                    held = full[full.continent == continent]
                    test = held[held.groupby("panel").species.transform("size") >= 3]
                    other = full[(full.continent != continent) & ~full.species.isin(held.species)]
                    train = other[other.groupby("panel").species.transform("size") >= 2]
                    assert not set(test.species) & set(train.species)
                    key = dict(zip(GROUP, [threshold, method, roster, continent]))
                    ready = len(test) > 0 and train.species.nunique() >= 3
                    coverage.append(dict(**key, eligible_species=held.species.nunique(),
                                         test_species=test.species.nunique(), test_panels=test.panel.nunique(),
                                         training_species=train.species.nunique(), training_panels=train.panel.nunique(),
                                         scored=ready))
                    if not ready:
                        continue
                    for model, cols in MODELS.items():
                        if not set(cols).issubset(features):
                            continue
                        fit = test.assign(prediction=predict(train, test, cols))
                        for (landscape, study, context), panel in fit.groupby(["landscape", "study", "context"]):
                            label = dict(**key, model=model, landscape=landscape, study=study, context=context)
                            err = (panel.prediction - panel.log_ratio).to_numpy()
                            mse = 2 * err.var(ddof=1)
                            # Independent identity check: enumerate each unordered pair directly.
                            observed = panel.log_ratio.to_numpy()
                            pred = panel.prediction.to_numpy()
                            pairs = list(combinations(range(len(err)), 2))
                            direct = np.mean([((pred[i]-pred[j])-(observed[i]-observed[j]))**2
                                              for i, j in pairs])
                            assert np.isclose(mse, direct, atol=1e-10)
                            panels.append(dict(**label, n_species=len(err), pair_mse=mse))
                            predictions.extend(dict(**label, species=r.species, observed=r.log_ratio,
                                                    predicted=r.prediction) for r in panel.itertuples())
    prefix = "inside_acoustic_" if inside_acoustic else ""
    pd.DataFrame(coverage).to_csv(ROOT / (prefix + "coverage.csv"), index=False)
    if not panels:
        return
    frame = pd.DataFrame(panels)
    # Equal weight at each successive level. Methods never share a fitted model.
    levels = GROUP + ["model", "landscape", "study"]
    study = frame.groupby(levels).pair_mse.mean()
    landscape = study.groupby(level=levels[:-1]).mean()
    scores = landscape.groupby(level=levels[:-2]).mean().unstack().reindex(columns=MODELS)
    for model in MODELS:
        if model != "base":
            scores["gain_" + model + "_vs_base_pct"] = (1 - scores[model] / scores.base) * 100
    for name, df in [("panel_scores", frame),
                     ("species_predictions", pd.DataFrame(predictions)), ("continent_scores", scores.reset_index())]:
        df.to_csv(ROOT / (prefix + name + ".csv"), index=False, float_format="%.10g")


if __name__ == "__main__":
    run()
    run(inside_acoustic=True)
