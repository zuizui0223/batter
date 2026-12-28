"""Leave out a forest and all its evaluated species when predicting vertical overlap."""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
TRAITS = ["AR", "WL_N_m2", "PF", "duration", "Band"]
MODELS = {
    "mean": [], "horizontal_phylogeny": ["log_age", "range_d", "climate_d10"],
    "add_wings": ["log_age", "range_d", "climate_d10", "wing"],
    "add_calls": ["log_age", "range_d", "climate_d10", "call"],
    "add_both": ["log_age", "range_d", "climate_d10", "wing", "call"],
    "interactions": ["log_age", "range_d", "climate_d10", "wing", "call",
                     "range_wing", "climate_wing", "range_call", "climate_call"],
}


def names(pairs):
    return set(pairs.a) | set(pairs.b)


def enrich(rows, log_traits, scale):
    frame = rows.copy()
    frame["log_age"] = np.log1p(frame.age_ma)
    for label, columns in [("wing", TRAITS[:2]), ("call", TRAITS[2:])]:
        active = [c for c in columns if scale[c] > 1e-10]
        if active:
            diff = (log_traits.loc[frame.a, active].to_numpy() - log_traits.loc[frame.b, active].to_numpy()) / scale[active].to_numpy()
            frame[label] = np.sqrt(np.mean(diff ** 2, axis=1))
        else:
            frame[label] = 0.
        frame["range_" + label] = frame.range_d * frame[label]
        frame["climate_" + label] = frame.climate_d10 * frame[label]
    return frame


def predict(train, test, cols):
    weights = 1 / train.groupby("forest").forest.transform("size").to_numpy()
    y = train.vertical_d.to_numpy()
    intercept = np.average(y, weights=weights)
    if not cols:
        return np.full(len(test), intercept)
    x = train[cols].to_numpy()
    center = np.average(x, axis=0, weights=weights)
    sd = np.sqrt(np.average((x-center)**2, axis=0, weights=weights))
    keep = sd > 1e-10
    x = (x[:, keep] - center[keep]) / sd[keep]
    beta = np.linalg.solve(x.T @ (weights[:,None]*x) + np.eye(x.shape[1]), x.T @ (weights*(y-intercept)))
    transformed = (test[cols].to_numpy()[:, keep] - center[keep]) / sd[keep]
    return np.clip(intercept + transformed @ beta, 0, 1)


def main():
    pairs = pd.read_csv(HERE / "forest_pairs.csv")
    traits = pd.read_csv(HERE.parent / "traits.csv").set_index("species", verify_integrity=True)[TRAITS]
    traits = np.log(traits.where(traits > 0)).dropna()
    coverage, predictions = [], []
    for method, panel in pairs.groupby("method"):
        complete = panel[panel.a.isin(traits.index) & panel.b.isin(traits.index)]
        for forest, target in panel.groupby("forest"):
            test = complete[complete.forest == forest].copy()
            held = names(test)
            train = complete[(complete.forest != forest) & ~complete.a.isin(held) & ~complete.b.isin(held)].copy()
            known = names(train)
            assert not (known & held) and forest not in set(train.forest)
            eligible = len(held) >= 2 and len(known) >= 3 and train.forest.nunique() >= 2
            coverage.append(dict(method=method, forest=forest, available_pairs=len(target), test_pairs=len(test),
                                 test_species=len(held), training_forests=train.forest.nunique(), training_species=len(known),
                                 training_pairs=len(train), eligible=eligible, test_names="|".join(sorted(held)),
                                 training_names="|".join(sorted(known))))
            if not eligible:
                continue
            scale = traits.loc[sorted(known)].std(ddof=0)
            train, test = enrich(train, traits, scale), enrich(test, traits, scale)
            table = test[["method", "forest", "a", "b", "vertical_d"]].copy()
            for model, columns in MODELS.items():
                table[model] = predict(train, test, columns)
            predictions.append(table)
    pd.DataFrame(coverage).to_csv(HERE / "trait_coverage.csv", index=False)
    forecasts = pd.concat(predictions, ignore_index=True)
    forecasts.to_csv(HERE / "trait_predictions.csv", index=False, float_format="%.12g")
    scores = []
    for (method, forest), sub in forecasts.groupby(["method", "forest"]):
        scores.append(dict(method=method, forest=forest, pairs=len(sub),
                           **{m: (sub[m]-sub.vertical_d).abs().mean() for m in MODELS}))
    pd.DataFrame(scores).to_csv(HERE/"trait_scores.csv", index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
