"""Forest-held-out contrasts of recorded captures; no local structure is imputed."""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
WING = ["mass", "aspect", "loading"]
CALL = WING + ["log_PF", "log_duration", "log_band"]


def predict(train, test, features, covariance, ratio):
    unique = train.drop_duplicates("id")[features]
    scale = unique.std(ddof=0).replace(0, 1)
    x = ((train[features] - unique.mean()) / scale).to_numpy()
    xt = ((test[features] - unique.mean()) / scale).to_numpy()
    intercepts = pd.get_dummies(train.panel, dtype=float).to_numpy()
    design = np.column_stack([intercepts, x])
    kernel = ratio * covariance.loc[train.id, train.id].to_numpy()
    noise = np.eye(len(train))
    inverse_design = np.linalg.solve(kernel + noise, design)
    penalty = np.diag([0.] * intercepts.shape[1] + [1.] * len(features))
    beta = np.linalg.solve(design.T @ inverse_design + penalty, inverse_design.T @ train.y)
    residual = np.linalg.solve(kernel + noise, train.y - design @ beta)
    # The unknown held-out panel intercept cancels in species-pair contrasts.
    return xt @ beta[-len(features):] + ratio * covariance.loc[test.id, train.id].to_numpy() @ residual


def score(data, covariance):
    results = []
    for minimum in (5, 10):
        for roster, columns in [("wing", WING), ("wing_call", CALL)]:
            cohort = data.loc[data.lower + data.upper >= minimum].dropna(subset=columns)
            for forest in sorted(cohort.landscape.unique()):
                train = cohort[(cohort.landscape != forest) & (cohort.study != "Peters")]
                for panel, test in cohort[cohort.landscape == forest].groupby("panel"):
                    info = dict(minimum=minimum, roster=roster, landscape=forest, panel=panel,
                                train_species=train.id.nunique(), test_species=len(test),
                                shared=len(set(train.id) & set(test.id)))
                    if len(test) < 3 or train.id.nunique() < 3:
                        results.append({**info, "status": "insufficient"})
                        continue
                    i, j = np.asarray(list(combinations(range(len(test)), 2))).T
                    obs = test.y.to_numpy()[i] - test.y.to_numpy()[j]
                    for ratio in (0.25, 1., 4.):
                        for name, features in [("base", ["mass"]), ("wing", WING), ("wing_call", CALL)]:
                            if name == "wing_call" and roster == "wing":
                                continue
                            predictions = predict(train, test, features, covariance, ratio)
                            diff = predictions[i] - predictions[j]
                            results.append({**info, "status": "scored", "ratio": ratio, "model": name,
                                            "pairs": len(i), "mse": np.mean((obs - diff)**2)})
    return pd.DataFrame(results)


if __name__ == "__main__":
    with np.load(ROOT.parent / "work/v55b_global/macro_fd_v55b_phylo.npz") as archive:
        names = archive["names"]
        cov = pd.DataFrame(archive["cov"], index=names, columns=names)
    data = pd.read_csv(ROOT / "species_context.csv").query("in_tree").copy()
    assert not data.duplicated(["study", "context", "id"]).any()
    for target, source in zip(WING, ["mass_g_physical", "AR", "WL_N_m2"]):
        data[target] = np.log(data[source])
    data["panel"] = data.study + "/" + data.context
    data["y"] = np.log((data.upper + .5) / (data.lower + .5))
    scores = score(data, cov)
    scores.to_csv(ROOT / "panel_scores.csv", index=False)
    scored = scores[scores.status == "scored"].copy()
    scored["study"] = scored.panel.str.split("/").str[0]
    levels = ["minimum", "roster", "landscape", "ratio", "model"]
    means = scored.groupby(levels + ["study"]).mse.mean().groupby(levels).mean()
    result = means.unstack("model")
    result["wing_gain_pct"] = 100 * (1 - result.wing / result.base)
    result["call_gain_over_wing_pct"] = 100 * (1 - result.wing_call / result.wing)
    result.to_csv(ROOT / "landscape_scores.csv")
    print(result.xs((5,1.), level=("minimum","ratio")).round(3).to_string())
