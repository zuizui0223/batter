"""Score predictions learned on separate continents against field foraging observations."""
from itertools import combinations
import numpy as np
import pandas as pd

from prepare import HERE, WING, CALL, DIET

MASS = ["adult_mass_g"]
MODELS = {"phylogeny": [], "mass": MASS, "wing": MASS + WING,
          "wing_diet": MASS + WING + DIET, "all": MASS + WING + DIET + CALL}
LABELS = ["endpoint", "wing_source", "roster", "train_strata", "threshold"]
PRED = "predicted_upper_score"


def held_records():
    m = pd.read_csv(HERE / "mangrove.csv")
    counts = m[["over4m", "above_to4m", "beside_open", "beside_surface", "inside"]]
    m["effort_filter"] = counts.sum(axis=1)
    m["observed"] = counts.iloc[:, :2].sum(axis=1) / m.effort_filter
    p = pd.read_csv(HERE / "pafuri.csv")
    assert np.allclose(p.filter(like="_pct").sum(axis=1), 100, atol=1.1)
    p = p.assign(observed=p.open_pct / 100, effort_filter=p.observations)
    t = pd.read_csv(HERE / "tracking.csv").assign(effort_filter=np.inf)
    t["observed"] = t["rank"]
    return {"Kimberley_above_crown": m.loc[m.foraging_eligible.eq(1)],
            "Pafuri_open_space": p, "Pafuri_tracked_height": t}


def fit(train, held, cols, cov):
    # Unpenalized study/context intercepts; no intercept is needed to rank a new landscape.
    panels = pd.get_dummies(train.panel, dtype=float).to_numpy()
    tr, te = train.tip.to_numpy(int), held.tip.to_numpy(int)
    unique = train.drop_duplicates("species")[cols]
    mu, sd = unique.mean(), unique.std(ddof=0).replace(0, 1)
    z = ((train[cols] - mu) / sd).to_numpy()
    target = ((held[cols] - mu) / sd).to_numpy()
    x = np.column_stack([panels, z])
    v = cov[np.ix_(tr, tr)] + np.eye(len(tr))
    vx = np.linalg.solve(v, x)
    penalty = np.diag([0.] * panels.shape[1] + [1.] * len(cols))
    beta = np.linalg.solve(x.T @ vx + penalty, vx.T @ train.y.to_numpy())
    residual = np.linalg.solve(v, train.y.to_numpy() - x @ beta)
    return target @ beta[panels.shape[1]:] + cov[np.ix_(te, tr)] @ residual


def concordance(group):
    outcomes = []
    for a, b in combinations(group.itertuples(), 2):
        delta = a.observed - b.observed
        if np.isclose(delta, 0):
            continue
        pred = getattr(a, PRED) - getattr(b, PRED)
        outcomes.append(0.5 if np.isclose(pred, 0, atol=1e-10) else float(pred * delta > 0))
    return len(outcomes), np.mean(outcomes) if outcomes else np.nan


def main():
    tree = np.load(HERE / "phylogeny.npz", allow_pickle=False)
    traits = pd.read_csv(HERE / "traits.csv").set_index("species")
    traits["tip"] = traits.index.map({s:i for i,s in enumerate(tree["names"])})
    regional = pd.read_csv(HERE / "regional_wings.csv").set_index("species")
    base = pd.read_csv(HERE / "acoustic_training.csv")
    rate = base.unit.eq("calls_per_night")
    correction = np.where(rate, 0, 0.5)
    base["y"] = np.log((base.upper + correction) / (base.lower + correction))
    base["panel"] = base.study + "/" + base.context
    endpoints = held_records()
    excluded = set(pd.concat(endpoints.values()).species.dropna())
    train = base.loc[~base.species.isin(excluded)].join(traits, on="species")
    assert not set(train.species) & excluded
    results, predictions, coverage = [], [], []
    for source in ["uniform", "regional"]:
        test_traits = traits.copy()
        if source == "regional":
            test_traits.update(regional[WING])
        for endpoint, obs in endpoints.items():
            raw = obs.join(test_traits, on="species")
            for threshold in [5, 10]:
                samples = train.loc[(train.upper + train.lower >= threshold) | train.unit.eq("calls_per_night")]
                field = raw.loc[raw.effort_filter >= threshold]
                for strata, mask in [("all", samples.above_canopy.notna()),
                                     ("inside", ~samples.above_canopy), ("above", samples.above_canopy)]:
                    for roster, features in [("wing_diet", MODELS["wing_diet"]), ("with_call", MODELS["all"])]:
                        tag = dict(zip(LABELS, [endpoint, source, roster, strata, threshold]))
                        training = samples.loc[mask].dropna(subset=features + ["tip"]).copy()
                        training = training[training.groupby("panel").species.transform("size") >= 2].copy()
                        held = field.dropna(subset=features + ["tip"]).copy()
                        cov_record = dict(**tag, test_source_rows=len(field), test_species=len(held),
                            train_species=training.species.nunique(), train_landscapes=training.landscape.nunique(),
                            train_continents=training.continent.nunique(), train_panels=training.panel.nunique())
                        coverage.append(cov_record)
                        if len(held) < 2 or training.species.nunique() < 5 or training.landscape.nunique() < 2:
                            continue
                        for frame in [training, held]:
                            for col in MASS + WING + [c for c in CALL if c in features]:
                                assert frame[col].gt(0).all()
                                frame[col] = np.log(frame[col])
                        for name, cols in MODELS.items():
                            if not set(cols).issubset(features):
                                continue
                            fit_rows = held.assign(**{PRED:fit(training, held, cols, tree["cov"])})
                            pairs, score = concordance(fit_rows)
                            predictions.extend(dict(**tag, model=name, species=r.species, observed=r.observed,
                                predicted_upper_score=getattr(r,PRED)) for r in fit_rows.itertuples())
                            results.append(dict(**cov_record, model=name, unequal_pairs=pairs, concordance=score))
    for name, rows in [("coverage",coverage), ("predictions",predictions), ("scores",results)]:
        pd.DataFrame(rows).to_csv(HERE / (name + ".csv"), index=False, float_format="%.12g")
    # Some historical Kimberley specimens catalogued as greyii were subsequently redetermined.
    # This taxon was never in training, so its omission only changes the held-out pair counts.
    scored = pd.DataFrame(predictions)
    certain = scored[scored.endpoint.eq('Kimberley_above_crown') & scored.species.ne('scotorepens_greyii')]
    sensitivity = []
    for key, group in certain.groupby(LABELS+['model']):
        pairs, accuracy = concordance(group)
        sensitivity.append(dict(zip(LABELS+['model'],key), test_species=len(group),
                                unequal_pairs=pairs, concordance=accuracy))
    pd.DataFrame(sensitivity).to_csv(HERE/'kimberley_taxonomy_sensitivity.csv',index=False,float_format='%.12g')


if __name__ == "__main__":
    main()
