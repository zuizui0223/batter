"""Predict joint forest-height and opening use using geographically separate training sources."""
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit, logit

ROOT = Path(__file__).resolve().parent
PREVIOUS = ROOT.parent / "multicontinent_strata_profiles"
sys.path.insert(0, str(PREVIOUS))
import score
from belarus import CODES, LEVELS, STRUCTURES

MASS = ["mass_g_physical"]
FEATURES = MASS + ["AR", "dphy_plant", "dphy_invertebrate", "PF", "duration", "Band"]
PHYSICAL = ["mass_g_physical", "AR", "PF", "duration", "Band"]
CELLS = [structure + "_" + level for structure in STRUCTURES for level in LEVELS]
MODELS = ["height_base", "height_traits", "common_gap", "gap_base", "gap_traits"]


def species_key(names):
    return names.str.lower().str.replace(" ", "_")


def with_traits(regional):
    df = pd.read_csv(ROOT / "traits.csv").set_index("species")
    if regional:
        local = pd.read_csv(PREVIOUS / "regional_aspect.csv").set_index("species")
        df.update(local)
    df[PHYSICAL] = np.log(df[PHYSICAL])
    with np.load(ROOT / "phylogeny.npz") as trees:
        df["tip"] = df.index.map(dict(zip(trees["names"], range(len(trees["names"])))))
        kernel = trees["cov"].copy()
    return df.dropna(subset=FEATURES + ["tip"]), kernel


def design(train, test, cols, kernel):
    tips = train.tip.to_numpy(int)
    factor = np.linalg.cholesky(kernel[np.ix_(tips, tips)])
    mu = train[cols].mean()
    sd = train[cols].std(ddof=0).replace(0, 1)

    def matrix(frame):
        cross_kernel = kernel[np.ix_(frame.tip.to_numpy(int), tips)]
        return np.column_stack([np.ones(len(frame)), (frame[cols] - mu) / sd,
                                np.linalg.solve(factor, cross_kernel.T).T])

    return matrix(train), matrix(test)


def gap_probability(train, test, cols, kernel):
    x, z = design(train, test, cols, kernel)
    y = (train.gap_low / (train.gap_low + train.closed_low)).to_numpy()

    def loss(beta):
        eta = x @ beta
        penalty = beta.copy()
        penalty[0] = 0
        return (np.sum(np.logaddexp(0, eta) - y * eta) + penalty @ penalty / 2,
                x.T @ (expit(eta) - y) + penalty)

    fit = minimize(loss, np.zeros(x.shape[1]), jac=True, method="BFGS", options={"gtol": 1e-8})
    assert np.max(np.abs(fit.jac)) < 1e-6
    return expit(z @ fit.x)


def height_prob(train, test, features, kernel):
    # The ancestral-height fit uses the previously published three-category likelihood.
    return np.exp(score.predict(train, test, features, kernel, test_log_effort=np.zeros(3)))


def metrics(counts, probs):
    assert (counts.sum(1) > 0).all() and np.allclose(probs.sum(1), 1)
    log_p = np.log(probs)
    residual = np.log(counts + .5) - log_p
    residual -= residual.mean(axis=1, keepdims=True)
    return dict(pair_clr_mse=2 * residual.var(axis=0, ddof=1).mean(),
                log_loss=-(counts / counts.sum(axis=1, keepdims=True) * log_p).sum(1).mean())


def matched_counts(nights):
    counts = nights.groupby(["structure", "height"])[list(CODES)].sum().T.rename(index=CODES)
    counts = counts.reindex(columns=pd.MultiIndex.from_product([STRUCTURES, LEVELS]))
    counts.columns = CELLS
    return counts


def joint_probabilities(train_height, swiss, test, kernel, mode):
    height_base = height_prob(train_height, test, MASS, kernel)
    height_traits = height_prob(train_height, test, FEATURES, kernel)
    gap = {model: [] for model in MODELS}
    train_sizes = []
    for name in test.index:
        excluded = test.index if mode == "exclude_all_test" else [name]
        train = swiss[~swiss.index.isin(excluded)]
        train_sizes.append(len(train))
        if len(train) < 3:
            return {}, min(train_sizes)
        one = test.loc[[name]]
        gap["height_base"].append(.5)
        gap["height_traits"].append(.5)
        gap["common_gap"].append((train.gap_low / (train.gap_low + train.closed_low)).mean())
        for label, cols in [("gap_base", MASS), ("gap_traits", FEATURES)]:
            gap[label].append(gap_probability(train, one, cols, kernel)[0])
    pred = {}
    for model, p in gap.items():
        h = height_base if model == "height_base" else height_traits
        g = np.array(p)[:, None]
        pred[model] = np.column_stack([h * (1 - g), h * g])
    return pred, min(train_sizes)


def structure_contrast(frame):
    return np.log((frame.edge_high + .5) / (frame.edge_low + .5)) - np.log(
        (frame.primary_high + .5) / (frame.primary_low + .5))


def contrast_validation(source, target, kernel):
    rows, predictions = [], []
    for each in [1, 5]:
        def eligible(frame):
            inside = frame.primary_low + frame.primary_high
            opening = frame.edge_low + frame.edge_high
            return frame[(inside >= each) & (opening >= each) & (inside + opening >= 5)]
        train, test = eligible(source), eligible(target)
        assert set(train.index).isdisjoint(test.index)
        y, observed = structure_contrast(train).to_numpy(), structure_contrast(test).to_numpy()
        for model, cols in [("zero", []), ("base", MASS), ("traits", FEATURES)]:
            key = dict(min_each=each, model=model, train=len(train), test=len(test))
            if min(len(train), len(test)) < 3:
                rows.append(key)
                continue
            prediction = np.zeros(len(test))
            if cols:
                x, z = design(train, test, cols, kernel)
                penalty = np.eye(x.shape[1])
                penalty[0, 0] = 0
                prediction = z @ np.linalg.solve(x.T @ x + penalty, x.T @ y)
            residual = observed - prediction
            pair_mse = np.mean([(residual[i] - residual[j]) ** 2
                                for i, j in combinations(range(len(residual)), 2)])
            rows.append(dict(**key, pair_mse=pair_mse, mse=np.mean(residual**2)))
            predictions.extend(dict(**key, species=name, observed=v, predicted=f)
                               for name, v, f in zip(test.index, observed, prediction))
    return rows, predictions


def main():
    eu, kernel = with_traits(False)
    br, _ = with_traits(True)
    old = pd.read_csv(PREVIOUS / "profiles.csv").query("forest=='Amana'").set_index("species")
    brazil = old.join(br, how="inner")
    swiss_raw = pd.read_csv(ROOT / "swiss.csv").query("exact")
    swiss = swiss_raw.set_index(species_key(swiss_raw.taxon)).join(eu, how="inner")
    nights = pd.read_csv(PREVIOUS / "belarus_matched_nights.csv")
    assert len(nights) == 42 and nights.date.nunique() == 7
    target = matched_counts(nights).join(eu, how="inner")
    results, predictions, swiss_results, audit = [], [], [], []
    for cutoff in [5, 10]:
        train = brazil[brazil[score.LAYERS].sum(axis=1) >= cutoff]
        assert len(train) == (7 if cutoff == 5 else 6)
        gap_train = swiss[(swiss.gap_low + swiss.closed_low) >= cutoff]
        test = target[target[CELLS].sum(axis=1) >= cutoff]
        assert set(train.index).isdisjoint(test.index)
        for label, frame in [("Amana", train), ("Swiss_gap", gap_train), ("Belarus", test)]:
            audit.extend(dict(threshold=cutoff, source=label, species=species,
                              plant=row.dphy_plant, invertebrate=row.dphy_invertebrate)
                         for species, row in frame.iterrows())
        for mode in ["exclude_one_test", "exclude_all_test"]:
            pred, size = joint_probabilities(train, gap_train, test, kernel, mode)
            if not pred:
                results.append(dict(threshold=cutoff, mode=mode, omitted_night="none",
                                    min_swiss_train=size, test=len(test)))
                continue
            for skip in ["none", *sorted(nights.date.unique())]:
                count = matched_counts(nights[nights.date.ne(skip)]).loc[test.index].to_numpy()
                valid = count.sum(axis=1) > 0
                for model, probs in pred.items():
                    key = dict(threshold=cutoff, mode=mode, model=model, omitted_night=skip,
                               min_swiss_train=size, test=int(valid.sum()))
                    results.append(dict(**key, **metrics(count[valid], probs[valid])))
                    if skip == "none":
                        for i, species in enumerate(test.index):
                            predictions.append(dict(**key, species=species,
                                **dict(zip(["count_" + s for s in CELLS], count[i])),
                                **dict(zip(["prob_" + s for s in CELLS], probs[i]))))
        swiss_vertical = swiss[(swiss.closed_low + swiss.closed_high) >= cutoff]
        for model, cols in [("base", MASS), ("traits", FEATURES)]:
            h = height_prob(train, swiss_vertical, cols, kernel)[:, [0, 2]]
            counts = swiss_vertical[["closed_low", "closed_high"]].to_numpy()
            swiss_results.append(dict(threshold=cutoff, model=model, train=len(train), test=len(counts),
                                      **metrics(counts, h / h.sum(axis=1, keepdims=True))))
    bdffp = pd.read_csv(ROOT / "bdffp.csv")
    bdffp = bdffp.set_index(species_key(bdffp.taxon)).join(br, how="inner")
    belarus = target.rename(columns={"closed canopy_low": "primary_low", "closed canopy_high": "primary_high",
                                     "gap_low": "edge_low", "gap_high": "edge_high"})
    contrast_scores, contrast_predictions = contrast_validation(bdffp, belarus, kernel)
    for name, records in [("joint_scores", results), ("joint_predictions", predictions),
                          ("swiss_vertical", swiss_results), ("model_species", audit),
                          ("contrast_scores", contrast_scores), ("contrast_predictions", contrast_predictions)]:
        pd.DataFrame(records).to_csv(ROOT / (name + ".csv"), index=False, float_format="%.10g")


if __name__ == "__main__":
    main()
