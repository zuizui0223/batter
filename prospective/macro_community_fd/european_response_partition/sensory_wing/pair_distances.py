"""Predict between-species differences in R50 responses with both endpoint genera held out."""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd


def read_panel(root, acoustic):
    points = pd.read_csv(root / "eu/results/point.csv").query("axis == 'r50'")
    wings = pd.read_csv(root / "traits/traits.csv")[["species", "AR", "WL"]]
    panel = points.merge(wings, on="species", validate="one_to_one")
    panel = panel.merge(pd.read_csv(acoustic), on="species", validate="one_to_one")
    if len(panel) != 14 or panel.species.duplicated().any():
        raise ValueError("Expected 14 unique matched species")
    traits = panel[["AR", "WL", "peak_khz", "duration_ms"]].to_numpy()
    if not np.all(np.isfinite(traits) & (traits > 0)):
        raise ValueError("All four traits must be positive and finite")
    with np.load(root / "traits/phylo_covariance.npz", allow_pickle=False) as trees:
        lookup = list(trees["species"].astype(str))
        order = [lookup.index(s) for s in panel.species]
        matrices = trees["matrices"][:, order, :][:, :, order]
    if matrices.shape != (20, 14, 14):
        raise ValueError("Expected 20 phylogenetic correlation matrices")
    return panel.reset_index(drop=True), np.log(traits), 1 - matrices.mean(axis=0)


def ridge_predictions(design, target, train, test):
    mean = design[train].mean(axis=0)
    spread = design[train].std(axis=0, ddof=1)
    if np.any(spread <= 0):
        raise ValueError("Constant distance in a training fold")
    standardized = (design - mean) / spread
    x = standardized[train]
    y = target[train]
    coefficients = np.linalg.solve(x.T @ x / len(y) + .1 * np.eye(x.shape[1]),
                                   x.T @ (y - y.mean()) / len(y))
    return y.mean() + standardized[test] @ coefficients, coefficients


def score(root, acoustic, out):
    panel, traits, phylo = read_panel(root, acoustic)
    i, j = np.array(list(combinations(range(len(panel)), 2))).T
    genera = panel.species.str.split().str[0].to_numpy()
    group = np.array(["+".join(sorted({a, b})) for a, b in zip(genera[i], genera[j])])
    labels = ["r50:" + str(key) for key in panel.species_key]
    slopes = panel.estimate.to_numpy()
    predictions = []
    full_distances = (traits[i] - traits[j]) / traits.std(axis=0, ddof=1)
    distance_table = pd.DataFrame({
        "species_i": panel.species.iloc[i].to_numpy(), "species_j": panel.species.iloc[j].to_numpy(),
        "wing": np.linalg.norm(full_distances[:, :2], axis=1),
        "emitted_call": np.linalg.norm(full_distances[:, 2:], axis=1)})
    for col in ("wing", "emitted_call"):
        distance_table[col + "_ascending_rank"] = distance_table[col].rank(method="min").astype(int)
    for covariance in ("spatial", "provider"):
        frame = pd.read_csv(root / f"eu/results/{covariance}_covariance.csv", index_col=0)
        s = frame.loc[labels, labels].to_numpy()
        if not np.allclose(s, s.T):
            raise ValueError("Covariance must be symmetric")
        target = (slopes[i] - slopes[j]) ** 2 - (s[i, i] + s[j, j] - 2 * s[i, j])
        for name in sorted(set(group)):
            allowed = ~np.isin(genera, name.split("+"))
            train = allowed[i] & allowed[j]
            test = group == name
            assert not np.any(train & test)
            difference = (traits[i] - traits[j]) / traits[allowed].std(axis=0, ddof=1)
            x = np.column_stack((phylo[i, j], np.linalg.norm(difference[:, :2], axis=1),
                                 np.linalg.norm(difference[:, 2:], axis=1)))
            for model, cols in {"P": [0], "PW": [0, 1], "PA": [0, 2], "PWA": [0, 1, 2]}.items():
                pred, coefficients = ridge_predictions(x[:, cols], target, train, test)
                for row, fitted in zip(np.flatnonzero(test), pred):
                    predictions.append(dict(
                        covariance=covariance, genus_pair=name, model=model,
                        species_i=panel.species[i[row]], species_j=panel.species[j[row]],
                        training_species=int(allowed.sum()), training_pairs=int(train.sum()),
                        adjusted_squared_difference=target[row], predicted=fitted,
                        squared_error=(fitted - target[row]) ** 2,
                        call_coefficient=coefficients[-1] if 2 in cols else np.nan))
    out.mkdir(parents=True, exist_ok=True)
    distance_table.to_csv(out / "trait_distances.csv", index=False)
    results = pd.DataFrame(predictions)
    if not (results.groupby(["covariance", "model"]).size() == 91).all():
        raise ValueError("Each model must predict every pair once")
    results.to_csv(out / "pair_predictions.csv", index=False)
    groups = results.groupby(["covariance", "model", "genus_pair"]).agg(
        mse=("squared_error", "mean"), n=("squared_error", "size"),
        call_coefficient=("call_coefficient", "first")).reset_index()
    groups.to_csv(out / "pair_genus_scores.csv", index=False)
    summary = groups.groupby(["covariance", "model"]).agg(
        mse=("mse", "mean"), n_pairs=("n", "sum"), n_groups=("n", "size")).reset_index()
    summary.to_csv(out / "pair_summary.csv", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--acoustic", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    score(args.root, args.acoustic, args.out)
