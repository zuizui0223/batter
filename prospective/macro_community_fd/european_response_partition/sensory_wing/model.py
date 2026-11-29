"""Leave one genus out for the European R50 response, with Gaussian trait priors.

Predictions concern latent differences from the training-species mean. The
archived bootstrap covariance enters the likelihood of the training contrasts.
Its entries for test species are never used to predict their response.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import helmert, solve_triangular
from scipy.special import logsumexp, ndtri


MODELS = {
    "phylogeny": [],
    "phylogeny_AR": ["AR"],
    "phylogeny_wings": ["AR", "WL"],
    "phylogeny_calls": ["peak_khz", "duration_ms"],
    "phylogeny_wings_calls": ["AR", "WL", "peak_khz", "duration_ms"],
}
PRIOR_SD = 0.1
COUNTS = (42, 22)


def probability_nodes(n):
    nodes, weights = np.polynomial.legendre.leggauss(n)
    return (nodes + 1) / 2, weights / 2


def predict_fold(y, sampling_cov, log_traits, trees, train, test, counts=COUNTS):
    """Return posterior mean predictions and realized deviations for a whole genus."""
    identity = np.eye(len(y))
    contrast = helmert(len(train)) @ identity[train]
    deviation = identity[test] - identity[train].mean(axis=0)
    observed = deviation @ y
    traits = log_traits
    if traits.shape[1]:
        sd = traits[train].std(axis=0, ddof=1)
        if np.any(sd <= 0) or not np.isfinite(sd).all():
            raise ValueError("Constant or nonfinite training trait")
        traits = (traits - traits[train].mean(axis=0)) / sd
    design = contrast @ traits
    sampling = contrast @ sampling_cov @ contrast.T
    if np.linalg.eigvalsh(sampling).min() <= 0:
        raise ValueError("Training contrast sampling covariance is not positive definite")

    # Integrating independent normal coefficients adds prior_sd^2 X X' to the
    # training covariance and prior_sd^2 X_test X_train' to its latent cross-block.
    fixed = sampling + PRIOR_SD**2 * design @ design.T
    fixed_cross = PRIOR_SD**2 * (deviation @ traits) @ design.T
    L = np.linalg.cholesky(fixed)
    whiten = solve_triangular(L, np.eye(len(L)), lower=True)
    target = whiten @ contrast @ y
    H = whiten @ contrast
    fixed_cross = fixed_cross @ whiten.T
    unit = H @ H.T
    unit_cross = deviation @ H.T

    probs, tau_weights = probability_nodes(counts[0])
    tau2 = (PRIOR_SD * ndtri((1 + probs) / 2))**2
    lam, lam_weights = probability_nodes(counts[1])
    log_grid_weight = np.log(lam_weights[:, None] * tau_weights[None, :] / len(trees))
    lam = lam[:, None, None]
    logs = []
    predictions = []
    for tree in trees:
        q = (1 - lam) * unit + lam * (H @ tree @ H.T)
        eigenvalues, vectors = np.linalg.eigh(q)
        diagonals = 1 + eigenvalues[:, None, :] * tau2[None, :, None]
        if np.any(diagonals <= 0):
            raise ValueError("Nonpositive quadrature covariance eigenvalue")
        rotated_y = np.einsum("lji,j->li", vectors, target)
        weighted_y = rotated_y[:, None, :] / diagonals
        quad = np.sum(rotated_y[:, None, :] * weighted_y, axis=-1)
        # det(fixed) is common to all nodes and trees of this fold and model.
        logw = log_grid_weight - 0.5 * (np.log(diagonals).sum(axis=-1) + quad)
        logs.append(logw.ravel())
        alpha = np.einsum("lij,ltj->lti", vectors, weighted_y)
        cross = (1 - lam) * unit_cross + lam * (deviation @ tree @ H.T)
        predicted = np.einsum("lij,ltj->lti", cross, alpha) * tau2[None, :, None]
        predicted += alpha @ fixed_cross.T
        predictions.append(predicted.reshape(-1, len(test)))
    logw = np.concatenate(logs)
    posterior_weights = np.exp(logw - logsumexp(logw))
    return posterior_weights @ np.concatenate(predictions), observed


def load_inputs(root, acoustic):
    paths = {
        "point": root / "eu/results/point.csv",
        "wing": root / "traits/traits.csv",
        "call": acoustic,
        "tree": root / "traits/phylo_covariance.npz",
    }
    point = pd.read_csv(paths["point"], dtype={"species_key": str})
    point = point.loc[point.axis.str.lower() == "r50", ["species_key", "species", "estimate"]]
    if len(point) != 14 or point.species.duplicated().any() or point.species_key.duplicated().any():
        raise ValueError("Expected 14 unique R50 species and species keys")
    wing = pd.read_csv(paths["wing"], dtype={"species_key": str})
    call = pd.read_csv(paths["call"])
    point = point.merge(wing[["species_key", "species", "AR", "WL"]],
                        on=["species_key", "species"], how="left", validate="one_to_one")
    point = point.merge(call[["species", "peak_khz", "duration_ms"]],
                        on="species", how="left", validate="one_to_one")
    traits = point[MODELS["phylogeny_wings_calls"]]
    if not np.isfinite(traits.to_numpy()).all() or (traits <= 0).to_numpy().any():
        raise ValueError("All species need finite positive values for all four traits")
    if not np.isfinite(point.estimate).all() or abs(point.estimate.mean()) > 1e-7:
        raise ValueError("Expected finite, sum-zero-centered first-stage responses")
    with np.load(paths["tree"], allow_pickle=False) as archive:
        labels = list(archive["species"].astype(str))
        if len(set(labels)) != len(labels):
            raise ValueError("Duplicate tree labels")
        order = [labels.index(sp) for sp in point.species]
        trees = archive["matrices"][:, order, :][:, :, order]
    if (trees.shape != (20, 14, 14) or not np.isfinite(trees).all()
            or not np.allclose(trees, trees.transpose(0, 2, 1), atol=1e-9, rtol=0)
            or not np.allclose(np.diagonal(trees, axis1=1, axis2=2), 1, atol=1e-7, rtol=0)
            or np.linalg.eigvalsh(trees).min() < -1e-8):
        raise ValueError("Expected 20 valid phylogenetic correlation matrices for 14 taxa")
    return point, np.log(traits), trees, paths


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--acoustic", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--covariance", choices=["spatial", "provider", "both"], default="both")
    parser.add_argument("--genus", help="Evaluate only this held-out genus")
    args = parser.parse_args()
    point, traits, trees, paths = load_inputs(args.root, args.acoustic)
    species = point.species.to_numpy()
    genus = point.species.str.split().str[0].to_numpy()
    genera = np.unique(genus)
    if args.genus and args.genus not in genera:
        parser.error("Unknown held-out genus")
    keys = ["r50:" + key for key in point.species_key]
    scores = []
    kinds = ["spatial", "provider"] if args.covariance == "both" else [args.covariance]
    for kind in kinds:
        cov_path = args.root / "eu/results" / (kind + "_covariance.csv")
        paths[kind] = cov_path
        frame = pd.read_csv(cov_path, index_col=0)
        if not (frame.index.is_unique and frame.columns.is_unique):
            raise ValueError("Duplicate covariance labels")
        S = frame.loc[keys, keys].to_numpy()
        if not np.isfinite(S).all() or not np.allclose(S, S.T, rtol=0, atol=1e-10):
            raise ValueError("Invalid sampling covariance")
        for g in ([args.genus] if args.genus else genera):
            train = np.flatnonzero(genus != g)
            test = np.flatnonzero(genus == g)
            for model, columns in MODELS.items():
                pred, observed = predict_fold(point.estimate.to_numpy(), S, traits[columns].to_numpy(),
                                              trees, train, test)
                scores.extend(dict(covariance=kind, model=model, genus=g, species=sp,
                                   observed=o, predicted=p, squared_error=(o-p)**2)
                              for sp, o, p in zip(species[test], observed, pred))
    species_scores = pd.DataFrame(scores)
    genus_scores = species_scores.groupby(["covariance", "model", "genus"], as_index=False
                                        ).squared_error.mean().rename(columns={"squared_error": "MSE"})
    overall = genus_scores.groupby(["covariance", "model"], as_index=False
                                  ).MSE.mean().rename(columns={"MSE": "genus_equal_MSE"})
    args.out.mkdir(parents=True, exist_ok=True)
    species_scores.to_csv(args.out / "cv_species.csv", index=False)
    genus_scores.to_csv(args.out / "cv_genus.csv", index=False)
    overall.to_csv(args.out / "cv_summary.csv", index=False)
    metadata = dict(models=MODELS, prior_sd=PRIOR_SD, quadrature=COUNTS, tree_count=len(trees),
                    n_species=len(species), tested_genera=sorted(species_scores.genus.unique()),
                    input_sha256={key: hashlib.sha256(path.read_bytes()).hexdigest()
                                  for key, path in paths.items()})
    (args.out / "inputs.json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    main()
