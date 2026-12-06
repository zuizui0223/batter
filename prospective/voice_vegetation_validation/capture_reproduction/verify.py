"""Repeat the independent input and numerical checks without an outcome fit.

Run from any directory: python path/to/capture_reproduction/verify.py

Only the existing capture input is read for its cohort and transformation
invariants. Numerical checks use a deterministic synthetic panel, never capture
outcomes. The existing independent_numeric_audit.json is left untouched; this
script writes outputs/verification.json with its seed and checked source hashes.
"""

from hashlib import sha256
from pathlib import Path
import json
import platform

import numpy as np
import pandas as pd
import scipy
from threadpoolctl import threadpool_limits

import model


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SYNTHETIC_SEED = 392611
ROW_SHUFFLE_SEED = 52
CENTRAL_DIFFERENCE_STEP = 1e-5


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def maximum_difference(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


def verify_inputs():
    """Check the frozen cohort and the explicitly chosen scaling conventions."""
    freeze = json.loads((HERE / "before_fit_freeze.json").read_text())
    for relative_path, expected in freeze["files"].items():
        require(digest(ROOT / relative_path) == expected,
                f"Frozen input or specification changed: {relative_path}")
    lock = json.loads((HERE / "inputs/source_lock.json").read_text())
    for label, source in lock["sources"].items():
        require(digest(ROOT / source["path"]) == source["sha256"],
                f"Pinned source changed: {label}")
    panel = pd.read_csv(HERE / "inputs/capture_panel.csv")
    species = panel.drop_duplicates("species")
    forests = panel.drop_duplicates("forest")
    observed = {
        "rows": len(panel),
        "species": int(panel.species.nunique()),
        "forests": int(panel.forest.nunique()),
        "forest_condition_panels": int(panel[["forest", "condition"]].drop_duplicates().shape[0]),
        "captures": int(panel.records.sum()),
        "phyllostomidae_species": int(species.phyllostomidae.sum()),
        "phyllostomidae_rows": int(panel.phyllostomidae.sum()),
        "fruit_majority_species": int(species.fruit_majority.sum()),
        "fruit_majority_rows": int(panel.fruit_majority.sum()),
    }
    expected = {
        "rows": 136, "species": 39, "forests": 11,
        "forest_condition_panels": 12, "captures": 6319,
        "phyllostomidae_species": 28, "phyllostomidae_rows": 116,
        "fruit_majority_species": 14, "fruit_majority_rows": 84,
    }
    require(observed == expected, f"Cohort changed: {observed}")
    require(panel.source_row.is_unique and panel.source_row.is_monotonic_increasing,
            "The original input row identity/order changed")
    require(not panel.duplicated(["forest", "condition", "species"]).any(),
            "Duplicate forest-condition-species rows")
    require(np.array_equal(panel.records.to_numpy(), (panel.low + panel.high).to_numpy()),
            "Capture totals do not equal high + low")
    require(panel.records.ge(5).all(), "Capture minimum differs from the frozen cohort")
    require(panel.method.eq("capture").all() and panel.tree_match.eq(True).all(),
            "The cohort includes ineligible rows")
    require(np.array_equal(panel.analysis_mass_g.to_numpy(), panel.adult_mass_g.to_numpy()),
            "Mass equivalence for this cohort changed")
    correlation = float(np.log(species.AR).corr(np.log(species.PF)))
    require(abs(correlation - (-0.7524378578097847)) < 1e-12,
            "The species-level log AR/log PF correlation changed")
    scale_checks = {}
    for column in model.TRAIT_COLUMNS:
        values = species[column].to_numpy()
        mean_error = abs(float(values.mean()))
        sd_error = abs(float(values.std(ddof=0)) - 1)
        require(max(mean_error, sd_error) < 1e-12,
                f"Species-weighted standardization changed for {column}")
        scale_checks[column] = {"mean_error": mean_error, "population_sd_error": sd_error}
    u_mean_error = abs(float(forests.zU_forests.mean()))
    u_sd_error = abs(float(forests.zU_forests.std(ddof=0)) - 1)
    require(max(u_mean_error, u_sd_error) < 1e-12,
            "Forest-weighted vegetation standardization changed")
    scale_checks["zU_forests"] = {"mean_error": u_mean_error, "population_sd_error": u_sd_error}
    return {
        "status": "PASS", "observed": observed,
        "log_AR_log_PF_correlation": correlation,
        "scaling": scale_checks,
        "capture_panel_sha256": digest(HERE / "inputs/capture_panel.csv"),
        "pinned_sources_checked": len(lock["sources"]),
        "before_fit_snapshot_files_checked": len(freeze["files"]),
    }


def synthetic_panel():
    """Construct the exact panel used in the independent numerical audit."""
    rng = np.random.default_rng(SYNTHETIC_SEED)
    names = np.array([f"s{i}" for i in range(7)])
    traits = rng.normal(size=(7, 3))
    loading = rng.normal(size=(7, 5))
    kernel = loading @ loading.T
    kernel /= np.sqrt(np.outer(np.diag(kernel), np.diag(kernel)))
    rows = []
    for forest, vegetation in enumerate([-1.5, -.8, 0., .6, 1.2]):
        conditions = ["logged", "unlogged"] if forest == 2 else ["pooled"]
        for condition in conditions:
            for tip, species in enumerate(names):
                high = int(rng.integers(0, 61))
                low = int(rng.integers(1, 101))
                rows.append({
                    "forest": f"f{forest}", "condition": condition, "species": species,
                    "high": high, "low": low, "records": high + low,
                    "effort_ratio": .2 + .15 * forest,
                    "zU_forests": vegetation, "tip": tip,
                    **dict(zip(model.TRAIT_COLUMNS, traits[tip])),
                })
    panel = pd.DataFrame(rows).sample(frac=1, random_state=ROW_SHUFFLE_SEED).reset_index(drop=True)
    return panel, kernel, names, traits


def verify_numerics():
    """Check derivatives and an independent full-GLS formulation at fixed theta."""
    panel, kernel, names, traits = synthetic_panel()
    data = model.build(panel, kernel)
    theta = np.array([.4, .2, .3])
    _, analytic = model.reml_objective(theta, data.y, data.X, data.base, data.kernels)
    finite_difference = []
    for j in range(3):
        step = np.eye(3)[j] * CENTRAL_DIFFERENCE_STEP
        upper = model.reml_objective(theta + step, data.y, data.X, data.base, data.kernels)[0]
        lower = model.reml_objective(theta - step, data.y, data.X, data.base, data.kernels)[0]
        finite_difference.append((upper - lower) / (2 * CENTRAL_DIFFERENCE_STEP))
    gradient_error = maximum_difference(analytic, finite_difference)
    require(gradient_error < 1e-7, f"REML gradient check failed: {gradient_error}")

    # Rebuild the full covariance/design independently, with explicit panel
    # intercepts, and solve GLS before comparing to contrast-space GLS.
    ordered = panel.iloc[data.input_row_order].reset_index(drop=True)
    tips = ordered.tip.to_numpy()
    vegetation = ordered.zU_forests.to_numpy()
    related = kernel[np.ix_(tips, tips)]
    forest_species = pd.factorize(pd.MultiIndex.from_frame(ordered[["forest", "species"]]))[0]
    same_forest_species = np.equal.outer(forest_species, forest_species).astype(float)
    full_covariance = (np.diag(data.full_v) + theta[0] * related
                       + theta[1] * related * np.outer(vegetation, vegetation)
                       + theta[2] * same_forest_species)
    panel_codes, panel_labels = pd.factorize(pd.MultiIndex.from_frame(ordered[["forest", "condition"]]))
    intercepts = np.eye(len(panel_labels))[panel_codes]
    full_design = np.column_stack((intercepts, data.full_traits,
                                   data.full_traits * vegetation[:, None]))
    full_inverse_design = np.linalg.solve(full_covariance, full_design)
    full_information = full_design.T @ full_inverse_design
    full_beta = np.linalg.solve(full_information, full_inverse_design.T @ data.full_y)
    full_beta_covariance = np.linalg.inv(full_information)
    contrast_covariance = data.base + np.einsum("k,kij->ij", theta, data.kernels)
    contrast_inverse_design = np.linalg.solve(contrast_covariance, data.X)
    contrast_information = data.X.T @ contrast_inverse_design
    contrast_beta = np.linalg.solve(contrast_information, contrast_inverse_design.T @ data.y)
    contrast_beta_covariance = np.linalg.inv(contrast_information)
    beta_error = maximum_difference(full_beta[-6:], contrast_beta)
    covariance_error = maximum_difference(full_beta_covariance[-6:, -6:], contrast_beta_covariance)
    require(beta_error < 1e-11 and covariance_error < 1e-11,
            f"Full GLS and Helmert GLS disagree: beta={beta_error}, covariance={covariance_error}")
    orthonormal_error = maximum_difference(data.transform @ data.transform.T, np.eye(len(data.y)))
    intercept_error = maximum_difference(data.transform @ intercepts, 0)
    require(max(orthonormal_error, intercept_error) < 1e-12,
            "The Helmert transform is not orthonormal or fails to remove panel intercepts")

    # Permute whole trait vectors by species labels, including repeated rows in
    # the forest with two conditions. Outcome arrays must remain unchanged.
    target_names = names[[6, 2, 1, 0, 5, 4, 3]]
    replacement = pd.DataFrame(traits, index=target_names, columns=model.TRAIT_COLUMNS)
    permuted = model.with_traits(data, replacement)
    trait_error = maximum_difference(permuted.full_traits, replacement.reindex(data.row_species).to_numpy())
    require(trait_error == 0, "Trait bundles were assigned to the wrong species")
    unchanged = {field: bool(np.array_equal(getattr(data, field), getattr(permuted, field)))
                 for field in ("y", "base", "kernels", "full_y", "full_v", "full_vegetation")}
    require(all(unchanged.values()), "Trait replacement changed an outcome or covariance array")
    expected_design = data.transform @ np.column_stack((permuted.full_traits,
                         permuted.full_traits * data.full_vegetation[:, None]))
    design_error = maximum_difference(permuted.X, expected_design)
    require(design_error < 1e-12, "Trait replacement did not rebuild the intended interactions")
    return {
        "status": "PASS", "synthetic_seed": SYNTHETIC_SEED,
        "row_shuffle_seed": ROW_SHUFFLE_SEED,
        "finite_difference_step": CENTRAL_DIFFERENCE_STEP,
        "theta": theta.tolist(), "synthetic_design": data.metadata,
        "gradient_analytic": analytic.tolist(), "gradient_central_difference": finite_difference,
        "gradient_max_abs_error": gradient_error,
        "full_GLS_vs_Helmert_beta_max_abs_error": beta_error,
        "full_GLS_vs_Helmert_beta_covariance_max_abs_error": covariance_error,
        "helmert_orthonormal_max_error": orthonormal_error,
        "helmert_intercept_annihilation_max_error": intercept_error,
        "trait_reindex_max_abs_error": trait_error,
        "trait_override_design_max_abs_error": design_error,
        "trait_override_unchanged_arrays": unchanged,
        "outcome_model_fits_performed": 0,
        "numerical_data_source": "deterministic synthetic data only",
    }


def main():
    model_hash = digest(HERE / "model.py")
    with threadpool_limits(limits=1):
        result = {
            "status": "PASS", "model_sha256": model_hash,
            "verification_script_sha256": digest(Path(__file__)),
            "python": platform.python_version(), "numpy": np.__version__,
            "pandas": pd.__version__, "scipy": scipy.__version__,
            "inputs": verify_inputs(), "numerics": verify_numerics(),
        }
    require(digest(HERE / "model.py") == model_hash, "model.py changed during verification")
    output = HERE / "outputs/verification.json"
    output.parent.mkdir(exist_ok=True)
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"status": "PASS", "output": str(output),
                      "gradient_max_abs_error": result["numerics"]["gradient_max_abs_error"],
                      "GLS_beta_max_abs_error": result["numerics"]["full_GLS_vs_Helmert_beta_max_abs_error"]}))


if __name__ == "__main__":
    main()
