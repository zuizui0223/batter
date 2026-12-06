"""Frozen building blocks for the capture-model reconstruction.

This is a reconstruction from documented repository conventions, not a recovered
copy of the missing 39-species analysis.  It does not choose a roster, standardize
inputs, fit on import, or load any capture outcomes from disk.

Canonical model
---------------
``build(panel, K)`` removes forest-by-condition fixed intercepts with orthonormal
Helmert contrasts.  The remaining six fixed columns are the three standardized
log traits and their interactions with standardized forest vegetation.  The
sampling covariance is propagated through the same contrasts.  The three
estimated covariance components are a Brownian species intercept, an independent
Brownian species slope, and a shared forest-by-species residual.

Input trait columns are already standardized over unique species; vegetation is
already standardized over unique forests.  Neither is standardized again here.
``count_cap=30`` follows ``all_pair_layer_transfer.analysis.counted``; ``None``
uses the original totals.  The cap is applied BEFORE adding 0.5, so it changes
both the response and its sampling variance.

Public API
----------
* ``build(panel, K, count_cap=30, trait_values=None, species_order=None)`` returns
  ``ModelData``.  K may be a full tip matrix with ``panel.tip``, a matrix with an
  explicit ``species_order``, or a species-indexed pandas DataFrame.
* ``with_traits(data, trait_values)`` reuses all response/covariance calculations
  for a trait permutation.  An array has rows in ``data.row_species`` order and
  three columns in mass, AR, PF order.  A species-indexed DataFrame is matched by
  name; a ``species`` column is also accepted.
* ``fit(data, ...)`` returns numeric arrays plus named coefficient and optimizer
  diagnostics.  It estimates all three covariance components on every call.
* ``fit_reml(y, X, base, kernels, ...)`` is the array-level API.  ``base`` is a
  sampling covariance matrix, not a vector of inverse-variance weights.
* ``reml_objective(theta, y, X, base, kernels)`` returns the REML objective and
  analytic gradient, and is useful for independent numerical verification.

Conditional coefficient SEs and normal-Wald p values treat estimated variance
components as fixed.  They are not finite-sample or cluster-bootstrap p values.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy.linalg import block_diag, cho_factor, cho_solve, helmert
from scipy.optimize import minimize
from scipy.special import ndtr


TRAIT_COLUMNS = (
    "zlog_mass_species",
    "zlog_AR_species",
    "zlog_PF_species",
)
VEGETATION_COLUMN = "zU_forests"
COEFFICIENT_NAMES = (
    "log_mass",
    "log_AR",
    "log_PF",
    "log_mass_x_U",
    "log_AR_x_U",
    "log_PF_x_U",
)
VARIANCE_NAMES = (
    "phylogenetic_intercept",
    "phylogenetic_vegetation_slope",
    "forest_species",
)


@dataclass(frozen=True)
class ModelData:
    """Arrays in contrast space, with the row information needed for replay.

    All ``full_*`` arrays and ``row_*`` identifiers have the canonical sorted
    order (forest, condition, species).  ``input_row_order`` maps that order to
    integer positions in the DataFrame originally passed to ``build``.
    """

    y: np.ndarray
    X: np.ndarray
    base: np.ndarray
    kernels: np.ndarray
    coefficient_names: tuple[str, ...]
    variance_names: tuple[str, ...]
    transform: np.ndarray
    full_y: np.ndarray
    full_v: np.ndarray
    full_traits: np.ndarray
    full_vegetation: np.ndarray
    row_species: np.ndarray
    row_forest: np.ndarray
    row_condition: np.ndarray
    input_row_order: np.ndarray
    metadata: dict[str, Any]


def counted(panel: pd.DataFrame, count_cap: float | None = 30) -> tuple[np.ndarray, np.ndarray]:
    """Return effort-adjusted log upper/lower odds and sampling variances.

    No rows are filtered, pooled, or reordered.  Species with zero counts in one
    layer remain defined through the 0.5 continuity correction.
    """

    high = panel["high"].to_numpy(dtype=float)
    low = panel["low"].to_numpy(dtype=float)
    effort = panel["effort_ratio"].to_numpy(dtype=float)
    total = high + low
    if not np.isfinite(np.column_stack((high, low, effort))).all():
        raise ValueError("Counts and effort ratios must be finite")
    if np.any(high < 0) or np.any(low < 0) or np.any(total <= 0) or np.any(effort <= 0):
        raise ValueError("Counts must be nonnegative, totals positive, and effort ratios positive")
    if "records" in panel and not np.allclose(
        panel["records"].to_numpy(dtype=float), total, rtol=0, atol=1e-10
    ):
        raise ValueError("records must equal high + low")
    if count_cap is None:
        effective = total
    else:
        if not np.isfinite(count_cap) or count_cap <= 0:
            raise ValueError("count_cap must be a positive finite number or None")
        effective = np.minimum(total, float(count_cap))
    adjusted_high = effective * high / total + 0.5
    adjusted_low = effective * low / total + 0.5
    y = np.log(adjusted_high / adjusted_low) - np.log(effort)
    variance = 1.0 / adjusted_high + 1.0 / adjusted_low
    return y, variance


def _trait_array(values: Any, species: np.ndarray, expected_rows: int) -> np.ndarray:
    """Resolve already standardized traits; never rescale or impute values."""

    if isinstance(values, pd.DataFrame):
        frame = values.set_index("species") if "species" in values else values
        if frame.index.has_duplicates:
            raise ValueError("A species trait table must have unique species labels")
        if all(col in frame for col in TRAIT_COLUMNS):
            frame = frame.loc[:, list(TRAIT_COLUMNS)]
        elif frame.shape[1] != 3:
            raise ValueError("Trait tables need the three named trait columns, or exactly three columns")
        array = frame.reindex(species).to_numpy(dtype=float)
    else:
        array = np.asarray(values, dtype=float)
    if array.shape != (expected_rows, 3) or not np.isfinite(array).all():
        raise ValueError("Trait values must be a finite rows-by-3 array in mass, AR, PF order")
    check = pd.DataFrame(array, columns=TRAIT_COLUMNS).assign(species=species)
    spread = check.groupby("species", sort=False)[list(TRAIT_COLUMNS)].agg(lambda x: np.ptp(x.to_numpy()))
    if np.any(spread.to_numpy() > 1e-12):
        raise ValueError("Each species must have the same trait vector in every forest and condition")
    return array.copy()


def _design(traits: np.ndarray, vegetation: np.ndarray, transform: np.ndarray) -> np.ndarray:
    return transform @ np.column_stack((traits, traits * vegetation[:, None]))


def build(
    panel: pd.DataFrame,
    K: np.ndarray | pd.DataFrame,
    *,
    count_cap: float | None = 30,
    trait_values: np.ndarray | pd.DataFrame | None = None,
    species_order: Sequence[str] | None = None,
) -> ModelData:
    """Construct the canonical model without estimating any parameters.

    Required columns are forest, condition, species, high, low, effort_ratio,
    zU_forests, and the three TRAIT_COLUMNS (unless traits are overridden).
    A numeric K needs either panel.tip or species_order.  A row-array override
    supplied here follows the INPUT panel order; with_traits instead follows
    the returned canonical row order.

    Forest/condition intercepts are removed rather than fitted as random effects.
    Consequently a shared vegetation main effect is not an additional estimable
    column.  A one-row panel contributes no Helmert contrast and is recorded in
    the metadata; it is not silently treated as an independent comparison.
    """

    required = {"forest", "condition", "species", "high", "low", "effort_ratio", VEGETATION_COLUMN}
    if trait_values is None:
        required.update(TRAIT_COLUMNS)
    missing = required - set(panel.columns)
    if missing:
        raise ValueError(f"Missing model columns: {sorted(missing)}")
    if len(panel) == 0 or panel[["forest", "condition", "species"]].isna().any().any():
        raise ValueError("The panel needs nonmissing forest, condition, and species identifiers")
    if panel.duplicated(["forest", "condition", "species"]).any():
        raise ValueError("Duplicate forest-condition-species rows must be resolved before modeling")
    original = panel.copy().reset_index(drop=True)
    source_traits = original.loc[:, list(TRAIT_COLUMNS)] if trait_values is None else trait_values
    if trait_values is None:
        input_traits = _trait_array(source_traits.to_numpy(), original.species.to_numpy(), len(original))
    else:
        input_traits = _trait_array(source_traits, original.species.to_numpy(), len(original))
    order = original.sort_values(["forest", "condition", "species"], kind="stable").index.to_numpy()
    rows = original.iloc[order].reset_index(drop=True)
    traits = input_traits[order]
    vegetation = rows[VEGETATION_COLUMN].to_numpy(dtype=float)
    if not np.isfinite(vegetation).all():
        raise ValueError("Standardized forest vegetation must be finite")
    spread = rows.groupby("forest", sort=False)[VEGETATION_COLUMN].agg(lambda x: np.ptp(x.to_numpy()))
    if np.any(spread.to_numpy() > 1e-12):
        raise ValueError("All conditions and species in one forest must share the vegetation value")

    if isinstance(K, pd.DataFrame):
        if K.index.has_duplicates or K.columns.has_duplicates:
            raise ValueError("The phylogenetic matrix needs unique species names")
        related = K.reindex(index=rows.species, columns=rows.species).to_numpy(dtype=float)
    else:
        matrix = np.asarray(K, dtype=float)
        if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
            raise ValueError("K must be a square phylogenetic covariance matrix")
        if species_order is not None:
            lookup = {name: i for i, name in enumerate(species_order)}
            if len(lookup) != len(species_order) or len(species_order) != len(matrix):
                raise ValueError("species_order must uniquely label every row and column of K")
            tips = rows.species.map(lookup).to_numpy(dtype=float)
        else:
            if "tip" not in rows:
                raise ValueError("A numeric K requires panel.tip or an explicit species_order")
            tips = rows.tip.to_numpy(dtype=float)
        if not np.isfinite(tips).all() or not np.equal(tips, np.floor(tips)).all():
            raise ValueError("Every panel species must have a finite integer phylogenetic index")
        tips = tips.astype(int)
        if np.any(tips < 0) or np.any(tips >= len(matrix)):
            raise ValueError("A phylogenetic index is outside K")
        related = matrix[np.ix_(tips, tips)]
    if not np.isfinite(related).all() or not np.allclose(related, related.T, rtol=0, atol=1e-10):
        raise ValueError("Observed phylogenetic covariance must be finite and symmetric")
    related = (related + related.T) / 2
    if np.linalg.eigvalsh(related).min() < -1e-8:
        raise ValueError("Observed phylogenetic covariance must be positive semidefinite")

    panel_sizes = rows.groupby(["forest", "condition"], sort=False).size()
    transform = block_diag(*(helmert(int(n)) for n in panel_sizes))
    if transform.shape[0] == 0:
        raise ValueError("At least one panel must contain two or more species")
    panel_codes = pd.factorize(pd.MultiIndex.from_frame(rows[["forest", "condition"]]))[0]
    labels = np.eye(len(panel_sizes))[panel_codes]
    if not np.allclose(transform @ labels, 0, rtol=0, atol=1e-12):
        raise ValueError("The Helmert transform does not remove every panel intercept")
    full_y, full_v = counted(rows, count_cap)
    forest_species = pd.factorize(pd.MultiIndex.from_frame(rows[["forest", "species"]]))[0]
    same_forest_species = np.equal.outer(forest_species, forest_species).astype(float)
    full_kernels = (
        related,
        related * np.outer(vegetation, vegetation),
        same_forest_species,
    )
    kernels = np.stack([transform @ component @ transform.T for component in full_kernels])
    kernels = (kernels + kernels.transpose(0, 2, 1)) / 2
    base = (transform * full_v) @ transform.T
    base = (base + base.T) / 2
    X = _design(traits, vegetation, transform)
    metadata = {
        "rows": len(rows),
        "species": int(rows.species.nunique()),
        "forests": int(rows.forest.nunique()),
        "panels": len(panel_sizes),
        "singleton_panels": int((panel_sizes == 1).sum()),
        "contrasts": transform.shape[0],
        "fixed_columns": X.shape[1],
        "fixed_rank": int(np.linalg.matrix_rank(X)),
        "count_cap": count_cap,
        "trait_columns": list(TRAIT_COLUMNS),
        "vegetation_column": VEGETATION_COLUMN,
        "standardization": "Provided upstream; no rescaling in build",
        "intercept_slope_covariance": 0.0,
    }
    return ModelData(
        y=transform @ full_y,
        X=X,
        base=base,
        kernels=kernels,
        coefficient_names=COEFFICIENT_NAMES,
        variance_names=VARIANCE_NAMES,
        transform=transform,
        full_y=full_y,
        full_v=full_v,
        full_traits=traits,
        full_vegetation=vegetation,
        row_species=rows.species.to_numpy(),
        row_forest=rows.forest.to_numpy(),
        row_condition=rows.condition.to_numpy(),
        input_row_order=order,
        metadata=metadata,
    )


def with_traits(data: ModelData, trait_values: np.ndarray | pd.DataFrame) -> ModelData:
    """Replace whole species trait vectors while preserving all outcome arrays."""

    traits = _trait_array(trait_values, data.row_species, len(data.row_species))
    X = _design(traits, data.full_vegetation, data.transform)
    metadata = dict(data.metadata, fixed_rank=int(np.linalg.matrix_rank(X)))
    return replace(data, X=X, full_traits=traits, metadata=metadata)


def _validate_arrays(y: Any, X: Any, base: Any, kernels: Any) -> tuple[np.ndarray, ...]:
    response = np.asarray(y, dtype=float)
    design = np.asarray(X, dtype=float)
    sampling = np.asarray(base, dtype=float)
    components = np.asarray(kernels, dtype=float)
    if response.ndim != 1 or design.ndim != 2 or design.shape[0] != len(response):
        raise ValueError("y must be a vector and X a matrix with the same row count")
    n, p = design.shape
    if n <= p or p == 0 or np.linalg.matrix_rank(design) != p:
        raise ValueError("The fixed design must have full column rank and positive residual degrees of freedom")
    if sampling.shape != (n, n) or components.ndim != 3 or components.shape[1:] != (n, n):
        raise ValueError("base and every covariance kernel must match the response dimension")
    if len(components) == 0:
        raise ValueError("At least one estimated covariance component is required")
    if not all(np.isfinite(array).all() for array in (response, design, sampling, components)):
        raise ValueError("All model arrays must be finite")
    if not np.allclose(sampling, sampling.T, rtol=0, atol=1e-10) or not np.allclose(
        components, components.transpose(0, 2, 1), rtol=0, atol=1e-10
    ):
        raise ValueError("Sampling covariance and kernels must be symmetric")
    cho_factor(sampling, lower=True, check_finite=False)
    return response, design, sampling, components


def _evaluate(
    theta: np.ndarray,
    y: np.ndarray,
    X: np.ndarray,
    base: np.ndarray,
    kernels: np.ndarray,
    *,
    details: bool = False,
) -> tuple[float, np.ndarray] | tuple[float, np.ndarray, dict[str, Any]]:
    """Evaluate REML and d/d(theta) with the restricted precision matrix."""

    covariance = base + np.einsum("k,kij->ij", theta, kernels, optimize=True)
    factor = cho_factor(covariance, lower=True, check_finite=False)
    inv_design = cho_solve(factor, X, check_finite=False)
    information = X.T @ inv_design
    information = (information + information.T) / 2
    info_factor = cho_factor(information, lower=True, check_finite=False)
    beta = cho_solve(info_factor, inv_design.T @ y, check_finite=False)
    residual = y - X @ beta
    alpha = cho_solve(factor, residual, check_finite=False)
    beta_covariance = cho_solve(info_factor, np.eye(X.shape[1]), check_finite=False)
    precision = cho_solve(factor, np.eye(len(y)), check_finite=False)
    restricted_precision = precision - inv_design @ beta_covariance @ inv_design.T
    logdet_covariance = float(2 * np.log(np.diag(factor[0])).sum())
    logdet_information = float(2 * np.log(np.diag(info_factor[0])).sum())
    quadratic = float(residual @ alpha)
    residual_df = len(y) - X.shape[1]
    objective = 0.5 * (
        logdet_covariance + logdet_information + quadratic + residual_df * np.log(2 * np.pi)
    )
    derivative_matrix = restricted_precision - np.outer(alpha, alpha)
    gradient = 0.5 * np.einsum("ij,kji->k", derivative_matrix, kernels, optimize=True)
    if not details:
        return float(objective), gradient
    return float(objective), gradient, {
        "beta": beta,
        "beta_covariance": (beta_covariance + beta_covariance.T) / 2,
        "logdet_covariance": logdet_covariance,
        "logdet_information": logdet_information,
        "quadratic": quadratic,
        "residual_df": residual_df,
        "information_condition_number": float(np.linalg.cond(information)),
    }


def reml_objective(
    theta: Sequence[float], y: Any, X: Any, base: Any, kernels: Any
) -> tuple[float, np.ndarray]:
    """Return conventional REML negative log likelihood and analytic gradient.

    The additive constant is (n-p)*log(2*pi)/2.  This objective is suitable for
    optimizing covariance components with the same fixed design; different
    fixed-effect designs should not be compared by their REML objective values.
    """

    arrays = _validate_arrays(y, X, base, kernels)
    params = np.asarray(theta, dtype=float)
    if params.shape != (len(arrays[3]),) or not np.isfinite(params).all() or np.any(params < 0):
        raise ValueError("theta must contain one finite nonnegative variance per kernel")
    return _evaluate(params, *arrays)


def _projected_gradient(theta: np.ndarray, gradient: np.ndarray, boundary_tolerance: float) -> np.ndarray:
    projected = gradient.copy()
    boundary = theta <= boundary_tolerance
    projected[boundary] = np.minimum(gradient[boundary], 0)
    return projected


def fit_reml(
    y: Any,
    X: Any,
    base: Any,
    kernels: Any,
    *,
    coefficient_names: Sequence[str] | None = None,
    variance_names: Sequence[str] | None = None,
    starts: Sequence[float | Sequence[float]] = (0.1, 1.0, 0.0),
    initial: Sequence[float] | None = None,
    maxiter: int = 1000,
    ftol: float = 1e-11,
    gtol: float = 1e-7,
    kkt_tolerance: float = 1e-5,
    boundary_tolerance: float = 1e-8,
) -> dict[str, Any]:
    """Estimate nonnegative variance components using deterministic multistart REML.

    The canonical defaults use all three starts (0.1, 1, and 0 in every
    component), then select the smallest objective among optimizer-successful
    solutions satisfying the projected-gradient/KKT tolerance.  If none passes,
    the smallest finite objective is returned with ``converged=False``.

    ``initial`` adds a warm start before the requested starts.  For computational
    reuse in permutation refits, callers may explicitly pass ``starts=()`` and
    an initial vector, but should retain a predetermined fallback/convergence
    policy.  This does not fix variance components: they are re-estimated.
    """

    arrays = _validate_arrays(y, X, base, kernels)
    y, X, base, kernels = arrays
    count = len(kernels)
    coef_names = tuple(coefficient_names or (f"beta_{j}" for j in range(X.shape[1])))
    var_names = tuple(variance_names or (f"variance_{j}" for j in range(count)))
    if len(coef_names) != X.shape[1] or len(var_names) != count:
        raise ValueError("Coefficient and variance names must match their arrays")
    requested = ([] if initial is None else [initial]) + list(starts)
    points = []
    for start in requested:
        point = np.full(count, float(start)) if np.ndim(start) == 0 else np.asarray(start, dtype=float)
        if point.shape != (count,) or not np.isfinite(point).all() or np.any(point < 0):
            raise ValueError("Every start must give one nonnegative finite value per covariance component")
        if not any(np.array_equal(point, previous) for previous in points):
            points.append(point.copy())
    if not points:
        raise ValueError("At least one initial point is required")

    attempts = []
    for point in points:
        solution = minimize(
            lambda theta: _evaluate(theta, *arrays),
            point,
            method="L-BFGS-B",
            jac=True,
            bounds=[(0, None)] * count,
            options={"maxiter": maxiter, "ftol": ftol, "gtol": gtol, "maxls": 40},
        )
        objective, gradient = _evaluate(solution.x, *arrays)
        projected = _projected_gradient(solution.x, gradient, boundary_tolerance)
        max_projected = float(np.max(np.abs(projected)))
        finite = bool(np.isfinite(objective) and np.isfinite(gradient).all() and np.isfinite(solution.x).all())
        kkt_pass = finite and max_projected <= kkt_tolerance
        attempts.append({
            "start": point,
            "theta": solution.x.copy(),
            "objective": float(objective),
            "gradient": gradient,
            "projected_gradient": projected,
            "max_projected_gradient": max_projected,
            "optimizer_success": bool(solution.success),
            "kkt_pass": bool(kkt_pass),
            "converged": bool(solution.success and kkt_pass),
            "finite": finite,
            "status": int(solution.status),
            "message": str(solution.message),
            "iterations": int(solution.nit),
            "evaluations": int(solution.nfev),
        })
    eligible = [i for i, attempt in enumerate(attempts) if attempt["converged"]]
    if not eligible:
        eligible = [i for i, attempt in enumerate(attempts) if attempt["finite"]]
    if not eligible:
        raise RuntimeError("Every REML optimization attempt returned nonfinite results")
    chosen = min(eligible, key=lambda i: attempts[i]["objective"])
    selected = attempts[chosen]
    objective, gradient, detail = _evaluate(selected["theta"], *arrays, details=True)
    beta = detail["beta"]
    diagonal = np.diag(detail["beta_covariance"])
    if np.any(diagonal <= 0) or not np.isfinite(diagonal).all():
        raise RuntimeError("Estimated fixed-effect covariance has invalid diagonal entries")
    se = np.sqrt(diagonal)
    z = beta / se
    pvalue = 2 * ndtr(-np.abs(z))
    critical = 1.959963984540054
    coefficients = {
        name: {
            "estimate": float(beta[j]),
            "se": float(se[j]),
            "wald_z": float(z[j]),
            "wald_p": float(pvalue[j]),
            "ci95_lower": float(beta[j] - critical * se[j]),
            "ci95_upper": float(beta[j] + critical * se[j]),
        }
        for j, name in enumerate(coef_names)
    }
    return {
        **detail,
        "se": se,
        "wald_z": z,
        "wald_p": pvalue,
        "coefficient_names": coef_names,
        "coefficients": coefficients,
        "theta": selected["theta"].copy(),
        "variance_names": var_names,
        "variance_components": dict(zip(var_names, map(float, selected["theta"]))),
        "objective": float(objective),
        "gradient": gradient,
        "projected_gradient": selected["projected_gradient"],
        "max_projected_gradient": selected["max_projected_gradient"],
        "optimizer_success": selected["optimizer_success"],
        "kkt_pass": selected["kkt_pass"],
        "converged": selected["converged"],
        "message": selected["message"],
        "selected_start": chosen,
        "attempts": attempts,
        "kkt_tolerance": kkt_tolerance,
        "boundary_tolerance": boundary_tolerance,
        "inference": "Conditional normal-Wald; variance-component uncertainty is not propagated",
    }


def fit(data: ModelData, **kwargs: Any) -> dict[str, Any]:
    """Fit a built model; no disk access or mutation of the ModelData occurs."""

    return fit_reml(
        data.y,
        data.X,
        data.base,
        data.kernels,
        coefficient_names=data.coefficient_names,
        variance_names=data.variance_names,
        **kwargs,
    )
