"""Gaussian trait prediction and uncertainty-aware Rao Q, in supplied trait units.

No automatic centering/rescaling, data discovery, file reads, or held-out trait
responses occur here. Caller supplies only training responses to fitting APIs.
Row covariance is normalized to unit diagonal. The two-axis covariance estimate
is plugged into a Gaussian predictor; its estimation uncertainty is not integrated.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
import json
from typing import Any, Sequence

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize, minimize_scalar


class ModelInputError(ValueError):
    """Invalid data, kernel, numerical rank, or covariance block."""


class ModelFitError(RuntimeError):
    """No valid fit under the specified covariance family."""


@dataclass(frozen=True)
class OptimizerConfig:
    nugget_floor: float = 1e-6
    scalar_xatol: float = 1e-8
    simplex_ftol: float = 1e-9
    maxiter: int = 400
    tie_rtol: float = 1e-10


@dataclass
class GaussianFit:
    model: str
    parameters: dict[str, float]
    n_train: int
    intercept: np.ndarray
    axis_covariance: np.ndarray
    train_covariance: np.ndarray
    objective: float
    logdet_row_covariance: float
    logdet_axis_covariance: float
    intercept_precision: float
    train_traits_sha256: str
    optimization: dict[str, Any] = field(default_factory=dict)
    family_train: tuple[str, ...] | None = None
    genus_train: tuple[str, ...] | None = None
    source_kernel_sha256: str | None = None
    _cholesky: Any = field(default=None, repr=False)
    _alpha: np.ndarray = field(default=None, repr=False)
    _inverse_ones: np.ndarray = field(default=None, repr=False)

    def summary(self) -> dict[str, Any]:
        return {
            "model": self.model, "parameters": self.parameters.copy(),
            "n_train": self.n_train, "n_axes": 2,
            "trait_units": "supplied_units_no_rescaling",
            "objective": self.objective,
            "intercept": self.intercept.tolist(),
            "axis_covariance": self.axis_covariance.tolist(),
            "intercept_precision": self.intercept_precision,
            "train_traits_sha256": self.train_traits_sha256,
            "source_kernel_sha256": self.source_kernel_sha256,
            "row_condition_number": float(np.linalg.cond(self.train_covariance)),
            "optimization": self.optimization,
            "uncertainty_scope": "Gaussian covariance using plug-in REML axis covariance; no S-parameter integration",
        }


@dataclass(frozen=True)
class GaussianPrediction:
    mean: np.ndarray
    row_covariance: np.ndarray
    axis_covariance: np.ndarray
    diagnostics: dict[str, Any]


def _matrix(a, name: str) -> np.ndarray:
    value = np.array(a, dtype=float, copy=True)
    if value.ndim != 2 or not np.isfinite(value).all():
        raise ModelInputError(f"{name} must be a finite 2-D matrix")
    return value


def _traits(y) -> np.ndarray:
    y = _matrix(y, "training_traits")
    if y.shape[1] != 2 or y.shape[0] < 3:
        raise ModelInputError("Two trait axes and at least three training species required")
    return y


def _symmetric(a, name: str, *, unit_diagonal=False, check_psd=False) -> np.ndarray:
    value = _matrix(a, name)
    if value.shape[0] != value.shape[1] or value.shape[0] == 0:
        raise ModelInputError(f"{name} must be a nonempty square matrix")
    if not np.allclose(value, value.T, rtol=1e-11, atol=1e-12):
        raise ModelInputError(f"{name} is not symmetric")
    value = (value + value.T) / 2
    if unit_diagonal and not np.allclose(np.diag(value), 1, rtol=0, atol=1e-10):
        raise ModelInputError(f"{name} must have unit diagonal")
    if check_psd:
        eig = np.linalg.eigvalsh(value)
        if eig[0] < -1e-10 * max(1.0, float(eig[-1])):
            raise ModelInputError(f"{name} is not positive semidefinite: {eig[0]}")
    return value


def _digest(a: np.ndarray) -> str:
    array = np.ascontiguousarray(a, dtype="<f8")
    return hashlib.sha256(json.dumps(array.shape).encode() + array.tobytes()).hexdigest()


def _profile(y: np.ndarray, v: np.ndarray, model: str, params: dict[str, float]) -> GaussianFit:
    """REML profile; no ridge/jitter is added to V or S."""
    n, p = y.shape
    if v.shape != (n, n):
        raise ModelInputError("Training row kernel dimension differs from training traits")
    try:
        chol = cho_factor(v, lower=True, check_finite=False)
        one = np.ones(n)
        inverse_ones = cho_solve(chol, one, check_finite=False)
        inverse_y = cho_solve(chol, y, check_finite=False)
        precision = float(one @ inverse_ones)
        if not np.isfinite(precision) or precision <= 0:
            raise ModelInputError("Nonpositive GLS intercept precision")
        intercept = (one @ inverse_y) / precision
        residual = y - intercept
        alpha = cho_solve(chol, residual, check_finite=False)
        s = residual.T @ alpha / (n - 1)
        s = (s + s.T) / 2
        axis_eigenvalues = np.linalg.eigvalsh(s)
        if axis_eigenvalues[0] <= 64*np.finfo(float).eps*max(0.,float(axis_eigenvalues[-1])):
            raise ModelInputError("Residual axis covariance is numerically rank deficient; no ridge added")
        chol_s = cho_factor(s, lower=True, check_finite=False)
        logdet_v = float(2 * np.log(np.diag(chol[0])).sum())
        logdet_s = float(2 * np.log(np.diag(chol_s[0])).sum())
        objective = p * logdet_v + p * np.log(precision) + (n - 1) * logdet_s
    except (np.linalg.LinAlgError, ValueError) as exc:
        raise ModelInputError(f"Non-positive-definite covariance or residual axis covariance: {exc}") from exc
    if not np.isfinite(objective):
        raise ModelInputError("Nonfinite REML profile objective")
    return GaussianFit(model, params.copy(), n, intercept.copy(), s.copy(), v.copy(),
                       float(objective), logdet_v, logdet_s, precision, _digest(y),
                       _cholesky=chol, _alpha=alpha.copy(), _inverse_ones=inverse_ones.copy())


def fit_fixed_covariance(training_traits, training_covariance, *, model="FIXED", parameters=None) -> GaussianFit:
    """Fit GLS intercept/S under one externally specified unit-diagonal row covariance."""
    y = _traits(training_traits)
    v = _symmetric(training_covariance, "training_covariance", unit_diagonal=True)
    return _profile(y, v, model, parameters or {})


def fit_iid(training_traits) -> GaussianFit:
    y = _traits(training_traits)
    fit = _profile(y, np.eye(len(y)), "IID", {"w0": 1.0})
    fit.optimization = {"method": "fixed", "converged": True, "candidate_count": 1,
                        "selected_objective": fit.objective, "jitter_added": 0.0}
    return fit


def _labels(values: Sequence[str], n: int, name: str) -> tuple[str, ...]:
    if len(values) != n:
        raise ModelInputError(f"{name} length differs from species count")
    labels = tuple(values)
    if any(not isinstance(x, str) or not x.strip() or x.strip().lower() in {"nan", "none", "na"} for x in labels):
        raise ModelInputError(f"{name} contains missing/invalid labels; missing labels must never form a shared group")
    return labels


def _consistent_taxonomy(family, genus):
    mapping: dict[str, str] = {}
    for f, g in zip(family, genus):
        if g in mapping and mapping[g] != f:
            raise ModelInputError(f"Genus {g!r} assigned to multiple families")
        mapping[g] = f


def _same(left, right) -> np.ndarray:
    return np.equal.outer(np.asarray(left, dtype=object), np.asarray(right, dtype=object)).astype(float)


def taxonomy_kernel(family, genus, *, w0: float, wF: float, wG: float) -> np.ndarray:
    n = len(family)
    f, g = _labels(family, n, "family"), _labels(genus, n, "genus")
    _consistent_taxonomy(f, g)
    weights = np.array([w0, wF, wG], dtype=float)
    if not np.isfinite(weights).all() or (weights < 0).any() or not np.isclose(weights.sum(), 1, atol=1e-12, rtol=0):
        raise ModelInputError("Taxonomy weights must be nonnegative and sum to one")
    return w0 * np.eye(n) + wF * _same(f, f) + wG * _same(g, g)


def _candidate(objective, params, method, *, success=True, message="", initial=None, nit=None, nfev=None):
    serial_params = {k:float(v) if np.isfinite(v) else None for k,v in params.items()}
    return {"method": method, "parameters": serial_params,
            "objective": float(objective) if np.isfinite(objective) else None,
            "valid": bool(np.isfinite(objective)), "optimizer_success": bool(success),
            "message": str(message), "initial": initial, "nit": nit, "nfev": nfev}


def _choose(candidates, config: OptimizerConfig):
    valid = [c for c in candidates if c["valid"] and c["optimizer_success"]]
    if not valid:
        raise ModelFitError("All optimization candidates invalid or unconverged")
    optimum = min(c["objective"] for c in valid)
    tolerance = config.tie_rtol * max(1.0, abs(optimum))
    unresolved = [c for c in candidates if c["valid"] and not c["optimizer_success"] and c["objective"] < optimum-tolerance]
    if unresolved:
        best=min(unresolved,key=lambda c:c["objective"])
        raise ModelFitError("A feasible unconverged candidate improves materially on the converged candidates: "
                            + json.dumps(best,sort_keys=True,allow_nan=False))
    tied = [c for c in valid if c["objective"] <= optimum + tolerance]
    # A deterministic preference for less off-diagonal structure only within numerical ties.
    selected = min(tied, key=lambda c: (c["parameters"].get("lambda", 1-c["parameters"].get("w0", 1)),
                                       tuple(sorted(c["parameters"].items())), c["method"]))
    return selected, optimum, tolerance


def fit_phylogeny(training_traits, phylogeny_train, *, config: OptimizerConfig | None=None) -> GaussianFit:
    config = config or OptimizerConfig()
    y = _traits(training_traits)
    k = _symmetric(phylogeny_train, "phylogeny_train", unit_diagonal=True, check_psd=True)
    if k.shape != (len(y), len(y)):
        raise ModelInputError("Phylogeny training kernel dimension mismatch")
    eye = np.eye(len(y)); invalid = []
    cache: dict[float, float] = {}
    def objective(lam):
        lam = float(lam)
        if lam not in cache:
            try:
                cache[lam] = _profile(y, (1-lam)*eye + lam*k, "PHY", {"lambda":lam}).objective
            except ModelInputError as exc:
                cache[lam] = np.inf
                invalid.append({"lambda":lam,"reason":str(exc)})
        return cache[lam]
    candidates = [_candidate(objective(lam), {"lambda":lam}, "endpoint") for lam in [0.0, 1.0]]
    result = minimize_scalar(objective, bounds=(0, 1), method="bounded",
        options={"xatol":config.scalar_xatol,"maxiter":config.maxiter})
    candidates.append(_candidate(objective(result.x), {"lambda":float(result.x)}, "bounded",
        success=result.success, message=result.message, nit=int(result.nit), nfev=int(result.nfev)))
    selected, optimum, tie = _choose(candidates, config)
    lam = selected["parameters"]["lambda"]
    fit = _profile(y, (1-lam)*eye + lam*k, "PHY", {"lambda":lam})
    fit.source_kernel_sha256 = _digest(k)
    fit.optimization = {"method":"bounded_plus_endpoints", "converged":bool(result.success),
        "selected_method":selected["method"],"candidates":candidates,"invalid_evaluations":invalid,
        "unique_evaluations":len(cache),"best_numerical_objective":optimum,"tie_tolerance":tie,
        "config":vars(config).copy(),"jitter_added":0.0}
    return fit


def fit_taxonomy(training_traits, family_train, genus_train, *, config: OptimizerConfig | None=None) -> GaussianFit:
    config = config or OptimizerConfig()
    if not (0 < config.nugget_floor < 1):
        raise ModelInputError("Taxonomy nugget_floor must lie strictly between zero and one")
    y = _traits(training_traits); n = len(y)
    family = _labels(family_train, n, "family_train")
    genus = _labels(genus_train, n, "genus_train")
    _consistent_taxonomy(family, genus)
    f, g, eye = _same(family,family), _same(genus,genus), np.eye(n)
    upper = 1-config.nugget_floor
    cache: dict[tuple[float,float],float] = {}; invalid = []
    def clean(x):
        a = np.asarray(x, dtype=float)
        if a.shape != (2,) or not np.isfinite(a).all() or a.min() < -1e-8 or a.sum() > upper+1e-8:
            raise ModelInputError("Optimizer returned infeasible simplex coordinates")
        a = np.maximum(a,0)
        if a.sum()>upper:
            a *= upper/a.sum()  # only <=1e-8 numerical feasibility correction
        return float(a[0]),float(min(a[1],upper-a[0]))
    def params(x):
        wf,wg=clean(x)
        return {"w0":float(1-(wf+wg)),"wF":wf,"wG":wg}
    def objective(x):
        try:
            wf,wg=clean(x)
        except ModelInputError:
            return np.inf
        key=(wf,wg)
        if key not in cache:
            try:
                par=params(key)
                cache[key]=_profile(y,par["w0"]*eye+wf*f+wg*g,"TAX",par).objective
            except ModelInputError as exc:
                cache[key]=np.inf;invalid.append({"wF":wf,"wG":wg,"reason":str(exc)})
        return cache[key]
    vertices=[(0.,0.),(upper,0.),(0.,upper)]
    candidates=[_candidate(objective(x),params(x),"vertex") for x in vertices]
    edges=[("IID_F",lambda t:(t,0.)),("IID_G",lambda t:(0.,t)),("F_G",lambda t:(t,upper-t))]
    for name, transform in edges:
        r=minimize_scalar(lambda t:objective(transform(t)),bounds=(0,upper),method="bounded",
                          options={"xatol":config.scalar_xatol,"maxiter":config.maxiter})
        x=transform(r.x)
        candidates.append(_candidate(objective(x),params(x),"edge_"+name,success=r.success,
            message=r.message,nit=int(r.nit),nfev=int(r.nfev)))
    starts=vertices+[(upper/3,upper/3),(upper/2,0.),(0.,upper/2),(upper/2,upper/2)]
    for start in starts:
        def finite_objective(x):
            value=objective(x)
            return value if np.isfinite(value) else 1e100
        r=minimize(finite_objective,np.array(start),method="SLSQP",bounds=[(0,upper),(0,upper)],
                   constraints=[{"type":"ineq","fun":lambda x:upper-x[0]-x[1]}],
                   options={"ftol":config.simplex_ftol,"maxiter":config.maxiter})
        try:
            par=params(r.x); value=objective(r.x)
        except ModelInputError:
            par={"w0":float("nan"),"wF":float("nan"),"wG":float("nan")};value=np.inf
        candidates.append(_candidate(value,par,"simplex_multistart",success=r.success,
            message=r.message,initial=list(start),nit=int(r.nit),nfev=int(r.nfev)))
    selected,optimum,tie=_choose(candidates,config)
    par=selected["parameters"]
    fit=_profile(y,par["w0"]*eye+par["wF"]*f+par["wG"]*g,"TAX",par)
    fit.family_train,fit.genus_train=family,genus
    edge_converged=all(c["optimizer_success"] for c in candidates if c["method"].startswith("edge_"))
    simplex_success_count=sum(c["optimizer_success"] for c in candidates if c["method"]=="simplex_multistart")
    fit.optimization={"method":"simplex_multistart_plus_all_edges_and_vertices","converged":bool(edge_converged and simplex_success_count>0),
        "selected_method":selected["method"],"candidates":candidates,"invalid_evaluations":invalid,
        "all_edges_converged":edge_converged,"simplex_success_count":simplex_success_count,
        "unique_evaluations":len(cache),"best_numerical_objective":optimum,"tie_tolerance":tie,
        "config":vars(config).copy(),"feasibility_roundoff_limit":1e-8,"jitter_added":0.0}
    return fit


def conditional_predict(fit: GaussianFit, held_train_covariance, held_covariance) -> GaussianPrediction:
    cross=_matrix(held_train_covariance,"held_train_covariance")
    held=_symmetric(held_covariance,"held_covariance",unit_diagonal=True)
    m=len(held)
    if cross.shape!=(m,fit.n_train):
        raise ModelInputError("Held/training cross-covariance dimension mismatch")
    inverse_cross=cho_solve(fit._cholesky,cross.T,check_finite=False)
    mean=fit.intercept+cross@fit._alpha
    gap=np.ones(m)-cross@fit._inverse_ones
    conditional=held-cross@inverse_cross
    conditional=(conditional+conditional.T)/2
    mean_uncertainty=np.outer(gap,gap)/fit.intercept_precision
    c=conditional+mean_uncertainty
    c=(c+c.T)/2
    eig=np.linalg.eigvalsh(c)
    tolerance=1e-9*max(1.,float(np.max(np.abs(np.diag(c)))))
    conditional_minimum=float(np.linalg.eigvalsh(conditional)[0])
    if conditional_minimum < -tolerance:
        raise ModelInputError(f"Conditional Schur covariance is not PSD: {conditional_minimum}; inconsistent kernel blocks")
    if eig[0]<-tolerance:
        raise ModelInputError(f"Predictive row covariance is not PSD: {eig[0]}; inconsistent kernel blocks")
    return GaussianPrediction(mean.copy(),c.copy(),fit.axis_covariance.copy(),{
        "mean_estimation_uncertainty_included":True,"minimum_row_covariance_eigenvalue":float(eig[0]),
        "minimum_conditional_schur_eigenvalue":conditional_minimum,
        "psd_roundoff_tolerance":tolerance,"row_covariance_projection_or_jitter":False,
        "training_traits_sha256":fit.train_traits_sha256,"source_model":fit.model,
        "mean_uncertainty_trace":float(np.trace(mean_uncertainty))})


def predict_iid(fit: GaussianFit, n_held: int) -> GaussianPrediction:
    if fit.model!="IID" or not isinstance(n_held,(int,np.integer)) or n_held<1:
        raise ModelInputError("IID prediction requires an IID fit and positive held species count")
    return conditional_predict(fit,np.zeros((n_held,fit.n_train)),np.eye(n_held))


def predict_taxonomy(fit: GaussianFit, family_held, genus_held) -> GaussianPrediction:
    if fit.model!="TAX" or fit.family_train is None or fit.genus_train is None:
        raise ModelInputError("Taxonomy prediction requires a taxonomy fit")
    m=len(family_held);f=_labels(family_held,m,"family_held");g=_labels(genus_held,m,"genus_held")
    _consistent_taxonomy(fit.family_train+f,fit.genus_train+g)
    p=fit.parameters
    cross=p["wF"]*_same(f,fit.family_train)+p["wG"]*_same(g,fit.genus_train)
    held=taxonomy_kernel(f,g,**p)
    return conditional_predict(fit,cross,held)


def predict_phylogeny(fit: GaussianFit, phylogeny_held_train, phylogeny_held) -> GaussianPrediction:
    if fit.model!="PHY":
        raise ModelInputError("Phylogeny prediction requires a phylogeny fit")
    cross=_matrix(phylogeny_held_train,"phylogeny_held_train")
    held=_symmetric(phylogeny_held,"phylogeny_held",unit_diagonal=True,check_psd=True)
    lam=fit.parameters["lambda"]
    return conditional_predict(fit,lam*cross,(1-lam)*np.eye(len(held))+lam*held)


def standardize_prediction(prediction: GaussianPrediction, trait_mean, trait_sd) -> GaussianPrediction:
    """Apply frozen two-axis scales after raw-log fitting, including covariance units."""
    center=np.asarray(trait_mean,dtype=float);scale=np.asarray(trait_sd,dtype=float)
    if center.shape!=(2,) or scale.shape!=(2,) or not np.isfinite(center).all() or not np.isfinite(scale).all() or (scale<=0).any():
        raise ModelInputError("Frozen trait_mean/trait_sd must be finite length-two vectors, with positive SDs")
    return GaussianPrediction((prediction.mean-center)/scale,prediction.row_covariance.copy(),
        prediction.axis_covariance/np.outer(scale,scale),
        {**prediction.diagnostics,"post_fit_trait_mean":center.tolist(),"post_fit_trait_sd":scale.tolist(),
         "standardization":"m_std=(m_raw-frozen_mean)/frozen_sd; S_std=D^-1 S_raw D^-1; row C unchanged"})


def expected_pair_distances(prediction: GaussianPrediction) -> dict[str,np.ndarray|int|float]:
    """Squared Euclidean distances; diagonal is zero for each species against itself."""
    m=prediction.mean;c=prediction.row_covariance
    delta=m[:,None,:]-m[None,:,:]
    plugin=np.einsum("ijk,ijk->ij",delta,delta)
    row_variance=np.diag(c)[:,None]+np.diag(c)[None,:]-2*c
    tol=1e-9*max(1.,float(np.max(np.abs(np.diag(c)))))
    if row_variance.min() < -tol:
        raise ModelInputError("Negative predicted variance of a species pair difference")
    tiny=int((row_variance<0).sum())
    row_variance=np.maximum(row_variance,0)  # only negative floating-point roundoff
    np.fill_diagonal(row_variance,0)
    uncertainty=float(np.trace(prediction.axis_covariance))*row_variance
    return {"expected":plugin+uncertainty,"plugin":plugin,"uncertainty":uncertainty,
            "roundoff_negative_variances_clipped":tiny,"roundoff_tolerance":tol}


def expected_rao_q(prediction: GaussianPrediction, weights) -> dict[str,np.ndarray]:
    """Rao Q = sum_i sum_j p_i p_j E||Y_i-Y_j||^2.

    One row per cell. Nonnegative weights are normalized within each cell.
    Empty/all-zero cells are rejected. One-species cells have Q=0 exactly.
    Matrix-normal identity includes joint species covariance, not only marginal variances.
    """
    w=np.asarray(weights,dtype=float)
    if w.ndim==1:w=w[None,:]
    if w.ndim!=2 or w.shape[0]<1 or w.shape[1]!=len(prediction.mean) or not np.isfinite(w).all() or (w<0).any() or (w.sum(axis=1)<=0).any():
        raise ModelInputError("Weights must be finite nonnegative cell-by-species rows with positive totals")
    p=w/w.sum(axis=1,keepdims=True);m=prediction.mean;c=prediction.row_covariance
    centered=m-m[0]  # translation invariance avoids loss of precision from a large common intercept
    mean_norm=np.einsum("ij,ij->i",centered,centered)
    weighted_mean=p@centered
    plugin=2*(p@mean_norm-np.einsum("ij,ij->i",weighted_mean,weighted_mean))
    variance_bracket=p@np.diag(c)-np.einsum("ij,ij->i",p@c,p)
    tol=1e-9*max(1.,float(np.max(np.abs(m)))**2,float(np.max(np.abs(np.diag(c)))))
    if plugin.min() < -tol or variance_bracket.min() < -tol:
        raise ModelInputError("Negative Rao component beyond floating-point tolerance")
    plugin=np.maximum(plugin,0);variance_bracket=np.maximum(variance_bracket,0)
    single=(p>0).sum(axis=1)==1
    plugin[single]=0;variance_bracket[single]=0
    uncertainty=2*float(np.trace(prediction.axis_covariance))*variance_bracket
    return {"expected":plugin+uncertainty,"plugin":plugin,"uncertainty":uncertainty,
            "normalized_weights":p,"positive_species_count":(p>0).sum(axis=1)}
