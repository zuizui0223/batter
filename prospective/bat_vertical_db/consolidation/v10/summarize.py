#!/usr/bin/env python3
"""Score frozen BatVerticalDB v0.9 core folds from v10 posterior files.

No models are fitted here. Full fits are descriptive posterior predictive
checks. CV summaries are released only when every supported canonical panel
fold in a mode has all five models with passing diagnostics. Missing, failed,
invalid and duplicate fits remain visible rather than changing the denominator.
"""
from __future__ import annotations

import argparse
import collections
import csv
import datetime as dt
import hashlib
import json
import math
import pathlib
from typing import Any

import numpy as np
from scipy.special import betaln, expit, gammaln, logsumexp


MODELS = ("M0", "M1", "M2", "M3", "M4")
HERE = pathlib.Path(__file__).resolve().parent
CORE = "capture_gedi_core_n5"
TRAITS = ("log_FL", "log_LD3_FL", "log_LD5_FL", "log_AR", "log_PF")
SEED = 20261214
BOOTSTRAP_REPLICATES = 10000
METRICS = (
    "log_predictive_density", "absolute_fraction_error", "signed_fraction_error",
    "observed_fraction", "predicted_mean_fraction", "covered_90", "covered_95",
)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def digest(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def seed_for(label: str) -> np.random.Generator:
    # Python's process-randomized hash is intentionally not used.
    word = int.from_bytes(hashlib.sha256(label.encode("utf-8")).digest()[:8], "little")
    return np.random.default_rng(np.random.SeedSequence([SEED, word]))


def json_default(value: Any) -> Any:
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, pathlib.Path):
        return str(value)
    raise TypeError(type(value).__name__)


def write_json(path: pathlib.Path, obj: Any) -> None:
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False, allow_nan=False,
                               default=json_default) + "\n", encoding="utf-8")


def read_csv(path: pathlib.Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def write_csv(path: pathlib.Path, rows: list[dict], required: list[str]) -> None:
    fields = list(dict.fromkeys([*required, *(k for row in rows for k in row)]))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def unique_ids(values: Any, label: str) -> list[str]:
    require(isinstance(values, list), label + " must be a list")
    require(all(isinstance(x, str) and x for x in values), label + " has invalid IDs")
    require(len(values) == len(set(values)), label + " contains duplicates")
    return values


def summarize_draws(draws: np.ndarray) -> dict[str, float]:
    values = np.asarray(draws, dtype=float).reshape(-1)
    require(values.size > 0 and bool(np.isfinite(values).all()), "nonfinite summary draws")
    quantiles = np.quantile(values, [.025, .05, .5, .95, .975])
    return dict(mean=float(values.mean()), median=float(quantiles[2]),
                lower_95=float(quantiles[0]), upper_95=float(quantiles[4]),
                lower_90=float(quantiles[1]), upper_90=float(quantiles[3]))


def beta_concentrations(p: np.ndarray, rho: np.ndarray,
                        eta: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Compute positive shapes without losing a small tail to rounded sigmoid.

    Saved eta is required for real fit files. The p-only path retains compatibility
    with analytic fixtures, using only a machine-epsilon log-PMF probability floor.
    A concentration outside floating-point range is an explicit failure, never an
    undocumented floor or degenerate replacement for a finite logit.
    """
    require(bool(np.isfinite(p).all()) and bool(((p >= 0) & (p <= 1)).all()),
            "probabilities must be finite and in [0, 1]")
    require(bool(np.isfinite(rho).all()) and bool(((rho > 0) & (rho < 1)).all()),
            "beta-binomial rho must be finite and strictly between 0 and 1")
    require(p.ndim == 2 and rho.shape == (p.shape[0],), "invalid flattened concentration shapes")
    if eta is None:
        eps = np.finfo(np.float64).eps
        bounded_p = np.clip(p, eps, 1 - eps)
        log_p, log_one_minus_p = np.log(bounded_p), np.log1p(-bounded_p)
    else:
        require(eta.shape == p.shape and bool(np.isfinite(eta).all()),
                "eta must be finite and match posterior probability shape")
        require(bool(np.allclose(p, expit(eta), rtol=1e-10, atol=1e-12)),
                "saved p differs from stable expit(eta)")
        log_p = -np.logaddexp(0.0, -eta)
        log_one_minus_p = -np.logaddexp(0.0, eta)
    log_kappa = (np.log1p(-rho) - np.log(rho))[:, None]
    with np.errstate(over="ignore", under="ignore"):
        alpha = np.exp(log_p + log_kappa)
        beta = np.exp(log_one_minus_p + log_kappa)
    require(bool(np.isfinite(alpha).all()) and bool(np.isfinite(beta).all())
            and bool((alpha > 0).all()) and bool((beta > 0).all()),
            "beta-binomial concentration outside positive floating-point range")
    return alpha, beta


def beta_binomial_logpmf(y: np.ndarray, n: np.ndarray,
                         p: np.ndarray, rho: np.ndarray,
                         eta: np.ndarray | None = None) -> np.ndarray:
    """Vectorized draws x rows log PMF; rho = 1 / (kappa + 1)."""
    alpha, beta = beta_concentrations(p, rho, eta)
    ans = (gammaln(n + 1) - gammaln(y + 1) - gammaln(n - y + 1)
           + betaln(y + alpha, n - y + beta) - betaln(alpha, beta))
    require(bool(np.isfinite(ans).all()), "nonfinite beta-binomial log density")
    return ans


def posterior_predictions(p: np.ndarray, rho: np.ndarray, y: np.ndarray,
                          n: np.ndarray, label: str,
                          eta: np.ndarray | None = None) -> tuple[list[dict], dict]:
    """Compute row summaries and replicated aggregates, preserving joint p draws."""
    flat_p = np.asarray(p, dtype=np.float64).reshape(-1, p.shape[-1])
    flat_rho = np.asarray(rho, dtype=np.float64).reshape(-1)
    require(flat_p.shape[0] == flat_rho.size, "rho and probability draw counts differ")
    if eta is not None:
        require(np.shape(eta) == np.shape(p), "eta and probability shapes differ")
        flat_eta = np.asarray(eta, dtype=np.float64).reshape(flat_p.shape)
    else:
        flat_eta = None
    lp = beta_binomial_logpmf(y, n, flat_p, flat_rho, flat_eta)
    row_logscore = logsumexp(lp, axis=0) - math.log(flat_p.shape[0])
    expected = (expit(flat_eta) if flat_eta is not None else flat_p).mean(axis=0)
    observed = y / n
    # Real fits use positive shapes from finite eta even when sigmoid rounds to
    # one. Endpoint degeneracy applies only to p-only compatibility fixtures.
    rng = seed_for("posterior_predictive:" + label)
    if flat_eta is not None:
        alpha, beta = beta_concentrations(flat_p, flat_rho, flat_eta)
        q = rng.beta(alpha, beta)
    else:
        kappa = ((1 - flat_rho) / flat_rho)[:, None]
        alpha, beta = flat_p * kappa, (1 - flat_p) * kappa
        q = np.array(flat_p, copy=True)
        interior = (flat_p > 0) & (flat_p < 1)
        q[interior] = rng.beta(alpha[interior], beta[interior])
    replicated = rng.binomial(n[None, :], q)
    intervals = np.quantile(replicated, [.025, .05, .95, .975], axis=0,
                            method="inverted_cdf")
    rows = []
    for i in range(n.size):
        rows.append(dict(
            upper_count=int(y[i]), lower_count=int(n[i] - y[i]), total_count=int(n[i]),
            observed_fraction=float(observed[i]), predicted_mean_fraction=float(expected[i]),
            log_predictive_density=float(row_logscore[i]),
            absolute_fraction_error=float(abs(expected[i] - observed[i])),
            signed_fraction_error=float(expected[i] - observed[i]),
            predictive_count_lower_90=int(intervals[1, i]),
            predictive_count_upper_90=int(intervals[2, i]),
            predictive_count_lower_95=int(intervals[0, i]),
            predictive_count_upper_95=int(intervals[3, i]),
            covered_90=int(intervals[1, i] <= y[i] <= intervals[2, i]),
            covered_95=int(intervals[0, i] <= y[i] <= intervals[3, i]),
            posterior_draws=int(flat_rho.size),
        ))
    zero_lp = beta_binomial_logpmf(np.zeros_like(y), n, flat_p, flat_rho, flat_eta)
    allupper_lp = beta_binomial_logpmf(n, n, flat_p, flat_rho, flat_eta)
    checks = dict(
        scope="in_sample_conditional_posterior_predictive_when_kind_full",
        aggregation="equal weight per recorded pair; not an independent validation score",
        rows=int(n.size), draws=int(flat_rho.size),
        observed=dict(zero_upper_pairs=int((y == 0).sum()),
                      all_upper_pairs=int((y == n).sum()),
                      mean_upper_fraction=float(observed.mean())),
        expected=dict(zero_upper_pairs=float(np.exp(zero_lp).mean(axis=0).sum()),
                      all_upper_pairs=float(np.exp(allupper_lp).mean(axis=0).sum()),
                      mean_upper_fraction=float(expected.mean())),
        replicated=dict(zero_upper_pairs=summarize_draws((replicated == 0).sum(axis=1)),
                        all_upper_pairs=summarize_draws((replicated == n).sum(axis=1)),
                        mean_upper_fraction=summarize_draws((replicated / n).mean(axis=1))),
        interval_coverage=dict(nominal_90=float(np.mean([r["covered_90"] for r in rows])),
                               nominal_95=float(np.mean([r["covered_95"] for r in rows]))),
        simulation="one beta-binomial count per joint posterior draw and row; shared latent p draws retained",
        concentration_calculation=("stable log sigmoid from saved eta" if flat_eta is not None
                                   else "p-only analytic-fixture compatibility path"),
        seed=SEED,
    )
    return rows, checks


def parameter_rows(meta: dict, arrays: dict[str, np.ndarray], shape: tuple) -> list[dict]:
    required = ["alpha", "sigma_landscape", "rho"]
    index = MODELS.index(meta["model"])
    if index >= 1:
        required += ["sigma_phylo", "sigma_species"]
    if index >= 2:
        required += ["beta"]
    if index >= 3:
        required += ["gamma"]
    if index >= 4:
        required += ["delta"]
    supplied = meta.get("main_parameter_names", [])
    require(isinstance(supplied, list) and all(isinstance(x, str) for x in supplied),
            "main_parameter_names must contain NPZ base keys")
    result = []
    for name in dict.fromkeys([*required, *supplied]):
        require(name in arrays, "missing full-fit parameter " + name)
        arr = np.asarray(arrays[name], dtype=float)
        require(arr.shape[:2] == shape and arr.ndim >= 2,
                "parameter chain/draw dimensions disagree: " + name)
        require(bool(np.isfinite(arr).all()), "nonfinite parameter: " + name)
        if name == "beta":
            require(arr.shape[2:] == (5,), "beta must have the five frozen trait coefficients")
        if arr.ndim == 2:
            components = [(name, arr)]
        else:
            components = []
            for ix in np.ndindex(arr.shape[2:]):
                suffix = TRAITS[ix[0]] if name == "beta" else ",".join(map(str, ix))
                components.append((name + "[" + suffix + "]", arr[(slice(None), slice(None), *ix)]))
        for label, vals in components:
            row = dict(fit_key=meta["fit_key"], model=meta["model"], kind="full",
                       parameter=label, diagnostics_passed=1, chains=shape[0],
                       draws_per_chain=shape[1], **summarize_draws(vals))
            row["posterior_probability_positive"] = (
                float((vals > 0).mean()) if name in {"beta", "gamma", "delta"} else "")
            row["interpretation"] = "full_fit_descriptive_equal_tailed_posterior_summary"
            result.append(row)
    return result


def prepare_inputs(input_dir: pathlib.Path) -> tuple[dict, dict, dict, dict]:
    roster = read_csv(input_dir / "capture_gedi_core_n5.csv")
    require(len(roster) == 99, "expected the frozen 99-pair core roster")
    by_id = {r["pair_id"]: r for r in roster}
    require(len(by_id) == 99, "core roster contains duplicate pair IDs")
    for row in roster:
        require(row["method"] == "capture", "acoustic row in capture core")
        for key in ("upper_count", "lower_count"):
            value = float(row[key])
            require(math.isfinite(value) and value >= 0 and value.is_integer(),
                    "invalid recorded capture count: " + row["pair_id"])
            row[key] = int(value)
        require(row["upper_count"] + row["lower_count"] >= 5, "core count below five")
    payloads = json.loads((input_dir / "fold_membership_and_train_scaling.json").read_text())
    require(isinstance(payloads, list), "fold membership is not a list")
    membership = {r["fold_id"]: r for r in payloads}
    require(len(membership) == len(payloads), "duplicate canonical fold membership ID")
    support_rows = [r for r in read_csv(input_dir / "fold_support.csv") if r["cohort"] == CORE]
    support = {r["fold_id"]: r for r in support_rows}
    require(len(support) == len(support_rows) and bool(support), "invalid core support manifest")
    for fid, row in support.items():
        require(fid in membership, "missing canonical fold payload " + fid)
        fold = membership[fid]
        train = unique_ids(fold["train_pair_ids"], fid + " train")
        test = unique_ids(fold["test_pair_ids"], fid + " test")
        require(set(train).issubset(by_id) and set(test).issubset(by_id), "fold outside core99")
        require(not (set(train) & set(test)), "overlapping canonical train and test")
        require(bool(fold["support_eligible"]) == (row["support_eligible"] == "1"),
                "support and fold membership disagree")
        require(all(by_id[x]["landscape_id"] == row["held_landscape"] for x in test),
                "canonical test landscape mismatch")
        require(all(by_id[x]["panel_id"] == row["test_panel"] for x in test),
                "canonical test panel mismatch")
        require(all(by_id[x]["landscape_id"] != row["held_landscape"] for x in train),
                "canonical training landscape leakage")
    provenance = {name: digest(input_dir / name) for name in (
        "capture_gedi_core_n5.csv", "fold_membership_and_train_scaling.json", "fold_support.csv")}
    return by_id, support, membership, provenance


def read_fit(path: pathlib.Path, fits_dir: pathlib.Path, by_id: dict,
             support: dict, membership: dict, expected_pins: dict[str, str]) -> dict:
    meta = json.loads(path.read_text(encoding="utf-8"))
    require(isinstance(meta, dict), "fit metadata is not an object")
    record = dict(metadata_file=path.name, fit_key=meta.get("fit_key"), model=meta.get("model"),
                  kind=meta.get("kind"), state=meta.get("state"),
                  diagnostics=meta.get("diagnostics"), fold_ids=meta.get("fold_ids", []))
    if meta.get("model") not in MODELS or meta.get("kind") not in {"full", "cv"}:
        return dict(record=record | {"score_state": "out_of_scope"})
    require(isinstance(meta.get("fit_key"), str) and bool(meta["fit_key"]), "missing fit_key")
    for field, expected in expected_pins.items():
        require(meta.get(field) == expected, "fit producer pin mismatch: " + field)
        record[field] = expected
    if meta.get("state") != "completed":
        return dict(record=record | {"score_state": "not_completed"})
    if not isinstance(meta.get("diagnostics"), dict) or meta["diagnostics"].get("passed") is not True:
        return dict(record=record | {"score_state": "diagnostics_not_passed"})
    train = unique_ids(meta.get("train_pair_ids"), "metadata train_pair_ids")
    test = unique_ids(meta.get("test_pair_ids"), "metadata test_pair_ids")
    require(set(train).issubset(by_id) and set(test).issubset(by_id), "fit contains non-core99 IDs")
    fold_ids = unique_ids(meta.get("fold_ids", []), "metadata fold_ids")
    if meta["kind"] == "full":
        require(set(train) == set(by_id) and set(test) == set(by_id), "full fit must train/test on core99")
        require(not fold_ids, "full fit cannot claim canonical held-out folds")
    else:
        if fold_ids and not any(fid in support for fid in fold_ids):
            return dict(record=record | {"score_state": "out_of_scope_noncore_folds"})
        require(bool(fold_ids), "CV fit has no canonical fold IDs")
        union = set()
        for fid in fold_ids:
            require(fid in support, "unknown/noncore canonical fold " + fid)
            require(support[fid]["support_eligible"] == "1", "fit claims unsupported frozen fold " + fid)
            require(set(train) == set(membership[fid]["train_pair_ids"]),
                    "training membership differs from frozen fold " + fid)
            union.update(membership[fid]["test_pair_ids"])
        require(set(test) == union, "combined CV test IDs differ from canonical union")
        require(not (set(train) & set(test)), "fit train/test IDs overlap")
    posterior_name = meta.get("posterior_npz")
    require(isinstance(posterior_name, str) and bool(posterior_name), "missing posterior_npz")
    posterior_path = (path.parent / posterior_name).resolve()
    require(posterior_path.parent == fits_dir.resolve(), "posterior NPZ must be in fits directory")
    require(posterior_path.is_file(), "posterior NPZ missing")
    posterior_digest = digest(posterior_path)
    require(meta.get("posterior_npz_sha256") == posterior_digest,
            "posterior NPZ digest does not match producer metadata")
    with np.load(posterior_path, allow_pickle=False) as archive:
        arrays = {key: archive[key] for key in archive.files}
    require({"p", "eta", "rho", "test_pair_ids"}.issubset(arrays),
            "missing posterior prediction arrays (real fits require saved eta)")
    require(arrays["test_pair_ids"].ndim == 1 and arrays["test_pair_ids"].astype(str).tolist() == test,
            "NPZ test ordering differs from metadata")
    p = np.asarray(arrays["p"], dtype=float)
    eta = np.asarray(arrays["eta"], dtype=float)
    rho = np.asarray(arrays["rho"], dtype=float)
    require(p.ndim == 3 and all(x > 0 for x in p.shape) and p.shape[-1] == len(test),
            "p must have chains x draws x test-rows shape")
    require(rho.shape == p.shape[:2], "rho must have chains x draws shape")
    require(eta.shape == p.shape and bool(np.isfinite(eta).all()),
            "eta must be finite with chains x draws x test-rows shape")
    y = np.array([by_id[x]["upper_count"] for x in test], dtype=np.int64)
    n = y + np.array([by_id[x]["lower_count"] for x in test], dtype=np.int64)
    predictions, ppc = posterior_predictions(p, rho, y, n, meta["fit_key"], eta=eta)
    scores = {pid: row for pid, row in zip(test, predictions)}
    parameters = parameter_rows(meta, arrays, p.shape[:2]) if meta["kind"] == "full" else []
    record.update(score_state="valid", posterior_file=posterior_path.name,
                  metadata_sha256=digest(path), posterior_sha256=posterior_digest,
                  producer_integrity_pins_verified=True,
                  chains=p.shape[0], draws_per_chain=p.shape[1], train_rows=len(train), test_rows=len(test))
    return dict(record=record, meta=meta, scores=scores, parameters=parameters, ppc=ppc)


def mean_metrics(rows: list[dict]) -> dict[str, float]:
    require(bool(rows), "cannot aggregate an empty set")
    return {key: float(np.mean([row[key] for row in rows])) for key in METRICS}


def stratified_cv_diagnostics(mode: str, prediction_rows: list[dict]) -> list[dict]:
    """Add the predefined seen/unseen report without changing primary scores.

    Caller must pass a mode with every supported canonical fold complete for
    every model. Each subgroup has its own panel and landscape coverage; this
    does not create a matched seen-versus-unseen contrast.
    """
    grouped_models = {model: [r for r in prediction_rows if r["kind"] == "cv"
                             and r["mode"] == mode and r["model"] == model]
                      for model in MODELS}
    require(all(grouped_models.values()), "stratified diagnostics require every model")
    reference = {r["pair_id"] for r in grouped_models["M0"]}
    for model, rows in grouped_models.items():
        require(len(rows) == len({r["pair_id"] for r in rows}),
                "duplicate test pair within stratified CV mode " + mode + " " + model)
        require({r["pair_id"] for r in rows} == reference,
                "different model rosters in stratified CV mode " + mode)
        require(all(r["cv_mode_complete"] == 1 for r in rows),
                "incomplete CV mode cannot release stratified diagnostic scores")
    output = []
    for grouping in ("taxon_seen_in_training", "genus_seen_in_training"):
        for seen in (1, 0):
            reference_subgroup = {r["pair_id"] for r in grouped_models["M0"] if r[grouping] == seen}
            for model, rows in grouped_models.items():
                selected = [r for r in rows if r[grouping] == seen]
                require({r["pair_id"] for r in selected} == reference_subgroup,
                        "seen/unseen membership differs between matched models")
                panels = collections.defaultdict(list)
                for row in selected:
                    panels[row["fold_id"]].append(row)
                forests = collections.defaultdict(list)
                for panel_rows in panels.values():
                    forests[panel_rows[0]["landscape_id"]].append(mean_metrics(panel_rows))
                forest_scores = [mean_metrics(panel_means) for panel_means in forests.values()]
                record = dict(
                    mode=mode, model=model, grouping=grouping,
                    subgroup="seen" if seen else "unseen", seen_in_training=seen,
                    status="complete_mode_subgroup_diagnostic" if selected else "empty_subgroup_in_complete_mode",
                    test_rows=len(selected), taxon_keys=len({r["taxon_key"] for r in selected}),
                    genera=len({r["genus"] for r in selected}), panels=len(panels), landscapes=len(forests),
                    landscape_ids=";".join(sorted(forests)),
                    panels_with_one_subgroup_row=sum(len(rr) == 1 for rr in panels.values()),
                    mode_test_rows=len(rows), mode_panels=len({r["fold_id"] for r in rows}),
                    mode_landscapes=len({r["landscape_id"] for r in rows}),
                    fraction_of_mode_test_rows=len(selected) / len(rows),
                    subgroup_pair_ids_sha256=hashlib.sha256(
                        ("\n".join(sorted(reference_subgroup)) + "\n").encode()).hexdigest(),
                    aggregation="mean subgroup rows within panel; mean nonempty panels within landscape; mean subgroup landscapes",
                    interpretation="descriptive within subgroup; seen/unseen groups differ in taxa and spatial coverage and are not a matched contrast",
                )
                if forest_scores:
                    record.update(mean_metrics(forest_scores))
                output.append(record)
    return output


def delta_summary(values: np.ndarray, label: str) -> dict:
    values = np.asarray(values, dtype=float)
    require(values.ndim == 1 and values.size > 0 and bool(np.isfinite(values).all()), "invalid forest deltas")
    result = dict(mean=float(values.mean()), positive_landscapes=int((values > 0).sum()),
                  zero_landscapes=int((values == 0).sum()), negative_landscapes=int((values < 0).sum()),
                  landscapes=int(values.size))
    if values.size > 1:
        deleted = (values.sum() - values) / (values.size - 1)
        result.update(delete_one_landscape_mean_min=float(deleted.min()),
                      delete_one_landscape_mean_max=float(deleted.max()))
    else:
        result.update(delete_one_landscape_mean_min=None, delete_one_landscape_mean_max=None)
    sampled = seed_for("paired_landscape_bootstrap:" + label).choice(
        values, size=(BOOTSTRAP_REPLICATES, values.size), replace=True).mean(axis=1)
    interval = np.quantile(sampled, [.025, .975])
    result.update(descriptive_paired_bootstrap_lower_95=float(interval[0]),
                  descriptive_paired_bootstrap_upper_95=float(interval[1]),
                  bootstrap_replicates=BOOTSTRAP_REPLICATES)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=pathlib.Path, required=True)
    parser.add_argument("--result-dir", type=pathlib.Path, required=True)
    args = parser.parse_args()
    input_dir, result_dir = args.input_dir.resolve(), args.result_dir.resolve()
    result_dir.mkdir(parents=True, exist_ok=True)
    by_id, support, membership, input_hashes = prepare_inputs(input_dir)
    expected_pins = {"contract_sha256": digest(HERE / "CONTRACT.json"),
                     "source_code_sha256": digest(HERE / "run_models.py")}
    fits_dir = result_dir / "fits"
    fits = []
    records = []
    for path in sorted(fits_dir.glob("*.json")) if fits_dir.exists() else []:
        try:
            fit = read_fit(path, fits_dir, by_id, support, membership, expected_pins)
            records.append(fit["record"])
            if fit["record"]["score_state"] == "valid":
                fits.append(fit)
        except (OSError, ValueError, TypeError, KeyError, IndexError, OverflowError) as error:
            records.append(dict(metadata_file=path.name, score_state="invalid",
                                error_type=type(error).__name__, reason=str(error)))
    # Duplicate claims do not authorize selecting the most favorable result.
    claims = collections.defaultdict(list)
    full_claims = collections.defaultdict(list)
    for fit in fits:
        meta = fit["meta"]
        if meta["kind"] == "full":
            full_claims[meta["model"]].append(fit)
        else:
            for fid in meta["fold_ids"]:
                claims[(meta["model"], fid)].append(fit)
    duplicate_claims = []
    for (model, fid), candidates in claims.items():
        if len(candidates) > 1:
            duplicate_claims.append(dict(kind="cv", model=model, fold_id=fid,
                                         fit_keys=[x["meta"]["fit_key"] for x in candidates]))
    for model, candidates in full_claims.items():
        if len(candidates) > 1:
            duplicate_claims.append(dict(kind="full", model=model,
                                         fit_keys=[x["meta"]["fit_key"] for x in candidates]))
    valid_claims = {key: val[0] for key, val in claims.items() if len(val) == 1}
    valid_full = {key: val[0] for key, val in full_claims.items() if len(val) == 1}
    modes = sorted({r["mode"] for r in support.values()})
    mode_summaries = {}
    for mode in modes:
        expected = sorted(fid for fid, r in support.items()
                          if r["mode"] == mode and r["support_eligible"] == "1")
        unsupported = [dict(fold_id=fid, held_landscape=r["held_landscape"],
                            failure_reasons=r["failure_reasons"])
                       for fid, r in sorted(support.items())
                       if r["mode"] == mode and r["support_eligible"] != "1"]
        missing = {model: [fid for fid in expected if (model, fid) not in valid_claims] for model in MODELS}
        common = [fid for fid in expected if all((model, fid) in valid_claims for model in MODELS)]
        complete = bool(expected) and not any(missing.values())
        mode_summaries[mode] = dict(
            status="COMPLETE_SUPPORTED_RETROSPECTIVE_CV" if complete else "INCOMPLETE_STATUS_ONLY",
            complete=complete, expected_supported_panel_folds=len(expected),
            expected_supported_landscapes=len({support[x]["held_landscape"] for x in expected}),
            expected_supported_fold_ids=expected, common_diagnostic_passed_fold_ids=common,
            missing_or_invalid_by_model=missing, frozen_unsupported_folds=unsupported,
            aggregate_scores_released=complete,
        )
    rows_out = []
    parameter_out = []
    ppc_out = dict(status="FULL_FIT_DESCRIPTIVE_ONLY", models={}, seed=SEED,
                   notes=["Checks reuse observed outcomes through the full-fit posterior.",
                          "Intervals are posterior predictive count intervals, not held-out calibration."])
    for model, fit in sorted(valid_full.items()):
        parameter_out.extend(fit["parameters"])
        ppc_out["models"][model] = fit["ppc"] | {"fit_key": fit["meta"]["fit_key"],
                                                 "diagnostics_passed": True}
        training_taxa = {by_id[x]["taxon_key"] for x in fit["meta"]["train_pair_ids"]}
        training_genera = {by_id[x]["genus"] for x in fit["meta"]["train_pair_ids"]}
        for pid in fit["meta"]["test_pair_ids"]:
            original = by_id[pid]
            rows_out.append(dict(kind="full", model=model, fit_key=fit["meta"]["fit_key"],
                fold_id="full", mode="full_descriptive", pair_id=pid,
                landscape_id=original["landscape_id"], panel_id=original["panel_id"],
                taxon_key=original["taxon_key"], genus=original["genus"],
                taxon_seen_in_training=int(original["taxon_key"] in training_taxa),
                genus_seen_in_training=int(original["genus"] in training_genera), diagnostics_passed=1,
                score_role="in_sample_posterior_predictive_diagnostic", cv_mode_complete="",
                **fit["scores"][pid]))
    panel_scores = {}
    for (model, fid), fit in sorted(valid_claims.items()):
        frozen = support[fid]
        selected = []
        training_taxa = {by_id[x]["taxon_key"] for x in fit["meta"]["train_pair_ids"]}
        training_genera = {by_id[x]["genus"] for x in fit["meta"]["train_pair_ids"]}
        for pid in membership[fid]["test_pair_ids"]:
            original = by_id[pid]
            selected.append(fit["scores"][pid])
            rows_out.append(dict(kind="cv", model=model, fit_key=fit["meta"]["fit_key"],
                fold_id=fid, mode=frozen["mode"], pair_id=pid,
                landscape_id=original["landscape_id"], panel_id=original["panel_id"],
                taxon_key=original["taxon_key"], genus=original["genus"],
                taxon_seen_in_training=int(original["taxon_key"] in training_taxa),
                genus_seen_in_training=int(original["genus"] in training_genera), diagnostics_passed=1,
                score_role="retrospective_held_landscape_prediction",
                cv_mode_complete=int(mode_summaries[frozen["mode"]]["complete"]),
                **fit["scores"][pid]))
        panel_scores[(model, fid)] = mean_metrics(selected)
    landscapes_out = []
    comparisons_out = []
    stratified_out = []
    for mode, status in mode_summaries.items():
        if not status["complete"]:
            continue
        stratified_out.extend(stratified_cv_diagnostics(mode, rows_out))
        expected = status["expected_supported_fold_ids"]
        forest_ids = sorted({support[fid]["held_landscape"] for fid in expected})
        forest_scores = {}
        model_scores = {}
        for model in MODELS:
            for landscape in forest_ids:
                fids = [fid for fid in expected if support[fid]["held_landscape"] == landscape]
                metrics = mean_metrics([panel_scores[(model, fid)] for fid in fids])
                forest_scores[(model, landscape)] = metrics
                previous = MODELS[MODELS.index(model) - 1] if model != "M0" else None
                row = dict(mode=mode, model=model, landscape_id=landscape,
                           status="complete_supported_mode", panels=len(fids),
                           pairs=sum(len(membership[fid]["test_pair_ids"]) for fid in fids),
                           previous_model=previous or "", **metrics)
                if previous is not None:
                    old = forest_scores[(previous, landscape)]
                    row.update(logscore_gain_vs_previous=metrics["log_predictive_density"] - old["log_predictive_density"],
                               absolute_error_reduction_vs_previous=old["absolute_fraction_error"] - metrics["absolute_fraction_error"])
                landscapes_out.append(row)
            model_scores[model] = mean_metrics([forest_scores[(model, f)] for f in forest_ids])
        comparisons = []
        for previous, added in zip(MODELS[:-1], MODELS[1:]):
            log_delta = np.array([forest_scores[(added, f)]["log_predictive_density"]
                                 - forest_scores[(previous, f)]["log_predictive_density"] for f in forest_ids])
            error_delta = np.array([forest_scores[(previous, f)]["absolute_fraction_error"]
                                   - forest_scores[(added, f)]["absolute_fraction_error"] for f in forest_ids])
            log_stats = delta_summary(log_delta, mode + ":" + added + "-" + previous + ":logscore")
            error_stats = delta_summary(error_delta, mode + ":" + added + "-" + previous + ":absolute_error")
            detail = dict(previous_model=previous, added_model=added,
                          logscore_gain=log_stats, absolute_fraction_error_reduction=error_stats,
                          per_landscape=[dict(landscape_id=f, logscore_gain=float(ld),
                                              absolute_fraction_error_reduction=float(ed))
                                         for f, ld, ed in zip(forest_ids, log_delta, error_delta)])
            comparisons.append(detail)
            flat = dict(mode=mode, status="complete_supported_mode", previous_model=previous,
                        added_model=added, landscapes=len(forest_ids), canonical_panel_folds=len(expected),
                        bootstrap_interpretation="descriptive paired landscape resampling; no independent confirmation")
            flat.update({"logscore_gain_" + k: v for k, v in log_stats.items()})
            flat.update({"absolute_error_reduction_" + k: v for k, v in error_stats.items()})
            comparisons_out.append(flat)
        status.update(model_scores=model_scores, comparisons=comparisons,
                      landscapes=forest_ids, aggregation="mean rows within panel, mean panels within landscape, mean landscapes")
    full_complete = all(model in valid_full for model in MODELS)
    all_cv_complete = bool(mode_summaries) and all(x["complete"] for x in mode_summaries.values())
    summary = dict(
        status=("COMPLETE_DEVELOPMENT_FIT_AND_RETROSPECTIVE_CV" if full_complete and all_cv_complete
                else "INCOMPLETE_STATUS_ONLY_FOR_UNFINISHED_COMPONENTS"),
        generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        core_cohort=CORE, roster_pairs=99, roster_taxon_keys=len({r["taxon_key"] for r in by_id.values()}),
        roster_landscapes=len({r["landscape_id"] for r in by_id.values()}),
        source_input_sha256=input_hashes, models=list(MODELS),
        expected_fit_producer_pins=expected_pins,
        integrity_amendment=dict(stage="pre_release_before_prediction_scoring", date_jst="2026-12-14",
            checks=["Producer contract hash equals adjacent CONTRACT.json.",
                    "Producer source hash equals adjacent run_models.py.",
                    "Every scored posterior NPZ matches its producer-recorded SHA-256."],
            mathematical_scoring_changed=False),
        full_fit=dict(complete=full_complete, diagnostic_passed_models=sorted(valid_full),
                      missing_or_invalid_models=[x for x in MODELS if x not in valid_full],
                      interpretation="in-sample posterior description only"),
        retrospective_cv=mode_summaries, fit_status_records=records,
        predefined_seen_unseen_reporting=dict(
            output="cv_seen_unseen_diagnostics.csv",
            definitions={"taxon_seen_in_training": "exact archive taxon key appears in this fit's training rows",
                         "genus_seen_in_training": "literal archive genus appears in this fit's training rows"},
            release_gate="all M0-M4 passing on every supported canonical fold in the mode",
            complete_modes=[mode for mode, value in mode_summaries.items() if value["complete"]],
            diagnostic_records=len(stratified_out), primary_scores_changed=False,
            warning="Each subgroup uses its own nonempty panels/landscapes; between-subgroup differences are not matched tests."),
        duplicate_claims=duplicate_claims, model_fitted_by_this_script=False,
        new_independent_holdouts=0, simulation_seed=SEED,
        score_definition="row log mean posterior beta-binomial PMF, including the observed-total binomial coefficient",
        numerical_parameterization="positive beta-binomial shapes from log_p=-logaddexp(0,-eta), log_1mp=-logaddexp(0,eta), and log_kappa=log1p(-rho)-log(rho); saved p cross-checked against expit(eta)",
        improvement_direction="positive logscore gain and positive absolute-fraction-error reduction favor the added model",
        aggregation="equal rows within panel; equal panels within landscape; equal landscapes",
        uncertainty_note="Delete-one-landscape ranges and 10000 paired landscape bootstrap intervals are descriptive; landscapes are few and data were previously exposed.",
        limitations=[
            "Prediction concerns recorded upper/lower capture proportions conditional on observed totals and effort ratios.",
            "Full-fit predictive checks are separate from retrospective held-landscape scores.",
            "No random-row LOO, AIC, causal-height estimate, new independent validation, or SDM performance is calculated.",
            "Incomplete modes release fit status and raw valid predictions only; aggregate model comparisons are withheld.",
            "Frozen unsupported folds remain excluded with their original failure reasons; support thresholds are unchanged.",
            "Posterior predictive simulation preserves supplied shared latent probability draws across rows; observation-level beta-binomial noise is independent conditional on those draws.",
        ],
    )
    write_csv(result_dir / "row_predictions.csv", rows_out,
              ["kind", "model", "fit_key", "fold_id", "mode", "pair_id", "landscape_id", "panel_id", "taxon_key",
               "genus", "taxon_seen_in_training", "genus_seen_in_training"])
    write_csv(result_dir / "cv_seen_unseen_diagnostics.csv", stratified_out,
              ["mode", "model", "grouping", "subgroup", "status", "test_rows", "taxon_keys", "genera",
               "panels", "landscapes", "landscape_ids", *METRICS])
    write_csv(result_dir / "parameter_summary.csv", parameter_out,
              ["model", "fit_key", "parameter", "diagnostics_passed", "mean", "median", "lower_95", "upper_95", "posterior_probability_positive"])
    write_csv(result_dir / "per_landscape_scores.csv", landscapes_out,
              ["mode", "model", "landscape_id", "status", "panels", "pairs", *METRICS,
               "previous_model", "logscore_gain_vs_previous", "absolute_error_reduction_vs_previous"])
    write_csv(result_dir / "model_comparison.csv", comparisons_out,
              ["mode", "status", "previous_model", "added_model", "landscapes", "canonical_panel_folds"])
    write_json(result_dir / "posterior_predictive_checks.json", ppc_out)
    write_json(result_dir / "summary.json", summary)
    print(json.dumps(dict(status=summary["status"], full_models=sorted(valid_full),
                          cv_modes={key: {"complete": val["complete"],
                                          "common_panel_folds": len(val["common_diagnostic_passed_fold_ids"]),
                                          "expected_panel_folds": val["expected_supported_panel_folds"]}
                                    for key, val in mode_summaries.items()},
                          metadata_files=len(records), duplicate_claims=len(duplicate_claims),
                          valid_row_predictions=len(rows_out)), allow_nan=False))


if __name__ == "__main__":
    main()
