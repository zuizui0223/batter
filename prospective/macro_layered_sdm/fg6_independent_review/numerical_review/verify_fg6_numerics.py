"""Separate FG6 saved-coefficient/cache replay. Never import a fitting runner.

No optimizer is called. Full-data execution requires an explicit completion
flag and a successful non-audit-only FG6 manifest.
"""
import argparse
import csv
import hashlib
import io
import json
import platform
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

CODE_SHA = "6a21c786060df6fb81d8377510001c6e2f06cdc101c939c0fab41216782e835c"
PROTOCOL_COMMIT = "e1ffed29c0fbe21ce1c5d96bb1d7e156a9894dd9"
PROTOCOL_SHA = "c43686a7d866943b585faac758b323df6a29b476480de3e25db24025e95c33c8"
FG5_CODE_SHA = "22c3e3ea42838340969c3b140eb98f85b5ffb57f4b948088d5bab22f459d5faf"
REFERENCE_SHA = "02db0819bd0a3b948bef772e90b6366a38a8b5cf8ce1d56afe5243e1f50c0dc7"
FROZEN_SHA = "f79949511e4d24f0b95b649411a96c316aa38dfa95ec8d204f39bde3b9e3f35e"
PINS = {
    "fg4.zip": "e7a02e36ed0403221c2caf20cdbcc74b17a59801fe953f2f7212382e5078352a",
    "fg5.zip": "8d69a8ebfe59466e11614ef2fc712f072db4e52cf75d093e44db01f929b5b739",
    "b54.zip": "1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",
    "b58f.zip": "467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",
}
NPZ_SHA = "dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8"
BASE = ["bio1", "bio4", "bio5", "bio6", "bio12", "bio15", "within_entropy", "between_js",
        "horizontal_entropy", "RH98", "npp", "x", "y"]
FEATURES = {
    "CF": BASE,
    "CF_BG": BASE + ["background_resource"],
    "CF_BG_OWN": BASE + ["background_resource", "own_resource"],
    "CF_BG_OPP": BASE + ["background_resource", "opposing_resource"],
    "CF_BG_SAME": BASE + ["background_resource", "same_resource"],
    "CF_BG_OWN_OPP": BASE + ["background_resource", "own_resource", "opposing_resource"],
    "CF_BG_OWN_HALF": BASE + ["background_resource", "own_resource", "rel_half"],
}
ARMS = ["munster6", "updated6", "expanded7"]
PARAM_KEYS = ["beta", "mean", "sd", "keep", "reference_beta", "reference_mean", "reference_sd", "reference_keep"]


def require(value, message):
    if not bool(value):
        raise ValueError(message)


def sha(b):
    return hashlib.sha256(b).hexdigest()


def rows(b):
    return list(csv.DictReader(io.StringIO(b.decode("utf-8"))))


def open_zip(path, pin):
    raw = path.read_bytes()
    require(sha(raw) == pin, "archive SHA256 " + str(path))
    z = zipfile.ZipFile(io.BytesIO(raw))
    require(z.testzip() is None, "archive CRC " + str(path))
    return z


def member(z, name):
    names = [n for n in z.namelist() if n == name or n.endswith("/" + name)]
    require(len(names) == 1, "unique archive member " + name)
    return z.read(names[0])


def bool_value(v):
    require(v in (True, False, "True", "False"), "explicit Boolean value")
    return v is True or v == "True"


def fit_key(row, include_arm=True):
    fields = (["arm"] if include_arm else []) + ["frame", "level2", "bat", "model"]
    return tuple(str(row[k]) for k in fields)


def group_design(design):
    groups = defaultdict(list)
    for r in design:
        groups[(r["frame"], r["held_level2"], r["bat"])].append(r)
    return {key: sorted(q, key=lambda r: r["area"]) for key, q in groups.items()}


def build_input(q, response, model):
    X = np.array([[float(r[c]) for c in FEATURES[model]] for r in q], dtype=float)
    y = np.array([response[(r["area"], r["bat"])] for r in q], dtype=float)
    train = np.array([r["role"] == "train" for r in q], dtype=bool)
    require(np.isfinite(X).all() and np.isfinite(y).all() and 0 <= y.min() <= y.max() <= 1, "finite valid fit inputs")
    require(0 < y[train].mean() < 1, "finite unpenalized-intercept optimum")
    meta = {"frame": q[0]["frame"], "held": q[0]["held_level2"], "bat": q[0]["bat"], "model": model,
            "features": FEATURES[model], "areas": [r["area"] for r in q], "roles": [r["role"] for r in q],
            "penalty": .05, "intercept_penalized": False, "train_sd_ddof": 0, "train_sd_min": 1e-12,
            "newton_code_sha256": FG5_CODE_SHA, "reference_code_sha256": REFERENCE_SHA}
    xb = np.array(np.where(X == 0, 0., X), dtype="<f8", order="C").tobytes()
    yb = np.array(np.where(y == 0, 0., y), dtype="<f8", order="C").tobytes()
    fingerprint = sha(json.dumps(meta, sort_keys=True, separators=(",", ":")).encode() + xb + yb)
    return {"X": X, "y": y, "train": train, "meta": meta, "fingerprint": fingerprint}


def sigmoid(eta):
    out = np.empty_like(eta)
    positive = eta >= 0
    out[positive] = 1. / (1. + np.exp(-eta[positive]))
    e = np.exp(eta[~positive])
    out[~positive] = e / (1. + e)
    return out


def reconstruct(inp, par, prefix=""):
    X, y, train = inp["X"], inp["y"], inp["train"]
    XT = X[train]
    # Independently construct the train-only centering/scaling and augmented
    # matrices, without using any fitting implementation or saved predictions.
    mu = np.sum(XT, axis=0) / len(XT)
    sd = np.sqrt(np.sum((XT - mu) ** 2, axis=0) / len(XT))
    keep = sd > 1e-12
    saved_mu = np.asarray(par[prefix + "mean"], float)
    saved_sd = np.asarray(par[prefix + "sd"], float)
    saved_keep = np.asarray(par[prefix + "keep"], bool)
    require(np.array_equal(keep, saved_keep), "independent kept-column rule")
    mu_error = float(np.max(np.abs(mu - saved_mu)))
    sd_error = float(np.max(np.abs(sd - saved_sd)))
    require(np.array_equal(mu, saved_mu) and np.array_equal(sd, saved_sd), "exact independent training scaling")
    a = np.column_stack((np.ones(int(train.sum())), (XT[:, keep] - mu[keep]) / sd[keep]))
    b = np.column_stack((np.ones(int((~train).sum())), (X[~train][:, keep] - mu[keep]) / sd[keep]))
    beta = np.asarray(par[prefix + "beta"], float)
    require(len(beta) == a.shape[1] and np.isfinite(beta).all(), "finite coefficient dimensions")
    eta = a @ beta
    p = sigmoid(eta)
    objective = float(np.sum(np.logaddexp(0., eta) - y[train] * eta) / len(a) + .025 * np.dot(beta[1:], beta[1:]))
    gradient = np.dot(a.T, p - y[train]) / len(a)
    gradient[1:] += .05 * beta[1:]
    hessian = np.dot(a.T, (p * (1. - p))[:, None] * a) / len(a)
    hessian[1:, 1:] += .05 * np.eye(len(beta) - 1)
    held_eta = b @ beta
    held_p = sigmoid(held_eta)
    require(np.isfinite(held_eta).all() and np.isfinite(held_p).all(), "finite coefficient replay")
    return {"objective": objective, "gradient_inf": float(np.max(np.abs(gradient))),
            "intercept_score": float(gradient[0]), "minimum_hessian_eigenvalue": float(np.linalg.eigvalsh(hessian).min()),
            "held_eta": held_eta, "held_probability": held_p, "mean_error": mu_error, "sd_error": sd_error,
            "kept_predictors": int(keep.sum()), "dropped_columns": np.flatnonzero(~keep).tolist()}


def same_parameters(a, b):
    for k in PARAM_KEYS:
        x, y = a.get(k), b.get(k)
        if x is None or y is None:
            require(x is None and y is None, "cached reference availability " + k)
        else:
            require(np.array_equal(np.asarray(x), np.asarray(y)), "cached exact parameter equality " + k)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    p.add_argument("--inputs", type=Path)
    p.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    p.add_argument("--fits-complete", action="store_true")
    args = p.parse_args()
    require(args.fits_complete, "root must confirm all FG6 fits complete before numerical replay")
    root, result_dir = args.root.resolve(), args.root.resolve() / "fg6_results"
    input_dir = args.inputs.resolve() if args.inputs else root / "inputs"
    manifest = json.loads((result_dir / "manifest.json").read_bytes())
    require(manifest["audit_only"] is False, "completed scoring manifest required")
    require(manifest["code_sha256"] == CODE_SHA and sha((root / "fg6_resource_extension.py").read_bytes()) == CODE_SHA, "executed scorer hash")
    require(manifest["protocol_commit"] == PROTOCOL_COMMIT and manifest["protocol_sha256"] == PROTOCOL_SHA, "committed protocol identity")
    require(sha((root / "FG6_RESOURCE_EXTENSION_PROTOCOL.md").read_bytes()) == PROTOCOL_SHA, "protocol bytes")
    require(sha((root / "fg5_bounded_response.py").read_bytes()) == FG5_CODE_SHA, "unchanged primary helper")
    require(sha((root / "fg5_independent_solver.py").read_bytes()) == REFERENCE_SHA, "unchanged reference helper")
    for name, data in manifest["files"].items():
        require(sha((result_dir / name).read_bytes()) == data["sha256"], "output member hash " + name)
    z = {name: open_zip(input_dir / name, pin) for name, pin in PINS.items()}
    frozen = open_zip(root / "fg6_frozen_inputs.zip", FROZEN_SHA)
    raw_design = member(frozen, "design.csv")
    require(raw_design == (result_dir / "frozen_design.csv").read_bytes(), "exact frozen-design output")
    design = rows(raw_design)
    require(len(design) == 5795, "fixed design row count")
    old_design = rows(member(z["fg5.zip"], "frozen_design_replay.csv"))
    require(len(old_design) == 1830, "fixed old design row count")
    response_rows = rows((result_dir / "species_area_mapped_fraction.csv").read_bytes())
    area_col = next(iter(response_rows[0]))
    species = [k for k in response_rows[0] if k != area_col]
    require(len(response_rows) == 63 and len(species) == 7 and "sturnira tildae" in species, "63 by seven response rectangle")
    response = {(r[area_col], s): float(r[s]) for r in response_rows for s in species}
    require(len(response) == 441, "unique saved response keys")
    # This parser deliberately matches the inherited FG5 input interpretation.
    old_y = pd.read_csv(io.BytesIO(member(z["fg4.zip"], "species_area_mapped_fraction.csv")), index_col=0)
    require(old_y.shape == (63, 6), "saved original response dimensions")
    for area in old_y.index:
        for bat in old_y.columns:
            require(response[(area, bat)] == old_y.loc[area, bat], "unchanged exact old response")
    parents = rows(member(z["b58f.zip"], "parent_botanical_area.csv"))
    by_area = defaultdict(list)
    valid_areas = {r[area_col] for r in response_rows}
    for r in parents:
        if r["area_status"] == "UNIQUE" and r["area"] in valid_areas:
            by_area[r["area"]].append(int(r["parent_id"]))
    require(sum(map(len, by_area.values())) == 1602 and len(by_area) == 63, "independent parent census")
    npz = member(z["b54.zip"], "all_bat_range_cache.npz")
    require(sha(npz) == NPZ_SHA, "new response member hash")
    with np.load(io.BytesIO(npz), allow_pickle=False) as a:
        names = [" ".join(str(n).strip().casefold().replace("_", " ").split()) for n in a["names"]]
        require(names.count("sturnira tildae") == 1, "one new species response")
        new_bits = np.unpackbits(a["packed"][names.index("sturnira tildae")], count=51120)
    for area, ids in by_area.items():
        require(response[(area, "sturnira tildae")] == float(np.sum(new_bits[ids]) / len(ids)), "independent new species response replay")
    par_rows = json.loads((result_dir / "fitted_parameters.json").read_bytes())
    diag_rows = rows((result_dir / "fit_diagnostics.csv").read_bytes())
    pred_rows = rows((result_dir / "held_predictions.csv").read_bytes())
    require(len(par_rows) == len(diag_rows) == 1463 and len(pred_rows) == 1007, "logical evaluation census")
    pmap = {fit_key(r): r for r in par_rows}
    dmap = {fit_key(r): r for r in diag_rows}
    require(len(pmap) == len(dmap) == 1463 and pmap.keys() == dmap.keys(), "unique matching coefficient and diagnostic keys")
    predictions = {(r["arm"], r["frame"], r["level2"], r["bat"], r["area"]): r for r in pred_rows}
    require(len(predictions) == 1007, "unique held keys")
    old_params = {fit_key(r, False): r for r in json.loads(member(z["fg5.zip"], "fitted_parameters.json"))}
    old_diag = {fit_key(r, False): r for r in rows(member(z["fg5.zip"], "fit_diagnostics.csv"))}
    old_pred = {(r["frame"], r["level2"], r["bat"], r["area"]): r for r in rows(member(z["fg5.zip"], "fractional_logit_predictions.csv"))}
    require(len(old_params) == len(old_diag) == 462 and len(old_pred) == 318, "saved old cache census")
    bank = {}
    for (frame, held, bat), q in sorted(group_design(old_design).items()):
        for model in FEATURES:
            inp = build_input(q, response, model)
            key = (frame, held, bat, model)
            bank[inp["fingerprint"]] = {"inputs": inp, "source_arm": "baseline6", "source_fit_id": "|".join(key),
                                        "params": old_params[key], "diagnostics": old_diag[key], "prediction_arm": "baseline6"}
    require(len(bank) == 462, "unique initial cache fingerprints")
    review, origin_counts, source_flags, used_old = [], Counter(), Counter(), set()
    historical_ref_missing = 0
    basic_diag = ["train_n", "held_n", "kept_predictors", "newton_iterations", "newton_backtracks", "newton_roundoff_acceptances",
                  "newton_gradient_inf", "reference_gradient_inf", "reference_optimizer_status", "objective_difference",
                  "prediction_difference", "beta_difference", "objective", "held_min", "held_max"]
    for arm in ARMS:
        groups = group_design([r for r in design if r["arm"] == arm])
        for (frame, held, bat), q in sorted(groups.items()):
            for model in FEATURES:
                key = (arm, frame, held, bat, model)
                par, diag = pmap[key], dmap[key]
                inp = build_input(q, response, model)
                fp = inp["fingerprint"]
                require(fp == par["full_input_sha256"] == diag["full_input_sha256"], "full raw-input fingerprint")
                require(par["feature_columns"] == FEATURES[model], "fixed predictor column identities")
                cached = fp in bank
                if cached:
                    donor = bank[fp]
                    expected_origin = "reused_fg5" if donor["source_arm"] == "baseline6" else "reused_fg6"
                    require(inp["meta"] == donor["inputs"]["meta"] and np.array_equal(inp["X"], donor["inputs"]["X"])
                            and np.array_equal(inp["y"], donor["inputs"]["y"]), "full exact donor input identity")
                    same_parameters(par, donor["params"])
                    for field in basic_diag:
                        require(float(diag[field]) == float(donor["diagnostics"][field]), "unchanged donor diagnostic " + field)
                    require(bool_value(diag["reference_optimizer_success"]) == bool_value(donor["diagnostics"]["reference_optimizer_success"]), "unchanged donor success flag")
                    require(diag["reference_optimizer_message"] == donor["diagnostics"]["reference_optimizer_message"], "unchanged donor status message")
                else:
                    expected_origin = "new_fit"
                    donor = {"inputs": inp, "source_arm": arm, "source_fit_id": "|".join(key[1:]), "params": par,
                             "diagnostics": diag, "prediction_arm": arm}
                    bank[fp] = donor
                require(diag["evaluation_origin"] == par["evaluation_origin"] == expected_origin, "independent cache-origin reconstruction")
                require(diag["cache_source_arm"] == par["cache_source_arm"] == donor["source_arm"], "source arm identity")
                require(diag["cache_source_fit_id"] == par["cache_source_fit_id"] == donor["source_fit_id"], "source fit identity")
                origin_counts[expected_origin] += 1
                if expected_origin == "reused_fg5":
                    used_old.add(fp)
                source_flags[(diag["reference_optimizer_success"], diag["reference_optimizer_status"], diag["reference_optimizer_message"])] += 1
                a = reconstruct(inp, par)
                require(a["gradient_inf"] <= 1e-10, "independent primary gradient certificate")
                require(a["kept_predictors"] == int(diag["kept_predictors"]) and a["dropped_columns"] == json.loads(diag["dropped_columns"]), "saved variable-admission diagnostic")
                require(int(inp["train"].sum()) == int(diag["train_n"]) and int((~inp["train"]).sum()) == int(diag["held_n"]), "saved fold sizes")
                obj_error = abs(a["objective"] - float(diag["objective"]))
                grad_error = abs(a["gradient_inf"] - float(diag["newton_gradient_inf"]))
                require(obj_error < 1e-12 and grad_error < 1e-12, "primary objective and gradient replay")
                held_q = [r for r in q if r["role"] == "held"]
                actual = [predictions[(arm, frame, held, bat, r["area"])] for r in held_q]
                for r, y in zip(actual, inp["y"][~inp["train"]]):
                    require(float(r["observed"]) == y, "prediction response alignment")
                saved_p = np.array([float(r[model]) for r in actual])
                saved_eta = np.array([float(r["eta_" + model]) for r in actual])
                prediction_error = float(np.max(np.abs(a["held_probability"] - saved_p)))
                eta_error = float(np.max(np.abs(a["held_eta"] - saved_eta)))
                require(prediction_error < 1e-12 and eta_error < 1e-12, "coefficient-to-prediction replay")
                if cached:
                    if donor["prediction_arm"] == "baseline6":
                        dp = [old_pred[(frame, held, bat, r["area"])] for r in held_q]
                    else:
                        dp = [predictions[(donor["prediction_arm"], frame, held, bat, r["area"])] for r in held_q]
                    require(np.array_equal(saved_p, np.array([float(r[model]) for r in dp]))
                            and np.array_equal(saved_eta, np.array([float(r["eta_" + model]) for r in dp])), "reported cached predictions remain exact originals")
                has_reference = par["reference_beta"] is not None
                require(has_reference == bool_value(diag["reference_coefficients_available"]), "reference coefficient availability")
                item = {"arm": arm, "frame": frame, "held_level2": held, "bat": bat, "model": model,
                        "evaluation_origin": expected_origin, "full_input_sha256": fp,
                        "primary_gradient_inf_recomputed": a["gradient_inf"], "primary_objective_error": obj_error,
                        "primary_gradient_error": grad_error, "prediction_error": prediction_error, "eta_error": eta_error,
                        "minimum_primary_hessian_eigenvalue": a["minimum_hessian_eigenvalue"],
                        "reference_coefficients_available": has_reference}
                if has_reference:
                    b = reconstruct(inp, par, "reference_")
                    require(b["gradient_inf"] <= 1e-8, "independent reference gradient certificate")
                    difference = abs(a["objective"] - b["objective"])
                    pdifference = float(np.max(np.abs(a["held_probability"] - b["held_probability"])))
                    bdifference = float(np.max(np.abs(np.asarray(par["beta"]) - np.asarray(par["reference_beta"]))))
                    require(difference <= 1e-10 and pdifference <= 1e-6 and bdifference <= 1e-6, "independent solver coefficient agreement")
                    ref_gradient_error = abs(b["gradient_inf"] - float(diag["reference_gradient_inf"]))
                    require(ref_gradient_error < 1e-12, "reference saved gradient replay")
                    require(abs(difference - float(diag["objective_difference"])) < 1e-12
                            and abs(pdifference - float(diag["prediction_difference"])) < 1e-12
                            and abs(bdifference - float(diag["beta_difference"])) < 1e-12, "saved solver-difference replay")
                    item.update(reference_gradient_inf_recomputed=b["gradient_inf"], reference_gradient_error=ref_gradient_error,
                                minimum_reference_hessian_eigenvalue=b["minimum_hessian_eigenvalue"],
                                solver_objective_difference_recomputed=difference, solver_prediction_difference_recomputed=pdifference,
                                solver_beta_difference_recomputed=bdifference)
                else:
                    require(expected_origin == "reused_fg5" and all(par[k] is None for k in PARAM_KEYS if k.startswith("reference_")), "only archived FG5 references lack coefficients")
                    require(float(diag["reference_gradient_inf"]) <= 1e-8 and float(diag["objective_difference"]) <= 1e-10
                            and float(diag["prediction_difference"]) <= 1e-6 and float(diag["beta_difference"]) <= 1e-6, "historical saved reference certificates")
                    historical_ref_missing += 1
                review.append(item)
    require(len(review) == 1463 and sum(origin_counts.values()) == 1463, "all numerical rows audited")
    r = json.loads((result_dir / "result.json").read_bytes())
    require(dict(origin_counts) == r["verification"]["evaluations_by_origin"]
            and origin_counts["new_fit"] == r["verification"]["new_fits"], "published origin totals match independent reconstruction")
    available = [q for q in review if q["reference_coefficients_available"]]
    new = [q for q in review if q["evaluation_origin"] == "new_fit"]
    metrics = {
        "primary_max_gradient_inf_recomputed": max(q["primary_gradient_inf_recomputed"] for q in review),
        "primary_max_objective_replay_error": max(q["primary_objective_error"] for q in review),
        "primary_max_gradient_replay_error": max(q["primary_gradient_error"] for q in review),
        "held_max_probability_replay_error": max(q["prediction_error"] for q in review),
        "held_max_eta_replay_error": max(q["eta_error"] for q in review),
        "reference_max_gradient_inf_recomputed_available": max(q["reference_gradient_inf_recomputed"] for q in available),
        "reference_max_gradient_replay_error": max(q["reference_gradient_error"] for q in available),
        "solver_max_objective_difference_recomputed_available": max(q["solver_objective_difference_recomputed"] for q in available),
        "solver_max_probability_difference_recomputed_available": max(q["solver_prediction_difference_recomputed"] for q in available),
        "solver_max_beta_difference_recomputed_available": max(q["solver_beta_difference_recomputed"] for q in available),
        "minimum_primary_hessian_eigenvalue": min(q["minimum_primary_hessian_eigenvalue"] for q in review),
        "minimum_reference_hessian_eigenvalue_available": min(q["minimum_reference_hessian_eigenvalue"] for q in available),
    }
    report = {"status": "PASS", "scope": "Separate saved-coefficient and cache reconstruction; no fitting-code import and no optimizer calls",
              "executed_code_sha256": CODE_SHA, "protocol_commit": PROTOCOL_COMMIT, "protocol_sha256": PROTOCOL_SHA,
              "frozen_input_sha256": FROZEN_SHA, "input_sha256": PINS,
              "logical_evaluations": len(review), "independently_reconstructed_origins": dict(origin_counts),
              "unique_FG5_source_fits_reused": len(used_old), "new_reference_coefficient_sets": len(new),
              "logical_reference_coefficient_replays": len(available), "historical_reference_coefficients_unavailable": historical_ref_missing,
              "exact_cache_inputs_parameters_and_reported_predictions": True, "all_old_response_values_identical": True,
              "new_species_response_reconstructed_from_original_range_and_parent_tables": True,
              "reference_termination_census": [{"success": k[0], "status": k[1], "message": k[2], "logical_evaluations": n} for k, n in source_flags.items()],
              "metrics": metrics, "runtime": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__},
              "review_script_sha256": sha(Path(__file__).read_bytes()),
              "limitation": "Historical FG5 BFGS coefficients were never saved; their unchanged archived diagnostics are checked, not independently differentiated from unavailable coefficients"}
    args.out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(review)
    df.to_csv(args.out / "numerical_reconstruction.csv", index=False)
    (args.out / "NUMERICAL_REVIEW.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    text = f'''# FG6 numerical and cache replay review

**PASS.** Reconstructed all{len(review):,} primary coefficient evaluations without importing a fitting implementation or calling an optimizer. The original new species response was independently recovered from the pinned B54/B58F input joins; all63×6 old response values remain exactly unchanged.

## Fit provenance

- New physical fits: **{origin_counts['new_fit']:,}**.
- Reused FG5 logical evaluations: **{origin_counts['reused_fg5']:,}**, drawn from{len(used_old)} distinct saved FG5 fits.
- Reused earlier FG6 logical evaluations: **{origin_counts['reused_fg6']:,}**.
- Primary coefficient replays: **{len(review):,}**.
- Reference coefficient replays: **{len(available):,}** logical evaluations, including all{len(new):,} new physical fits.
- Historical FG5 reference coefficients unavailable: **{historical_ref_missing:,}** logical evaluations. Their archived numerical certificates and unchanged donor diagnostics were checked; unavailable coefficients were not reconstructed or invented.

Every declared reuse has exact full-matrix/response/ordered-key/version identity, exact inherited parameters and unchanged reported held predictions. Training means/SDs and constant-column selection independently agree exactly.

## Numerical replay

| Quantity | Maximum or minimum | Frozen bound |
|---|---:|---:|
| Primary gradient infinity norm | {metrics['primary_max_gradient_inf_recomputed']:.12g} | ≤1e-10 |
| Available reference gradient infinity norm | {metrics['reference_max_gradient_inf_recomputed_available']:.12g} | ≤1e-8 |
| Primary objective replay error | {metrics['primary_max_objective_replay_error']:.12g} | <1e-12 |
| Held probability replay error | {metrics['held_max_probability_replay_error']:.12g} | <1e-12 |
| Available primary/reference objective difference | {metrics['solver_max_objective_difference_recomputed_available']:.12g} | ≤1e-10 |
| Available primary/reference probability difference | {metrics['solver_max_probability_difference_recomputed_available']:.12g} | ≤1e-6 |
| Available primary/reference coefficient difference | {metrics['solver_max_beta_difference_recomputed_available']:.12g} | ≤1e-6 |
| Minimum primary Hessian eigenvalue | {metrics['minimum_primary_hessian_eigenvalue']:.12g} | reported diagnostic |

All reference status flags, including precision-loss states, are retained in the JSON census. Numeric certification does not mean the reference optimizer returned a success flag. This replay validates the saved numerical calculations and provenance, not an ecological causal interpretation.

Executed scorer SHA256: `{CODE_SHA}`. Protocol commit: `{PROTOCOL_COMMIT}`. Full row-level values are in `numerical_reconstruction.csv`; all pinned input and review-code hashes are in `NUMERICAL_REVIEW.json`.
'''
    (args.out / "NUMERICAL_REVIEW.md").write_text(text)
    print(json.dumps({"status": "PASS", "origins": dict(origin_counts), "reference_coefficients_replayed": len(available),
                      "historical_reference_coefficients_unavailable": historical_ref_missing, "metrics": metrics}, indent=2))


if __name__ == "__main__":
    main()
