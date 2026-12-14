#!/usr/bin/env python3
"""Score the frozen 109-row forest expansion without fitting any model.

All 144 new fits must complete and pass before any performance is released.
Failed, missing, or malformed fits never change the comparison denominator. Predictions
use the SHA-pinned v10 beta-binomial scorer. This module independently validates
the 109-row design, train-only scaling, and reconstructs each saved predictor from
its latent posterior draws before allowing any model comparison.
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import hashlib
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import expit


HERE = Path(__file__).resolve().parent
COHORT = "capture_jdf_diet_n5"
MODELS = ("B", "T", "D", "TD")
MODES = ("leave_landscape", "leave_landscape_and_panel_species",
         "leave_landscape_and_panel_genera")
TRAITS = ("log_FL", "log_LD3_FL", "log_LD5_FL", "log_AR", "log_PF")
DIET = ("det_inv", "det_vend", "det_vect", "det_vfish", "det_vunk", "det_scav",
        "det_fruit", "det_nect", "det_seed", "det_plantother")
CONTRASTS = (("diet_beyond_traits", "T", "TD", "primary"),
             ("traits_beyond_diet", "D", "TD", "primary"),
             ("traits_without_diet", "B", "T", "secondary"),
             ("diet_without_traits", "B", "D", "secondary"))
SCORER_SHA = "fdb0c3e5c364d03d3f9dd73a6a2ffcfd9ce4877a40760f463c90a43574d11c43"
K24_SHA = "f58daab461bc477e12b393dea92fc5a46669f2aab45610b35b447573e8bb1ac2"
SCHEDULE = [{"warmup": 1500, "draws": 1000, "target_accept": 0.95},
            {"warmup": 2500, "draws": 2000, "target_accept": 0.99}]
RUNTIME_SCALING_FIELDS = ("trait_mean", "trait_sd", "plant_fraction_mean", "plant_fraction_sd",
                          "trait_scaling_keys", "forest_scaling_landscapes")
OLD_COHORT = "capture_gedi_diet_n5"
OLD_DESIGN_SHA = "5c1d4e880021c1b59ff3904c5f8b57c82aa380b4e6b9eecc96679fc3ae2d0933"
OLD_REFERENCE_FILES = ("row_predictions.csv", "summary.json", "model_comparison.csv",
                       "per_landscape_scores.csv", "per_landscape_comparisons.csv",
                       "execution_completeness.json", "scoring_receipt.json")
EXTRA_TABLES = (
    "matched_row_predictions.csv", "matched_model_scores.csv", "matched_per_landscape_scores.csv",
    "matched_model_changes.csv", "matched_contrast_changes.csv", "matched_per_landscape_changes.csv",
    "target_group_model_scores.csv", "target_group_per_landscape_scores.csv",
    "target_group_comparisons.csv", "target_group_per_landscape_comparisons.csv", "paired_target_status.csv")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def id_set(values, label):
    require(isinstance(values, list) and all(isinstance(x, str) and x for x in values),
            label + ": invalid ID list")
    require(len(values) == len(set(values)), label + ": duplicate IDs")
    return set(values)


def roster_sha(values):
    return hashlib.sha256(("\n".join(sorted(values)) + "\n").encode()).hexdigest()


def load_helper():
    path = HERE.parent / "v10" / "summarize.py"
    require(sha(path) == SCORER_SHA, "The frozen v10 numerical scorer changed")
    spec = importlib.util.spec_from_file_location("bat_vertical_v13_numerical_scoring", path)
    require(spec is not None and spec.loader is not None, "Cannot import numerical scorer")
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    return helper


def independent_scaling(by_id, train):
    selected = [by_id[p] for p in sorted(train)]
    taxa = {r["taxon_key"]: r for r in selected}
    forests = {r["landscape_id"]: r for r in selected}
    if not taxa or not forests:
        return None
    keys, landscapes = sorted(taxa), sorted(forests)
    x = np.array([[float(taxa[k][t]) for t in TRAITS] for k in keys])
    p = np.array([float(taxa[k]["plant_diet_fraction"]) for k in keys])
    return dict(trait_mean=x.mean(0).tolist(), trait_sd=x.std(0).tolist(),
                forest_mean=None, forest_sd=None, forest_fixed_predictor_used=False,
                trait_scaling_keys=keys, forest_scaling_landscapes=landscapes,
                plant_fraction_mean=float(p.mean()), plant_fraction_sd=float(p.std()))


def same_scaling(actual, expected, label):
    require(isinstance(actual, dict), label + ": missing scaling")
    require(set(actual) == set(expected), label + ": unexpected or missing scaling fields")
    for key, value in expected.items():
        require(key in actual, label + ": missing scaling field " + key)
        if value is None:
            require(actual[key] is None, label + ": unused GEDI scaler must remain null")
        elif key == "forest_fixed_predictor_used":
            require(actual[key] is False and value is False, label + ": unused forest predictor flag must be false")
        elif key in ("trait_scaling_keys", "forest_scaling_landscapes"):
            require(actual[key] == value, label + ": training roster differs in " + key)
        else:
            a, b = np.asarray(actual[key], dtype=float), np.asarray(value, dtype=float)
            require(a.shape == b.shape and np.isfinite(a).all()
                    and np.allclose(a, b, rtol=1e-11, atol=1e-12),
                    label + ": training-only scaling differs in " + key)


def load_context(args):
    helper = load_helper()
    path = args.design_dir / "design_manifest.json"
    design = read_json(path)
    require(design["cohort"] == COHORT and design["models"] == list(MODELS),
            "Wrong cohort or model comparison")
    require(design["forest_fixed_predictor_in_any_v13_model"] is False,
            "A forest fixed predictor is outside the frozen v13 models")
    contrasts = [(c["name"], c["previous_model"], c["added_model"], c["role"])
                 for c in design["contrasts"]]
    require(contrasts == list(CONTRASTS), "Prespecified contrast list changed")
    for name, digest in design["output_pins"].items():
        require(Path(name).name == name and sha(args.design_dir / name) == digest,
                "Prepared input changed: " + name)
    rows = helper.read_csv(args.design_dir / "capture_jdf_diet_n5.csv")
    by_id = {r["pair_id"]: r for r in rows}
    require(len(by_id) == len(rows) == 109,
            "The frozen 109-row roster changed")
    keys = sorted({r["taxon_key"] for r in rows})
    forests = sorted({r["landscape_id"] for r in rows})
    panels = sorted({r["panel_id"] for r in rows})
    require(len(keys) == 24 and len(forests) == 13 and len(panels) == 15,
            "Wrong numerical universe")
    require(len({(r["panel_id"], r["taxon_key"]) for r in rows}) == len(rows),
            "More than one row per taxon and panel")
    taxon_predictors = {}
    for row in rows:
        require(row["method"] == "capture", "Noncapture row in cohort")
        for name in ("upper_count", "lower_count"):
            value = float(row[name])
            require(math.isfinite(value) and value >= 0 and value.is_integer(), "Invalid count")
            row[name] = int(value)
        require(row["upper_count"] + row["lower_count"] >= 5, "Count threshold changed")
        diet = np.array([float(row[name]) for name in DIET])
        require(np.isfinite(diet).all() and ((0 <= diet) & (diet <= 100)).all()
                and abs(diet.sum() - 100) < 1e-8, "Incomplete diet composition")
        require(abs(diet[6:].sum() / 100 - float(row["plant_diet_fraction"])) < 1e-12,
                "Plant fraction differs from its fixed definition")
        require(float(row["effort_ratio"]) > 0
                and abs(math.log(float(row["effort_ratio"])) - float(row["log_effort_offset"])) < 1e-12,
                "Effort offset orientation or value changed")
        vector = tuple(float(row[t]) for t in (*TRAITS, "plant_diet_fraction"))
        require(np.isfinite(vector).all(), "Nonfinite predictor")
        if row["taxon_key"] in taxon_predictors:
            require(vector == taxon_predictors[row["taxon_key"]], "Species predictor differs across rows")
        taxon_predictors[row["taxon_key"]] = vector
    universe = design["numerical_universe"]
    require(universe["pair_ids"] == sorted(by_id) and universe["taxon_keys"] == keys
            and universe["landscapes"] == forests, "Manifest numerical index mismatch")
    with np.load(args.design_dir / "phylogeny_JDF24_verified.npz", allow_pickle=False) as z:
        require(z["names"].astype(str).tolist() == keys, "Phylogenetic index mismatch")
        cov = np.asarray(z["cov"], dtype=float)
    require(cov.shape == (24, 24) and np.isfinite(cov).all()
            and np.max(abs(cov - cov.T)) < 1e-12 and np.min(np.linalg.eigvalsh(cov)) > 0,
            "Invalid K24 covariance")
    require(hashlib.sha256(np.asarray(cov, dtype="<f8").tobytes()).hexdigest() == K24_SHA,
            "K24 principal submatrix changed")
    folds = {f["fold_id"]: f for f in design["folds"]}
    expected_fids = {"|".join([COHORT, mode, panel]) for mode in MODES for panel in panels}
    require(len(folds) == len(design["folds"]) and set(folds) == expected_fids,
            "Canonical fold roster changed")
    for fid, fold in folds.items():
        mode, panel, landscape = fold["mode"], fold["test_panel"], fold["held_landscape"]
        train, test = id_set(fold["train_pair_ids"], fid), id_set(fold["test_pair_ids"], fid)
        require(test == {p for p, r in by_id.items() if r["panel_id"] == panel},
                "Test fold is not its entire focal panel")
        require(all(by_id[p]["landscape_id"] == landscape for p in test), "Test forest mismatch")
        outside = {p for p, r in by_id.items() if r["landscape_id"] != landscape}
        if mode != "leave_landscape":
            key = "taxon_key" if mode.endswith("_species") else "genus"
            held = {by_id[p][key] for p in test}
            outside = {p for p in outside if by_id[p][key] not in held}
        counts = collections.Counter(by_id[p]["panel_id"] for p in outside)
        expected_train = {p for p in outside if counts[by_id[p]["panel_id"]] >= 2}
        require(train == expected_train and not train.intersection(test),
                "Training exclusion or post-purge panel rule changed")
        scale = independent_scaling(by_id, train)
        if scale is None:
            require(fold["scaling"] is None, "Empty unsupported fold has a nonempty scaler")
        else:
            same_scaling(fold["scaling"], scale, fid)
        support = (scale is not None and len({by_id[p]["taxon_key"] for p in test}) >= 2
                   and len({by_id[p]["landscape_id"] for p in train}) >= 5
                   and len({by_id[p]["taxon_key"] for p in train}) >= 8
                   and len({by_id[p]["genus"] for p in train}) >= 5
                   and min(scale["trait_sd"]) > 1e-10
                   and scale["plant_fraction_sd"] > 1e-10)
        require(fold["support_eligible"] is bool(support), "Fold eligibility differs from frozen floors")
    require({m: sum(f["support_eligible"] and f["mode"] == m for f in folds.values()) for m in MODES}
            == dict(zip(MODES, (15, 13, 13))), "Supported fold denominators changed")
    jobs = {j["tag"]: j for j in design["jobs"]}
    require(len(jobs) == len(design["jobs"]) == 35, "Numerical training-set roster changed")
    fold_owner = {}
    expected = {}
    for tag, job in jobs.items():
        train, test = id_set(job["train_pair_ids"], tag), id_set(job["test_pair_ids"], tag)
        require(tag == roster_sha(train)[:16] and job["owner"] == "NEW", "Job identity or owner changed")
        require(job["models"] == list(MODELS), "Job is not shared by all four models")
        union = set()
        for fid in id_set(job["fold_ids"], tag):
            require(fid in folds and folds[fid]["support_eligible"] and fid not in fold_owner,
                    "Duplicate or unsupported fold owner")
            require(train == set(folds[fid]["train_pair_ids"]), "Job training differs from its fold")
            fold_owner[fid] = tag
            union.update(folds[fid]["test_pair_ids"])
        require(test == union and not train.intersection(test), "Job test union mismatch")
        require(set(job["modes"]) == {folds[f]["mode"] for f in job["fold_ids"]}, "Job modes differ")
        same_scaling(job["scaling"], independent_scaling(by_id, train), tag)
        for model in MODELS:
            expected[f"cv_{model}_{tag}"] = dict(job, model=model, kind="cv")
    require(set(fold_owner) == {fid for fid, f in folds.items() if f["support_eligible"]},
            "Supported folds do not have exactly one owner")
    full_scale = independent_scaling(by_id, by_id)
    same_scaling(design["full_scaling_for_prior_or_full_fit_only"], full_scale, "full109")
    for model in MODELS:
        expected[f"full_{model}_all109"] = dict(model=model, kind="full", train_pair_ids=sorted(by_id),
                                             test_pair_ids=sorted(by_id), fold_ids=[], modes=[], scaling=full_scale)
    contract = read_json(args.contract)
    require(contract["sampling_schedule"] == SCHEDULE, "Sampling schedule changed")
    pins = dict(source_code_sha256=sha(args.producer), contract_sha256=sha(args.contract),
                design_manifest_sha256=sha(path))
    require(contract.get("source_code_sha256") == pins["source_code_sha256"], "Contract producer pin differs")
    require(contract.get("design_manifest_sha256") == pins["design_manifest_sha256"], "Contract design pin differs")
    ctx = dict(helper=helper, design=design, by_id=by_id, keys=keys, forests=forests,
               chol=np.linalg.cholesky(cov), folds=folds, jobs=jobs, fold_owner=fold_owner,
               expected=expected, pins=pins, contract=contract)
    ctx.update(load_pairing(ctx, args))
    return ctx


def load_pairing(ctx, args):
    """Validate cohort/support identities and hash old results without reading scores."""
    mapping = read_json(args.design_dir / "v12_paired_target_map.json")
    require(mapping["schema_version"] == "batverticaldb_v13_v12_paired_target_map_v1"
            and mapping["v12_design_manifest_sha256"] == OLD_DESIGN_SHA
            and mapping["v12_cohort"] == OLD_COHORT and mapping["v13_cohort"] == COHORT,
            "Wrong frozen v12 target map")
    entries = mapping["entries"]
    require(len(entries) == 33, "Expected all 33 original candidate folds, including failures")
    old_ids = set().union(*(id_set(e["test_pair_ids"], "paired target") for e in entries))
    require(len(old_ids) == 91 and old_ids < set(ctx["by_id"]), "Old91 is not the exact preserved subset")
    old_panels = {ctx["by_id"][p]["panel_id"] for p in old_ids}
    require(len(old_panels) == 11 and len({ctx["by_id"][p]["landscape_id"] for p in old_ids}) == 9,
            "Old target panel or forest roster changed")
    expected = {(mode, panel) for mode in MODES for panel in old_panels}
    require({(e["mode"], e["test_panel"]) for e in entries} == expected, "Incomplete original target map")
    paired = {}
    by_id = ctx["by_id"]
    for entry in entries:
        mode, panel = entry["mode"], entry["test_panel"]
        fid = "|".join([COHORT, mode, panel])
        require(entry["v13_fold_id"] == fid and entry["v12_fold_id"] == "|".join([OLD_COHORT, mode, panel]),
                "Paired fold identity mismatch")
        fold = ctx["folds"][fid]
        test = id_set(entry["test_pair_ids"], fid)
        require(test == set(fold["test_pair_ids"]) == {p for p in old_ids if by_id[p]["panel_id"] == panel},
                "Old and new focal test panels differ")
        require(entry["held_landscape"] == fold["held_landscape"], "Paired forest identity differs")
        train = {p for p in old_ids if by_id[p]["landscape_id"] != fold["held_landscape"]}
        if mode != "leave_landscape":
            field = "taxon_key" if mode.endswith("_species") else "genus"
            held = {by_id[p][field] for p in test}
            train = {p for p in train if by_id[p][field] not in held}
        counts = collections.Counter(by_id[p]["panel_id"] for p in train)
        train = {p for p in train if counts[by_id[p]["panel_id"]] >= 2}
        scale = independent_scaling(by_id, train)
        eligible = bool(scale is not None and len({by_id[p]["landscape_id"] for p in train}) >= 5
                        and len({by_id[p]["taxon_key"] for p in train}) >= 8
                        and len({by_id[p]["genus"] for p in train}) >= 5
                        and min(scale["trait_sd"]) > 1e-10 and scale["plant_fraction_sd"] > 1e-10)
        require(entry["v12_support_eligible"] is eligible and
                entry["v13_support_eligible"] is fold["support_eligible"] and
                entry["shared_support_eligible"] is bool(eligible and fold["support_eligible"]),
                "Paired support classification changed")
        require(roster_sha(train) == entry["v12_train_roster_sha256"]
                and roster_sha(fold["train_pair_ids"]) == entry["v13_train_roster_sha256"],
                "Paired training roster hash differs")
        added = set(fold["train_pair_ids"]) - train
        removed = train - set(fold["train_pair_ids"])
        require(id_set(entry["added_train_pair_ids"], fid) == added
                and id_set(entry["removed_train_pair_ids"], fid) == removed
                and not removed and not added.intersection(old_ids), "Training addition does not preserve original rows")
        paired[fid] = dict(entry, v12_train_pair_ids=sorted(train))
    require({m: sum(e["shared_support_eligible"] and e["mode"] == m for e in entries) for m in MODES}
            == dict(zip(MODES, (11, 9, 8))), "Shared original target denominators changed")
    added_ids = set(by_id) - old_ids
    old_forests = {by_id[p]["landscape_id"] for p in old_ids}
    added_forests = {by_id[p]["landscape_id"] for p in added_ids}
    require(len(added_ids) == 18 and len(added_forests) == 4 and not added_forests.intersection(old_forests),
            "The 18 additional rows must come from four additional forests")
    pins = ctx["design"]["v12_reference"]["readback_pins"]
    require(set(OLD_REFERENCE_FILES) <= set(pins), "Incomplete frozen old-reference pins")
    for name, digest in pins.items():
        require(Path(name).name == name and sha(args.v12_readback_dir / name) == digest,
                "Pinned v12 readback changed: " + name)
    return dict(pairing=paired, old_ids=old_ids, added_ids=added_ids,
                old_forests=sorted(old_forests), added_forests=sorted(added_forests),
                v12_readback_pins=pins, paired_map_sha256=sha(args.design_dir / "v12_paired_target_map.json"))


def validate_diagnostics(meta):
    attempts = meta["attempts"]
    require(isinstance(attempts, list) and 1 <= len(attempts) <= 2, "Unexpected attempt count")
    for i, attempt in enumerate(attempts):
        require(attempt["attempt"] == i + 1 and attempt["config"] == SCHEDULE[i], "Sampling schedule mismatch")
        if i < len(attempts) - 1:
            require(attempt["diagnostics"]["passed"] is False, "A passed fit was rerun for selection")
    diag = meta["diagnostics"]
    require(diag == attempts[-1]["diagnostics"], "Final diagnostics differ from the final attempt")
    require(type(diag["passed"]) is bool, "Diagnostic pass is not boolean")
    if not diag["passed"]:
        return False
    values = [diag[k] for k in ("max_rhat", "predictive_max_rhat", "min_bulk_ess",
                               "min_tail_ess", "predictive_min_bulk_ess", "predictive_min_tail_ess")]
    require(np.isfinite(values).all(), "Nonfinite passed diagnostics")
    require(max(diag["max_rhat"], diag["predictive_max_rhat"]) < 1.01, "R-hat gate not met")
    require(min(diag["min_bulk_ess"], diag["predictive_min_bulk_ess"]) >= 400
            and min(diag["min_tail_ess"], diag["predictive_min_tail_ess"]) >= 400, "ESS gate not met")
    bfmi = np.asarray(diag["bfmi_by_chain"], dtype=float)
    require(bfmi.shape == (4,) and np.isfinite(bfmi).all() and bfmi.min() >= 0.3, "BFMI gate not met")
    require(diag["divergences"] == 0 and not diag["failure_reasons"], "Passed fit has diagnostic failures")
    return True


def parameter_rows(meta, arrays, helper):
    names = ["alpha", "sigma_landscape", "sigma_phylo", "sigma_species", "rho"]
    if meta["model"] in ("T", "TD"):
        names.append("beta")
    if meta["model"] in ("D", "TD"):
        names.append("theta_diet")
    output = []
    for name in names:
        arr = arrays[name]
        components = [(name, arr)] if name != "beta" else [
            ("beta[" + t + "]", arr[:, :, i]) for i, t in enumerate(TRAITS)]
        for label, vals in components:
            output.append(dict(model=meta["model"], fit_key=meta["fit_key"], kind="full", parameter=label,
                               diagnostics_passed=1, chains=vals.shape[0], draws_per_chain=vals.shape[1],
                               **helper.summarize_draws(vals),
                               posterior_probability_positive=float((vals > 0).mean())
                               if name in ("beta", "theta_diet") else "",
                               interpretation="full-fit conditional posterior description; no causal or mediation interpretation"))
    return output


def load_fit(key, ctx, fits_dir):
    expected = ctx["expected"][key]
    record = dict(fit_key=key, model=expected["model"], kind=expected["kind"], score_state="missing",
                  train_rows=len(expected["train_pair_ids"]), test_rows=len(expected["test_pair_ids"]))
    path = fits_dir / (key + ".json")
    if not path.is_file():
        return dict(record=record)
    try:
        meta = read_json(path)
        record.update(metadata_sha256=sha(path), state=meta.get("state"))
        require(meta["fit_key"] == key and meta["model"] == expected["model"]
                and meta["kind"] == expected["kind"], "Fit identity mismatch")
        for field, value in ctx["pins"].items():
            require(meta[field] == value, "Producer pin mismatch: " + field)
        for field in ("train_pair_ids", "test_pair_ids", "fold_ids", "modes"):
            require(id_set(meta[field], key + ":" + field) == set(expected[field]), "Membership differs: " + field)
        # Preparation-only fields (two null GEDI scalers and the explicit false
        # forest-use flag) are validated in load_context. The pinned producer
        # writes exactly these six numerical-scaler and latent-index fields.
        runtime_scaling = {k: expected["scaling"][k] for k in RUNTIME_SCALING_FIELDS}
        same_scaling(meta["scaling"], runtime_scaling, key)
        if meta.get("state") != "completed":
            record["score_state"] = "not_completed"
            return dict(record=record)
        require(meta["posterior_npz"] == key + ".npz", "Unexpected posterior filename")
        npz = fits_dir / meta["posterior_npz"]
        require(npz.is_file() and sha(npz) == meta["posterior_npz_sha256"], "Posterior hash mismatch")
        record["posterior_npz_sha256"] = sha(npz)
        record["integrity_verified"] = True
        passed = validate_diagnostics(meta)
        diag = meta["diagnostics"]
        record.update(diagnostics_passed=passed, attempt_count=len(meta["attempts"]),
                      repaired=len(meta["attempts"]) == 2,
                      elapsed_seconds=sum(float(a["elapsed_seconds"]) for a in meta["attempts"]),
                      diagnostics=diag, versions=meta.get("versions", {}))
        if not passed:
            record["score_state"] = "diagnostics_not_passed"
            return dict(record=record)
        with np.load(npz, allow_pickle=False) as z:
            arrays = {name: z[name] for name in z.files}
        test = meta["test_pair_ids"]
        require(arrays["test_pair_ids"].astype(str).tolist() == test, "Posterior test order mismatch")
        shape = (4, meta["attempts"][-1]["config"]["draws"])
        required_shapes = dict(alpha=shape, sigma_landscape=shape, sigma_phylo=shape,
                               sigma_species=shape, rho=shape, z_landscape=(*shape, len(ctx["forests"])),
                               z_phylo=(*shape, len(ctx["keys"])), z_species=(*shape, len(ctx["keys"])),
                               p=(*shape, len(test)), eta=(*shape, len(test)))
        if meta["model"] in ("T", "TD"):
            required_shapes["beta"] = (*shape, 5)
        if meta["model"] in ("D", "TD"):
            required_shapes["theta_diet"] = shape
        for name, target in required_shapes.items():
            require(name in arrays and arrays[name].shape == target
                    and arrays[name].dtype == np.dtype("float64") and np.isfinite(arrays[name]).all(),
                    "Invalid posterior array: " + name)
        require(((arrays["rho"] > 0) & (arrays["rho"] < 1)).all(), "Dispersion out of support")
        require(all((arrays[name] > 0).all() for name in ("sigma_landscape", "sigma_phylo", "sigma_species")),
                "Random-effect standard deviation out of support")
        rows = [ctx["by_id"][p] for p in test]
        si = np.array([ctx["keys"].index(r["taxon_key"]) for r in rows])
        fi = np.array([ctx["forests"].index(r["landscape_id"]) for r in rows])
        eta = (np.array([float(r["log_effort_offset"]) for r in rows])[None, None, :]
               + arrays["alpha"][..., None]
               + arrays["sigma_landscape"][..., None] * arrays["z_landscape"][..., fi])
        species = (arrays["sigma_phylo"][..., None] * (arrays["z_phylo"] @ ctx["chol"].T)
                   + arrays["sigma_species"][..., None] * arrays["z_species"])
        eta += species[..., si]
        scale = expected["scaling"]
        if meta["model"] in ("T", "TD"):
            x = np.array([[float(r[t]) for t in TRAITS] for r in rows])
            x = (x - np.asarray(scale["trait_mean"])) / np.asarray(scale["trait_sd"])
            eta += arrays["beta"] @ x.T
        if meta["model"] in ("D", "TD"):
            d = np.array([float(r["plant_diet_fraction"]) for r in rows])
            d = (d - scale["plant_fraction_mean"]) / scale["plant_fraction_sd"]
            eta += arrays["theta_diet"][..., None] * d
        reconstruction_error = float(np.max(abs(eta - arrays["eta"])))
        require(reconstruction_error < 1e-9, "Saved eta differs from latent/feature reconstruction")
        require(np.max(abs(expit(arrays["eta"]) - arrays["p"])) < 1e-12, "Saved p differs from eta")
        y = np.array([r["upper_count"] for r in rows], dtype=np.int64)
        n = y + np.array([r["lower_count"] for r in rows], dtype=np.int64)
        predictions, ppc = ctx["helper"].posterior_predictions(
            arrays["p"], arrays["rho"], y, n, "v13:" + key, eta=arrays["eta"])
        record.update(score_state="valid", predictor_max_abs_reconstruction_error=reconstruction_error,
                      chains=shape[0], draws_per_chain=shape[1])
        parameters = parameter_rows(meta, arrays, ctx["helper"]) if meta["kind"] == "full" else []
        return dict(record=record, meta=meta, scores=dict(zip(test, predictions)), ppc=ppc, parameters=parameters)
    except (KeyError, ValueError, TypeError, OSError, IndexError, OverflowError) as error:
        record.update(score_state="invalid", error_type=type(error).__name__, error=str(error))
        return dict(record=record)


def mean_metrics(rows, helper):
    return helper.mean_metrics(rows)


def summarize_delta(values, label, helper):
    values = np.asarray(values, dtype=float)
    if values.size > 1:
        return helper.delta_summary(values, label)
    require(values.shape == (1,) and np.isfinite(values).all(), "Invalid single-forest descriptive delta")
    value = float(values[0])
    return dict(mean=value, positive_landscapes=int(value > 0), zero_landscapes=int(value == 0),
                negative_landscapes=int(value < 0), landscapes=1, delete_one_landscape_mean_min=None,
                delete_one_landscape_mean_max=None, descriptive_paired_bootstrap_lower_95=None,
                descriptive_paired_bootstrap_upper_95=None, bootstrap_replicates=0,
                interval_note="One forest only; no forest resampling interval is estimated")


def flat_deltas(log_stats, error_stats):
    return {**{"logscore_gain_" + k: v for k, v in log_stats.items()},
            **{"absolute_error_reduction_" + k: v for k, v in error_stats.items()}}


def aggregate_fixed_rows(rows, helper):
    """Aggregate the explicitly supplied common target roster, never native weights."""
    require(rows, "Cannot aggregate an empty target roster")
    forests = sorted({r["landscape_id"] for r in rows})
    ids_by_model = {m: {(r["panel_id"], r["pair_id"]) for r in rows if r["model"] == m} for m in MODELS}
    require(all(ids_by_model[m] == ids_by_model[MODELS[0]] for m in MODELS), "Different model targets in subgroup")
    target = ids_by_model[MODELS[0]]
    require(all(sum(r["model"] == m for r in rows) == len(target) for m in MODELS), "Duplicate subgroup prediction")
    model_scores, forest_scores, weighted_rows, forest_rows = {}, {}, [], []
    for model in MODELS:
        selected = [r for r in rows if r["model"] == model]
        groups = collections.defaultdict(list)
        for row in selected:
            groups[row["landscape_id"], row["panel_id"]].append(row)
        for forest in forests:
            panel_keys = sorted(k for k in groups if k[0] == forest)
            require(panel_keys, "Missing subgroup forest")
            score = mean_metrics([mean_metrics(groups[k], helper) for k in panel_keys], helper)
            forest_scores[model, forest] = score
            forest_rows.append(dict(model=model, landscape_id=forest, panels=len(panel_keys),
                                    pairs=sum(len(groups[k]) for k in panel_keys), **score))
            for panel_key in panel_keys:
                weight = 1 / (len(forests) * len(panel_keys) * len(groups[panel_key]))
                weighted_rows.extend(dict(r, final_row_weight=weight) for r in groups[panel_key])
        model_scores[model] = mean_metrics([forest_scores[model, f] for f in forests], helper)
        weighted = [r for r in weighted_rows if r["model"] == model]
        require(abs(sum(r["final_row_weight"] for r in weighted) - 1) < 1e-12, "Subgroup weights do not sum to one")
        for metric in helper.METRICS:
            require(abs(sum(r["final_row_weight"] * float(r[metric]) for r in weighted)
                        - model_scores[model][metric]) < 1e-11, "Subgroup weighted score differs from hierarchy")
    info = dict(landscapes=forests, panels=len({p for p, _ in target}), test_rows=len(target),
                model_scores=model_scores, aggregation="Equal rows within nonempty panel; equal panels within forest; equal forests")
    return info, forest_scores, weighted_rows, forest_rows


def contrast_summaries(info, forest_scores, helper, seed_prefix, role_override=None):
    details, tables, local = [], [], []
    forests = info["landscapes"]
    for name, previous, added, original_role in CONTRASTS:
        logs = np.array([forest_scores[added, f]["log_predictive_density"]
                         - forest_scores[previous, f]["log_predictive_density"] for f in forests])
        errors = np.array([forest_scores[previous, f]["absolute_fraction_error"]
                           - forest_scores[added, f]["absolute_fraction_error"] for f in forests])
        ls = summarize_delta(logs, seed_prefix + ":" + name + ":logscore", helper)
        es = summarize_delta(errors, seed_prefix + ":" + name + ":absolute_error", helper)
        role = original_role if role_override is None else role_override
        per_forest = [dict(landscape_id=f, logscore_gain=float(l), absolute_fraction_error_reduction=float(e))
                      for f, l, e in zip(forests, logs, errors)]
        details.append(dict(name=name, previous_model=previous, added_model=added, role=role,
                            within_version_role=original_role, logscore_gain=ls,
                            absolute_fraction_error_reduction=es, per_landscape=per_forest))
        tables.append(dict(comparison=name, previous_model=previous, added_model=added, role=role,
                           within_version_role=original_role, landscapes=len(forests), panels=info["panels"],
                           test_rows=info["test_rows"], **flat_deltas(ls, es),
                           interval_interpretation="Descriptive paired forest bootstrap; one-forest groups have no interval"))
        local.extend(dict(comparison=name, previous_model=previous, added_model=added, role=role,
                          within_version_role=original_role, **r) for r in per_forest)
    return details, tables, local


def load_old_predictions(ctx, args):
    """Read pinned v12 scores only after the entire new-fit gate has passed."""
    root, helper = args.v12_readback_dir, ctx["helper"]
    for name, digest in ctx["v12_readback_pins"].items():
        require(sha(root / name) == digest, "Old-reference pin changed during execution: " + name)
    old_summary = read_json(root / "summary.json")
    old_execution = read_json(root / "execution_completeness.json")
    old_receipt = read_json(root / "scoring_receipt.json")
    require(old_summary["status"] == "COMPLETE_DEVELOPMENT_FIT_AND_RETROSPECTIVE_CV"
            and old_summary["models"] == list(MODELS)
            and old_summary["expected_fit_producer_pins"]["design_manifest_sha256"] == OLD_DESIGN_SHA,
            "Pinned old score release has the wrong design or is incomplete")
    require(old_execution["status"] == "COMPLETE_ALL_DIAGNOSTICS_PASSED"
            and old_execution["expected_fits"] == old_execution["diagnostic_passed_fits"] == 104,
            "Old reference fit inventory incomplete")
    for name in OLD_REFERENCE_FILES:
        if name != "scoring_receipt.json":
            require(old_receipt["outputs"][name] == ctx["v12_readback_pins"][name], "Old receipt does not attest " + name)
    expected = {(e["mode"], m, p): e for e in ctx["pairing"].values() if e["v12_support_eligible"]
                for m in MODELS for p in e["test_pair_ids"]}
    raw = helper.read_csv(root / "row_predictions.csv")
    require(len(raw) == 1128 and sum(r["kind"] == "full" for r in raw) == 364, "Old release row inventory differs")
    found = {}
    for row in raw:
        if row["kind"] != "cv":
            continue
        key = row["mode"], row["model"], row["pair_id"]
        require(key in expected and key not in found, "Unexpected or duplicate old CV row")
        entry, original = expected[key], ctx["by_id"][row["pair_id"]]
        require(row["fold_id"] == entry["v12_fold_id"] and row["panel_id"] == entry["test_panel"]
                and row["landscape_id"] == entry["held_landscape"]
                and row["taxon_key"] == original["taxon_key"] and row["genus"] == original["genus"],
                "Old row observation identity changed")
        require(row["cv_mode_complete"] == "1" and row["diagnostics_passed"] == "1", "Incomplete old row")
        for field in helper.METRICS:
            row[field] = float(row[field])
        row["final_row_weight"] = float(row["final_row_weight"])
        require(np.isfinite([row[k] for k in (*helper.METRICS, "final_row_weight")]).all(), "Nonfinite old metric")
        for name in ("upper_count", "lower_count"):
            require(int(row[name]) == original[name], "Old response changed: " + name)
        total = original["upper_count"] + original["lower_count"]
        require(int(row["total_count"]) == total and abs(row["observed_fraction"] - original["upper_count"] / total) < 1e-12,
                "Old response fraction differs")
        require(abs(row["absolute_fraction_error"] - abs(row["predicted_mean_fraction"] - row["observed_fraction"])) < 1e-12
                and abs(row["signed_fraction_error"] - row["predicted_mean_fraction"] + row["observed_fraction"]) < 1e-12,
                "Old error summary inconsistent")
        found[key] = row
    require(set(found) == set(expected), "Old reference does not cover every original supported target")
    for mode in MODES:
        info = old_summary["retrospective_cv"][mode]
        require(info["complete"] is True and info["aggregate_scores_released"] is True, "Incomplete old holdout mode")
        selected = [r for (md, _, _), r in found.items() if md == mode]
        reconstructed, _, weighted, _ = aggregate_fixed_rows(selected, helper)
        require(reconstructed["test_rows"] == info["expected_supported_test_rows"]
                and reconstructed["landscapes"] == info["landscapes"], "Old aggregate target mismatch")
        for row in weighted:
            require(abs(row["final_row_weight"] - found[mode, row["model"], row["pair_id"]]["final_row_weight"]) < 1e-12,
                    "Old published row weight disagrees with target hierarchy")
        for model in MODELS:
            for metric in helper.METRICS:
                require(abs(reconstructed["model_scores"][model][metric] - info["model_scores"][model][metric]) < 1e-11,
                        "Old row scores do not reproduce the pinned aggregate")
    return found, old_summary


def expansion_comparisons(ctx, args, rows_out):
    """Keep target-population changes separate from same-target training changes."""
    helper = ctx["helper"]
    old, old_summary = load_old_predictions(ctx, args)
    current = {(r["mode"], r["model"], r["pair_id"]): r for r in rows_out if r["kind"] == "cv"}
    tables = {name: [] for name in EXTRA_TABLES}
    result = dict(status="COMPLETE_MATCHED_AND_DESCRIPTIVE_EXPANSION_EVALUATION",
                  matched_v12_targets={}, added_forests={}, newly_supported_old_targets={},
                  v12_readback_pins=ctx["v12_readback_pins"], paired_target_map_sha256=ctx["paired_map_sha256"],
                  old_rows=91, added_rows=18, added_forest_ids=ctx["added_forests"],
                  comparison_rule="Training changes use identical mode/panel/pair targets and fixed paired forest weights only",
                  interpretation="Expanded native versus old native aggregates have different targets and are not estimates of a training-data effect",
                  new_independent_holdouts=0)
    for fid, fold in sorted(ctx["folds"].items()):
        entry = ctx["pairing"].get(fid)
        tables["paired_target_status.csv"].append(dict(
            mode=fold["mode"], v13_fold_id=fid, v12_fold_id=entry["v12_fold_id"] if entry else "",
            test_panel=fold["test_panel"], landscape_id=fold["held_landscape"], test_rows=len(fold["test_pair_ids"]),
            target_origin="existing_v12_panel" if entry else "added_forest",
            v12_support_eligible=int(entry["v12_support_eligible"]) if entry else "",
            v13_support_eligible=int(fold["support_eligible"]),
            shared_support_eligible=int(entry["shared_support_eligible"]) if entry else 0,
            v12_failure_reasons=json.dumps(entry["v12_failure_reasons"]) if entry else "",
            v13_failure_reasons=json.dumps(fold["failure_reasons"])))
    for mode in MODES:
        entries = [e for e in ctx["pairing"].values() if e["mode"] == mode and e["shared_support_eligible"]]
        ids = set().union(*(set(e["test_pair_ids"]) for e in entries))
        require(len(ids) == dict(zip(MODES, (91, 55, 45)))[mode], "Matched original target size changed")
        infos, scores = {}, {}
        within = {}
        for version, lookup in (("v12", old), ("v13", current)):
            selected = [dict(lookup[mode, model, pid], training_version=version) for model in MODELS for pid in sorted(ids)]
            info, forest_scores, weighted, forest_rows = aggregate_fixed_rows(selected, helper)
            infos[version], scores[version] = info, forest_scores
            tables["matched_row_predictions.csv"].extend(weighted)
            tables["matched_per_landscape_scores.csv"].extend(dict(mode=mode, training_version=version, **r) for r in forest_rows)
            for model in MODELS:
                tables["matched_model_scores.csv"].append(dict(mode=mode, model=model, training_version=version,
                    landscapes=len(info["landscapes"]), panels=info["panels"], test_rows=info["test_rows"], **info["model_scores"][model]))
            seed_prefix = "v12:" + mode if version == "v12" else "v13:matched:" + mode + ":within:v13"
            within[version], _, _ = contrast_summaries(info, forest_scores, helper, seed_prefix)
        require(infos["v12"]["landscapes"] == infos["v13"]["landscapes"], "Matched forest sets differ")
        forests = infos["v13"]["landscapes"]
        model_changes, contrast_changes = [], []
        for model in MODELS:
            logs = np.array([scores["v13"][model, f]["log_predictive_density"]
                             - scores["v12"][model, f]["log_predictive_density"] for f in forests])
            errors = np.array([scores["v12"][model, f]["absolute_fraction_error"]
                               - scores["v13"][model, f]["absolute_fraction_error"] for f in forests])
            ls = helper.delta_summary(logs, "v13:matched:" + mode + ":model:" + model + ":logscore")
            es = helper.delta_summary(errors, "v13:matched:" + mode + ":model:" + model + ":absolute_error")
            per_forest = [dict(landscape_id=f, logscore_gain=float(l), absolute_fraction_error_reduction=float(e))
                          for f, l, e in zip(forests, logs, errors)]
            model_changes.append(dict(model=model, role="secondary_training_expansion", logscore_gain=ls,
                                      absolute_fraction_error_reduction=es, per_landscape=per_forest))
            tables["matched_model_changes.csv"].append(dict(mode=mode, model=model, role="secondary_training_expansion",
                landscapes=len(forests), panels=infos["v13"]["panels"], test_rows=len(ids),
                change_definition="logscore: v13 minus v12; MAE reduction: v12 minus v13; identical evaluation targets",
                v12_logscore_mean=infos["v12"]["model_scores"][model]["log_predictive_density"],
                v13_logscore_mean=infos["v13"]["model_scores"][model]["log_predictive_density"],
                v12_mae=infos["v12"]["model_scores"][model]["absolute_fraction_error"],
                v13_mae=infos["v13"]["model_scores"][model]["absolute_fraction_error"], **flat_deltas(ls, es)))
            tables["matched_per_landscape_changes.csv"].extend(dict(mode=mode, change_kind="model_change", comparison=model,
                role="secondary_training_expansion", **r) for r in per_forest)
        for name, previous, added, original_role in CONTRASTS:
            old_c = next(c for c in within["v12"] if c["name"] == name)
            new_c = next(c for c in within["v13"] if c["name"] == name)
            # Both subtraction levels retain exactly the same row/panel/forest targets.
            logs = np.array([new_c["per_landscape"][i]["logscore_gain"] - old_c["per_landscape"][i]["logscore_gain"]
                             for i in range(len(forests))])
            errors = np.array([new_c["per_landscape"][i]["absolute_fraction_error_reduction"]
                               - old_c["per_landscape"][i]["absolute_fraction_error_reduction"] for i in range(len(forests))])
            ls = helper.delta_summary(logs, "v13:matched:" + mode + ":contrast:" + name + ":logscore")
            es = helper.delta_summary(errors, "v13:matched:" + mode + ":contrast:" + name + ":absolute_error")
            per_forest = [dict(landscape_id=f, logscore_gain=float(l), absolute_fraction_error_reduction=float(e))
                          for f, l, e in zip(forests, logs, errors)]
            detail = dict(name=name, previous_model=previous, added_model=added, role="secondary_training_expansion",
                          within_version_role=original_role, logscore_gain=ls, absolute_fraction_error_reduction=es,
                          change_definition="v13 within-model contrast minus v12 within-model contrast on identical targets; MAE contrasts use previous minus added model",
                          v12_logscore_gain_mean=old_c["logscore_gain"]["mean"], v13_logscore_gain_mean=new_c["logscore_gain"]["mean"],
                          v12_absolute_error_reduction_mean=old_c["absolute_fraction_error_reduction"]["mean"],
                          v13_absolute_error_reduction_mean=new_c["absolute_fraction_error_reduction"]["mean"], per_landscape=per_forest)
            contrast_changes.append(detail)
            flat = {k: v for k, v in detail.items() if k not in ("name", "logscore_gain", "absolute_fraction_error_reduction", "per_landscape")}
            tables["matched_contrast_changes.csv"].append(dict(mode=mode, comparison=name, landscapes=len(forests),
                panels=infos["v13"]["panels"], test_rows=len(ids), **flat, **flat_deltas(ls, es)))
            tables["matched_per_landscape_changes.csv"].extend(dict(mode=mode, change_kind="contrast_change", comparison=name,
                role="secondary_training_expansion", **r) for r in per_forest)
        result["matched_v12_targets"][mode] = dict(status="COMPLETE_MATCHED_TARGETS", landscapes=forests,
            panels=infos["v13"]["panels"], test_rows=len(ids), v12_fold_ids=[e["v12_fold_id"] for e in entries],
            v13_fold_ids=[e["v13_fold_id"] for e in entries],
            model_scores={v: infos[v]["model_scores"] for v in ("v12", "v13")},
            within_version_contrasts=within, model_changes=model_changes, contrast_changes=contrast_changes,
            change_direction="Positive model gain means better v13 prediction; positive contrast change means a larger v13 increment")
        groups = {
            "added_forests": {p for p in ctx["added_ids"] if (mode, MODELS[0], p) in current},
            "newly_supported_old_targets": {p for e in ctx["pairing"].values()
                                            if e["mode"] == mode and e["v13_support_eligible"] and not e["v12_support_eligible"]
                                            for p in e["test_pair_ids"]},
        }
        require(len(groups["added_forests"]) == 18, "Additional-forest targets changed")
        require(len(groups["newly_supported_old_targets"]) == (10 if mode.endswith("_genera") else 0),
                "Newly supported old target roster changed")
        for group, target_ids in groups.items():
            if not target_ids:
                result[group][mode] = dict(status="NO_TARGET_ROWS", landscapes=[], panels=0, test_rows=0,
                                          model_scores={}, comparisons=[])
                continue
            selected = [current[mode, model, pid] for model in MODELS for pid in sorted(target_ids)]
            info, forest_scores, _, forest_rows = aggregate_fixed_rows(selected, helper)
            contrasts, comparisons, local = contrast_summaries(info, forest_scores, helper,
                "v13:group:" + group + ":" + mode, role_override="descriptive_target_subset")
            result[group][mode] = dict(info, status="COMPLETE_DESCRIPTIVE_TARGET_SUBSET", comparisons=contrasts,
                independence_note="Previously exposed archival observations; this subset is not an independent new validation")
            tables["target_group_per_landscape_scores.csv"].extend(dict(target_group=group, mode=mode, **r) for r in forest_rows)
            tables["target_group_comparisons.csv"].extend(dict(target_group=group, mode=mode, **r) for r in comparisons)
            tables["target_group_per_landscape_comparisons.csv"].extend(dict(target_group=group, mode=mode, **r) for r in local)
            for model in MODELS:
                tables["target_group_model_scores.csv"].append(dict(target_group=group, mode=mode, model=model,
                    landscapes=len(info["landscapes"]), panels=info["panels"], test_rows=info["test_rows"], **info["model_scores"][model]))
    require(len(tables["matched_row_predictions.csv"]) == 1528, "Matched row table must contain 2 versions x 4 models x 191 targets")
    return result, tables


def preflight_fits(ctx, fits_dir):
    """Require every new fit before evaluating even one predictive score."""
    records = []
    for key, expected in sorted(ctx["expected"].items()):
        record = dict(fit_key=key, model=expected["model"], kind=expected["kind"], score_state="missing",
                      train_rows=len(expected["train_pair_ids"]), test_rows=len(expected["test_pair_ids"]))
        path = fits_dir / (key + ".json")
        if not path.is_file():
            records.append(record)
            continue
        try:
            meta = read_json(path)
            record.update(metadata_sha256=sha(path), state=meta.get("state"))
            require(meta["fit_key"] == key and meta["model"] == expected["model"]
                    and meta["kind"] == expected["kind"], "Fit identity mismatch")
            for field, value in ctx["pins"].items():
                require(meta[field] == value, "Producer pin mismatch: " + field)
            for field in ("train_pair_ids", "test_pair_ids", "fold_ids", "modes"):
                require(id_set(meta[field], key + ":" + field) == set(expected[field]), "Membership differs: " + field)
            runtime_scaling = {k: expected["scaling"][k] for k in RUNTIME_SCALING_FIELDS}
            same_scaling(meta["scaling"], runtime_scaling, key)
            if meta.get("state") != "completed":
                record["score_state"] = "not_completed"
            else:
                require(meta["posterior_npz"] == key + ".npz", "Unexpected posterior filename")
                path_npz = fits_dir / meta["posterior_npz"]
                require(path_npz.is_file() and sha(path_npz) == meta["posterior_npz_sha256"], "Posterior hash mismatch")
                passed = validate_diagnostics(meta)
                record.update(diagnostics_passed=passed, attempt_count=len(meta["attempts"]),
                              repaired=len(meta["attempts"]) == 2, posterior_npz_sha256=meta["posterior_npz_sha256"],
                              score_state="ready_unscored" if passed else "diagnostics_not_passed")
        except (KeyError, ValueError, TypeError, OSError, IndexError, OverflowError) as error:
            record.update(score_state="invalid", error_type=type(error).__name__, error=str(error))
        records.append(record)
    return records


def write_status_only(ctx, args, records, unexpected, orphan_posteriors, phase):
    """An incomplete global gate never emits partial numerical performance."""
    out, helper = args.out_dir, ctx["helper"]
    existing = [p.name for p in out.iterdir() if p.name in
                ("row_predictions.csv", "model_comparison.csv", "parameters.csv", *EXTRA_TABLES)]
    require(not existing, "Incomplete run requires a fresh output directory; existing numerical tables: " + ", ".join(existing))
    state_counts = dict(collections.Counter(r["score_state"] for r in records))
    execution = dict(status="INCOMPLETE_OR_FAILED", gate_phase=phase, expected_fits=len(ctx["expected"]),
                     expected_full_fits=4, expected_cv_fits=4 * len(ctx["jobs"]), fit_state_counts=state_counts,
                     diagnostic_passed_fits=sum(r.get("diagnostics_passed", False) for r in records),
                     missing_fits=state_counts.get("missing", 0), failed_fits=state_counts.get("diagnostics_not_passed", 0),
                     invalid_fits=state_counts.get("invalid", 0), repaired_fits=sum(r.get("repaired", False) for r in records),
                     unexpected_metadata_files=unexpected, unexpected_posterior_files=orphan_posteriors,
                     expected_producer_pins=ctx["pins"], all_expected_fit_keys=sorted(ctx["expected"]),
                     fit_status_records=records, performance_evaluated=(phase != "metadata_preflight"),
                     performance_released=False)
    modes = {mode: dict(status="INCOMPLETE_GLOBAL_GATE", complete=False, aggregate_scores_released=False,
                        expected_supported_panel_folds=sum(f["mode"] == mode and f["support_eligible"] for f in ctx["folds"].values()),
                        frozen_unsupported_folds=[dict(fold_id=fid, held_landscape=f["held_landscape"],
                                                       failure_reasons=f["failure_reasons"])
                                                  for fid, f in ctx["folds"].items()
                                                  if f["mode"] == mode and not f["support_eligible"]]) for mode in MODES}
    summary = dict(status="INCOMPLETE_STATUS_ONLY_NO_PERFORMANCE_RELEASE", cohort=COHORT, models=list(MODELS),
                   expected_fit_producer_pins=ctx["pins"], retrospective_cv=modes,
                   full_fit=dict(complete=False), execution_summary={k: execution[k] for k in
                   ("expected_fits", "diagnostic_passed_fits", "missing_fits", "failed_fits", "invalid_fits", "repaired_fits")},
                   model_fitted_by_this_script=False, new_independent_holdouts=0,
                   performance_released=False, required_gate="All 144 new fits complete, pass diagnostics and numerical integrity")
    helper.write_json(out / "execution_completeness.json", execution)
    helper.write_json(out / "summary.json", summary)
    helper.write_csv(out / "diagnostics.csv", records, ["fit_key", "kind", "model", "score_state"])
    fold_rows = [dict(mode=f["mode"], fold_id=fid, test_panel=f["test_panel"], held_landscape=f["held_landscape"],
                      support_eligible=int(f["support_eligible"]), support_failure_reasons=f["failure_reasons"],
                      score_state="global_gate_blocked" if f["support_eligible"] else "unsupported")
                 for fid, f in sorted(ctx["folds"].items())]
    helper.write_csv(out / "fold_status.csv", fold_rows, ["mode", "fold_id", "support_eligible", "score_state"])
    names = ("execution_completeness.json", "summary.json", "diagnostics.csv", "fold_status.csv")
    helper.write_json(out / "scoring_receipt.json", dict(status=summary["status"], source_pins=ctx["pins"],
                      scorer_sha256=sha(Path(__file__)), numerical_scorer_sha256=SCORER_SHA,
                      v12_readback_pins=ctx["v12_readback_pins"], outputs={n: sha(out / n) for n in names},
                      model_fitted=False, row_predictions=0, complete_cv_modes=[]))
    print(json.dumps(dict(status=summary["status"], fit_state_counts=state_counts, row_predictions=0), allow_nan=False))
    return summary


def run(args):
    ctx = load_context(args)
    helper, folds, by_id = ctx["helper"], ctx["folds"], ctx["by_id"]
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)
    fits_dir = args.result_dir / "fits"
    unexpected = sorted(p.name for p in fits_dir.glob("*.json") if p.stem not in ctx["expected"])
    orphan_posteriors = sorted(p.name for p in fits_dir.glob("*.npz") if p.stem not in ctx["expected"])
    preliminary = preflight_fits(ctx, fits_dir)
    if unexpected or orphan_posteriors or not all(r["score_state"] == "ready_unscored" for r in preliminary):
        return write_status_only(ctx, args, preliminary, unexpected, orphan_posteriors, "metadata_preflight")
    fits = {key: load_fit(key, ctx, fits_dir) for key in sorted(ctx["expected"])}
    records = [fit["record"] for fit in fits.values()]
    valid = {key: fit for key, fit in fits.items() if fit["record"]["score_state"] == "valid"}
    if len(valid) != len(ctx["expected"]):
        return write_status_only(ctx, args, records, unexpected, orphan_posteriors, "posterior_numerical_integrity")
    full_complete = all(f"full_{m}_all109" in valid for m in MODELS)
    global_integrity = not unexpected and not orphan_posteriors
    statuses = {}
    fold_status = []
    for mode in MODES:
        expected = sorted(fid for fid, f in folds.items() if f["mode"] == mode and f["support_eligible"])
        missing = {m: [fid for fid in expected if f"cv_{m}_{ctx['fold_owner'][fid]}" not in valid] for m in MODELS}
        common = [fid for fid in expected if all(f"cv_{m}_{ctx['fold_owner'][fid]}" in valid for m in MODELS)]
        complete = bool(expected) and not any(missing.values()) and full_complete and global_integrity
        unsupported = [dict(fold_id=fid, held_landscape=f["held_landscape"], failure_reasons=f["failure_reasons"])
                       for fid, f in sorted(folds.items()) if f["mode"] == mode and not f["support_eligible"]]
        statuses[mode] = dict(status="COMPLETE_SUPPORTED_RETROSPECTIVE_CV" if complete else "INCOMPLETE_STATUS_ONLY",
                              complete=complete, aggregate_scores_released=complete,
                              expected_supported_panel_folds=len(expected),
                              expected_supported_landscapes=len({folds[f]["held_landscape"] for f in expected}),
                              expected_supported_test_rows=sum(len(folds[f]["test_pair_ids"]) for f in expected),
                              expected_supported_fold_ids=expected, common_diagnostic_passed_fold_ids=common,
                              missing_or_invalid_by_model=missing, frozen_unsupported_folds=unsupported)
        for fid, fold in sorted(folds.items()):
            if fold["mode"] != mode:
                continue
            for model in MODELS:
                key = f"cv_{model}_{ctx['fold_owner'][fid]}" if fold["support_eligible"] else ""
                fold_status.append(dict(mode=mode, model=model, fold_id=fid, held_landscape=fold["held_landscape"],
                                        test_panel=fold["test_panel"], support_eligible=int(fold["support_eligible"]),
                                        fit_key=key, score_state=fits[key]["record"]["score_state"] if key else "unsupported",
                                        support_failure_reasons=fold["failure_reasons"],
                                        cv_mode_complete=int(complete)))
    rows_out, parameters, panel_out = [], [], []
    ppc_out = dict(status="IN_SAMPLE_DESCRIPTIVE_ONLY", models={},
                   interpretation="Full-fit posterior predictive checks reuse the observed responses; they are not CV scores")
    panels = {}
    for model in MODELS:
        key = f"full_{model}_all109"
        if key in valid:
            fit = valid[key]
            parameters.extend(fit["parameters"])
            ppc_out["models"][model] = fit["ppc"]
            for pid, score in fit["scores"].items():
                r = by_id[pid]
                rows_out.append(dict(kind="full", model=model, fit_key=key, mode="full_descriptive", fold_id="full",
                                     pair_id=pid, landscape_id=r["landscape_id"], panel_id=r["panel_id"],
                                     taxon_key=r["taxon_key"], genus=r["genus"], plant_diet_fraction=float(r["plant_diet_fraction"]),
                                     taxon_seen_in_training=1, genus_seen_in_training=1, cv_mode_complete="",
                                     diagnostics_passed=1, final_row_weight=1 / len(by_id),
                                     score_role="in_sample_posterior_predictive_diagnostic", **score))
        for fid, fold in sorted(folds.items()):
            if not fold["support_eligible"]:
                continue
            key = f"cv_{model}_{ctx['fold_owner'][fid]}"
            if key not in valid:
                continue
            fit, status = valid[key], statuses[fold["mode"]]
            taxa = {by_id[p]["taxon_key"] for p in fit["meta"]["train_pair_ids"]}
            genera = {by_id[p]["genus"] for p in fit["meta"]["train_pair_ids"]}
            panels_per_forest = sum(folds[f]["held_landscape"] == fold["held_landscape"]
                                   for f in status["expected_supported_fold_ids"])
            weight = 1 / (status["expected_supported_landscapes"] * panels_per_forest * len(fold["test_pair_ids"]))
            selected = [fit["scores"][pid] for pid in fold["test_pair_ids"]]
            panels[model, fid] = mean_metrics(selected, helper)
            panel_out.append(dict(mode=fold["mode"], model=model, fold_id=fid, landscape_id=fold["held_landscape"],
                                  panel_id=fold["test_panel"], pairs=len(selected),
                                  cv_mode_complete=int(status["complete"]), **panels[model, fid]))
            for pid in fold["test_pair_ids"]:
                r = by_id[pid]
                rows_out.append(dict(kind="cv", model=model, fit_key=key, mode=fold["mode"], fold_id=fid,
                                     pair_id=pid, landscape_id=r["landscape_id"], panel_id=r["panel_id"],
                                     taxon_key=r["taxon_key"], genus=r["genus"], plant_diet_fraction=float(r["plant_diet_fraction"]),
                                     taxon_seen_in_training=int(r["taxon_key"] in taxa), genus_seen_in_training=int(r["genus"] in genera),
                                     cv_mode_complete=int(status["complete"]), diagnostics_passed=1,
                                     final_row_weight=weight, score_role="retrospective_held_forest_prediction",
                                     **fit["scores"][pid]))
    landscape_out, comparison_out, landscape_comparison_out = [], [], []
    for mode, status in statuses.items():
        if not status["complete"]:
            continue
        fids = status["expected_supported_fold_ids"]
        forests = sorted({folds[f]["held_landscape"] for f in fids})
        forest_scores = {}
        model_scores = {}
        for model in MODELS:
            for forest in forests:
                ids = [f for f in fids if folds[f]["held_landscape"] == forest]
                value = mean_metrics([panels[model, f] for f in ids], helper)
                forest_scores[model, forest] = value
                landscape_out.append(dict(mode=mode, model=model, landscape_id=forest, status="complete_supported_mode",
                                          panels=len(ids), pairs=sum(len(folds[f]["test_pair_ids"]) for f in ids), **value))
            model_scores[model] = mean_metrics([forest_scores[model, f] for f in forests], helper)
            selected = [r for r in rows_out if r["model"] == model and r["mode"] == mode and r["kind"] == "cv"]
            require(len({r["pair_id"] for r in selected}) == len(selected) == status["expected_supported_test_rows"],
                    "Duplicate or missing evaluated rows")
            require(abs(sum(r["final_row_weight"] for r in selected) - 1) < 1e-12, "Evaluation weights do not sum to one")
            for metric in helper.METRICS:
                value = sum(r["final_row_weight"] * r[metric] for r in selected)
                require(abs(value - model_scores[model][metric]) < 1e-11, "Explicit row weights disagree with hierarchy")
        contrasts = []
        for name, previous, added, role in CONTRASTS:
            log_delta = np.array([forest_scores[added, f]["log_predictive_density"]
                                  - forest_scores[previous, f]["log_predictive_density"] for f in forests])
            error_delta = np.array([forest_scores[previous, f]["absolute_fraction_error"]
                                    - forest_scores[added, f]["absolute_fraction_error"] for f in forests])
            log_stats = helper.delta_summary(log_delta, "v13:" + mode + ":" + name + ":logscore")
            err_stats = helper.delta_summary(error_delta, "v13:" + mode + ":" + name + ":absolute_error")
            detail = dict(name=name, previous_model=previous, added_model=added, role=role,
                          logscore_gain=log_stats, absolute_fraction_error_reduction=err_stats, per_landscape=[])
            for forest, ld, ed in zip(forests, log_delta, error_delta):
                item = dict(landscape_id=forest, logscore_gain=float(ld), absolute_fraction_error_reduction=float(ed))
                detail["per_landscape"].append(item)
                landscape_comparison_out.append(dict(mode=mode, comparison=name, previous_model=previous,
                                                     added_model=added, role=role, **item))
            contrasts.append(detail)
            comparison_out.append(dict(mode=mode, comparison=name, previous_model=previous, added_model=added,
                                       role=role, status="complete_supported_mode", landscapes=len(forests),
                                       canonical_panel_folds=len(fids), test_rows=status["expected_supported_test_rows"],
                                       **{"logscore_gain_" + k: v for k, v in log_stats.items()},
                                       **{"absolute_error_reduction_" + k: v for k, v in err_stats.items()},
                                       interval_interpretation="descriptive paired forest bootstrap, not an independent confirmation test"))
        status.update(landscapes=forests, model_scores=model_scores, comparisons=contrasts,
                      aggregation="mean rows within panel; mean panels within forest; mean forests")
    state_counts = dict(collections.Counter(r["score_state"] for r in records))
    all_complete = full_complete and global_integrity and all(x["complete"] for x in statuses.values())
    require(all_complete and len(rows_out) == 1456, "Global release or expected prediction-row gate failed")
    for row in rows_out:
        added = row["pair_id"] in ctx["added_ids"]
        row["data_origin"] = "added_forest" if added else "existing_v12_row"
        if row["kind"] == "cv":
            entry = ctx["pairing"].get(row["fold_id"])
            shared = bool(entry and entry["shared_support_eligible"])
            row["was_scored_in_v12_mode"] = int(shared)
            row["evaluation_partition"] = ("added_forests" if added else
                                            "matched_v12_targets" if shared else "newly_supported_old_targets")
        else:
            row["was_scored_in_v12_mode"] = ""
            row["evaluation_partition"] = "full_descriptive"
    expansion, extra_tables = expansion_comparisons(ctx, args, rows_out)
    execution = dict(status="COMPLETE_ALL_DIAGNOSTICS_PASSED" if all_complete else "INCOMPLETE_OR_FAILED",
                     expected_fits=len(ctx["expected"]), expected_full_fits=4, expected_cv_fits=4 * len(ctx["jobs"]),
                     fit_state_counts=state_counts, completed_metadata=sum(r.get("state") == "completed" for r in records),
                     diagnostic_passed_fits=len(valid), missing_fits=state_counts.get("missing", 0),
                     failed_fits=state_counts.get("diagnostics_not_passed", 0), invalid_fits=state_counts.get("invalid", 0),
                     repaired_fits=sum(r.get("repaired", False) for r in records),
                     unexpected_metadata_files=unexpected, unexpected_posterior_files=orphan_posteriors,
                     global_integrity=global_integrity, expected_producer_pins=ctx["pins"],
                     all_expected_fit_keys=sorted(ctx["expected"]), fit_status_records=records,
                     max_abs_latent_predictor_readback_error=max((r.get("predictor_max_abs_reconstruction_error", 0.0)
                                                                 for r in records), default=None))
    summary = dict(status="COMPLETE_DEVELOPMENT_FIT_AND_RETROSPECTIVE_CV" if all_complete else "INCOMPLETE_STATUS_ONLY_FOR_UNFINISHED_COMPONENTS",
                   generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(), cohort=COHORT,
                   roster_pairs=len(by_id), roster_taxon_keys=len(ctx["keys"]),
                   roster_genera=len({r["genus"] for r in by_id.values()}), roster_landscapes=len(ctx["forests"]),
                   models=list(MODELS), model_definitions=ctx["design"]["model_definitions"],
                   contrasts=ctx["design"]["contrasts"], expected_fit_producer_pins=ctx["pins"],
                   numerical_scorer_sha256=SCORER_SHA, scorer_sha256=sha(Path(__file__)),
                   full_fit=dict(complete=full_complete, diagnostic_passed_models=[m for m in MODELS if f"full_{m}_all109" in valid],
                                 interpretation="in-sample posterior description only"), retrospective_cv=statuses,
                   expansion_evaluation=expansion,
                   execution_summary={k: execution[k] for k in ("expected_fits", "diagnostic_passed_fits", "missing_fits", "failed_fits", "invalid_fits", "repaired_fits")},
                   model_fitted_by_this_script=False, new_independent_holdouts=0,
                   score_definition="Log posterior mean beta-binomial PMF for observed upper counts conditional on recorded totals and effort ratio",
                   improvement_direction="Positive logscore gain and positive MAE reduction favor the added model",
                   aggregation="Equal rows within each panel, equal panels within each forest, equal forests",
                   uncertainty_note="10000 paired forest bootstrap replicates and delete-one-forest means are descriptive; few forests and overlapping training sets",
                   predictor_collinearity=ctx["design"]["full_predictor_design_diagnostics"],
                   limitations=ctx["design"]["limits"] + [
                       "Primary increments describe conditional predictive information, not independent causal effects or mediation.",
                       "The four models are newly fitted on the same 109-row diet-complete cohort; full109 versus old91 aggregates describe different target populations.",
                       "Matched v12 comparisons use the intersection of supported mode/panel/pair targets, not an unrestricted filter to old91 pair IDs.",
                       "The four added forests and newly supported old targets are separately descriptive; prior exposure remains and no new independent holdout is claimed.",
                       "Holdout modes cover different taxa and forests and cannot identify the effect of taxonomic distance.",
                       "Every new fit must complete and pass before any numerical performance is released; all unsupported folds remain visible.",
                       "Latent predictor reconstruction verifies numerical implementation; it is not new ecological replication."])
    helper.write_csv(out / "row_predictions.csv", rows_out,
                     ["kind", "model", "fit_key", "mode", "fold_id", "pair_id", "landscape_id", "panel_id", "taxon_key", "genus"])
    helper.write_csv(out / "panel_scores.csv", panel_out, ["mode", "model", "fold_id", "landscape_id", "panel_id", "pairs", *helper.METRICS])
    helper.write_csv(out / "per_landscape_scores.csv", landscape_out, ["mode", "model", "landscape_id", "status", "panels", "pairs", *helper.METRICS])
    helper.write_csv(out / "per_landscape_comparisons.csv", landscape_comparison_out,
                     ["mode", "comparison", "role", "previous_model", "added_model", "landscape_id", "logscore_gain", "absolute_fraction_error_reduction"])
    helper.write_csv(out / "model_comparison.csv", comparison_out, ["mode", "comparison", "role", "previous_model", "added_model", "landscapes", "test_rows"])
    helper.write_csv(out / "parameters.csv", parameters,
                     ["model", "fit_key", "parameter", "mean", "median", "lower_95", "upper_95", "posterior_probability_positive"])
    helper.write_csv(out / "fold_status.csv", fold_status, ["mode", "model", "fold_id", "support_eligible", "fit_key", "score_state", "support_failure_reasons"])
    extra_required = {
        "matched_row_predictions.csv": ["training_version", "mode", "model", "pair_id", "panel_id", "landscape_id", "final_row_weight", *helper.METRICS],
        "matched_model_scores.csv": ["mode", "model", "training_version", "landscapes", "panels", "test_rows", *helper.METRICS],
        "matched_per_landscape_scores.csv": ["mode", "model", "training_version", "landscape_id", "panels", "pairs", *helper.METRICS],
        "matched_model_changes.csv": ["mode", "model", "role", "landscapes", "test_rows"],
        "matched_contrast_changes.csv": ["mode", "comparison", "role", "within_version_role", "landscapes", "test_rows"],
        "matched_per_landscape_changes.csv": ["mode", "change_kind", "comparison", "role", "landscape_id", "logscore_gain", "absolute_fraction_error_reduction"],
        "target_group_model_scores.csv": ["target_group", "mode", "model", "landscapes", "panels", "test_rows", *helper.METRICS],
        "target_group_per_landscape_scores.csv": ["target_group", "mode", "model", "landscape_id", "panels", "pairs", *helper.METRICS],
        "target_group_comparisons.csv": ["target_group", "mode", "comparison", "role", "within_version_role", "landscapes", "test_rows"],
        "target_group_per_landscape_comparisons.csv": ["target_group", "mode", "comparison", "role", "landscape_id", "logscore_gain", "absolute_fraction_error_reduction"],
        "paired_target_status.csv": ["mode", "v13_fold_id", "v12_fold_id", "test_panel", "landscape_id", "test_rows", "target_origin", "shared_support_eligible"],
    }
    for name in EXTRA_TABLES:
        helper.write_csv(out / name, extra_tables[name], extra_required[name])
    diagnostic_rows = []
    for record in records:
        flat = {k: v for k, v in record.items() if k not in ("diagnostics", "versions")}
        if "diagnostics" in record:
            for k, v in record["diagnostics"].items():
                flat["final_" + k] = json.dumps(v) if isinstance(v, (list, dict)) else v
        diagnostic_rows.append(flat)
    helper.write_csv(out / "diagnostics.csv", diagnostic_rows, ["fit_key", "kind", "model", "score_state", "attempt_count", "diagnostics_passed"])
    helper.write_json(out / "posterior_predictive_checks.json", ppc_out)
    helper.write_json(out / "execution_completeness.json", execution)
    helper.write_json(out / "summary.json", summary)
    helper.write_json(out / "scoring_receipt.json", dict(
        status=summary["status"], source_pins=ctx["pins"], scorer_sha256=sha(Path(__file__)),
        numerical_scorer_sha256=SCORER_SHA, v12_readback_pins=ctx["v12_readback_pins"],
        paired_target_map_sha256=ctx["paired_map_sha256"], outputs={p.name: sha(p) for p in sorted(out.iterdir())
                                                  if p.is_file() and p.name in (
                                                      "row_predictions.csv", "panel_scores.csv", "per_landscape_scores.csv", "per_landscape_comparisons.csv",
                                                      "model_comparison.csv", "parameters.csv", "fold_status.csv", "diagnostics.csv", "posterior_predictive_checks.json",
                                                      "execution_completeness.json", "summary.json", *EXTRA_TABLES)},
        model_fitted=False, row_predictions=len(rows_out), matched_row_predictions=len(extra_tables["matched_row_predictions.csv"]),
        complete_cv_modes=[m for m, s in statuses.items() if s["complete"]]))
    print(json.dumps(dict(status=summary["status"], fit_state_counts=state_counts, row_predictions=len(rows_out),
                          cv_modes={m: s["complete"] for m, s in statuses.items()}), allow_nan=False))
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--design-dir", type=Path, required=True)
    parser.add_argument("--result-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--producer", type=Path, default=HERE / "run_expansion_models.py")
    parser.add_argument("--contract", type=Path, default=HERE / "CONTRACT.json")
    parser.add_argument("--v12-readback-dir", type=Path, default=HERE.parent / "v12" / "readback")
    args = parser.parse_args()
    run(args)


if __name__ == "__main__":
    main()
