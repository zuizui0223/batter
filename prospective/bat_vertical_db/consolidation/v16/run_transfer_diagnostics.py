#!/usr/bin/env python3
"""Describe the transfer domain of frozen BatVerticalDB v15 predictions.

No model is fitted, no row is reclassified by its score, and no p value or new
confidence interval is calculated. The main descriptive association is between
forest mean six-feature novelty and the previously verified TD-D log-score gain
under forest-and-genus holdout. All other fixed contrasts/modes are retained.
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import hashlib
import io
import json
import math
import platform
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import rankdata

HERE = Path(__file__).resolve().parent
MODES = ("leave_landscape", "leave_landscape_and_panel_species", "leave_landscape_and_panel_genera")
SCENARIOS = ("nominal_6_7", "ratio_1", "ratio_5_7")
RATIOS = {"nominal_6_7": 6 / 7, "ratio_1": 1., "ratio_5_7": 5 / 7}
MODELS = ("D", "DW", "DA", "TD")
FEATURES = ("log_FL", "log_LD3_FL", "log_LD5_FL", "log_AR", "log_PF", "plant_diet_fraction")
NOVELTY = ("novelty_6", "novelty_w4", "novelty_pf", "novelty_diet")
RANGE = ("range6_outside", "range_w4_outside", "range_pf_outside", "range_diet_outside")
COMPARISONS = (
    ("traits_beyond_diet", "D", "TD"),
    ("wing_beyond_acoustics_and_diet", "DA", "TD"),
    ("acoustics_beyond_wing_and_diet", "DW", "TD"),
    ("wing_beyond_diet", "D", "DW"),
    ("acoustics_beyond_diet", "D", "DA"),
)
CATEGORIES = ("both_improve", "mae_only_improves", "log_only_improves", "both_worsen", "any_exact_tie")
BASE_METRICS = ("log_predictive_density", "absolute_fraction_error", "signed_fraction_error",
                "observed_fraction", "predicted_mean_fraction")
INTERVAL_METRICS = tuple(f"{metric}_{level}" for level in (90, 95) for metric in
                         ("interval_width", "covered", "miss_below", "miss_above",
                          "interval_lower_penalty", "interval_upper_penalty", "interval_score"))
CALIBRATION_METRICS = (*BASE_METRICS, *INTERVAL_METRICS, "novelty_6")
CONTRAST_METRICS = ("logscore_gain", "absolute_error_reduction", "signed_error_change",
                   "interval_score_reduction_90", "interval_score_reduction_95")
ROW_IDENTIFIERS = ("mode", "fold_id", "pair_id", "landscape_id", "panel_id", "taxon_key", "genus")
COUNTS = ("rows", "forests", "panels", "taxa", "genera")
NUMERIC_TOLERANCE = 1e-9
SCALER_TOLERANCE = 1e-12
NEAREST_LABEL_TOLERANCE = 1e-12
EXPECTED_MODE_COUNTS = {
    MODES[0]: dict(rows=109, forests=13, panels=15, taxa=24, genera=16),
    MODES[1]: dict(rows=73, forests=11, panels=13, taxa=19, genera=14),
    MODES[2]: dict(rows=73, forests=11, panels=13, taxa=19, genera=14),
}
SUPPORT_FIELDS = [*ROW_IDENTIFIERS, "training_tag", "train_pairs", "train_taxa", "train_genera", "train_forests",
                  "taxon_seen_in_training", "genus_seen_in_training", "final_row_weight", "forest_row_weight",
                  *FEATURES, *NOVELTY, "nearest_taxon_keys", *RANGE, "range_outside_columns",
                  *["outside_" + name for name in FEATURES],
                  *["train_min_" + name for name in FEATURES],
                  *["train_max_" + name for name in FEATURES]]
CV_FIELDS = ["scenario_id", "scenario_effort_ratio", "model", *ROW_IDENTIFIERS, "fit_key", "source_table",
             "final_row_weight", "forest_row_weight", "upper_count", "lower_count", "total_count",
             *BASE_METRICS, "predictive_count_lower_90", "predictive_count_upper_90",
             "predictive_count_lower_95", "predictive_count_upper_95", *INTERVAL_METRICS, *NOVELTY, *RANGE]
CONTRAST_FIELDS = ["scenario_id", *ROW_IDENTIFIERS, "comparison", "previous_model", "added_model",
                   "final_row_weight", "forest_row_weight", *NOVELTY, *RANGE,
                   *CONTRAST_METRICS, "discordance_category"]
FOREST_CONTRAST_FIELDS = ["scenario_id", "mode", "comparison", "previous_model", "added_model", "landscape_id",
                          *COUNTS, "weight_mass", *NOVELTY, *RANGE, *CONTRAST_METRICS]
CALIBRATION_FIELDS = ["scenario_id", "mode", "model", *COUNTS, "weight_mass", *CALIBRATION_METRICS]
FOREST_CALIBRATION_FIELDS = ["scenario_id", "mode", "model", "landscape_id", *COUNTS,
                             "weight_mass", *CALIBRATION_METRICS]
ASSOCIATION_FIELDS = ["scenario_id", "mode", "comparison", "endpoint", "predictor", "forests", "rho", "status",
                      "delete_one_min", "delete_one_max", "defined_delete_one_count",
                      "undefined_delete_one_count", "diagnostic_role"]
DELETE_ONE_FIELDS = ["scenario_id", "mode", "comparison", "endpoint", "predictor", "omitted_landscape_id",
                     "forests_retained", "rho", "status"]
GROUP_FIELDS = ["scenario_id", "mode", "comparison", "grouping", "group_id", *COUNTS, "weight_mass",
                 "novelty_6_mean", "logscore_gain_mean", "logscore_gain_global_contribution",
                 "absolute_error_reduction_mean", "absolute_error_reduction_global_contribution"]
DISCORDANCE_FIELDS = ["scenario_id", "mode", "comparison", "discordance_category", *COUNTS, "weight_mass",
                       "logscore_gain_mean", "logscore_gain_global_contribution",
                       "absolute_error_reduction_mean", "absolute_error_reduction_global_contribution"]
OUTPUT_FIELDS = {
    "row_support.csv": SUPPORT_FIELDS,
    "cv_predictions.csv": CV_FIELDS,
    "row_contrasts.csv": CONTRAST_FIELDS,
    "forest_contrasts.csv": FOREST_CONTRAST_FIELDS,
    "model_calibration.csv": CALIBRATION_FIELDS,
    "forest_calibration.csv": FOREST_CALIBRATION_FIELDS,
    "forest_associations.csv": ASSOCIATION_FIELDS,
    "delete_one_forest_associations.csv": DELETE_ONE_FIELDS,
    "group_contributions.csv": GROUP_FIELDS,
    "score_discordance.csv": DISCORDANCE_FIELDS,
}
EXPECTED_OUTPUT_ROWS = {"row_support.csv": 255, "cv_predictions.csv": 3060, "row_contrasts.csv": 3825,
                        "forest_contrasts.csv": 525, "model_calibration.csv": 36,
                        "forest_calibration.csv": 420, "forest_associations.csv": 90,
                        "delete_one_forest_associations.csv": 1050,
                        "group_contributions.csv": 1680, "score_discordance.csv": 225}
INPUT_NAMES = ("data", "design_manifest", "v15_row_predictions", "v15_reference_row_predictions",
               "v15_scoring_receipt", "v15_numerical_readback", "v15_model_scores",
               "v15_model_comparison", "v15_reference_model_comparison")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def clean(value):
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return float(value) if math.isfinite(value) else None
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def read_csv(path, **kwargs):
    return pd.read_csv(path, keep_default_na=False, float_precision="round_trip", **kwargs)


def csv_text(frame, fields):
    require(set(frame.columns) == set(fields), "Unexpected output columns")
    return frame.loc[:, fields].to_csv(index=False, float_format="%.17g", lineterminator="\n", na_rep="")


def roundtrip(frame, fields):
    return read_csv(io.StringIO(csv_text(frame, fields)))


def describe(frame):
    return dict(rows=int(len(frame)), forests=int(frame["landscape_id"].nunique()),
                panels=int(frame["panel_id"].nunique()), taxa=int(frame["taxon_key"].nunique()),
                genera=int(frame["genus"].nunique()))


def truth(value):
    return str(value).strip().lower() in ("1", "1.0", "true")


def check_inputs(args):
    paths = {
        "data": args.input_dir / "capture_jdf_diet_n5.csv",
        "design_manifest": args.design_manifest,
        **{"v15_" + name: args.v15_readback_dir / (name + (".json" if name in
             ("scoring_receipt", "numerical_readback") else ".csv")) for name in
           ("row_predictions", "reference_row_predictions", "scoring_receipt", "numerical_readback",
            "model_scores", "model_comparison", "reference_model_comparison")},
    }
    require(set(paths) == set(INPUT_NAMES), "Internal input roster differs")
    contract = load(args.contract)
    require(contract.get("source_code_sha256") == sha(__file__), "Producer is not the frozen source")
    require(set(contract["input_pins"]) == set(paths), "Contract input pin roster differs")
    pins = {name: sha(path) for name, path in paths.items()}
    require(pins == contract["input_pins"], "Frozen input bytes changed")
    if "output_schema_sha256" in contract:
        require(contract["output_schema_sha256"] == sha(HERE / "OUTPUT_SCHEMA.json"), "Output schema changed")
    scoring = load(paths["v15_scoring_receipt"])
    numerical = load(paths["v15_numerical_readback"])
    require(scoring["status"] == "COMPLETE_RETROSPECTIVE_TRAIT_BLOCK_ABLATION" and scoring["performance_released"] is True,
            "Frozen v15 scoring is incomplete")
    require(numerical["status"] == "PASS_ALL_216_FITS_AND_PAIRED_TRAIT_BLOCK_SCORES" and numerical["fits_verified"] == 216,
            "Frozen v15 numerical verification is incomplete")
    require(scoring["outputs"] == numerical["verified_score_outputs"], "v15 numerical receipt binds other score outputs")
    require(len(scoring["outputs"]) == 13, "Expected complete 13-file v15 score manifest")
    for name, pin in scoring["outputs"].items():
        require(Path(name).name == name and sha(args.v15_readback_dir / name) == pin,
                "Frozen v15 score output changed: " + name)
    design = load(args.design_manifest)
    require(tuple(design["trait_columns"]) == FEATURES[:5] and len(design["folds"]) == 45 and len(design["jobs"]) == 35,
            "Wrong inherited design")
    return paths, pins, contract, scoring, numerical, design


def unique_taxa(frame):
    require(not frame.empty, "Empty training cohort")
    feature_matrix = frame.loc[:, FEATURES].to_numpy(float)
    require(np.isfinite(feature_matrix).all(), "Nonfinite source feature")
    rows = []
    for key, group in frame.groupby("taxon_key", sort=True):
        x = group.loc[:, FEATURES].to_numpy(float)
        require(np.max(np.abs(x - x[0])) <= SCALER_TOLERANCE and group["genus"].nunique() == 1,
                "Inconsistent repeated taxon features or genus: " + str(key))
        rows.append(group.iloc[0])
    return pd.DataFrame(rows).reset_index(drop=True)


def reconstruct_scaling(train, frozen):
    taxa = unique_taxa(train)
    keys = taxa["taxon_key"].tolist()
    require(keys == frozen["trait_scaling_keys"], "Training scaler taxon roster changed")
    x = taxa.loc[:, FEATURES].to_numpy(float)
    means, sds = x.mean(axis=0), x.std(axis=0, ddof=0)
    saved_mean = np.array([*frozen["trait_mean"], frozen["plant_fraction_mean"]], float)
    saved_sd = np.array([*frozen["trait_sd"], frozen["plant_fraction_sd"]], float)
    require(saved_mean.shape == saved_sd.shape == (6,) and np.all(saved_sd > 0), "Nonpositive or malformed inherited scaler")
    mean_error = float(np.max(np.abs(means - saved_mean)))
    sd_error = float(np.max(np.abs(sds - saved_sd)))
    require(max(mean_error, sd_error) <= SCALER_TOLERANCE, "Frozen train-only population scaler does not reconstruct")
    return taxa, saved_mean, saved_sd, max(mean_error, sd_error)


def geometry(train_x, target_x, means, sds, training_keys):
    train_x, target_x = np.asarray(train_x, float), np.asarray(target_x, float)
    means, sds = np.asarray(means, float), np.asarray(sds, float)
    require(train_x.ndim == 2 and train_x.shape[1] == len(FEATURES) and target_x.shape == (6,), "Wrong geometry shape")
    require(len(training_keys) == len(train_x) and list(training_keys) == sorted(set(training_keys)), "Training keys must be unique and sorted")
    require(means.shape == sds.shape == (6,) and np.all(sds > 0), "Geometry scaler invalid")
    require(np.isfinite(train_x).all() and np.isfinite(target_x).all(), "Geometry features nonfinite")
    ztrain, ztarget = (train_x - means) / sds, (target_x - means) / sds
    squared = (ztrain - ztarget) ** 2
    d6 = np.sqrt(np.mean(squared, axis=1))
    closest = float(np.min(d6))
    labels = [k for k, distance in zip(training_keys, d6) if abs(float(distance) - closest) <= NEAREST_LABEL_TOLERANCE]
    minimum, maximum = train_x.min(axis=0), train_x.max(axis=0)
    outside = (target_x < minimum) | (target_x > maximum)
    result = dict(novelty_6=closest, novelty_w4=float(np.sqrt(np.mean(squared[:, :4], axis=1)).min()),
                  novelty_pf=float(np.sqrt(squared[:, 4]).min()), novelty_diet=float(np.sqrt(squared[:, 5]).min()),
                  nearest_taxon_keys=json.dumps(labels, separators=(",", ":")),
                  range6_outside=int(outside.any()), range_w4_outside=int(outside[:4].any()),
                  range_pf_outside=int(outside[4]), range_diet_outside=int(outside[5]),
                  range_outside_columns=json.dumps([n for n, flag in zip(FEATURES, outside) if flag], separators=(",", ":")))
    for i, name in enumerate(FEATURES):
        result[name] = float(target_x[i])
        result["outside_" + name] = int(outside[i])
        result["train_min_" + name] = float(minimum[i])
        result["train_max_" + name] = float(maximum[i])
    return result


def build_support(data, design):
    require(len(data) == 109 and data["pair_id"].is_unique, "Input must retain all 109 unique capture pairs")
    require(describe(data) == EXPECTED_MODE_COUNTS[MODES[0]], "Input cohort census differs")
    unique_taxa(data)
    by_id = data.set_index("pair_id", drop=False)
    folds = {f["fold_id"]: f for f in design["folds"]}
    require(len(folds) == len(design["folds"]) == 45, "Duplicate inherited fold")
    owners = {}
    for job in design["jobs"]:
        require(len(job["train_pair_ids"]) == len(set(job["train_pair_ids"])), "Duplicate job training pair")
        for fid in job["fold_ids"]:
            require(fid in folds and fid not in owners and folds[fid]["support_eligible"], "Invalid fold job owner")
            require(set(job["train_pair_ids"]) == set(folds[fid]["train_pair_ids"]), "Job and fold training rosters differ")
            owners[fid] = job["tag"]
    require(set(owners) == {fid for fid, f in folds.items() if f["support_eligible"]}, "Every supported fold requires one owner")
    support, errors = [], []
    for fid in sorted(folds):
        fold = folds[fid]
        mode = fold["mode"]
        require(mode in MODES, "Unknown inherited CV mode")
        test = data[(data["landscape_id"] == fold["held_landscape"]) & (data["panel_id"] == fold["test_panel"])]
        require(set(test["pair_id"]) == set(fold["test_pair_ids"]) and len(test) == len(fold["test_pair_ids"]), "Frozen test roster does not reconstruct")
        train = data[data["landscape_id"] != fold["held_landscape"]]
        if mode == MODES[1]:
            train = train[~train["taxon_key"].isin(test["taxon_key"])]
        elif mode == MODES[2]:
            train = train[~train["genus"].isin(test["genus"])]
        panel_sizes = train.groupby("panel_id")["pair_id"].transform("size")
        train = train[panel_sizes >= 2]
        require(set(train["pair_id"]) == set(fold["train_pair_ids"]) and len(train) == len(fold["train_pair_ids"]),
                "Frozen training purge/singleton removal does not reconstruct")
        require(not set(train["pair_id"]) & set(test["pair_id"]), "Train/test capture leakage")
        if not fold["support_eligible"]:
            continue
        taxa, means, sds, error = reconstruct_scaling(train, fold["scaling"])
        errors.append(error)
        training_keys = taxa["taxon_key"].tolist()
        training_genera = set(taxa["genus"])
        if mode == MODES[1]:
            require(not set(training_keys) & set(test["taxon_key"]), "Held species leaked into training")
        if mode == MODES[2]:
            require(not training_genera & set(test["genus"]), "Held genus leaked into training")
        matrix = taxa.loc[:, FEATURES].to_numpy(float)
        for _, row in test.sort_values("pair_id").iterrows():
            record = {name: row[name] for name in ROW_IDENTIFIERS if name not in ("mode", "fold_id")}
            record.update(mode=mode, fold_id=fid, training_tag=owners[fid], train_pairs=int(len(train)),
                          train_taxa=int(len(taxa)), train_genera=len(training_genera),
                          train_forests=int(train["landscape_id"].nunique()),
                          taxon_seen_in_training=int(row["taxon_key"] in training_keys),
                          genus_seen_in_training=int(row["genus"] in training_genera))
            record.update(geometry(matrix, row.loc[list(FEATURES)].to_numpy(float), means, sds, training_keys))
            support.append(record)
    out = pd.DataFrame(support)
    require(len(out) == 255 and not out.duplicated(["mode", "fold_id", "pair_id"]).any(), "Wrong supported target roster")
    for mode in MODES:
        selected = out[out["mode"] == mode]
        require(describe(selected) == EXPECTED_MODE_COUNTS[mode] and selected["pair_id"].is_unique, "Supported mode census differs")
        n_forests = selected["landscape_id"].nunique()
        for landscape, forest in selected.groupby("landscape_id", sort=True):
            n_panels = forest["panel_id"].nunique()
            for panel, rows in forest.groupby("panel_id", sort=True):
                out.loc[rows.index, "final_row_weight"] = 1 / (n_forests * n_panels * len(rows))
                out.loc[rows.index, "forest_row_weight"] = 1 / (n_panels * len(rows))
        require(abs(float(out.loc[selected.index, "final_row_weight"].sum()) - 1) <= SCALER_TOLERANCE, "Global target weights do not sum to one")
    out = out.sort_values(["mode", "fold_id", "pair_id"], kind="stable").reset_index(drop=True)
    return out.loc[:, SUPPORT_FIELDS], dict(scaler_max_abs_error=max(errors), supported_folds=len(owners),
                                           unique_training_jobs=len(design["jobs"]), target_rows=len(out),
                                           feature_only_geometry=True)


def interval_diagnostics(y, n, lower, upper, level):
    y, n, lower, upper = (np.asarray(x, float) for x in (y, n, lower, upper))
    require(level in (90, 95), "Unsupported interval level")
    require(np.all(n > 0) and np.all((0 <= y) & (y <= n)), "Invalid capture total/outcome")
    require(np.all((0 <= lower) & (lower <= upper) & (upper <= n)), "Invalid predictive count interval")
    alpha = (100 - level) / 100
    width = (upper - lower) / n
    low = (2 / alpha) * np.maximum(lower - y, 0) / n
    high = (2 / alpha) * np.maximum(y - upper, 0) / n
    return {f"interval_width_{level}": width, f"covered_{level}": ((lower <= y) & (y <= upper)).astype(int),
            f"miss_below_{level}": (y < lower).astype(int), f"miss_above_{level}": (y > upper).astype(int),
            f"interval_lower_penalty_{level}": low, f"interval_upper_penalty_{level}": high,
            f"interval_score_{level}": width + low + high}


def build_predictions(paths, data, support):
    all_parts = []
    for key, label, models in (("v15_row_predictions", "v15_new", {"DW", "DA"}),
                               ("v15_reference_row_predictions", "v15_reference", {"D", "TD"})):
        original = read_csv(paths[key])
        require(len(original) == 2184 and set(original["model"]) == models, "Frozen row prediction source census differs")
        part = original[original["kind"] == "cv"].copy()
        require(len(part) == 1530 and all(truth(x) for x in part["diagnostics_passed"])
                and all(truth(x) for x in part["cv_mode_complete"]), "Invalid or incomplete frozen CV rows")
        part["source_table"] = label
        all_parts.append(part)
    old = pd.concat(all_parts, ignore_index=True)
    require(len(old) == 3060 and set(old["scenario_id"]) == set(SCENARIOS) and set(old["mode"]) == set(MODES), "Incomplete model/scenario/mode roster")
    join = ["mode", "fold_id", "pair_id"]
    require(not old.duplicated(["scenario_id", "model", *join]).any(), "Duplicate frozen CV prediction")
    support_lookup = support.set_index(join)
    by_id = data.set_index("pair_id")
    records, weight_errors, score_errors = [], [], []
    for (scenario, model, mode), rows in old.groupby(["scenario_id", "model", "mode"], sort=True):
        expected = support[support["mode"] == mode]
        require(set(zip(rows["fold_id"], rows["pair_id"])) == set(zip(expected["fold_id"], expected["pair_id"])), "Frozen model targets differ")
        require(describe(rows) == EXPECTED_MODE_COUNTS[mode], "Frozen prediction mode census differs")
        for _, row in rows.sort_values(["fold_id", "pair_id"]).iterrows():
            s = support_lookup.loc[(mode, row["fold_id"], row["pair_id"])]
            source = by_id.loc[row["pair_id"]]
            require(all(str(row[k]) == str(s[k]) for k in ("landscape_id", "panel_id", "taxon_key", "genus")), "Frozen row identity differs")
            require(row["fit_key"] == f'cv_{model}_{s["training_tag"]}', "Frozen fit ownership differs")
            require(abs(float(row["scenario_effort_ratio"]) - RATIOS[scenario]) <= SCALER_TOLERANCE, "Effort scenario differs")
            require(all(int(float(row[k])) == int(s[k]) for k in ("taxon_seen_in_training", "genus_seen_in_training")), "Frozen seen/unseen classification differs")
            weight_errors.append(abs(float(row["final_row_weight"]) - float(s["final_row_weight"])))
            y, lo, n = (float(row[k]) for k in ("upper_count", "lower_count", "total_count"))
            require(y.is_integer() and lo.is_integer() and n.is_integer() and y + lo == n and n > 0, "Invalid frozen capture counts")
            require(y == float(source["upper_count"]) and lo == float(source["lower_count"]) and n == float(source["count_total"]), "Frozen outcomes differ from pinned input")
            pred, obs = float(row["predicted_mean_fraction"]), float(row["observed_fraction"])
            require(0 <= pred <= 1 and abs(obs - y / n) <= SCALER_TOLERANCE, "Invalid frozen predicted/observed fraction")
            score_errors.extend((abs(float(row["absolute_fraction_error"]) - abs(pred - obs)),
                                 abs(float(row["signed_fraction_error"]) - (pred - obs))))
            record = {k: row[k] for k in ["scenario_id", "scenario_effort_ratio", "model", *ROW_IDENTIFIERS,
                                           "fit_key", "source_table", "final_row_weight", *BASE_METRICS]}
            # Non-CV rows can contain empty fields and make a whole CSV column
            # string-typed. Preserve the frozen values, but make CV metric types explicit.
            for name in ("scenario_effort_ratio", "final_row_weight", *BASE_METRICS):
                record[name] = float(row[name])
            record.update(forest_row_weight=float(s["forest_row_weight"]), upper_count=int(y), lower_count=int(lo), total_count=int(n))
            for level in (90, 95):
                lower, upper = (float(row[f"predictive_count_{side}_{level}"]) for side in ("lower", "upper"))
                require(lower.is_integer() and upper.is_integer(), "Frozen count quantile is not integer")
                record[f"predictive_count_lower_{level}"] = int(lower)
                record[f"predictive_count_upper_{level}"] = int(upper)
                metrics = interval_diagnostics(y, n, lower, upper, level)
                require(int(metrics[f"covered_{level}"]) == int(row[f"covered_{level}"]), "Frozen coverage differs from count interval")
                record.update({k: (int(v) if any(k.startswith(p) for p in ("covered_", "miss_")) else float(v)) for k, v in metrics.items()})
            require(record["predictive_count_lower_95"] <= record["predictive_count_lower_90"] <=
                    record["predictive_count_upper_90"] <= record["predictive_count_upper_95"], "Frozen interval nesting differs")
            record.update({k: float(s[k]) if k in NOVELTY else int(s[k]) for k in (*NOVELTY, *RANGE)})
            records.append(record)
    require(max(weight_errors) <= SCALER_TOLERANCE and max(score_errors) <= SCALER_TOLERANCE, "Frozen weights/errors fail reconstruction")
    frame = pd.DataFrame(records).loc[:, CV_FIELDS]
    require(np.isfinite(frame.select_dtypes(include=[np.number]).to_numpy()).all(), "Nonfinite CV metric")
    return frame.sort_values(["scenario_id", "mode", "model", "fold_id", "pair_id"], kind="stable").reset_index(drop=True), \
        dict(source_row_weight_max_abs_error=max(weight_errors), frozen_error_reconstruction_max_abs_error=max(score_errors),
             frozen_prediction_rows=4368, frozen_cv_prediction_rows=len(frame), full_fit_rows_used=0)


def discordance(log_gain, mae_gain):
    if log_gain == 0 or mae_gain == 0:
        return "any_exact_tie"
    if log_gain > 0 and mae_gain > 0:
        return "both_improve"
    if log_gain < 0 and mae_gain > 0:
        return "mae_only_improves"
    if log_gain > 0 and mae_gain < 0:
        return "log_only_improves"
    return "both_worsen"


def build_contrasts(predictions):
    key = ["scenario_id", *ROW_IDENTIFIERS]
    tables = {model: predictions[predictions["model"] == model].set_index(key) for model in MODELS}
    records = []
    for comparison, previous, added in COMPARISONS:
        left, right = tables[previous], tables[added]
        require(set(left.index) == set(right.index), "Unpaired comparison target")
        for ident in sorted(left.index):
            old, new = left.loc[ident], right.loc[ident]
            require(old["total_count"] == new["total_count"] and old["upper_count"] == new["upper_count"] and
                    old["final_row_weight"] == new["final_row_weight"], "Frozen paired outcomes/weights differ")
            record = dict(zip(key, ident))
            record.update(comparison=comparison, previous_model=previous, added_model=added)
            record.update({k: old[k] for k in ("final_row_weight", "forest_row_weight", *NOVELTY, *RANGE)})
            record.update(logscore_gain=float(new["log_predictive_density"] - old["log_predictive_density"]),
                          absolute_error_reduction=float(old["absolute_fraction_error"] - new["absolute_fraction_error"]),
                          signed_error_change=float(new["signed_fraction_error"] - old["signed_fraction_error"]))
            for level in (90, 95):
                record[f"interval_score_reduction_{level}"] = float(old[f"interval_score_{level}"] - new[f"interval_score_{level}"])
            record["discordance_category"] = discordance(record["logscore_gain"], record["absolute_error_reduction"])
            records.append(record)
    return pd.DataFrame(records).loc[:, CONTRAST_FIELDS].sort_values(
        ["scenario_id", "mode", "comparison", "fold_id", "pair_id"], kind="stable").reset_index(drop=True)


def weighted_metrics(frame, metrics, normalize):
    weights = frame["final_row_weight"].to_numpy(float)
    total = float(weights.sum())
    require(total > 0, "Cannot aggregate an empty weighted group")
    denominator = total if normalize else 1.
    return {name: float(np.dot(weights, frame[name].to_numpy(float)) / denominator) for name in metrics}


def make_calibration(predictions):
    overall, forests = [], []
    for key, rows in predictions.groupby(["scenario_id", "mode", "model"], sort=True):
        info = dict(zip(("scenario_id", "mode", "model"), key))
        mass = float(rows["final_row_weight"].sum())
        require(abs(mass - 1) <= SCALER_TOLERANCE, "Model global target weight differs from one")
        overall.append(dict(**info, **describe(rows), weight_mass=mass,
                            **weighted_metrics(rows, CALIBRATION_METRICS, normalize=False)))
        for landscape, local in rows.groupby("landscape_id", sort=True):
            forests.append(dict(**info, landscape_id=landscape, **describe(local),
                                weight_mass=float(local["final_row_weight"].sum()),
                                **weighted_metrics(local, CALIBRATION_METRICS, normalize=True)))
    return pd.DataFrame(overall).loc[:, CALIBRATION_FIELDS], pd.DataFrame(forests).loc[:, FOREST_CALIBRATION_FIELDS]


def make_forest_contrasts(contrasts):
    records = []
    for key, rows in contrasts.groupby(["scenario_id", "mode", "comparison", "landscape_id"], sort=True):
        records.append(dict(zip(("scenario_id", "mode", "comparison", "landscape_id"), key)) |
                       dict(previous_model=rows["previous_model"].iloc[0], added_model=rows["added_model"].iloc[0],
                            **describe(rows), weight_mass=float(rows["final_row_weight"].sum()),
                            **weighted_metrics(rows, (*NOVELTY, *RANGE, *CONTRAST_METRICS), normalize=True)))
    return pd.DataFrame(records).loc[:, FOREST_CONTRAST_FIELDS]


def spearman_no_p(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    require(x.shape == y.shape and x.ndim == 1 and np.isfinite(x).all() and np.isfinite(y).all(), "Association inputs invalid")
    if len(x) < 3:
        return None, "too_few_forests"
    if len(set(x.tolist())) < 2:
        return None, "constant_predictor"
    if len(set(y.tolist())) < 2:
        return None, "constant_endpoint"
    rx, ry = rankdata(x, method="average"), rankdata(y, method="average")
    value = float(np.corrcoef(rx, ry)[0, 1])
    require(math.isfinite(value), "Defined Spearman returned nonfinite result")
    return value, "defined"


def make_associations(serialized_forests):
    associations, omissions = [], []
    for key, group in serialized_forests.groupby(["scenario_id", "mode", "comparison"], sort=True):
        group = group.sort_values("landscape_id", kind="stable")
        info = dict(zip(("scenario_id", "mode", "comparison"), key))
        x = group["novelty_6"].to_numpy(float)
        for endpoint in ("logscore_gain", "absolute_error_reduction"):
            y = group[endpoint].to_numpy(float)
            rho, status = spearman_no_p(x, y)
            defined = []
            for i, landscape in enumerate(group["landscape_id"]):
                mask = np.arange(len(group)) != i
                partial, partial_status = spearman_no_p(x[mask], y[mask])
                omissions.append(dict(**info, endpoint=endpoint, predictor="novelty_6", omitted_landscape_id=landscape,
                                      forests_retained=len(group) - 1, rho=partial, status=partial_status))
                if partial is not None:
                    defined.append(partial)
            associations.append(dict(**info, endpoint=endpoint, predictor="novelty_6", forests=len(group), rho=rho, status=status,
                                     delete_one_min=min(defined) if defined else None,
                                     delete_one_max=max(defined) if defined else None,
                                     defined_delete_one_count=len(defined), undefined_delete_one_count=len(group) - len(defined),
                                     diagnostic_role="main" if info["mode"] == MODES[2] and info["comparison"] == "traits_beyond_diet"
                                     and endpoint == "logscore_gain" else "secondary"))
    return pd.DataFrame(associations).loc[:, ASSOCIATION_FIELDS], pd.DataFrame(omissions).loc[:, DELETE_ONE_FIELDS]


def contribution(frame):
    mass = float(frame["final_row_weight"].sum()) if len(frame) else 0.
    result = dict(**describe(frame), weight_mass=mass)
    for metric in ("logscore_gain", "absolute_error_reduction"):
        total = float(np.dot(frame["final_row_weight"].to_numpy(float), frame[metric].to_numpy(float))) if len(frame) else 0.
        result[metric + "_mean"] = total / mass if mass > 0 else None
        result[metric + "_global_contribution"] = total
    return result


def make_groups(contrasts):
    grouped, discordant, audits = [], [], []
    for key, rows in contrasts.groupby(["scenario_id", "mode", "comparison"], sort=True):
        info = dict(zip(("scenario_id", "mode", "comparison"), key))
        whole = contribution(rows)
        for grouping in ("range6", "taxon", "genus"):
            if grouping == "range6":
                parts = [("range_contained", rows[rows["range6_outside"] == 0]),
                         ("range_outside", rows[rows["range6_outside"] == 1])]
            else:
                parts = list(rows.groupby("taxon_key" if grouping == "taxon" else "genus", sort=True))
            entries = []
            for label, part in parts:
                entry = dict(**info, grouping=grouping, group_id=label, **contribution(part))
                entry["novelty_6_mean"] = (float(np.dot(part["final_row_weight"], part["novelty_6"])) / entry["weight_mass"]
                                           if entry["weight_mass"] > 0 else None)
                grouped.append(entry)
                entries.append(entry)
            errors = [abs(sum(e["weight_mass"] for e in entries) - whole["weight_mass"])]
            errors += [abs(sum(e[m + "_global_contribution"] for e in entries) - whole[m + "_global_contribution"])
                       for m in ("logscore_gain", "absolute_error_reduction")]
            audits.extend(errors)
        entries = []
        for category in CATEGORIES:
            part = rows[rows["discordance_category"] == category]
            entry = dict(**info, discordance_category=category, **contribution(part))
            discordant.append(entry)
            entries.append(entry)
        audits += [abs(sum(e["weight_mass"] for e in entries) - whole["weight_mass"])]
        audits += [abs(sum(e[m + "_global_contribution"] for e in entries) - whole[m + "_global_contribution"])
                   for m in ("logscore_gain", "absolute_error_reduction")]
    require(max(audits) <= NUMERIC_TOLERANCE, "Original-weight subgroup contributions do not reconstruct total")
    return pd.DataFrame(grouped).loc[:, GROUP_FIELDS], pd.DataFrame(discordant).loc[:, DISCORDANCE_FIELDS], max(audits)


def check_frozen_aggregates(paths, calibration, contrasts, forest_contrasts):
    original_models = read_csv(paths["v15_model_scores"])
    original_models = original_models[original_models["target_group"] == "all_forests"]
    expected = original_models.set_index(["scenario_id", "mode", "model"])
    actual = calibration.set_index(["scenario_id", "mode", "model"])
    require(set(expected.index) == set(actual.index) and len(actual) == 36, "Model aggregate roster differs from frozen v15")
    errors = []
    for key in expected.index:
        for metric in (*BASE_METRICS, "covered_90", "covered_95"):
            errors.append(abs(float(actual.loc[key, metric]) - float(expected.loc[key, metric])))
    comparisons = pd.concat([read_csv(paths["v15_model_comparison"]), read_csv(paths["v15_reference_model_comparison"])], ignore_index=True)
    comparisons = comparisons[comparisons["target_group"] == "all_forests"].set_index(["scenario_id", "mode", "comparison"])
    require(len(comparisons) == 45 and comparisons.index.is_unique, "Frozen comparison roster differs")
    contrast_errors, forest_errors = [], []
    for key, rows in contrasts.groupby(["scenario_id", "mode", "comparison"], sort=True):
        old = comparisons.loc[key]
        local = forest_contrasts[(forest_contrasts["scenario_id"] == key[0]) &
                                 (forest_contrasts["mode"] == key[1]) & (forest_contrasts["comparison"] == key[2])]
        for metric in ("logscore_gain", "absolute_error_reduction"):
            total = float(np.dot(rows["final_row_weight"], rows[metric]))
            contrast_errors.append(abs(total - float(old[metric + "_mean"])))
            forest_errors.append(abs(total - float(local[metric].mean())))
    require(max([*errors, *contrast_errors, *forest_errors]) <= NUMERIC_TOLERANCE, "Frozen v15 aggregate scores did not reconstruct")
    return dict(model_aggregate_fields_checked=len(errors), model_aggregate_max_abs_error=max(errors),
                contrast_aggregate_fields_checked=len(contrast_errors), contrast_aggregate_max_abs_error=max(contrast_errors),
                forest_to_global_fields_checked=len(forest_errors), forest_to_global_max_abs_error=max(forest_errors),
                comparison_count=45, source_role="Reconstruction of previously verified frozen scores; no new fitting")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--design-manifest", type=Path, required=True)
    parser.add_argument("--v15-readback-dir", type=Path, required=True)
    parser.add_argument("--contract", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--freeze-commit", required=True)
    args = parser.parse_args()
    require(len(args.freeze_commit) == 40 and all(c in "0123456789abcdef" for c in args.freeze_commit), "Full frozen commit required")
    outputs_expected = [*OUTPUT_FIELDS, "summary.json", "diagnostics_receipt.json"]
    require(not any((args.out_dir / name).exists() for name in outputs_expected), "Refusing to overwrite existing diagnostic outputs")
    paths, pins, contract, scoring, numerical, design = check_inputs(args)
    data = read_csv(paths["data"])
    support, geometry_audit = build_support(data, design)
    predictions, source_audit = build_predictions(paths, data, support)
    contrasts = build_contrasts(predictions)
    calibration, forest_calibration = make_calibration(predictions)
    forest_contrasts = make_forest_contrasts(contrasts)
    # Correlations use the same exact floats delivered in forest_contrasts.csv.
    serialized_forests = roundtrip(forest_contrasts, FOREST_CONTRAST_FIELDS)
    associations, omissions = make_associations(serialized_forests)
    groups, discordant, conservation = make_groups(contrasts)
    frozen_audit = check_frozen_aggregates(paths, calibration, contrasts, forest_contrasts)
    tables = {
        "row_support.csv": support, "cv_predictions.csv": predictions, "row_contrasts.csv": contrasts,
        "forest_contrasts.csv": forest_contrasts, "model_calibration.csv": calibration,
        "forest_calibration.csv": forest_calibration, "forest_associations.csv": associations,
        "delete_one_forest_associations.csv": omissions, "group_contributions.csv": groups,
        "score_discordance.csv": discordant,
    }
    counts = {name: len(frame) for name, frame in tables.items()}
    require(counts == EXPECTED_OUTPUT_ROWS, "Diagnostic output census differs: " + json.dumps(counts))
    versions = dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__)
    summary = dict(
        status="COMPLETE_RETROSPECTIVE_TRANSFER_DOMAIN_DIAGNOSTICS", generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        date_jst="2026-12-15", analysis_role="retrospective_development_transfer_domain_diagnostics",
        freeze_commit=args.freeze_commit, input_pins=pins, source_code_sha256=sha(__file__), contract_sha256=sha(args.contract),
        output_schema_sha256=sha(HERE / "OUTPUT_SCHEMA.json"), versions=versions, counts=counts,
        primary_diagnostic=dict(mode=MODES[2], comparison="traits_beyond_diet", endpoint="logscore_gain", predictor="novelty_6",
                                scenarios=list(SCENARIOS), direction_prespecified=False,
                                method="Spearman of equal-forest mean novelty and paired log-score gain; every delete-one-forest result retained",
                                forests=11, rows=73, taxa=19, genera=14, panels=13, p_values=False, new_confidence_intervals=False),
        geometry=dict(features=list(FEATURES), scaling="Frozen training-only unique-taxon population mean and SD",
                      distance="Minimum RMS Euclidean standardized distance to a unique training taxon; each of six columns equally weighted",
                      nearest_label_absolute_tolerance=NEAREST_LABEL_TOLERANCE,
                      range_rule="Any raw predictor below training minimum or above training maximum; boundaries included",
                      range_containment_is_convex_hull_membership=False, **geometry_audit),
        weighting=dict(global_rule="Original equal rows within panel, equal panels within forest, equal forests",
                       subgroups="Original global weight mass; conditional mean=sum(w*metric)/sum(w); global contribution=sum(w*metric)",
                       subgroup_forests_reweighted_equally=False, contribution_conservation_max_abs_error=conservation),
        interval_diagnostics=dict(levels=[90, 95], scale="capture fraction",
                                  formula="(u-l)/N + (2/alpha)*max(l-y,0)/N + (2/alpha)*max(y-u,0)/N",
                                  logscore_decomposition=False, quantiles_recomputed=False, posterior_refitted=False),
        rank_protocol=dict(source="Exact serialized forest_contrasts.csv values after full-precision roundtrip",
                           ties="Exact float equality; average ranks; no rounding or tie epsilon", p_values_computed=False,
                           independent_reconstruction_tolerance=NUMERIC_TOLERANCE),
        source_reconstruction=source_audit, frozen_aggregate_reconstruction=frozen_audit,
        associations=clean(associations.to_dict(orient="records")), model_calibration=clean(calibration.to_dict(orient="records")),
        main_group_contributions=clean(groups[(groups["mode"] == MODES[2]) & (groups["comparison"] == "traits_beyond_diet") &
                                             (groups["grouping"] == "range6")].to_dict(orient="records")),
        model_fitted=False, new_independent_ecological_holdouts=0, prior_v15_scores_already_exposed=True,
        independent_v16_verification="pending separate implementation",
        limitations=[
            "The same previously exposed development observations are reused; new diagnostics are retrospective.",
            "The three effort scenarios are alternative assumptions on the same records, not independent replications.",
            "Only eleven eligible forests contribute to the main association, and training sets and taxon occurrences overlap.",
            "Forest associations are descriptive; neither significance tests nor new confidence intervals are calculated.",
            "Range-contained means within each marginal training min/max, not inside a convex hull or proven interpolation.",
            "Six-column Euclidean novelty does not remove predictor correlation; four wing/size columns and one PF column cannot rank biological mechanisms.",
            "Taxon and genus contributions retain original forest weights; their weight masses differ and are not independent replicates.",
            "Interval widths, coverage and interval scores diagnose forecast behavior but do not algebraically decompose mixture log-score gains.",
            "Discrete count intervals may overcover; stored predictive quantiles retain Monte Carlo uncertainty.",
            "Observed capture allocation is conditional on sampling effort and counts; it is not detection-corrected use or continuous flight height.",
        ])
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, table in tables.items():
        (args.out_dir / name).write_text(csv_text(table, OUTPUT_FIELDS[name]))
    (args.out_dir / "summary.json").write_text(json.dumps(clean(summary), ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    outputs = {name: sha(args.out_dir / name) for name in [*tables, "summary.json"]}
    receipt = dict(status=summary["status"], producer_sha256=sha(__file__), contract_sha256=sha(args.contract),
                   output_schema_sha256=sha(HERE / "OUTPUT_SCHEMA.json"), freeze_commit=args.freeze_commit,
                   input_pins=pins, outputs=outputs, counts=counts, versions=versions,
                   v15_numerical_status=numerical["status"], v15_fits_previously_verified=numerical["fits_verified"],
                   v15_verified_score_outputs=scoring["outputs"], geometry=geometry_audit,
                   source_reconstruction=source_audit, frozen_aggregate_reconstruction=frozen_audit,
                   group_contribution_conservation_max_abs_error=conservation,
                   model_fitted=False, new_independent_ecological_holdouts=0,
                   statistical_testing_performed=False, new_confidence_intervals=False,
                   independent_v16_verification="pending separate implementation")
    (args.out_dir / "diagnostics_receipt.json").write_text(json.dumps(clean(receipt), ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    print(json.dumps(dict(status=receipt["status"], rows=counts, model_fitted=False), ensure_ascii=False))


if __name__ == "__main__":
    main()
