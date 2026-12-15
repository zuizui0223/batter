#!/usr/bin/env python3
"""Independent replay of frozen v16 transfer-domain diagnostics.

The producer is never imported. Geometry, weights, calibration, contrasts and
contributions are rebuilt with Python's standard library. Rank correlations use
an independently implemented average-rank Pearson calculation. This program
does not fit a model or generate new ecological validation observations.
"""
from __future__ import annotations

import argparse
import collections
import csv
import datetime as dt
import hashlib
import importlib.metadata
import json
import math
import platform
import re
from pathlib import Path
from decimal import Decimal, InvalidOperation

HERE = Path(__file__).resolve().parent
SCENARIOS = {"nominal_6_7": 6 / 7, "ratio_1": 1.0, "ratio_5_7": 5 / 7}
MODELS = ("D", "DW", "DA", "TD")
MODES = ("leave_landscape", "leave_landscape_and_panel_species", "leave_landscape_and_panel_genera")
FEATURES = ("log_FL", "log_LD3_FL", "log_LD5_FL", "log_AR", "log_PF", "plant_diet_fraction")
CONTRASTS = (("traits_beyond_diet", "D", "TD"),
             ("wing_beyond_acoustics_and_diet", "DA", "TD"),
             ("acoustics_beyond_wing_and_diet", "DW", "TD"),
             ("wing_beyond_diet", "D", "DW"),
             ("acoustics_beyond_diet", "D", "DA"))
ENDPOINTS = ("logscore_gain", "absolute_error_reduction")
DISCORDANCE = ("both_improve", "mae_only_improves", "log_only_improves", "both_worsen", "any_exact_tie")
SCALE_TOLERANCE = 1e-12
NUMERIC_TOLERANCE = 1e-9
NEAREST_LABEL_TOLERANCE = 1e-12


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def load_json(path):
    with Path(path).open() as stream:
        return json.load(stream)


def read_csv(path):
    with Path(path).open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_json(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n")


def finite(value):
    result = float(value)
    require(math.isfinite(result), "Nonfinite number: " + str(value))
    return result


def integer(value):
    result = finite(value)
    require(result.is_integer(), "Nonintegral count: " + str(value))
    return int(result)


def binary(value):
    if value in (True, 1, "1", "True", "true"):
        return 1
    if value in (False, 0, "0", "False", "false"):
        return 0
    # Frozen CSV coverage may be written as 0.0/1.0. Decimal preserves exact
    # textual equality, including strings closer to one than float precision.
    try:
        number = Decimal(str(value))
    except InvalidOperation:
        number = None
    if number is not None and number.is_finite() and number in (0, 1):
        return int(number)
    raise ValueError("Invalid binary field: " + str(value))


def keyed(rows, columns):
    result = {}
    for row in rows:
        key = tuple(row[column] for column in columns)
        require(key not in result, "Duplicate identity: " + repr(key))
        result[key] = row
    return result


def groups(rows, columns):
    result = collections.defaultdict(list)
    for row in rows:
        result[tuple(row[column] for column in columns)].append(row)
    return dict(result)


def mean(values):
    values = list(values)
    require(bool(values), "Empty mean")
    return math.fsum(values) / len(values)


def population_sd(values):
    values = list(values)
    centre = mean(values)
    return math.sqrt(math.fsum((value - centre) ** 2 for value in values) / len(values))


def weighted_mean(rows, field, weight="final_row_weight"):
    mass = math.fsum(row[weight] for row in rows)
    return math.fsum(row[weight] * row[field] for row in rows) / mass if mass else None


def ranks(values):
    """Exact average ranks, with no rounding or near-tie threshold."""
    values = list(values)
    result = [None] * len(values)
    order = sorted(range(len(values)), key=lambda index: values[index])
    start = 0
    while start < len(order):
        stop = start + 1
        while stop < len(order) and values[order[stop]] == values[order[start]]:
            stop += 1
        average = (start + 1 + stop) / 2
        for index in order[start:stop]:
            result[index] = average
        start = stop
    return result


def spearman(x, y):
    require(len(x) == len(y), "Correlation length mismatch")
    if len(x) < 3:
        return None, "too_few_forests"
    a, b = ranks(x), ranks(y)
    if len(set(a)) < 2:
        return None, "constant_predictor"
    if len(set(b)) < 2:
        return None, "constant_endpoint"
    ma, mb = mean(a), mean(b)
    numerator = math.fsum((va - ma) * (vb - mb) for va, vb in zip(a, b))
    denominator = math.sqrt(math.fsum((va - ma) ** 2 for va in a) * math.fsum((vb - mb) ** 2 for vb in b))
    return numerator / denominator, "defined"


def sign_category(log_gain, mae_reduction):
    if log_gain == 0 or mae_reduction == 0:
        return "any_exact_tie"
    if log_gain > 0 and mae_reduction > 0:
        return "both_improve"
    if log_gain < 0 and mae_reduction > 0:
        return "mae_only_improves"
    if log_gain > 0 and mae_reduction < 0:
        return "log_only_improves"
    return "both_worsen"


def geometry_for_one(x, matrix, sd, train_taxa):
    """Distances use raw differences / fixed scale, independently of centring."""
    distances = {}
    for block, columns in (("6", range(6)), ("w4", range(4)), ("pf", (4,)), ("diet", (5,))):
        columns = tuple(columns)
        distances[block] = [math.sqrt(math.fsum(((x[j] - candidate[j]) / sd[j]) ** 2 for j in columns) / len(columns))
                            for candidate in matrix]
    novelty = {"novelty_" + block: min(values) for block, values in distances.items()}
    nearest = [key for key, value in zip(train_taxa, distances["6"])
               if abs(value - novelty["novelty_6"]) <= NEAREST_LABEL_TOLERANCE]
    minima = [min(row[j] for row in matrix) for j in range(6)]
    maxima = [max(row[j] for row in matrix) for j in range(6)]
    outside = [x[j] < minima[j] or x[j] > maxima[j] for j in range(6)]
    return novelty, nearest, outside, minima, maxima


class Audit:
    def __init__(self):
        self.max_errors = collections.defaultdict(float)
        self.checked = collections.Counter()

    def equal(self, actual, expected, label):
        require(actual == expected, label + ": " + repr(actual) + " != " + repr(expected))
        self.checked[label.split(":")[0]] += 1

    def close(self, actual, expected, label, tolerance=NUMERIC_TOLERANCE):
        actual, expected = finite(actual), finite(expected)
        error = abs(actual - expected)
        category = label.split(":")[0]
        self.max_errors[category] = max(self.max_errors[category], error)
        self.checked[category] += 1
        require(error <= tolerance, label + ": absolute error " + repr(error))


def independent_support(data, design, audit):
    """Rebuild geometry from source features without using capture outcomes."""
    by_pair = keyed(data, ("pair_id",))
    by_pair = {key[0]: row for key, row in by_pair.items()}
    by_taxon = {}
    for row in data:
        features = tuple(finite(row[column]) for column in FEATURES)
        taxon = row["taxon_key"]
        if taxon in by_taxon:
            for actual, expected in zip(features, by_taxon[taxon]):
                audit.close(actual, expected, "feature_consistency:" + taxon, SCALE_TOLERANCE)
        else:
            by_taxon[taxon] = features
        require(row["genus"] == taxon.split("_")[0], "Genus identity mismatch")
    audit.equal(len(by_pair), 109, "input_rows")
    audit.equal(len(by_taxon), 24, "input_taxa")
    audit.equal(census(data), dict(rows=109, forests=13, panels=15, taxa=24, genera=16), "input_census")
    audit.equal(list(design["trait_columns"]), list(FEATURES[:5]), "feature_order")
    audit.equal(len(keyed(design["folds"], ("fold_id",))), 45, "candidate_fold_census")
    audit.equal(len(keyed(design["jobs"], ("tag",))), 35, "training_job_census")
    for fold in design["folds"]:
        fid, mode = fold["fold_id"], fold["mode"]
        require(mode in MODES, "Unexpected candidate CV mode")
        target = [r for r in data if r["landscape_id"] == fold["held_landscape"] and r["panel_id"] == fold["test_panel"]]
        taxa, genera = {r["taxon_key"] for r in target}, {r["genus"] for r in target}
        remaining = [r for r in data if r["landscape_id"] != fold["held_landscape"]
                     and (mode != MODES[1] or r["taxon_key"] not in taxa)
                     and (mode != MODES[2] or r["genus"] not in genera)]
        panel_counts = collections.Counter(r["panel_id"] for r in remaining)
        true_train = {r["pair_id"] for r in remaining if panel_counts[r["panel_id"]] >= 2}
        audit.equal(set(fold["test_pair_ids"]), {r["pair_id"] for r in target}, "all_candidate_test_rosters:" + fid)
        audit.equal(set(fold["train_pair_ids"]), true_train, "all_candidate_train_rosters:" + fid)
        audit.equal(len(fold["train_pair_ids"]), len(true_train), "candidate_train_uniqueness:" + fid)
        audit.equal(len(fold["test_pair_ids"]), len(target), "candidate_test_uniqueness:" + fid)
    folds = [fold for fold in design["folds"] if fold["support_eligible"]]
    audit.equal(len(folds), 41, "supported_folds")
    fold_by_id = {key[0]: value for key, value in keyed(folds, ("fold_id",)).items()}
    owners = {}
    for job in design["jobs"]:
        for fid in job["fold_ids"]:
            require(fid not in owners and fid in fold_by_id, "Unknown or repeated fold owner")
            audit.equal(set(job["train_pair_ids"]), set(fold_by_id[fid]["train_pair_ids"]), "job_train_roster:" + fid)
            owners[fid] = job["tag"]
    audit.equal(set(owners), set(fold_by_id), "fold_owner_census")
    by_mode = groups(folds, ("mode",))
    result = []
    all_details = {}
    for fold in sorted(folds, key=lambda item: item["fold_id"]):
        mode, fold_id = fold["mode"], fold["fold_id"]
        require(mode in MODES, "Unrecognized CV mode")
        train_ids, test_ids = fold["train_pair_ids"], fold["test_pair_ids"]
        require(len(train_ids) == len(set(train_ids)) and len(test_ids) == len(set(test_ids)), "Repeated train/test row")
        require(not set(train_ids) & set(test_ids), "Train/test row leak")
        require(set(train_ids) | set(test_ids) <= set(by_pair), "Unknown row in fold")
        train = [by_pair[pid] for pid in train_ids]
        test = [by_pair[pid] for pid in test_ids]
        require(all(row["landscape_id"] != fold["held_landscape"] for row in train), "Held forest leaked")
        require(all(row["landscape_id"] == fold["held_landscape"] and row["panel_id"] == fold["test_panel"] for row in test), "Held panel mismatch")
        true_test = {row["pair_id"] for row in data if row["landscape_id"] == fold["held_landscape"] and row["panel_id"] == fold["test_panel"]}
        audit.equal(set(test_ids), true_test, "fold_target_roster:" + fold_id)
        train_taxa = sorted({row["taxon_key"] for row in train})
        train_genera = {row["genus"] for row in train}
        test_taxa, test_genera = {row["taxon_key"] for row in test}, {row["genus"] for row in test}
        if mode.endswith("_species"):
            require(not set(train_taxa) & test_taxa, "Held taxon leaked")
        if mode.endswith("_genera"):
            require(not train_genera & test_genera, "Held genus leaked")
        scale = fold["scaling"]
        audit.equal(train_taxa, scale["trait_scaling_keys"], "training_scale_keys:" + fold_id)
        mu = [*scale["trait_mean"], scale["plant_fraction_mean"]]
        sd = [*scale["trait_sd"], scale["plant_fraction_sd"]]
        matrix = [by_taxon[key] for key in train_taxa]
        for column in range(6):
            values = [row[column] for row in matrix]
            audit.close(mu[column], mean(values), "scaler_mean:" + fold_id, SCALE_TOLERANCE)
            audit.close(sd[column], population_sd(values), "scaler_sd:" + fold_id, SCALE_TOLERANCE)
            require(sd[column] > 1e-10, "Degenerate training scale")
        mode_folds = by_mode[(mode,)]
        forests = {item["held_landscape"] for item in mode_folds}
        panels = [item for item in mode_folds if item["held_landscape"] == fold["held_landscape"]]
        weight = 1 / (len(forests) * len(panels) * len(test_ids))
        all_details[fold_id] = dict(train_taxa=train_taxa, train_genera=train_genera,
                                   train_ids=train_ids, test_ids=test_ids, forest_count=len(forests),
                                   train_contains_guaribas=int(any(row["landscape_id"] == "Guaribas_SEMA3" for row in train)))
        for row in test:
            x = by_taxon[row["taxon_key"]]
            novelty, nearest, outside, minima, maxima = geometry_for_one(x, matrix, sd, train_taxa)
            record = dict(mode=mode, fold_id=fold_id, pair_id=row["pair_id"],
                          landscape_id=row["landscape_id"], panel_id=row["panel_id"],
                          taxon_key=row["taxon_key"], genus=row["genus"],
                          training_tag=owners[fold_id], final_row_weight=weight, forest_row_weight=weight * len(forests),
                          train_pairs=len(train_ids), train_taxa=len(train_taxa), train_genera=len(train_genera),
                          train_forests=len({item["landscape_id"] for item in train}),
                          taxon_seen_in_training=int(row["taxon_key"] in train_taxa),
                          genus_seen_in_training=int(row["genus"] in train_genera),
                          **novelty,
                          nearest_taxon_keys=json.dumps(nearest, separators=(",", ":")),
                          range6_outside=int(any(outside)), range_w4_outside=int(any(outside[:4])),
                          range_pf_outside=int(outside[4]), range_diet_outside=int(outside[5]),
                          range_outside_columns=json.dumps([name for name, flag in zip(FEATURES, outside) if flag], separators=(",", ":")))
            for j, name in enumerate(FEATURES):
                record[name] = x[j]
                record["outside_" + name] = int(outside[j])
                record["train_min_" + name] = minima[j]
                record["train_max_" + name] = maxima[j]
            result.append(record)
    audit.equal(len(result), 255, "support_rows")
    support = keyed(result, ("mode", "fold_id", "pair_id"))
    for mode in MODES:
        selected = [row for row in result if row["mode"] == mode]
        audit.close(math.fsum(row["final_row_weight"] for row in selected), 1.0, "weight_total:" + mode, 1e-12)
        expected = 109 if mode == "leave_landscape" else 73
        audit.equal(len(selected), expected, "target_count:" + mode)
        audit.equal(census(selected), dict(rows=expected, forests=13 if mode == MODES[0] else 11,
                                          panels=15 if mode == MODES[0] else 13,
                                          taxa=24 if mode == MODES[0] else 19,
                                          genera=16 if mode == MODES[0] else 14), "target_census:" + mode)
        audit.equal(len({r["pair_id"] for r in selected}), expected, "unique_mode_targets:" + mode)
    return result, support, by_pair, all_details


def calibration_fields(row):
    """Independently compute saved predictive-interval diagnostics."""
    n, y = integer(row["total_count"]), integer(row["upper_count"])
    require(n > 0 and 0 <= y <= n, "Invalid capture counts")
    result = {}
    for level, alpha in ((90, 0.10), (95, 0.05)):
        lower = integer(row[f"predictive_count_lower_{level}"])
        upper = integer(row[f"predictive_count_upper_{level}"])
        require(0 <= lower <= upper <= n, "Invalid predictive count interval")
        width = (upper - lower) / n
        below = int(y < lower)
        above = int(y > upper)
        lp = (2 / alpha) * (lower - y) / n if below else 0.0
        up = (2 / alpha) * (y - upper) / n if above else 0.0
        result.update({f"interval_width_{level}": width, f"covered_{level}": int(not below and not above),
                       f"miss_below_{level}": below, f"miss_above_{level}": above,
                       f"interval_lower_penalty_{level}": lp, f"interval_upper_penalty_{level}": up,
                       f"interval_score_{level}": math.fsum((width, lp, up))})
    return result


NOVELTIES = ("novelty_6", "novelty_w4", "novelty_pf", "novelty_diet")
RANGES = ("range6_outside", "range_w4_outside", "range_pf_outside", "range_diet_outside")
POINT_METRICS = ("log_predictive_density", "absolute_fraction_error", "signed_fraction_error",
                 "observed_fraction", "predicted_mean_fraction")
INTERVAL_METRICS = tuple(f"{prefix}_{level}" for level in (90, 95) for prefix in (
    "interval_width", "covered", "miss_below", "miss_above", "interval_lower_penalty", "interval_upper_penalty", "interval_score"))
CALIBRATION_METRICS = (*POINT_METRICS, *INTERVAL_METRICS, "novelty_6")
CONTRAST_METRICS = ("logscore_gain", "absolute_error_reduction", "signed_error_change",
                    "interval_score_reduction_90", "interval_score_reduction_95")
IDENTIFIERS = ("mode", "fold_id", "pair_id", "landscape_id", "panel_id", "taxon_key", "genus")
CENSUS_FIELDS = ("rows", "forests", "panels", "taxa", "genera")
GROUP_METRICS = tuple(field + suffix for field in ENDPOINTS for suffix in ("_mean", "_global_contribution"))
TABLE_FIELDS = {
    "row_support.csv": (*IDENTIFIERS, "training_tag", "train_pairs", "train_taxa", "train_genera", "train_forests",
                        "taxon_seen_in_training", "genus_seen_in_training", "final_row_weight", "forest_row_weight",
                        *FEATURES, *NOVELTIES, "nearest_taxon_keys", *RANGES, "range_outside_columns",
                        *("outside_" + field for field in FEATURES), *("train_min_" + field for field in FEATURES),
                        *("train_max_" + field for field in FEATURES)),
    "cv_predictions.csv": ("scenario_id", "scenario_effort_ratio", "model", *IDENTIFIERS, "fit_key", "source_table",
                           "final_row_weight", "forest_row_weight", "upper_count", "lower_count", "total_count",
                           *POINT_METRICS, "predictive_count_lower_90", "predictive_count_upper_90",
                           "predictive_count_lower_95", "predictive_count_upper_95", *INTERVAL_METRICS, *NOVELTIES, *RANGES),
    "row_contrasts.csv": ("scenario_id", *IDENTIFIERS, "comparison", "previous_model", "added_model",
                          "final_row_weight", "forest_row_weight", *NOVELTIES, *RANGES, *CONTRAST_METRICS, "discordance_category"),
    "forest_contrasts.csv": ("scenario_id", "mode", "comparison", "previous_model", "added_model", "landscape_id",
                             *CENSUS_FIELDS, "weight_mass", *NOVELTIES, *RANGES, *CONTRAST_METRICS),
    "model_calibration.csv": ("scenario_id", "mode", "model", *CENSUS_FIELDS, "weight_mass", *CALIBRATION_METRICS),
    "forest_calibration.csv": ("scenario_id", "mode", "model", "landscape_id", *CENSUS_FIELDS, "weight_mass", *CALIBRATION_METRICS),
    "forest_associations.csv": ("scenario_id", "mode", "comparison", "endpoint", "predictor", "forests", "rho", "status",
                                "delete_one_min", "delete_one_max", "defined_delete_one_count", "undefined_delete_one_count", "diagnostic_role"),
    "delete_one_forest_associations.csv": ("scenario_id", "mode", "comparison", "endpoint", "predictor", "omitted_landscape_id",
                                           "forests_retained", "rho", "status"),
    "group_contributions.csv": ("scenario_id", "mode", "comparison", "grouping", "group_id", *CENSUS_FIELDS,
                                "weight_mass", "novelty_6_mean", *GROUP_METRICS),
    "score_discordance.csv": ("scenario_id", "mode", "comparison", "discordance_category", *CENSUS_FIELDS,
                              "weight_mass", *GROUP_METRICS),
}
TABLE_KEYS = {
    "row_support.csv": ("mode", "fold_id", "pair_id"),
    "cv_predictions.csv": ("scenario_id", "model", "mode", "fold_id", "pair_id"),
    "row_contrasts.csv": ("scenario_id", "mode", "comparison", "fold_id", "pair_id"),
    "forest_contrasts.csv": ("scenario_id", "mode", "comparison", "landscape_id"),
    "model_calibration.csv": ("scenario_id", "mode", "model"),
    "forest_calibration.csv": ("scenario_id", "mode", "model", "landscape_id"),
    "forest_associations.csv": ("scenario_id", "mode", "comparison", "endpoint"),
    "delete_one_forest_associations.csv": ("scenario_id", "mode", "comparison", "endpoint", "omitted_landscape_id"),
    "group_contributions.csv": ("scenario_id", "mode", "comparison", "grouping", "group_id"),
    "score_discordance.csv": ("scenario_id", "mode", "comparison", "discordance_category"),
}
TABLE_COUNTS = dict(zip(TABLE_FIELDS, (255, 3060, 3825, 525, 36, 420, 90, 1050, 1680, 225)))


def checked_schema(path, audit):
    schema = load_json(path)
    audit.equal(schema["schema_version"], "batverticaldb_v16_diagnostic_outputs_v1", "schema_version")
    audit.equal(schema["models"], list(MODELS), "schema_models")
    audit.equal(schema["features"], list(FEATURES), "schema_features")
    audit.equal(schema["novelty_columns"], list(NOVELTIES), "schema_novelty_columns")
    audit.equal(schema["range_columns"], list(RANGES), "schema_range_columns")
    audit.equal(schema["discordance_categories"], list(DISCORDANCE), "schema_discordance")
    audit.equal(schema["association_endpoint_columns"], list(ENDPOINTS), "schema_endpoints")
    audit.equal([(x["comparison"], x["previous_model"], x["added_model"]) for x in schema["comparisons"]],
                list(CONTRASTS), "schema_contrasts")
    audit.equal(set(schema["files"]), set(TABLE_FIELDS) | {"summary.json", "diagnostics_receipt.json"}, "schema_file_census")
    for filename in TABLE_FIELDS:
        definition = schema["files"][filename]
        audit.equal(definition["fields"], list(TABLE_FIELDS[filename]), "schema_field_census:" + filename)
        audit.equal(definition["keys"], list(TABLE_KEYS[filename]), "schema_key_census:" + filename)
        if "rows" in definition:
            audit.equal(definition["rows"], TABLE_COUNTS[filename], "schema_row_census:" + filename)
    audit.equal(schema["files"]["group_contributions.csv"]["grouping"], ["range6", "taxon", "genus"], "schema_grouping")
    audit.equal(schema["files"]["group_contributions.csv"]["range_group_ids"], ["range_contained", "range_outside"], "schema_range_groups")
    return schema


def compare_cell(actual, expected, label, audit, csv_value=False):
    if expected is None:
        audit.equal(actual, "" if csv_value else None, label)
    elif isinstance(expected, bool):
        audit.equal(binary(actual), int(expected), label)
    elif isinstance(expected, int):
        audit.equal(integer(actual), expected, label)
    elif isinstance(expected, float):
        audit.close(actual, expected, label)
    elif isinstance(expected, str):
        audit.equal(actual, expected, label)
    else:
        raise TypeError("Unsupported scalar type in " + label)


def compare_records(actual, expected, filename, audit, csv_value=True, expected_count=None):
    fields, keys = TABLE_FIELDS[filename], TABLE_KEYS[filename]
    actual_by_key, expected_by_key = keyed(actual, keys), keyed(expected, keys)
    audit.equal(set(actual_by_key), set(expected_by_key), "output_roster:" + filename)
    audit.equal(len(actual), TABLE_COUNTS[filename] if expected_count is None else expected_count, "output_count:" + filename)
    for key in sorted(expected_by_key):
        observed, calculated = actual_by_key[key], expected_by_key[key]
        if not csv_value:
            audit.equal(set(observed), set(fields), filename + ":json_fields")
        for field in fields:
            label = filename + ":" + repr(key) + ":" + field
            if field in ("nearest_taxon_keys", "range_outside_columns"):
                audit.equal(json.loads(observed[field]), json.loads(calculated[field]), label)
            else:
                compare_cell(observed[field], calculated[field], label, audit, csv_value)


def check_csv(directory, filename, expected, audit):
    with (directory / filename).open(newline="") as stream:
        reader = csv.DictReader(stream)
        audit.equal(reader.fieldnames, list(TABLE_FIELDS[filename]), "output_columns:" + filename)
        rows = list(reader)
    require(all(None not in row and None not in row.values() for row in rows), "Malformed CSV " + filename)
    compare_records(rows, expected, filename, audit)
    return rows


def check_json_tree(actual, expected, label, audit):
    if isinstance(expected, dict):
        require(isinstance(actual, dict), "Expected object in " + label)
        audit.equal(set(actual), set(expected), label + ":keys")
        for key in expected:
            check_json_tree(actual[key], expected[key], label + ":" + key, audit)
    elif isinstance(expected, list):
        require(isinstance(actual, list), "Expected array in " + label)
        audit.equal(len(actual), len(expected), label + ":length")
        for i, (value, reference) in enumerate(zip(actual, expected)):
            check_json_tree(value, reference, label + ":" + str(i), audit)
    else:
        compare_cell(actual, expected, label, audit)


def checked_sources(args, audit):
    contract = load_json(args.contract)
    require(contract["status"] != "DESIGN_PENDING_CODE_FREEZE", "Contract was not frozen")
    require(contract.get("source_code_sha256") == digest(args.producer), "Producer differs from frozen contract")
    require(contract.get("independent_verifier_sha256") == digest(__file__), "Verifier differs from frozen contract")
    require(contract.get("output_schema_sha256") == digest(args.output_schema), "Output schema differs from frozen contract")
    audit.equal(contract["scenarios"], list(SCENARIOS), "contract_scenarios")
    audit.equal(contract["models"], list(MODELS), "contract_models")
    audit.equal(contract["cv_modes"], list(MODES), "contract_modes")
    audit.equal(contract["feature_columns"], list(FEATURES), "contract_features")
    audit.equal([(x["comparison"], x["previous_model"], x["added_model"]) for x in contract["contrasts"]],
                list(CONTRASTS), "contract_contrasts")
    audit.equal(contract["verification"]["numeric_absolute_tolerance"], NUMERIC_TOLERANCE, "contract_numeric_tolerance")
    audit.equal(contract["novelty"]["scaler_reconstruction_tolerance"], SCALE_TOLERANCE, "contract_scaler_tolerance")
    audit.equal(contract["novelty"]["nearest_label_absolute_tie_tolerance"], NEAREST_LABEL_TOLERANCE, "contract_label_tolerance")
    require(contract["new_model_fits"] == contract["new_independent_ecological_holdouts"] == 0
            and contract["scenario_pooling"] is False and contract["parameter_tuning"] is False,
            "Diagnostic role changed")
    paths = {"data": args.input_dir / "capture_jdf_diet_n5.csv", "design_manifest": args.design_manifest}
    paths.update({"v15_" + key: args.v15_readback_dir / (key + "." + extension) for key, extension in (
        ("row_predictions", "csv"), ("reference_row_predictions", "csv"), ("scoring_receipt", "json"),
        ("numerical_readback", "json"), ("model_scores", "csv"), ("model_comparison", "csv"),
        ("reference_model_comparison", "csv"))})
    audit.equal(set(paths), set(contract["input_pins"]), "input_pin_census")
    for name, path in paths.items():
        audit.equal(digest(path), contract["input_pins"][name], "input_sha256:" + name)
    old_score, old_check = load_json(paths["v15_scoring_receipt"]), load_json(paths["v15_numerical_readback"])
    require(old_check["status"] == "PASS_ALL_216_FITS_AND_PAIRED_TRAIT_BLOCK_SCORES"
            and old_check["fits_verified"] == 216, "v15 independent PASS missing")
    audit.equal(old_score["outputs"], old_check["verified_score_outputs"], "v15_receipt_output_link")
    audit.equal(len(old_score["outputs"]), 13, "v15_output_census")
    for name, pin in old_score["outputs"].items():
        require(Path(name).name == name, "Unsafe reference filename")
        audit.equal(digest(args.v15_readback_dir / name), pin, "v15_output_sha256:" + name)
    return contract, paths


def check_intervention_metadata(original, source_name, expected_flags, reference_pins, audit):
    """Validate supplied flags, or the strictly pinned v13 structural absence."""
    fields = ("test_offset_changed", "training_contains_guaribas")
    require(all(field in original for field in fields), "Intervention metadata columns missing")
    require(original["kind"] == "cv", "Intervention metadata check requires a CV row")
    legacy = False
    if source_name == "v15_reference_row_predictions":
        require(original["model"] in ("D", "TD"), "Unexpected reference model for metadata")
        version = "v13" if original["scenario_id"] == "nominal_6_7" else "v14"
        audit.equal(original.get("reference_source_version"), version, "reference_metadata_source_version")
        for field, filename in (("reference_row_predictions_sha256", "row_predictions.csv"),
                                 ("reference_scoring_receipt_sha256", "scoring_receipt.json"),
                                 ("reference_numerical_readback_sha256", "numerical_readback.json")):
            audit.equal(original.get(field), reference_pins[version][filename], "reference_metadata_pin:" + field)
        legacy = version == "v13"
    else:
        require(source_name == "v15_row_predictions" and original["model"] in ("DW", "DA"), "Unexpected new-model metadata source")
    if legacy:
        require(all(original[field] == "" for field in fields), "Legacy nominal reference requires BOTH structural blanks")
        for field in fields:
            audit.equal(original[field], "", "legacy_nominal_metadata_absence:" + field)
    else:
        require(all(original[field] != "" for field in fields), "Nonlegacy intervention metadata must be supplied")
        for field in fields:
            audit.equal(binary(original[field]), expected_flags[field], "provided_intervention_metadata:" + field)
    return legacy


def independent_predictions(paths, support, source_data, details, audit):
    result = []
    prior_receipt = load_json(paths["v15_scoring_receipt"])
    reference_pins = {version: prior_receipt[version + "_readback_pins"] for version in ("v13", "v14")}
    legacy_metadata_rows = 0
    for name, allowed in (("v15_row_predictions", {"DW", "DA"}), ("v15_reference_row_predictions", {"D", "TD"})):
        original_rows = read_csv(paths[name])
        audit.equal(len(original_rows), 2184, "source_prediction_rows:" + name)
        for original in original_rows:
            require(original["model"] in allowed, "Unexpected model in frozen source")
            if original["kind"] != "cv":
                require(original["kind"] == "full", "Unexpected source prediction kind")
                continue
            key = tuple(original[k] for k in ("mode", "fold_id", "pair_id"))
            require(key in support, "Frozen prediction not in eligible fold")
            shared = support[key]
            row = dict(shared)
            row["source_table"] = "v15_new" if name == "v15_row_predictions" else "v15_reference"
            for field in ("scenario_id", "model", "kind", "fit_key", "score_role"):
                row[field] = original[field]
            audit.equal(row["fit_key"], f'cv_{row["model"]}_{shared["training_tag"]}', "frozen_fit_ownership")
            require(row["scenario_id"] in SCENARIOS, "Unknown effort scenario")
            row["scenario_effort_ratio"] = SCENARIOS[row["scenario_id"]]
            audit.close(original["scenario_effort_ratio"], row["scenario_effort_ratio"], "scenario_ratio", 1e-14)
            for field in ("landscape_id", "panel_id", "taxon_key", "genus"):
                audit.equal(original[field], shared[field], "prediction_identity:" + field)
            for field in ("diagnostics_passed", "cv_mode_complete"):
                audit.equal(binary(original[field]), 1, "frozen_gate:" + field)
                row[field] = 1
            for field in ("taxon_seen_in_training", "genus_seen_in_training"):
                audit.equal(binary(original[field]), shared[field], "frozen_training_seen:" + field)
            audit.close(original["final_row_weight"], shared["final_row_weight"], "source_weight", 1e-12)
            data = source_data[row["pair_id"]]
            y, lower = integer(original["upper_count"]), integer(original["lower_count"])
            n = integer(original["total_count"])
            audit.equal((y, lower, n), (integer(data["upper_count"]), integer(data["lower_count"]), integer(data["count_total"])), "source_count_identity")
            audit.equal(y + lower, n, "count_sum")
            row.update(upper_count=y, lower_count=lower, total_count=n)
            for field in POINT_METRICS:
                row[field] = finite(original[field])
            require(0 <= row["predicted_mean_fraction"] <= 1, "Mean prediction out of bounds")
            audit.close(row["observed_fraction"], y / n, "observed_fraction", 1e-12)
            difference = row["predicted_mean_fraction"] - row["observed_fraction"]
            audit.close(row["signed_fraction_error"], difference, "frozen_signed_error", 1e-12)
            audit.close(row["absolute_fraction_error"], abs(difference), "frozen_absolute_error", 1e-12)
            for level in (90, 95):
                for edge in ("lower", "upper"):
                    field = f"predictive_count_{edge}_{level}"
                    row[field] = integer(original[field])
            row.update(calibration_fields(original))
            for level in (90, 95):
                audit.equal(binary(original[f"covered_{level}"]), row[f"covered_{level}"], "frozen_coverage")
            require(row["predictive_count_lower_95"] <= row["predictive_count_lower_90"]
                    and row["predictive_count_upper_90"] <= row["predictive_count_upper_95"], "Saved intervals not nested")
            focal = int(row["landscape_id"] == "Guaribas_SEMA3" and row["scenario_id"] != "nominal_6_7")
            row["test_offset_changed"] = focal
            row["training_contains_guaribas"] = details[row["fold_id"]]["train_contains_guaribas"]
            expected_flags = {field: row[field] for field in ("test_offset_changed", "training_contains_guaribas")}
            legacy_metadata_rows += int(check_intervention_metadata(original, name, expected_flags, reference_pins, audit))
            row["posterior_draws"] = integer(original["posterior_draws"])
            result.append(row)
    indexed = keyed(result, ("scenario_id", "model", "mode", "fold_id", "pair_id"))
    expected = {(scenario, model, *key) for scenario in SCENARIOS for model in MODELS for key in support}
    audit.equal(set(indexed), expected, "frozen_prediction_roster")
    audit.equal(len(result), 3060, "cv_model_rows")
    audit.equal(legacy_metadata_rows, 510, "legacy_nominal_reference_metadata_rows")
    audit.equal(len(result) - legacy_metadata_rows, 2550, "provided_intervention_metadata_rows")
    return result, indexed


def independent_contrasts(support, predictions, audit):
    result = []
    for scenario in SCENARIOS:
        for comparison, previous, added in CONTRASTS:
            for key, shared in sorted(support.items()):
                old, new = predictions[(scenario, previous, *key)], predictions[(scenario, added, *key)]
                row = dict(shared, scenario_id=scenario, scenario_effort_ratio=SCENARIOS[scenario],
                           comparison=comparison, previous_model=previous, added_model=added)
                row["logscore_gain"] = new["log_predictive_density"] - old["log_predictive_density"]
                row["absolute_error_reduction"] = old["absolute_fraction_error"] - new["absolute_fraction_error"]
                row["signed_error_change"] = new["signed_fraction_error"] - old["signed_fraction_error"]
                for level in (90, 95):
                    row[f"interval_score_reduction_{level}"] = old[f"interval_score_{level}"] - new[f"interval_score_{level}"]
                row["discordance_category"] = sign_category(row["logscore_gain"], row["absolute_error_reduction"])
                result.append(row)
    audit.equal(len(result), 3825, "row_contrasts")
    return result


def census(rows):
    return dict(rows=len(rows), forests=len({r["landscape_id"] for r in rows}),
                panels=len({r["panel_id"] for r in rows}), taxa=len({r["taxon_key"] for r in rows}),
                genera=len({r["genus"] for r in rows}))


def independent_aggregates(predictions, contrasts, audit):
    forest_contrasts, model_calibration, forest_calibration = [], [], []
    for key, rows in sorted(groups(contrasts, ("scenario_id", "mode", "comparison", "landscape_id")).items()):
        scenario, mode, comparison, forest = key
        first = rows[0]
        row = dict(scenario_id=scenario, scenario_effort_ratio=SCENARIOS[scenario], mode=mode,
                   comparison=comparison, landscape_id=forest,
                   previous_model=first["previous_model"], added_model=first["added_model"],
                   weight_mass=math.fsum(r["final_row_weight"] for r in rows), **census(rows))
        for field in (*NOVELTIES, *RANGES, *CONTRAST_METRICS):
            row[field] = weighted_mean(rows, field)
        forest_contrasts.append(row)
    for keys, output in ((("scenario_id", "mode", "model"), model_calibration),
                         (("scenario_id", "mode", "model", "landscape_id"), forest_calibration)):
        for key, rows in sorted(groups(predictions, keys).items()):
            row = dict(zip(keys, key))
            row.update(scenario_effort_ratio=SCENARIOS[row["scenario_id"]],
                       weight_mass=math.fsum(r["final_row_weight"] for r in rows), **census(rows))
            for field in CALIBRATION_METRICS:
                row[field] = weighted_mean(rows, field)
            output.append(row)
    audit.equal(len(forest_contrasts), 525, "forest_contrasts")
    audit.equal(len(model_calibration), 36, "model_calibration")
    audit.equal(len(forest_calibration), 420, "forest_calibration")
    return forest_contrasts, model_calibration, forest_calibration


def contribution_row(rows):
    mass = math.fsum(r["final_row_weight"] for r in rows)
    row = dict(weight_mass=mass, novelty_6_mean=weighted_mean(rows, "novelty_6"), **census(rows))
    for field in ENDPOINTS:
        row[field + "_global_contribution"] = math.fsum(r["final_row_weight"] * r[field] for r in rows)
        row[field + "_mean"] = row[field + "_global_contribution"] / mass if mass else None
    return row


def independent_partitions(contrasts, audit):
    partitions, discordance = [], []
    for scope, rows in sorted(groups(contrasts, ("scenario_id", "mode", "comparison")).items()):
        labels = dict(zip(("scenario_id", "mode", "comparison"), scope))
        labels.update(scenario_effort_ratio=SCENARIOS[scope[0]], previous_model=rows[0]["previous_model"], added_model=rows[0]["added_model"])
        for grouping, field in (("range6", "range6_outside"), ("taxon", "taxon_key"), ("genus", "genus")):
            values = (0, 1) if grouping == "range6" else sorted({r[field] for r in rows})
            local = []
            for value in values:
                group_id = ("range_contained" if value == 0 else "range_outside") if grouping == "range6" else value
                selected = [r for r in rows if r[field] == value]
                item = dict(labels, grouping=grouping, group_id=group_id, **contribution_row(selected))
                partitions.append(item)
                local.append(item)
            audit.close(math.fsum(r["weight_mass"] for r in local), 1, "partition_weight", 1e-12)
            for endpoint in ENDPOINTS:
                audit.close(math.fsum(r[endpoint + "_global_contribution"] for r in local),
                            math.fsum(r["final_row_weight"] * r[endpoint] for r in rows), "partition_conservation", 1e-12)
        local = []
        for category in DISCORDANCE:
            selected = [r for r in rows if r["discordance_category"] == category]
            item = dict(labels, discordance_category=category, **contribution_row(selected))
            discordance.append(item)
            local.append(item)
        audit.close(math.fsum(r["weight_mass"] for r in local), 1, "discordance_weight", 1e-12)
    audit.equal(len(discordance), 225, "score_discordance")
    audit.equal(len(partitions), 1680, "group_contributions")
    return partitions, discordance


def float_rows(rows, fields):
    return [dict(row, **{field: finite(row[field]) for field in fields}) for row in rows]


def rank_audit_item(serialized_rows, raw_rows, endpoint, labels):
    serialized_rows = sorted(serialized_rows, key=lambda row: row["landscape_id"])
    raw_rows = sorted(raw_rows, key=lambda row: row["landscape_id"])
    require([r["landscape_id"] for r in serialized_rows] == [r["landscape_id"] for r in raw_rows], "Raw rank audit roster mismatch")
    x = [r["novelty_6"] for r in serialized_rows]
    y = [r[endpoint] for r in serialized_rows]
    rx = [r["novelty_6"] for r in raw_rows]
    ry = [r[endpoint] for r in raw_rows]
    canonical_rho, canonical_status = spearman(x, y)
    raw_rho, raw_status = spearman(rx, ry)
    difference = abs(canonical_rho - raw_rho) if canonical_rho is not None and raw_rho is not None else None
    xr, yr, rxr, ryr = ranks(x), ranks(y), ranks(rx), ranks(ry)
    changed_x = sum(a != b for a, b in zip(xr, rxr))
    changed_y = sum(a != b for a, b in zip(yr, ryr))
    primary = labels["mode"] == MODES[2] and labels["comparison"] == "traits_beyond_diet" and endpoint == "logscore_gain"
    return dict(labels, endpoint=endpoint, forests=len(x),
                serialized_status=canonical_status, independent_raw_status=raw_status,
                serialized_rho=canonical_rho, independent_raw_rho=raw_rho, absolute_rho_difference=difference,
                changed_predictor_ranks=changed_x, changed_endpoint_ranks=changed_y,
                primary_or_primary_delete_one=primary,
                requires_report_sensitivity=bool(primary and (canonical_status != raw_status or (difference is not None and difference > NUMERIC_TOLERANCE))))


def independent_associations(serialized, raw, audit):
    """Use validated serialized forest means; separately audit raw replay ranks."""
    main, omitted, rank_records = [], [], []
    fields = ("scenario_id", "mode", "comparison")
    serialized = float_rows(serialized, (*NOVELTIES, *CONTRAST_METRICS))
    source_groups, raw_groups = groups(serialized, fields), groups(raw, fields)
    audit.equal(set(source_groups), set(raw_groups), "rank_scope_census")
    for scope in sorted(source_groups):
        group = sorted(source_groups[scope], key=lambda row: row["landscape_id"])
        raw_group = raw_groups[scope]
        labels = dict(zip(fields, scope))
        labels.update(scenario_effort_ratio=SCENARIOS[scope[0]], predictor="novelty_6")
        for endpoint in ENDPOINTS:
            x, y = [r["novelty_6"] for r in group], [r[endpoint] for r in group]
            rho, status = spearman(x, y)
            rhos = []
            rank_records.append(rank_audit_item(group, raw_group, endpoint, dict(labels, omitted_landscape_id="")))
            for forest in [r["landscape_id"] for r in group]:
                selected = [r for r in group if r["landscape_id"] != forest]
                rx = [r["novelty_6"] for r in selected]
                ry = [r[endpoint] for r in selected]
                value, state = spearman(rx, ry)
                if value is not None:
                    rhos.append(value)
                omitted.append(dict(labels, endpoint=endpoint, omitted_landscape_id=forest,
                                    forests_retained=len(selected), rho=value, status=state))
                rank_records.append(rank_audit_item(selected, [r for r in raw_group if r["landscape_id"] != forest],
                                                    endpoint, dict(labels, omitted_landscape_id=forest)))
            primary = scope[1] == MODES[2] and scope[2] == "traits_beyond_diet" and endpoint == "logscore_gain"
            main.append(dict(labels, endpoint=endpoint, forests=len(group), rho=rho, status=status,
                             delete_one_min=min(rhos) if rhos else None,
                             delete_one_max=max(rhos) if rhos else None,
                             defined_delete_one_count=len(rhos), undefined_delete_one_count=len(group) - len(rhos),
                             diagnostic_role="main" if primary else "secondary"))
    audit.equal(len(main), 90, "forest_associations")
    audit.equal(len(omitted), 1050, "delete_one_associations")
    audit.equal(len(rank_records), 1140, "raw_rank_audit_count")
    nonempty_differences = [r["absolute_rho_difference"] for r in rank_records if r["absolute_rho_difference"] is not None]
    disagreements = [r for r in rank_records if r["changed_predictor_ranks"] or r["changed_endpoint_ranks"]
                     or r["serialized_status"] != r["independent_raw_status"]]
    raw_audit = dict(rank_source="Exact serialized forest means, after independent continuous validation",
                     rank_rounding=False, rank_epsilon=None, computations_checked=len(rank_records),
                     original_associations=90, delete_one_associations=1050,
                     maximum_absolute_rho_difference=max(nonempty_differences, default=0.0),
                     disagreement_count=len(disagreements), records=rank_records,
                     report_sensitivity_required=any(r["requires_report_sensitivity"] for r in rank_records),
                     primary_sensitivity_cases=[r for r in rank_records if r["requires_report_sensitivity"]])
    return main, omitted, raw_audit


def check_frozen_aggregate_anchors(paths, models, contrasts, forest_contrasts, audit):
    old_models = [r for r in read_csv(paths["v15_model_scores"]) if r["target_group"] == "all_forests"]
    keys = ("scenario_id", "mode", "model")
    old_model_map, new_model_map = keyed(old_models, keys), keyed(models, keys)
    audit.equal(set(old_model_map), set(new_model_map), "v15_model_aggregate_roster")
    audit.equal(len(old_models), 36, "v15_model_aggregate_count")
    metrics = (*POINT_METRICS, "covered_90", "covered_95")
    for key, old in old_model_map.items():
        new = new_model_map[key]
        for metric in metrics:
            audit.close(new[metric], old[metric], "v15_model_aggregate:" + repr(key) + ":" + metric)
        for old_field, new_field in (("landscapes", "forests"), ("panels", "panels"), ("test_rows", "rows")):
            audit.equal(integer(old[old_field]), new[new_field], "v15_model_aggregate_census:" + old_field)
    old_comparisons = [r for source in ("v15_model_comparison", "v15_reference_model_comparison")
                       for r in read_csv(paths[source]) if r["target_group"] == "all_forests"]
    keys = ("scenario_id", "mode", "comparison")
    old_map, new_map, forest_map = keyed(old_comparisons, keys), groups(contrasts, keys), groups(forest_contrasts, keys)
    audit.equal(set(old_map), set(new_map), "v15_contrast_aggregate_roster")
    audit.equal(set(old_map), set(forest_map), "v15_forest_aggregate_roster")
    audit.equal(len(old_map), 45, "v15_contrast_aggregate_count")
    for key, old in old_map.items():
        rows = new_map[key]
        for field in ("previous_model", "added_model"):
            audit.equal(old[field], rows[0][field], "v15_contrast_identity:" + field)
        for metric in ENDPOINTS:
            total = math.fsum(row["final_row_weight"] * row[metric] for row in rows)
            audit.close(total, old[metric + "_mean"], "v15_contrast_aggregate:" + repr(key) + ":" + metric)
            audit.close(total, mean(r[metric] for r in forest_map[key]), "forest_global_conservation:" + repr(key) + ":" + metric)
    return dict(model_aggregate_fields_checked=36 * len(metrics),
                model_aggregate_max_abs_error=audit.max_errors["v15_model_aggregate"],
                contrast_aggregate_fields_checked=45 * len(ENDPOINTS),
                contrast_aggregate_max_abs_error=audit.max_errors["v15_contrast_aggregate"],
                forest_to_global_fields_checked=45 * len(ENDPOINTS),
                forest_to_global_max_abs_error=audit.max_errors["forest_global_conservation"],
                comparison_count=45, source_role="Reconstruction of previously verified frozen scores; no new fitting")


def output_pin_gate(args, contract, audit):
    receipt = load_json(args.readback_dir / "diagnostics_receipt.json")
    audit.equal(receipt["status"], "COMPLETE_RETROSPECTIVE_TRANSFER_DOMAIN_DIAGNOSTICS", "producer_status")
    for field, expected in (("producer_sha256", digest(args.producer)), ("contract_sha256", digest(args.contract)),
                            ("output_schema_sha256", digest(args.output_schema)), ("freeze_commit", args.freeze_commit),
                            ("input_pins", contract["input_pins"]), ("counts", TABLE_COUNTS)):
        audit.equal(receipt[field], expected, "producer_pin:" + field)
    audit.equal(set(receipt["outputs"]), set(TABLE_FIELDS) | {"summary.json"}, "producer_output_pin_census")
    for filename, pin in receipt["outputs"].items():
        audit.equal(digest(args.readback_dir / filename), pin, "producer_output_sha256:" + filename)
    return receipt


def check_receipt_and_summary(args, contract, receipt, paths, associations, models, partitions, frozen_audit, audit):
    expected_keys = {"status", "producer_sha256", "contract_sha256", "output_schema_sha256", "freeze_commit", "input_pins",
                     "outputs", "counts", "versions", "v15_numerical_status", "v15_fits_previously_verified",
                     "v15_verified_score_outputs", "geometry", "source_reconstruction", "frozen_aggregate_reconstruction",
                     "group_contribution_conservation_max_abs_error", "model_fitted", "new_independent_ecological_holdouts",
                     "statistical_testing_performed", "new_confidence_intervals", "independent_v16_verification"}
    audit.equal(set(receipt), expected_keys, "producer_receipt_fields")
    old_readback, old_receipt = load_json(paths["v15_numerical_readback"]), load_json(paths["v15_scoring_receipt"])
    audit.equal(receipt["v15_numerical_status"], old_readback["status"], "producer_v15_status")
    audit.equal(receipt["v15_fits_previously_verified"], 216, "producer_v15_fit_count")
    audit.equal(receipt["v15_verified_score_outputs"], old_receipt["outputs"], "producer_v15_output_pins")
    for field, expected in (("model_fitted", False), ("new_independent_ecological_holdouts", 0),
                            ("statistical_testing_performed", False), ("new_confidence_intervals", False),
                            ("independent_v16_verification", "pending separate implementation")):
        compare_cell(receipt[field], expected, "producer_role:" + field, audit)
    versions = dict(python=platform.python_version(), **{name: importlib.metadata.version(name) for name in ("numpy", "pandas", "scipy")})
    audit.equal(receipt["versions"], versions, "producer_runtime_versions")
    audit.equal(versions["python"], contract["runtime_python"], "contract_runtime_python")
    geometry_audit = dict(scaler_max_abs_error=max(audit.max_errors["scaler_mean"], audit.max_errors["scaler_sd"]),
                          supported_folds=41, unique_training_jobs=35, target_rows=255, feature_only_geometry=True)
    source_audit = dict(source_row_weight_max_abs_error=audit.max_errors["source_weight"],
                        frozen_error_reconstruction_max_abs_error=max(audit.max_errors["frozen_signed_error"], audit.max_errors["frozen_absolute_error"]),
                        frozen_prediction_rows=4368, frozen_cv_prediction_rows=3060, full_fit_rows_used=0)
    for key, reference, tolerance in (("geometry", geometry_audit, SCALE_TOLERANCE),
                                       ("source_reconstruction", source_audit, SCALE_TOLERANCE),
                                       ("frozen_aggregate_reconstruction", frozen_audit, NUMERIC_TOLERANCE)):
        check_json_tree(receipt[key], reference, "producer_audit:" + key, audit)
        for field, value in receipt[key].items():
            if field.endswith("max_abs_error"):
                require(0 <= finite(value) <= tolerance, "Producer audit exceeded tolerance: " + key + ":" + field)
    conservation = finite(receipt["group_contribution_conservation_max_abs_error"])
    require(0 <= conservation <= NUMERIC_TOLERANCE, "Producer group conservation failed")
    audit.close(conservation, audit.max_errors["partition_conservation"], "producer_group_conservation")

    summary = load_json(args.readback_dir / "summary.json")
    require(isinstance(summary.get("generated_utc"), str), "Missing generation timestamp")
    stamp = dt.datetime.fromisoformat(summary["generated_utc"])
    require(stamp.utcoffset() == dt.timedelta(0), "Producer timestamp is not UTC")
    main_groups = [r for r in partitions if r["mode"] == MODES[2] and r["comparison"] == "traits_beyond_diet" and r["grouping"] == "range6"]
    compare_records(summary["associations"], associations, "forest_associations.csv", audit, csv_value=False)
    compare_records(summary["model_calibration"], models, "model_calibration.csv", audit, csv_value=False)
    compare_records(summary["main_group_contributions"], main_groups, "group_contributions.csv", audit, csv_value=False, expected_count=6)
    # Numerical arrays above are checked independently; scalar metadata below has
    # a complete key census, including explicit limits and no-refit declarations.
    expected = dict(
        status="COMPLETE_RETROSPECTIVE_TRANSFER_DOMAIN_DIAGNOSTICS", generated_utc=summary["generated_utc"],
        date_jst=contract["date_jst"], analysis_role="retrospective_development_transfer_domain_diagnostics",
        freeze_commit=args.freeze_commit, input_pins=contract["input_pins"], source_code_sha256=digest(args.producer),
        contract_sha256=digest(args.contract), output_schema_sha256=digest(args.output_schema), versions=versions, counts=TABLE_COUNTS,
        primary_diagnostic=dict(mode=MODES[2], comparison="traits_beyond_diet", endpoint="logscore_gain", predictor="novelty_6",
                                scenarios=list(SCENARIOS), direction_prespecified=False,
                                method="Spearman of equal-forest mean novelty and paired log-score gain; every delete-one-forest result retained",
                                forests=11, rows=73, taxa=19, genera=14, panels=13, p_values=False, new_confidence_intervals=False),
        geometry=dict(features=list(FEATURES), scaling="Frozen training-only unique-taxon population mean and SD",
                      distance="Minimum RMS Euclidean standardized distance to a unique training taxon; each of six columns equally weighted",
                      nearest_label_absolute_tolerance=NEAREST_LABEL_TOLERANCE,
                      range_rule="Any raw predictor below training minimum or above training maximum; boundaries included",
                      range_containment_is_convex_hull_membership=False, **receipt["geometry"]),
        weighting=dict(global_rule="Original equal rows within panel, equal panels within forest, equal forests",
                       subgroups="Original global weight mass; conditional mean=sum(w*metric)/sum(w); global contribution=sum(w*metric)",
                       subgroup_forests_reweighted_equally=False, contribution_conservation_max_abs_error=conservation),
        interval_diagnostics=dict(levels=[90, 95], scale="capture fraction",
                                  formula="(u-l)/N + (2/alpha)*max(l-y,0)/N + (2/alpha)*max(y-u,0)/N",
                                  logscore_decomposition=False, quantiles_recomputed=False, posterior_refitted=False),
        rank_protocol=dict(source="Exact serialized forest_contrasts.csv values after full-precision roundtrip",
                           ties="Exact float equality; average ranks; no rounding or tie epsilon", p_values_computed=False,
                           independent_reconstruction_tolerance=NUMERIC_TOLERANCE),
        source_reconstruction=receipt["source_reconstruction"], frozen_aggregate_reconstruction=receipt["frozen_aggregate_reconstruction"],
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
    arrays = {"associations", "model_calibration", "main_group_contributions"}
    check_json_tree({k: v for k, v in summary.items() if k not in arrays}, expected, "summary_metadata", audit)
    return dict(geometry=geometry_audit, source_reconstruction=source_audit, frozen_aggregate_reconstruction=frozen_audit)


def self_tests():
    """Small algebraic fixtures; no repository data or frozen outcomes are read."""
    tests = []
    audit = Audit()
    audit.equal(ranks([4, 1, 1, 3]), [4.0, 1.5, 1.5, 3.0], "fixture_average_ranks")
    for x, y, target in (([1, 1, 3], [3, 3, 1], -1.0), ([1, 2, 3], [2, 3, 1], -0.5)):
        value, state = spearman(x, y)
        audit.equal(state, "defined", "fixture_rank_status")
        audit.close(value, target, "fixture_rank_value", 1e-14)
    audit.equal(spearman([1, 1, 1], [1, 2, 3]), (None, "constant_predictor"), "fixture_constant_predictor")
    audit.equal(spearman([1, 2, 3], [1, 1, 1]), (None, "constant_endpoint"), "fixture_constant_endpoint")
    audit.equal(spearman([1, 2], [2, 1]), (None, "too_few_forests"), "fixture_small_n")
    tests.append("manual_average_ranks_and_undefined_correlation")

    matrix, sd, taxa = [[0.0] * 6, [4.0] * 6], [2.0] * 6, ["a", "b"]
    novelty, nearest, outside, minima, maxima = geometry_for_one([2.0] * 6, matrix, sd, taxa)
    audit.equal(nearest, ["a", "b"], "fixture_nearest_ties")
    for value in novelty.values():
        audit.close(value, 1.0, "fixture_rms", 1e-14)
    audit.equal(outside, [False] * 6, "fixture_inside_range")
    for x, expected in (([0.0] * 6, False), ([4.0] * 6, False), ([5.0] * 6, True)):
        audit.equal(geometry_for_one(x, matrix, sd, taxa)[2], [expected] * 6, "fixture_raw_range_boundary")
    x = [2.0, 0, 0, 0, 0, 0]
    novelty = geometry_for_one(x, matrix, sd, taxa)[0]
    audit.close(novelty["novelty_6"], math.sqrt(1 / 6), "fixture_dimension_normalization", 1e-14)
    audit.close(novelty["novelty_w4"], 0.5, "fixture_dimension_normalization", 1e-14)
    audit.equal((novelty["novelty_pf"], novelty["novelty_diet"]), (0.0, 0.0), "fixture_single_column_distance")
    tests.append("six_feature_and_block_rms_nearest_ties_and_range_boundaries")

    for y, side in ((0, "lower"), (10, "upper"), (2, "boundary")):
        row = dict(total_count=10, upper_count=y, predictive_count_lower_90=2, predictive_count_upper_90=8,
                   predictive_count_lower_95=2, predictive_count_upper_95=8)
        values = calibration_fields(row)
        for level, penalty in ((90, 4.0), (95, 8.0)):
            audit.close(values[f"interval_width_{level}"], 0.6, "fixture_interval_width", 1e-14)
            audit.close(values[f"interval_score_{level}"], 0.6 + (0 if side == "boundary" else penalty), "fixture_interval_score", 1e-14)
            audit.equal(values[f"covered_{level}"], int(side == "boundary"), "fixture_boundary_coverage")
            audit.close(values[f"interval_lower_penalty_{level}"], penalty if side == "lower" else 0, "fixture_lower_penalty", 1e-14)
            audit.close(values[f"interval_upper_penalty_{level}"], penalty if side == "upper" else 0, "fixture_upper_penalty", 1e-14)
    tests.append("discrete_interval_boundaries_and_lower_upper_penalties")

    audit.equal(sign_category(1, 1), "both_improve", "fixture_discordance")
    audit.equal(sign_category(-1, 1), "mae_only_improves", "fixture_discordance")
    audit.equal(sign_category(1, -1), "log_only_improves", "fixture_discordance")
    audit.equal(sign_category(-1, -1), "both_worsen", "fixture_discordance")
    audit.equal(sign_category(1e-300, -1e-300), "log_only_improves", "fixture_no_sign_epsilon")
    audit.equal(sign_category(0, -1), "any_exact_tie", "fixture_exact_tie")
    tests.append("exact_discordance_signs_without_near_zero_rounding")

    rows = []
    for forest, taxon, weight, gain in (("a", "x", 0.25, 2.0), ("a", "y", 0.25, 4.0), ("b", "x", 0.5, -1.0)):
        rows.append(dict(landscape_id=forest, panel_id=forest, taxon_key=taxon, genus=taxon,
                         final_row_weight=weight, novelty_6=1.0, logscore_gain=gain, absolute_error_reduction=gain / 10))
    gx = contribution_row([r for r in rows if r["taxon_key"] == "x"])
    gy = contribution_row([r for r in rows if r["taxon_key"] == "y"])
    audit.close(gx["weight_mass"], 0.75, "fixture_group_mass", 1e-14)
    audit.close(gx["logscore_gain_mean"], 0.0, "fixture_no_within_group_forest_reweight", 1e-14)
    audit.close(gx["logscore_gain_global_contribution"] + gy["logscore_gain_global_contribution"], 1.0, "fixture_group_conservation", 1e-14)
    empty = contribution_row([])
    audit.equal((empty["weight_mass"], empty["logscore_gain_mean"], empty["logscore_gain_global_contribution"]), (0.0, None, 0.0), "fixture_empty_group")
    tests.append("original_group_weight_mass_and_empty_partition")

    canonical = [dict(landscape_id=str(i), novelty_6=x, logscore_gain=i + 1) for i, x in enumerate([1.0, 1.0, 2.0, 3.0])]
    raw = [dict(r) for r in canonical]
    raw[1]["novelty_6"] += 1e-15
    check = rank_audit_item(canonical, raw, "logscore_gain",
                           dict(mode=MODES[2], comparison="traits_beyond_diet", scenario_id="nominal_6_7", omitted_landscape_id=""))
    require(check["requires_report_sensitivity"] and check["changed_predictor_ranks"] == 2,
            "Raw rank sensitivity must be surfaced")
    tests.append("serialized_rank_rule_with_explicit_raw_rank_sensitivity")
    audit.close(mean([0.0, 4.0]), 2.0, "fixture_unique_taxon_mean", 1e-14)
    audit.close(population_sd([0.0, 4.0]), 2.0, "fixture_population_not_sample_sd", 1e-14)
    sample = dict(scenario_id="fixture", mode="fixture", comparison="fixture", endpoint="logscore_gain",
                  predictor="novelty_6", forests=3, rho=0.5, status="defined", delete_one_min=None,
                  delete_one_max=None, defined_delete_one_count=0, undefined_delete_one_count=3, diagnostic_role="secondary")
    serialized = {k: "" if v is None else str(v) for k, v in sample.items()}
    compare_records([serialized], [sample], "forest_associations.csv", audit, expected_count=1)
    for representation, expected in (("0.0", 0), ("1.0", 1), ("1e0", 1), ("-0.0", 0)):
        audit.equal(binary(representation), expected, "fixture_exact_numeric_binary")
    rejection_cases = [lambda: keyed([{"id": "duplicate"}, {"id": "duplicate"}], ("id",)),
                       lambda: compare_cell("NaN", 0.5, "fixture_nonfinite_rejected", Audit(), True),
                       lambda: compare_cell("1.5", 1, "fixture_integer_rejected", Audit(), True),
                       lambda: compare_cell("0", None, "fixture_undefined_rejected", Audit(), True),
                       lambda: compare_cell("0.50000001", 0.5, "fixture_numeric_tamper_rejected", Audit(), True)]
    rejection_cases.extend(lambda value=value: binary(value) for value in (
        "NaN", "Infinity", "-Infinity", "0.5", "1.000000000000001", "1.000000000000000000001"))
    for reject in rejection_cases:
        try:
            reject()
        except ValueError:
            audit.checked["fixture_negative_rejection"] += 1
        else:
            raise ValueError("Expected rejection fixture incorrectly passed")
    tests.append("population_scaler_and_csv_roster_numeric_undefined_fail_closed_checks")
    fixture_pins = {version: {filename: version + "_" + filename for filename in
                             ("row_predictions.csv", "scoring_receipt.json", "numerical_readback.json")} for version in ("v13", "v14")}
    legacy = dict(kind="cv", scenario_id="nominal_6_7", model="D", reference_source_version="v13",
                  reference_row_predictions_sha256=fixture_pins["v13"]["row_predictions.csv"],
                  reference_scoring_receipt_sha256=fixture_pins["v13"]["scoring_receipt.json"],
                  reference_numerical_readback_sha256=fixture_pins["v13"]["numerical_readback.json"],
                  test_offset_changed="", training_contains_guaribas="")
    derived = dict(test_offset_changed=0, training_contains_guaribas=1)
    audit.equal(check_intervention_metadata(legacy, "v15_reference_row_predictions", derived, fixture_pins, audit),
                True, "fixture_pinned_legacy_metadata_absent")
    audit.equal((legacy["training_contains_guaribas"], derived["training_contains_guaribas"]), ("", 1), "fixture_no_blank_false_imputation")
    modern = dict(legacy, scenario_id="ratio_1", reference_source_version="v14", test_offset_changed="0", training_contains_guaribas="1")
    for field, filename in (("reference_row_predictions_sha256", "row_predictions.csv"),
                             ("reference_scoring_receipt_sha256", "scoring_receipt.json"),
                             ("reference_numerical_readback_sha256", "numerical_readback.json")):
        modern[field] = fixture_pins["v14"][filename]
    audit.equal(check_intervention_metadata(modern, "v15_reference_row_predictions", derived, fixture_pins, audit),
                False, "fixture_v14_metadata_checked")
    fresh = dict(kind="cv", scenario_id="nominal_6_7", model="DW", test_offset_changed="0", training_contains_guaribas="1")
    audit.equal(check_intervention_metadata(fresh, "v15_row_predictions", derived, fixture_pins, audit),
                False, "fixture_new_model_metadata_checked")
    bad_cases = ((dict(legacy, scenario_id="ratio_1"), "v15_reference_row_predictions"),
                 (dict(legacy, test_offset_changed="0"), "v15_reference_row_predictions"),
                 (dict(legacy, reference_row_predictions_sha256="wrong_pin"), "v15_reference_row_predictions"),
                 (dict(legacy, model="DW"), "v15_reference_row_predictions"),
                 (dict(modern, training_contains_guaribas=""), "v15_reference_row_predictions"),
                 (dict(fresh, test_offset_changed="", training_contains_guaribas=""), "v15_row_predictions"))
    for wrong, source_name in bad_cases:
        try:
            check_intervention_metadata(wrong, source_name, derived, fixture_pins, Audit())
        except ValueError:
            audit.checked["fixture_legacy_metadata_negative_rejection"] += 1
        else:
            raise ValueError("Source-aware metadata fixture accepted the wrong scope, pin, or missingness pattern")
    tests.append("pinned_legacy_reference_metadata_scope_paired_missingness_and_no_false_imputation")
    return dict(status="PASS_INDEPENDENT_VERIFIER_SYNTHETIC_FIXTURES", actual_outcomes_read=False,
                model_fitted=False, tests=tests, check_count=sum(audit.checked.values()),
                maximum_numeric_errors=dict(audit.max_errors), verifier_sha256=digest(__file__))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path)
    parser.add_argument("--design-manifest", type=Path)
    parser.add_argument("--v15-readback-dir", type=Path)
    parser.add_argument("--contract", type=Path, default=HERE / "CONTRACT.json")
    parser.add_argument("--producer", type=Path, default=HERE / "run_transfer_diagnostics.py")
    parser.add_argument("--output-schema", type=Path, default=HERE / "OUTPUT_SCHEMA.json")
    parser.add_argument("--readback-dir", type=Path)
    parser.add_argument("--freeze-commit")
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--fixture-receipt", type=Path)
    args = parser.parse_args()
    if args.self_test:
        result = self_tests()
        if args.fixture_receipt:
            write_json(args.fixture_receipt, result)
        print(json.dumps(result, ensure_ascii=False, allow_nan=False))
        return
    for field in ("input_dir", "design_manifest", "v15_readback_dir", "readback_dir", "freeze_commit"):
        require(getattr(args, field) is not None, "Required argument missing: --" + field.replace("_", "-"))
    require(re.fullmatch(r"[0-9a-f]{40}", args.freeze_commit) is not None, "A full frozen Git commit is required")
    destination = args.readback_dir / "numerical_readback.json"
    require(not destination.exists(), "Refusing to overwrite the independent numerical receipt")
    audit = Audit()
    contract, paths = checked_sources(args, audit)
    checked_schema(args.output_schema, audit)
    receipt = output_pin_gate(args, contract, audit)
    producer_receipt_sha = digest(args.readback_dir / "diagnostics_receipt.json")

    support_rows, support, data_by_pair, details = independent_support(read_csv(paths["data"]), load_json(paths["design_manifest"]), audit)
    check_csv(args.readback_dir, "row_support.csv", support_rows, audit)
    predictions, indexed_predictions = independent_predictions(paths, support, data_by_pair, details, audit)
    check_csv(args.readback_dir, "cv_predictions.csv", predictions, audit)
    contrasts = independent_contrasts(support, indexed_predictions, audit)
    serialized_contrasts = check_csv(args.readback_dir, "row_contrasts.csv", contrasts, audit)
    for row in serialized_contrasts:
        audit.equal(row["discordance_category"], sign_category(finite(row["logscore_gain"]), finite(row["absolute_error_reduction"])),
                    "serialized_row_signs")
    forest_contrasts, models, forests = independent_aggregates(predictions, contrasts, audit)
    serialized_forests = check_csv(args.readback_dir, "forest_contrasts.csv", forest_contrasts, audit)
    check_csv(args.readback_dir, "model_calibration.csv", models, audit)
    check_csv(args.readback_dir, "forest_calibration.csv", forests, audit)
    partitions, discordance = independent_partitions(contrasts, audit)
    check_csv(args.readback_dir, "group_contributions.csv", partitions, audit)
    check_csv(args.readback_dir, "score_discordance.csv", discordance, audit)
    associations, omissions, raw_audit = independent_associations(serialized_forests, forest_contrasts, audit)
    check_csv(args.readback_dir, "forest_associations.csv", associations, audit)
    check_csv(args.readback_dir, "delete_one_forest_associations.csv", omissions, audit)
    frozen_audit = check_frozen_aggregate_anchors(paths, models, contrasts, forest_contrasts, audit)
    reconstruction = check_receipt_and_summary(args, contract, receipt, paths, associations, models, partitions, frozen_audit, audit)

    # Recheck all fixed artifacts after replay so a changed file cannot receive PASS.
    check_json_tree(output_pin_gate(args, contract, audit), receipt, "producer_receipt_unchanged", audit)
    audit.equal(digest(args.readback_dir / "diagnostics_receipt.json"), producer_receipt_sha, "producer_receipt_sha256_unchanged")
    for name, path in paths.items():
        audit.equal(digest(path), contract["input_pins"][name], "input_sha256_unchanged:" + name)
    audit.equal(digest(args.contract), receipt["contract_sha256"], "contract_sha256_unchanged")
    audit.equal(digest(args.producer), contract["source_code_sha256"], "producer_sha256_unchanged")
    audit.equal(digest(__file__), contract["independent_verifier_sha256"], "verifier_sha256_unchanged")
    audit.equal(digest(args.output_schema), contract["output_schema_sha256"], "schema_sha256_unchanged")
    result = dict(status="PASS_INDEPENDENT_TRANSFER_DOMAIN_DIAGNOSTICS",
                  generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(), date_jst=contract["date_jst"],
                  freeze_commit=args.freeze_commit, verifier_sha256=digest(__file__), producer_sha256=digest(args.producer),
                  contract_sha256=digest(args.contract), output_schema_sha256=digest(args.output_schema),
                  producer_receipt_sha256=producer_receipt_sha, input_pins=contract["input_pins"],
                  verified_output_pins=receipt["outputs"], counts=TABLE_COUNTS,
                  numeric_absolute_tolerance=NUMERIC_TOLERANCE, scaler_absolute_tolerance=SCALE_TOLERANCE,
                  maximum_numeric_error=max(audit.max_errors.values(), default=0.0),
                  maximum_numeric_errors=dict(audit.max_errors), checks_by_category=dict(audit.checked),
                  total_checks=sum(audit.checked.values()), reconstruction=reconstruction,
                  rank_raw_audit=raw_audit, primary_raw_rank_sensitivity_requires_report=raw_audit["report_sensitivity_required"],
                  implementation="Python standard library; math.fsum; direct standardized raw differences; manual exact average ranks and Pearson correlation",
                  producer_imported=False, model_fitted=False, new_independent_ecological_holdouts=0,
                  legacy_reference_metadata=dict(rows=510, source="Pinned v13 nominal D/TD reference CV rows",
                                                 structurally_absent_fields=["test_offset_changed", "training_contains_guaribas"],
                                                 supplied_rows_per_field_checked=2550, blank_coercion_performed=False,
                                                 expected_values_source="Scenario and exact manifest training roster"),
                  prior_v15_fits_verified=216, prior_v15_output_pins=receipt["v15_verified_score_outputs"],
                  inference="Retrospective descriptive diagnostics on already exposed development data; no p-values or new confidence intervals",
                  runtime=dict(python=platform.python_version(), platform=platform.platform()))
    write_json(destination, result)
    print(json.dumps(dict(status=result["status"], counts=result["counts"], total_checks=result["total_checks"],
                          maximum_numeric_error=result["maximum_numeric_error"], raw_rank_disagreement_count=raw_audit["disagreement_count"],
                          primary_raw_rank_sensitivity_requires_report=raw_audit["report_sensitivity_required"],
                          numerical_readback_sha256=digest(destination)), ensure_ascii=False, allow_nan=False))


if __name__ == "__main__":
    main()

