"""Independent scalar replay of the frozen B60D conditional shared-food benchmark.

Reads immutable B58V and B60C ZIPs and the main B60D result directory.  It does
not import the analysis module, refit a model, or introduce new endpoints.
Only the Python standard library is used for arithmetic and source parsing.
"""

import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import sys
import zipfile


ZIP_SHA = "61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1"
MEMBER_SHA = {
    "fruit_held_area_forecasts.csv.gz": "502c1124dfd071e0cf40eb5c8607b45d3f91990fb67b910d42860a5b6a8cc437",
    "source_taxon_catalogue.csv": "4910d33494074ad57734932f1e2d901a7bd82721d9ea3e751515a0074989ba3c",
    "result.json": "2bbca223bae655da275078ab4d1c9dfdca0831d2afdd585b14e887144c0eb802",
}
MODELS = ("CF", "CFR", "CF_background", "CF_both_R_background")
B60C_SHA = "6cb8b7112178e73ad31714d8f04c7ca64d0a1a87483fa074f8d92c2d71cf6223"
B60C_RESULT_SHA = "cddd7513004cdee9b64c8a7905b61cb522346065645e75cdd84e80956fb7fd6f"
CONTRASTS = {
    "own_food_given_shared": ("focal", "CF_background", "CF_both_R_background"),
    "own_food_replaces_shared": ("diagnostic", "CF_background", "CFR"),
}
ENDPOINTS = {
    "mapped_mass_fixed12": ("mass_error", None),
    "hellinger_composition_fixed12": ("composition_error", "observed_mass"),
    "regional_wing_Q_fixed8": ("wing_Q_error", "observed_wing_mass"),
}
AXES = ("AR", "WL_N_m2")


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def mean(values):
    values = list(values)
    require(bool(values), "mean of an empty sequence")
    return math.fsum(values) / len(values)


def norm_name(value):
    return value.strip().lower().replace("_", " ")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_csv_bytes(data, compressed=False):
    if compressed:
        data = gzip.decompress(data)
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def finite_positive(value):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return False
    return math.isfinite(number) and number > 0


def load_source(path):
    data = Path(path).read_bytes()
    require(digest(data) == ZIP_SHA, "immutable source ZIP SHA-256 mismatch")
    require(len(data) == 41876971, "immutable source ZIP byte size mismatch")
    members = {}
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        require(archive.testzip() is None, "source ZIP CRC failure")
        for basename, expected_sha in MEMBER_SHA.items():
            names = [n for n in archive.namelist() if Path(n).name == basename]
            require(len(names) == 1, "source member basename is not unique: " + basename)
            value = archive.read(names[0])
            require(digest(value) == expected_sha, "source member SHA-256 mismatch: " + basename)
            members[basename] = value
    catalogue = read_csv_bytes(members["source_taxon_catalogue.csv"])
    taxa = {}
    for row in catalogue:
        key = norm_name(row["species"])
        require(key not in taxa, "duplicate exact catalogue species: " + key)
        taxa[key] = row
    require(len(taxa) == 1141, "source catalogue census changed")
    forecasts = {}
    for tag, member in (("fruit", "fruit_held_area_forecasts.csv.gz"),):
        rows = read_csv_bytes(members[member], True)
        seen = set()
        area_groups = {}
        for row in rows:
            row["bat"] = norm_name(row["bat"])
            require(row["bat"] in taxa, "forecast taxon has no exact catalogue match")
            key = (row["bat"], row["area"])
            require(key not in seen, "duplicate species-area forecast")
            seen.add(key)
            area_groups.setdefault(row["area"], row["level2"])
            require(area_groups[row["area"]] == row["level2"], "inconsistent area geography")
            for field in ("mapped_fraction", *MODELS):
                row[field] = float(row[field])
                require(math.isfinite(row[field]), "nonfinite source forecast")
            require(0 <= row["mapped_fraction"] <= 1, "observed fraction outside [0,1]")
        forecasts[tag] = rows
    return taxa, forecasts, json.loads(members["result.json"])


def fixed_roster(rows):
    by_area = {}
    for row in rows:
        by_area.setdefault(row["area"], set()).add(row["bat"])
    return sorted(set.intersection(*by_area.values()))


def old_hierarchical_mse(rows, model):
    # Equal groups, then equal eligible species within each group, then areas.
    grouped = {}
    for row in rows:
        grouped.setdefault(row["level2"], {}).setdefault(row["bat"], []).append(
            (row[model] - row["mapped_fraction"]) ** 2)
    return mean(mean(mean(losses) for losses in species.values())
                for species in grouped.values())


def scalar_scale(taxa):
    complete = sorted(name for name, row in taxa.items()
                      if all(finite_positive(row[axis]) for axis in AXES))
    require(len(complete) == 264, "complete positive wing scaling population changed")
    scales = {}
    for axis in AXES:
        values = [math.log(float(taxa[name][axis])) for name in complete]
        mu = mean(values)
        sd = math.sqrt(mean((value - mu) ** 2 for value in values))
        require(sd > 0, "zero global trait scaling SD")
        scales[axis] = {"n": len(values), "mean_log": mu, "sd_log": sd}
    z = {name: {axis: (math.log(float(taxa[name][axis])) - scales[axis]["mean_log"])
                      / scales[axis]["sd_log"] for axis in AXES}
         for name in complete}
    return complete, scales, z


def rao_scalar(species, weights, z):
    total = math.fsum(weights)
    if total <= 0:
        return None, None
    probabilities = [weight / total for weight in weights]
    pair_terms = []
    for i, name_i in enumerate(species):
        for j, name_j in enumerate(species):
            distance = mean((z[name_i][axis] - z[name_j][axis]) ** 2 for axis in AXES)
            pair_terms.append(probabilities[i] * probabilities[j] * distance)
    q = math.fsum(pair_terms)
    variances = []
    for axis in AXES:
        center = math.fsum(p * z[name][axis] for p, name in zip(probabilities, species))
        variances.append(math.fsum(p * (z[name][axis] - center) ** 2
                                   for p, name in zip(probabilities, species)))
    identity_value = 2 * mean(variances)
    require(math.isclose(q, identity_value, rel_tol=2e-12, abs_tol=2e-12),
            "independent Rao/variance identity failed")
    return q, abs(q - identity_value)


def hellinger_scalar(observed, predicted):
    observed_total = math.fsum(observed)
    predicted_total = math.fsum(predicted)
    if observed_total <= 0 or predicted_total <= 0:
        return None
    return 0.5 * math.fsum((math.sqrt(o / observed_total) - math.sqrt(p / predicted_total)) ** 2
                           for o, p in zip(observed, predicted))



class Audit:
    def __init__(self):
        self.checked_values = 0
        self.numeric_values = 0
        self.max_abs_error = 0.0
        self.max_relative_scale_error = 0.0
        self.max_abs_error_context = None

    def check(self, actual, expected, context):
        self.checked_values += 1
        if expected is None:
            require(actual is None or actual == "", context + ": expected null")
        elif isinstance(expected, bool):
            if isinstance(actual, str):
                require(actual.lower() in ("true", "false"), context + ": invalid Boolean")
                actual = actual.lower() == "true"
            require(actual is expected, context + ": Boolean mismatch")
        elif isinstance(expected, (int, float)):
            require(actual is not None and actual != "", context + ": missing numeric value")
            actual = float(actual)
            require(math.isfinite(actual), context + ": nonfinite output")
            error = abs(actual - expected)
            self.numeric_values += 1
            if error > self.max_abs_error:
                self.max_abs_error = error
                self.max_abs_error_context = context
            self.max_relative_scale_error = max(self.max_relative_scale_error,
                                                error / max(1.0, abs(expected)))
            require(math.isclose(actual, expected, rel_tol=1e-11, abs_tol=1e-11),
                    context + ": numeric mismatch " + repr((actual, expected)))
        elif isinstance(expected, list):
            require(isinstance(actual, list) and len(actual) == len(expected), context + ": list length mismatch")
            for i, value in enumerate(expected):
                self.check(actual[i], value, context + "[" + str(i) + "]")
        elif isinstance(expected, dict):
            require(isinstance(actual, dict), context + ": expected mapping")
            for key, value in expected.items():
                require(key in actual, context + ": missing key " + key)
                self.check(actual[key], value, context + "." + key)
        else:
            require(actual == expected, context + ": mismatch " + repr((actual, expected)))


def read_output_table(directory, name, keys):
    data = (directory / name).read_bytes()
    rows = read_csv_bytes(data, name.endswith(".gz"))
    indexed = {}
    for row in rows:
        key = tuple(row[field] for field in keys)
        require(key not in indexed, name + ": duplicate output key " + repr(key))
        indexed[key] = row
    return indexed


def support_expected(rows, roster, wing, taxa):
    all_species = sorted({row["bat"] for row in rows})
    output = {
        "available_rows": len(rows), "available_species": len(all_species),
        "areas": len({row["area"] for row in rows}), "groups": len({row["level2"] for row in rows}),
        "complete_all_area_roster": roster, "composition_species": len(roster),
        "excluded_incomplete_species": sorted(set(all_species) - set(roster)),
        "wing_roster": wing, "wing_species": len(wing),
        "wing_genera": len({taxa[name]["genus"] for name in wing}),
        "complete_EO_CD_species_in_full_cohort": sum(all(finite_positive(taxa[name][axis]) for axis in ("EO", "CD"))
                                                        for name in all_species),
    }
    for label, species in (("composition", roster), ("wing", wing)):
        by_area = {}
        for row in rows:
            if row["bat"] in species:
                by_area.setdefault((row["level2"], row["area"]), []).append(row)
        positives = {key: [row["bat"] for row in values if row["mapped_fraction"] > 0]
                     for key, values in by_area.items()}
        output[label + "_observed_nonempty_areas"] = sum(bool(value) for value in positives.values())
        output[label + "_observed_nonempty_groups"] = sorted({int(key[0]) for key, value in positives.items() if value})
        output[label + "_observed_multispecies_areas"] = sum(len(value) >= 2 for value in positives.values())
        if label == "wing":
            informative = {key: value for key, value in positives.items()
                           if len(value) >= 2 and any(len({float(taxa[name][axis]) for name in value}) > 1 for axis in AXES)}
            output["wing_informative_areas"] = len(informative)
            output["wing_informative_groups"] = sorted({int(key[0]) for key in informative})
    return output


def load_b60c(path):
    data = Path(path).read_bytes()
    require(digest(data) == B60C_SHA and len(data) == 124417, "immutable B60C ZIP identity")
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        require(archive.testzip() is None, "B60C ZIP CRC failure")
        members = {}
        for name in archive.namelist():
            if name.endswith("/"):
                continue
            key = Path(name).name
            require(key not in members, "duplicate B60C member basename")
            members[key] = archive.read(name)
    require(digest(members["result.json"]) == B60C_RESULT_SHA, "B60C result hash")
    manifest = json.loads(members["output_manifest.json"])["files_sha256"]
    require(len(manifest) == 17, "B60C manifest census")
    for name, expected in manifest.items():
        require(name in members and digest(members[name]) == expected, "B60C manifest entry: " + name)
    return members, json.loads(members["result.json"])


def derive(atlas_path, prior_path):
    taxa, forecasts, source_result = load_source(atlas_path)
    prior_members, prior_result = load_b60c(prior_path)
    fruit = forecasts["fruit"]
    require(len(fruit) == 802, "fruit source row census")
    complete, scales, z = scalar_scale(taxa)
    roster = fixed_roster(fruit)
    wing = [name for name in roster if name in z]
    require(len(roster) == 12 and len(wing) == 8, "fixed fruit/wing roster census")
    require(roster == prior_result["support"]["fruit"]["complete_all_area_roster"], "B60C composition roster")
    require(wing == prior_result["support"]["fruit"]["wing_roster"], "B60C wing roster")
    original = {model: old_hierarchical_mse(fruit, model) for model in MODELS}
    for model in ("CF", "CFR"):
        require(math.isclose(original[model], source_result["resource"]["fruit"][model + "_MSE"],
                             rel_tol=1e-12, abs_tol=1e-12), "original B58H raw MSE " + model)
    for model, rounded in (("CF_background", .063491657), ("CF_both_R_background", .055018627)):
        require(abs(original[model] - rounded) <= 1e-9, "rounded original raw MSE " + model)
    lookup = {(row["area"], row["bat"]): row for row in fruit}
    areas = sorted({row["area"] for row in fruit})
    groups = {row["area"]: row["level2"] for row in fruit}
    require(len(areas) == 58 and len(set(groups.values())) == 11, "58 areas and 11 groups")
    expected_areas = []
    maximum_identity_error = 0.0
    for area in areas:
        source_rows = [lookup[(area, name)] for name in roster]
        weights = {"observed": [row["mapped_fraction"] for row in source_rows]}
        weights.update({model: [min(1.0, max(0.0, row[model])) for row in source_rows] for model in MODELS})
        wing_indices = [roster.index(name) for name in wing]
        wing_weights = {model: [values[i] for i in wing_indices] for model, values in weights.items()}
        record = {"area": area, "level2": groups[area]}
        for model, values in weights.items():
            record[model + "_mass"] = math.fsum(values)
            record[model + "_wing_mass"] = math.fsum(wing_weights[model])
            q, identity_error = rao_scalar(wing, wing_weights[model], z)
            record[model + "_Q"] = q
            maximum_identity_error = max(maximum_identity_error, identity_error or 0.0)
        record["observed_present_species"] = sum(v > 0 for v in weights["observed"])
        record["observed_present_wing_species"] = sum(v > 0 for v in wing_weights["observed"])
        record["informative_wing"] = record["observed_present_wing_species"] >= 2 and (record["observed_Q"] or 0) > 0
        for model in MODELS:
            record[model + "_raw_mass"] = math.fsum(row[model] for row in source_rows)
            record[model + "_raw_wing_mass"] = math.fsum(lookup[(area, name)][model] for name in wing)
            record[model + "_mass_error"] = (record[model + "_mass"] - record["observed_mass"]) ** 2
            record[model + "_composition_error"] = hellinger_scalar(weights["observed"], weights[model])
            q, observed_q = record[model + "_Q"], record["observed_Q"]
            record[model + "_wing_Q_error"] = (q - observed_q) ** 2 if q is not None and observed_q is not None else None
            record[model + "_raw_species_MSE"] = mean((row[model] - row["mapped_fraction"]) ** 2 for row in source_rows)
            record[model + "_projected_species_MSE"] = mean((p - row["mapped_fraction"]) ** 2
                                                               for p, row in zip(weights[model], source_rows))
        expected_areas.append(record)
    informative = sorted({int(r["level2"]) for r in expected_areas if r["informative_wing"]})
    require(informative == [79, 80, 82, 83, 84, 85], "six informative groups retained")
    return {"taxa": taxa, "source_rows": fruit, "roster": roster, "wing": wing,
            "scaling_taxa": complete, "scales": scales, "z": z, "areas": expected_areas,
            "original_mse": original, "prior_members": prior_members, "prior_result": prior_result,
            "maximum_identity_error": maximum_identity_error, "informative_groups": informative}


def eligible_rows(areas, endpoint):
    _, observed_mass = ENDPOINTS[endpoint]
    return [row for row in areas if observed_mass is None or row[observed_mass] > 0]


def group_model_expected(areas, endpoint, group, model):
    suffix, _ = ENDPOINTS[endpoint]
    all_rows = [r for r in areas if r["level2"] == group]
    rows = eligible_rows(all_rows, endpoint)
    failed = sum(r[model + "_" + suffix] is None for r in rows)
    status = "NO_OBSERVED_WEIGHT" if not rows else "PREDICTION_DEGENERACY" if failed else "DESCRIPTIVE"
    return {"endpoint": endpoint, "level2": int(group), "model": model,
            "all_areas": len(all_rows), "eligible_areas": len(rows), "degenerate_areas": failed,
            "status": status, "error": mean(r[model + "_" + suffix] for r in rows) if rows and not failed else None}


def model_summary_expected(areas, endpoint, model):
    rows = eligible_rows(areas, endpoint)
    groups = sorted({r["level2"] for r in rows})
    group_rows = [group_model_expected(areas, endpoint, g, model) for g in groups]
    failed = sum(r["degenerate_areas"] for r in group_rows)
    return {"status": "NO_OBSERVED_WEIGHT" if not rows else "PREDICTION_DEGENERACY" if failed else "DESCRIPTIVE",
            "areas": len(rows), "groups": len(groups), "degenerate_areas": failed,
            "error": mean(r["error"] for r in group_rows) if rows and not failed else None}


def comparison_group_expected(areas, endpoint, group, comparison, role, baseline, candidate):
    suffix, _ = ENDPOINTS[endpoint]
    all_rows = [r for r in areas if r["level2"] == group]
    rows = eligible_rows(all_rows, endpoint)
    failed = sum(any(r[m + "_" + suffix] is None for m in (baseline, candidate)) for r in rows)
    valid = bool(rows) and failed == 0
    b = mean(r[baseline + "_" + suffix] for r in rows) if valid else None
    c = mean(r[candidate + "_" + suffix] for r in rows) if valid else None
    return {"comparison": comparison, "role": role, "baseline": baseline, "candidate": candidate,
            "endpoint": endpoint, "level2": int(group), "all_areas": len(all_rows),
            "eligible_areas": len(rows), "degenerate_areas": failed,
            "status": "NO_OBSERVED_WEIGHT" if not rows else "PREDICTION_DEGENERACY" if failed else "DESCRIPTIVE",
            "baseline_error": b, "candidate_error": c, "gain": b - c if valid else None}


def comparison_summary_expected(areas, endpoint, baseline, candidate):
    rows = eligible_rows(areas, endpoint)
    groups = sorted({r["level2"] for r in rows})
    values = [comparison_group_expected(areas, endpoint, g, "", "", baseline, candidate) for g in groups]
    failed = sum(r["degenerate_areas"] for r in values)
    out = {"status": "NO_OBSERVED_WEIGHT" if not rows else "PREDICTION_DEGENERACY" if failed else "DESCRIPTIVE",
           "areas": len(rows), "groups": len(groups), "degenerate_areas": failed,
           "baseline_error": None, "candidate_error": None, "gain": None,
           "relative_error_reduction": None, "positive_groups": None,
           "leave_one_group_gain_range": None, "p_value": None, "confidence_interval": None}
    if rows and not failed:
        b, c = mean(r["baseline_error"] for r in values), mean(r["candidate_error"] for r in values)
        gains = [r["gain"] for r in values]
        deleted = [mean(gains[:i] + gains[i + 1:]) for i in range(len(gains))] if len(gains) > 1 else []
        out.update(baseline_error=b, candidate_error=c, gain=mean(gains),
                   relative_error_reduction=(b - c) / b if b > 0 else None,
                   positive_groups=sum(g > 0 for g in gains),
                   leave_one_group_gain_range=[min(deleted), max(deleted)] if deleted else None)
    return out


def decomposition_model_expected(areas, kind, group, stratum, model):
    all_rows = [r for r in areas if r["level2"] == group]
    rows = [r for r in all_rows if stratum == "all"
            or (r["observed_mass"] == 0 if stratum == "observed_roster_empty" else r["observed_mass"] > 0)]
    total = math.fsum(r[model + "_" + kind + "_species_MSE"] for r in rows)
    return {"kind": kind, "level2": int(group), "stratum": stratum, "model": model,
            "stratum_areas": len(rows), "group_all_areas": len(all_rows),
            "contribution": total / len(all_rows), "conditional_group_mse": total / len(rows) if rows else None}


def verify(atlas_path, prior_path, result_directory, report_path=None):
    directory = Path(result_directory)
    require((directory / "result.json").is_file(), "main result required before independent replay")
    d = derive(atlas_path, prior_path)
    main = json.loads((directory / "result.json").read_text())
    audit = Audit()
    files_checked = {"result.json"}

    def check_table(name, keys, expected_rows):
        files_checked.add(name)
        actual = read_output_table(directory, name, keys)
        expected = {tuple(str(row[k]) for k in keys): row for row in expected_rows}
        require(len(expected) == len(expected_rows), "duplicate independent expected row: " + name)
        require(set(actual) == set(expected), "table key support differs: " + name)
        for key, row in expected.items():
            audit.check(actual[key], row, name + "." + ":".join(key))
        return actual

    def document(name):
        files_checked.add(name)
        return json.loads((directory / name).read_text())

    roster, wing, source, taxa = d["roster"], d["wing"], d["source_rows"], d["taxa"]
    by_area = {row["area"]: row for row in d["areas"]}
    all_groups = sorted({row["level2"] for row in d["areas"]})
    source_by_area = {name: [row for row in source if row["area"] == name] for name in by_area}
    all_names = sorted({r["bat"] for r in source})

    scales = []
    for axis, value in d["scales"].items():
        scales.append({"trait": axis, "transform": "natural_log", "n": 264,
                       "mean": value["mean_log"], "population_sd": value["sd_log"], "ddof": 0})
    check_table("wing_standardization.csv", ("trait",), scales)
    for scale in scales:
        rows = [row for row in main["trait_scale"] if row["trait"] == scale["trait"]]
        require(len(rows) == 1, "JSON trait-scale row unique")
        audit.check(rows[0], scale, "result.trait_scale." + scale["trait"])
    traits = []
    for name in d["scaling_taxa"]:
        row = {"key": name, "species": taxa[name]["species"], "family": taxa[name]["family"],
               "genus": taxa[name]["genus"], "in_fruit_full_cohort": name in all_names,
               "in_composition_roster": name in roster, "in_wing_roster": name in wing}
        for axis in AXES:
            row[axis] = float(taxa[name][axis])
            row["log_" + axis] = math.log(row[axis])
            row["z_" + axis] = d["z"][name][axis]
        traits.append(row)
    check_table("wing_trait_rows.csv", ("key",), traits)
    distances = []
    for name in wing:
        distances.append({"bat": name, **{other: mean((d["z"][name][axis] - d["z"][other][axis]) ** 2
                                                    for axis in AXES) for other in wing}})
    check_table("wing_distance_matrix.csv", ("bat",), distances)
    check_table("fruit_roster.csv", ("key",),
                [{"key": name, "composition_roster": name in roster, "wing_roster": name in wing} for name in all_names])

    projection = []
    for label, names in (("available_full_cohort_variable_roster", all_names),
                         ("composition_fixed12", roster), ("wing_fixed8", wing)):
        for model in MODELS:
            values = [row[model] for row in source if row["bat"] in names]
            below, above = [v for v in values if v < 0], [v for v in values if v > 1]
            projection.append({"roster": label, "model": model, "n_values": len(values),
                               "below_zero_count": len(below), "above_one_count": len(above),
                               "below_zero_fraction": len(below) / len(values), "above_one_fraction": len(above) / len(values),
                               "added_at_lower_bound": -math.fsum(below),
                               "removed_at_upper_bound": math.fsum(v - 1 for v in above),
                               "raw_min": min(values), "raw_max": max(values)})
    check_table("projection_audit.csv", ("roster", "model"), projection)
    for expected in projection:
        rows = [r for r in main["projection_audit"] if r["roster"] == expected["roster"] and r["model"] == expected["model"]]
        require(len(rows) == 1, "JSON projection unique row")
        audit.check(rows[0], expected, "result.projection." + expected["roster"] + ":" + expected["model"])

    processed = []
    for raw in source:
        area, name = raw["area"], raw["bat"]
        expected = {"area": area, "bat": name, "level2": int(raw["level2"]),
                    "mapped_fraction": raw["mapped_fraction"], "composition_roster": name in roster,
                    "wing_roster": name in wing,
                    "strict_food_fraction": float(raw["strict_food_fraction"]),
                    "shared_food_fraction": float(raw["shared_food_fraction"])}
        for model in MODELS:
            projected = min(1.0, max(0.0, raw[model]))
            expected[model] = raw[model]
            expected[model + "_projected"] = projected
            expected[model + "_raw_squared_error"] = (raw[model] - raw["mapped_fraction"]) ** 2
            expected[model + "_projected_squared_error"] = (projected - raw["mapped_fraction"]) ** 2
        for label, names, suffix in (("composition", roster, "_mass"), ("wing", wing, "_wing_mass")):
            for model in ("observed", *MODELS):
                value = raw["mapped_fraction"] if model == "observed" else expected[model + "_projected"]
                total = by_area[area][model + suffix]
                expected[label + "_p_" + model] = value / total if name in names and total > 0 else None
        processed.append(expected)
    check_table("processed_forecasts.csv.gz", ("area", "bat"), processed)

    area_expected = []
    coverage = []
    for name, values in by_area.items():
        full = source_by_area[name]
        row = {"area": name, "level2": int(values["level2"]), "composition_species": 12, "wing_species": 8,
               "available_full_species": len(full), "full14_complete": len(full) == 14,
               "composition_positive_observed_species": values["observed_present_species"],
               "wing_positive_observed_species": values["observed_present_wing_species"],
               "composition_observed_empty": values["observed_mass"] == 0,
               "wing_observed_empty": values["observed_wing_mass"] == 0}
        for model in ("observed", *MODELS):
            cm, wm = values[model + "_mass"], values[model + "_wing_mass"]
            row["composition_mass_" + model] = cm
            row["wing_mass_" + model] = wm
            row["wing_Q_" + model] = values[model + "_Q"]
            full_mass = (math.fsum(r["mapped_fraction"] if model == "observed" else min(1.0, max(0.0, r[model]))
                                   for r in full) if len(full) == 14 else None)
            coverage.append({"area": name, "level2": int(values["level2"]), "weights": model,
                             "wing_mass": wm, "composition12_mass": cm,
                             "wing_fraction_of_composition12_mass": wm / cm if cm > 0 else None,
                             "full14_complete": len(full) == 14, "full14_mass": full_mass,
                             "wing_fraction_of_full14_mass": wm / full_mass if full_mass is not None and full_mass > 0 else None})
        for model in MODELS:
            row["composition_mass_raw_" + model] = values[model + "_raw_mass"]
            row["wing_mass_raw_" + model] = values[model + "_raw_wing_mass"]
            row["mass_error_" + model] = values[model + "_mass_error"]
            row["hellinger_error_" + model] = values[model + "_composition_error"]
            row["wing_Q_error_" + model] = values[model + "_wing_Q_error"]
            row["composition_degenerate_" + model] = values["observed_mass"] > 0 and values[model + "_mass"] <= 0
            row["wing_degenerate_" + model] = values["observed_wing_mass"] > 0 and values[model + "_wing_mass"] <= 0
            for kind in ("raw", "projected"):
                row["species_mse_" + kind + "_" + model] = values[model + "_" + kind + "_species_MSE"]
        area_expected.append(row)
    check_table("area_endpoints.csv", ("area",), area_expected)
    check_table("mass_coverage.csv", ("area", "weights"), coverage)

    group_models = [group_model_expected(d["areas"], endpoint, group, model)
                    for endpoint in ENDPOINTS for group in all_groups for model in MODELS]
    check_table("group_model_errors.csv", ("endpoint", "level2", "model"), group_models)
    for endpoint in ENDPOINTS:
        for model in MODELS:
            audit.check(main["endpoint_model_summaries"][endpoint][model],
                        model_summary_expected(d["areas"], endpoint, model),
                        "result.endpoint_model_summaries." + endpoint + ":" + model)
    group_contrasts = []
    for comparison, (role, baseline, candidate) in CONTRASTS.items():
        audit.check(main["comparisons"][comparison], {"role": role, "baseline": baseline, "candidate": candidate},
                    "result.comparison." + comparison)
        for endpoint in ENDPOINTS:
            group_contrasts.extend(comparison_group_expected(d["areas"], endpoint, g, comparison, role, baseline, candidate)
                                   for g in all_groups)
            audit.check(main["comparisons"][comparison]["endpoint_summaries"][endpoint],
                        comparison_summary_expected(d["areas"], endpoint, baseline, candidate),
                        "result.comparison_summary." + comparison + ":" + endpoint)
    check_table("group_contrasts.csv", ("comparison", "endpoint", "level2"), group_contrasts)

    strata = ("all", "observed_roster_empty", "observed_roster_nonempty")
    model_decomp = [decomposition_model_expected(d["areas"], kind, group, stratum, model)
                    for kind in ("raw", "projected") for group in all_groups for stratum in strata for model in MODELS]
    check_table("zero_nonzero_model_mse.csv", ("kind", "level2", "stratum", "model"), model_decomp)
    indexed_decomp = {(r["kind"], str(r["level2"]), r["stratum"], r["model"]): r for r in model_decomp}
    contrast_decomp = []
    for comparison, (role, baseline, candidate) in CONTRASTS.items():
        for kind in ("raw", "projected"):
            aggregate = {}
            for stratum in strata:
                br = [indexed_decomp[(kind, g, stratum, baseline)] for g in all_groups]
                cr = [indexed_decomp[(kind, g, stratum, candidate)] for g in all_groups]
                b, c = mean(r["contribution"] for r in br), mean(r["contribution"] for r in cr)
                aggregate[stratum] = {"baseline_contribution": b, "candidate_contribution": c, "gain_contribution": b - c}
                for group, bs, cs in zip(all_groups, br, cr):
                    contrast_decomp.append({"comparison": comparison, "role": role, "baseline": baseline, "candidate": candidate,
                                           "kind": kind, "level2": int(group), "stratum": stratum,
                                           "stratum_areas": bs["stratum_areas"], "group_all_areas": bs["group_all_areas"],
                                           "baseline_contribution": bs["contribution"], "candidate_contribution": cs["contribution"],
                                           "gain_contribution": bs["contribution"] - cs["contribution"],
                                           "baseline_conditional_group_mse": bs["conditional_group_mse"],
                                           "candidate_conditional_group_mse": cs["conditional_group_mse"]})
            total = aggregate["all"]["gain_contribution"]
            for stratum in strata:
                aggregate[stratum]["gain_share_of_total"] = aggregate[stratum]["gain_contribution"] / total if total != 0 else None
            for field in ("baseline_contribution", "candidate_contribution", "gain_contribution"):
                audit.check(aggregate["all"][field], aggregate["observed_roster_empty"][field] + aggregate["observed_roster_nonempty"][field],
                            "independent additive closure:" + comparison + ":" + kind + ":" + field)
            audit.check(main["comparisons"][comparison]["species_mse_decomposition"][kind]["strata"], aggregate,
                        "result.decomposition." + comparison + ":" + kind)
            require(main["comparisons"][comparison]["species_mse_decomposition"][kind]["additivity_abs_error"] < 1e-11,
                    "reported additive error tolerance")
    check_table("zero_nonzero_contrasts.csv", ("comparison", "kind", "level2", "stratum"), contrast_decomp)

    # Replay all prior CF/CFR area values, model outputs and their equal-group summaries.
    old_areas = {r["area"]: r for r in read_csv_bytes(d["prior_members"]["area_endpoints.csv"])}
    for row in area_expected:
        expected = {k: v for k, v in row.items() if k in old_areas[row["area"]]}
        audit.check(old_areas[row["area"]], expected, "immutable B60C area replay." + row["area"])
    old_processed = {(r["area"], r["bat"]): r for r in read_csv_bytes(d["prior_members"]["processed_forecasts.csv.gz"], True)}
    for row in processed:
        old = old_processed[(row["area"], row["bat"])]
        audit.check(old, {k: v for k, v in row.items() if k in old}, "immutable B60C forecast replay." + row["area"] + ":" + row["bat"])
    old_groups = {(r["endpoint"], r["level2"]): r for r in read_csv_bytes(d["prior_members"]["group_errors.csv"])}
    for endpoint in ENDPOINTS:
        summary = comparison_summary_expected(d["areas"], endpoint, "CF", "CFR")
        renamed = {("CF_error" if k == "baseline_error" else "CFR_error" if k == "candidate_error" else k): v for k, v in summary.items()}
        audit.check(d["prior_result"]["endpoint_summaries"][endpoint], renamed, "immutable B60C summary." + endpoint)
        for group in all_groups:
            expected = comparison_group_expected(d["areas"], endpoint, group, "", "", "CF", "CFR")
            expected = {("CF_error" if k == "baseline_error" else "CFR_error" if k == "candidate_error" else k): v
                        for k, v in expected.items() if k not in ("comparison", "role", "baseline", "candidate")}
            audit.check(old_groups[(endpoint, group)], expected, "immutable B60C group replay." + endpoint + ":" + group)

    # Metadata adapters below are deliberately separate from the independent arithmetic.
    verify_metadata(directory, main, d, audit, document)
    manifest = document("output_manifest.json")
    for name, expected in manifest["files_sha256"].items():
        require((directory / name).is_file() and digest((directory / name).read_bytes()) == expected,
                "B60D output manifest hash: " + name)
    report = {"stage": "B60D", "status": "PASS", "primary_transfer_status": "SUPPORT_STOP",
              "independent_implementation": "Python standard-library scalar pair sums; no main-module import",
              "source_atlas_sha256": ZIP_SHA, "source_B60C_zip_sha256": B60C_SHA,
              "main_result_sha256": digest((directory / "result.json").read_bytes()),
              "independent_code_sha256": digest(Path(__file__).read_bytes()),
              "checked_values": audit.checked_values, "checked_numeric_values": audit.numeric_values,
              "max_abs_error": audit.max_abs_error, "max_abs_error_context": audit.max_abs_error_context,
              "max_relative_scale_error": audit.max_relative_scale_error,
              "maximum_scalar_pair_variance_identity_error": d["maximum_identity_error"],
              "absolute_tolerance": 1e-11, "relative_tolerance": 1e-11,
              "output_manifest_hashes_verified": len(manifest["files_sha256"]), "B60C_manifest_hashes_verified": 17,
              "area_rows_verified": len(area_expected), "group_model_rows_verified": len(group_models),
              "group_comparison_rows_verified": len(group_contrasts), "decomposition_model_rows_verified": len(model_decomp),
              "decomposition_comparison_rows_verified": len(contrast_decomp), "informative_groups": d["informative_groups"],
              "all_four_models_and_two_comparisons_verified": True, "original_raw_MSE_hierarchy_verified": True,
              "B60C_area_group_summary_replayed": True, "projection_and_coverage_verified": True,
              "empty_nonempty_additivity_verified": True, "no_models_fit": True, "no_new_endpoints": True,
              "no_random_draws": True, "no_nectar_effect_scores": True, "verified_output_files": sorted(files_checked)}
    if report_path:
        Path(report_path).write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")
    return report


def verify_metadata(directory, main, d, audit, document):
    audit.check(main, {"stage": "B60D", "primary_transfer_status": "SUPPORT_STOP",
                       "primary_transfer_adopted": False, "all_new_scores_descriptive": True,
                       "focal_comparison": "own_food_given_shared", "focal_endpoint": "regional_wing_Q_fixed8",
                       "background_is_all_regional_flora": False, "shared_union_includes_focal_species": True,
                       "shared_union_not_rebuilt_for_fixed_rosters": True,
                       "species_coverage": {"wing_of_composition_roster": 8 / 12, "wing_of_original_fruit_cohort": 8 / 14},
                       "claim_limits": {"independent_resource_identity_or_causality": False,
                           "local_coexistence_or_mean_cell_FD": False, "abundance_weighted_FD": False,
                           "measured_vertical_use": False, "independent_FHD_effect": False,
                           "independent_new_validation_data": False, "nectar_effect_scored": False,
                           "fruit_nectar_comparison": False, "B60A_or_B60B_rescue": False,
                           "equal_realized_model_complexity_claim": False}}, "result metadata")
    expected_support = {"fruit": support_expected(d["source_rows"], d["roster"], d["wing"], d["taxa"]),
                        "minimum_informative_geographic_groups": 8, "primary_status_before_scores": "SUPPORT_STOP",
                        "b60c_support_unchanged": True}
    audit.check(document("support_census.json"), expected_support, "support_census")
    audit.check(main["support"], expected_support, "result.support")
    audit.check(d["prior_result"]["support"]["fruit"], expected_support["fruit"], "B60C support unchanged")
    require(len(d["informative_groups"]) < 8, "broad support stop remains necessary")
    for area in {r["area"] for r in d["source_rows"]}:
        shared = {float(r["shared_food_fraction"]) for r in d["source_rows"] if r["area"] == area}
        require(len(shared) == 1 and all(0 <= value <= 1 for value in shared), "original common shared fraction: " + area)
    receipts = document("source_receipts.json")
    expected_receipts = {"atlas_artifact_id": 15977111477, "atlas_archive_bytes": 41876971,
                         "atlas_archive_sha256": ZIP_SHA, "atlas_members": MEMBER_SHA,
                         "b60c_artifact_id": 15986602221, "b60c_archive_bytes": 124417,
                         "b60c_archive_sha256": B60C_SHA, "b60c_result_sha256": B60C_RESULT_SHA,
                         "b60c_manifest_entries_verified": 17, "zip_crc": "PASS",
                         "b58h_artifact_id": 15972125669,
                         "b58h_archive_sha256": "ce6cabe2e7815b7575196962d7950d57d8e4c3a196609c022902b8aa31b6f937",
                         "protocol_commit": "e21685e95c50f134d6677264ab67fc2b9a72b03a",
                         "protocol_sha256": "aa8d71694b536c8863ff7de18b278e7ae129b109d201fddbce8ed924a0de080a",
                         "shared_union_definition_preserved": True}
    audit.check(receipts, expected_receipts, "source_receipts")
    audit.check(main["source_receipts"], receipts, "result.source_receipts")
    require(digest((directory / "PROTOCOL.md").read_bytes()) == expected_receipts["protocol_sha256"], "archived protocol receipt")
    require(digest((directory / "stage_b60d_shared_food_conditional_transfer.py").read_bytes()) == receipts["analysis_sha256"],
            "archived main analysis receipt")
    original = document("original_raw_mse_replay.json")
    audit.check(original, {"status": "PASS", "groups": 11, "species_fold_pairs": 152}, "original_raw_mse_replay")
    for model, value in d["original_mse"].items():
        if model in ("CF", "CFR"):
            expected = d["prior_result"]["original_raw_mse_replay"]["fruit"][model + "_expected"]
            tolerance = 1e-10
            precision = "full stored precision"
            for row in d["source_rows"]:
                audit.check(row[model + "_loss"], (row[model] - row["mapped_fraction"]) ** 2,
                            "original saved raw loss:" + row["area"] + ":" + row["bat"] + ":" + model)
        else:
            expected = {"CF_background": .063491657, "CF_both_R_background": .055018627}[model]
            tolerance = 5.00001e-10
            precision = "published nine-decimal rounding"
        recorded = original["models"][model]
        audit.check(recorded, {"MSE": value, "expected": expected,
                               "abs_error": abs(value - expected), "reference_precision": precision},
                    "original_raw_mse_replay." + model)
        require(recorded["tolerance"] <= tolerance and recorded["abs_error"] <= recorded["tolerance"],
                "original MSE tolerance " + model)
    audit.check(main["original_raw_mse_replay"], original, "result.original_raw_mse_replay")
    replay = document("b60c_replay.json")
    audit.check(replay, {"status": "PASS", "reference_result_sha256": B60C_RESULT_SHA,
                         "exact_original_input_keys_and_values": True}, "b60c_replay")
    require(replay["max_abs_error"] <= 1e-11 and replay["absolute_tolerance"] <= 1e-11,
            "recorded prior replay tolerance")
    for endpoint in ENDPOINTS:
        summary = comparison_summary_expected(d["areas"], endpoint, "CF", "CFR")
        expected = {("CF_error" if k == "baseline_error" else "CFR_error" if k == "candidate_error" else k): v
                    for k, v in summary.items()}
        audit.check(replay["endpoint_summaries"][endpoint], expected, "b60c_replay.summary." + endpoint)
    audit.check(main["b60c_replay"], replay, "result.b60c_replay")
    checks = document("numerical_checks.json")
    audit.check(checks, {"status": "PASS", "source_hashes": "PASS", "original_raw_mse": "PASS", "b60c_replay": "PASS",
                         "fixed_12_species_by_58_area_rows": 696, "fixed_8_wing_species_by_58_area_rows": 464,
                         "no_models_fit": True, "no_random_draws": True, "shared_union_not_rebuilt": True}, "numerical_checks")
    for key in ("max_pair_variance_Q_abs_error", "max_decomposition_abs_error", "max_b60c_replay_abs_error"):
        require(checks[key] <= 1e-11, "main numerical audit tolerance: " + key)
    audit.check(main["checks"], checks, "result.checks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atlas_zip")
    parser.add_argument("b60c_zip")
    parser.add_argument("result_directory")
    parser.add_argument("--report")
    args = parser.parse_args()
    print(json.dumps(verify(args.atlas_zip, args.b60c_zip, args.result_directory, args.report),
                     indent=2, sort_keys=True, allow_nan=False))


