"""Independent scalar replay of the frozen B60C fixed-forecast benchmark.

Reads the immutable B58V source ZIP and the main result directory.  It does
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
    "nectar_secondary_held_area_forecasts.csv.gz": "b7df0d68116970a40f189ac7559094d624ad68e080b2449951551c9a66acf8a1",
    "source_taxon_catalogue.csv": "4910d33494074ad57734932f1e2d901a7bd82721d9ea3e751515a0074989ba3c",
    "result.json": "2bbca223bae655da275078ab4d1c9dfdca0831d2afdd585b14e887144c0eb802",
}
MODELS = ("CF", "CFR")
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
    for tag, member in (("fruit", "fruit_held_area_forecasts.csv.gz"),
                        ("nectar_secondary", "nectar_secondary_held_area_forecasts.csv.gz")):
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


def derive(source_path):
    taxa, forecasts, source_result = load_source(source_path)
    complete, scales, z = scalar_scale(taxa)
    original = {}
    for tag, rows in forecasts.items():
        original[tag] = {}
        for model in MODELS:
            value = old_hierarchical_mse(rows, model)
            reference = source_result["resource"][tag][model + "_MSE"]
            require(math.isclose(value, reference, rel_tol=1e-12, abs_tol=1e-12),
                    "original B58H hierarchy replay failed")
            original[tag][model] = value

    rosters = {tag: fixed_roster(rows) for tag, rows in forecasts.items()}
    require(len(rosters["fruit"]) == 12 and len(rosters["nectar_secondary"]) == 7,
            "fixed species roster census changed")
    wing_rosters = {tag: [name for name in roster if name in z]
                    for tag, roster in rosters.items()}
    require(len(wing_rosters["fruit"]) == 8 and len(wing_rosters["nectar_secondary"]) == 5,
            "complete wing roster census changed")
    fruit = forecasts["fruit"]
    roster, wing = rosters["fruit"], wing_rosters["fruit"]
    lookup = {(row["area"], row["bat"]): row for row in fruit}
    areas = sorted({row["area"] for row in fruit})
    require(len(areas) == 58, "fruit area census changed")
    groups = {row["area"]: row["level2"] for row in fruit}
    expected_areas = []
    processed = []
    maximum_identity_error = 0.0
    for area in areas:
        area_rows = [lookup[(area, name)] for name in roster]
        weights = {"observed": [row["mapped_fraction"] for row in area_rows]}
        for model in MODELS:
            weights[model] = [min(1.0, max(0.0, row[model])) for row in area_rows]
        record = {"area": area, "level2": groups[area]}
        wing_indices = [roster.index(name) for name in wing]
        wing_weights = {model: [values[i] for i in wing_indices] for model, values in weights.items()}
        for model, values in weights.items():
            record[model + "_mass"] = math.fsum(values)
            record[model + "_wing_mass"] = math.fsum(wing_weights[model])
            record[model + "_wing_coverage"] = (record[model + "_wing_mass"] / record[model + "_mass"]
                                                   if record[model + "_mass"] > 0 else None)
            q, identity_error = rao_scalar(wing, wing_weights[model], z)
            record[model + "_Q"] = q
            maximum_identity_error = max(maximum_identity_error, identity_error or 0.0)
        record["observed_present_species"] = sum(value > 0 for value in weights["observed"])
        record["observed_present_wing_species"] = sum(value > 0 for value in wing_weights["observed"])
        record["informative_wing"] = (record["observed_present_wing_species"] >= 2
                                        and (record["observed_Q"] or 0) > 0)
        for model in MODELS:
            record[model + "_raw_mass"] = math.fsum(row[model] for row in area_rows)
            record[model + "_mass_error"] = (record[model + "_mass"] - record["observed_mass"]) ** 2
            record[model + "_composition_error"] = hellinger_scalar(weights["observed"], weights[model])
            q = record[model + "_Q"]
            observed_q = record["observed_Q"]
            record[model + "_wing_Q_error"] = (q - observed_q) ** 2 if q is not None and observed_q is not None else None
            record[model + "_raw_species_MSE"] = mean((row[model] - row["mapped_fraction"]) ** 2 for row in area_rows)
            record[model + "_projected_species_MSE"] = mean((prediction - row["mapped_fraction"]) ** 2
                                                            for row, prediction in zip(area_rows, weights[model]))
        for i, row in enumerate(area_rows):
            processed.append({"bat": row["bat"], "area": area, "level2": groups[area],
                              "mapped_fraction": row["mapped_fraction"], "wing_complete": row["bat"] in wing,
                              "CF": row["CF"], "CFR": row["CFR"],
                              "CF_projected": weights["CF"][i], "CFR_projected": weights["CFR"][i]})
        expected_areas.append(record)

    expected_groups = []
    summaries = {}
    for endpoint, suffix, observed_mass in (("mapped_mass", "mass_error", None),
                                            ("composition_hellinger", "composition_error", "observed_mass"),
                                            ("wing_rao_q", "wing_Q_error", "observed_wing_mass")):
        eligible = [row for row in expected_areas if observed_mass is None or row[observed_mass] > 0]
        bad = [row["area"] for row in eligible if any(row[model + "_" + suffix] is None for model in MODELS)]
        endpoint_groups = []
        for group in sorted({row["level2"] for row in eligible}):
            kept = [row for row in eligible if row["level2"] == group]
            row = {"endpoint": endpoint, "level2": group, "areas": len(kept)}
            failed = any(item[model + "_" + suffix] is None for item in kept for model in MODELS)
            for model in MODELS:
                values = [item[model + "_" + suffix] for item in kept]
                row[model] = mean(values) if not failed else None
            row["gain"] = row["CF"] - row["CFR"] if all(row[m] is not None for m in MODELS) else None
            endpoint_groups.append(row)
        expected_groups.extend(endpoint_groups)
        summary = {"areas": len(eligible), "groups": len(endpoint_groups), "degenerate_areas": bad}
        if bad:
            summary.update({"status": "PREDICTION_DEGENERACY", "CF": None, "CFR": None,
                            "gain": None, "relative_error_reduction": None,
                            "positive_groups": None, "leave_one_group_range": None})
        else:
            cf, cfr = (mean(row[model] for row in endpoint_groups) for model in MODELS)
            gains = [row["gain"] for row in endpoint_groups]
            leave_one = [mean(gains[:i] + gains[i + 1:]) for i in range(len(gains))] if len(gains) > 1 else []
            summary.update({"status": "DESCRIPTIVE_ONLY", "CF": cf, "CFR": cfr, "gain": cf - cfr,
                            "relative_error_reduction": (cf - cfr) / cf if cf > 0 else None,
                            "positive_groups": sum(gain > 0 for gain in gains),
                            "leave_one_group_range": [min(leave_one), max(leave_one)] if leave_one else None})
        summaries[endpoint] = summary

    decomposition = []
    all_groups = sorted(set(groups.values()))
    require(len(all_groups) == 11, "fruit held-group census changed")
    for processing in ("raw", "projected"):
        for stratum in ("all", "empty", "nonempty"):
            entry = {"processing": processing, "stratum": stratum}
            for model in MODELS:
                contributions = []
                for group in all_groups:
                    held = [row for row in expected_areas if row["level2"] == group]
                    selected = [row for row in held if stratum == "all"
                                or (row["observed_mass"] == 0 if stratum == "empty" else row["observed_mass"] > 0)]
                    contributions.append(math.fsum(row[model + "_" + processing + "_species_MSE"] for row in selected) / len(held))
                entry[model] = mean(contributions)
            entry["gain"] = entry["CF"] - entry["CFR"]
            decomposition.append(entry)
    informative_groups = sorted({row["level2"] for row in expected_areas if row["informative_wing"]})
    require(informative_groups == ["79", "80", "82", "83", "84", "85"], "informative wing support changed")
    return {"original_mse": original, "rosters": rosters, "wing_rosters": wing_rosters,
            "scaling_taxa": complete, "scales": scales, "z": z, "areas": expected_areas,
            "groups": expected_groups, "summaries": summaries, "processed": processed,
            "decomposition": decomposition, "maximum_variance_identity_error": maximum_identity_error,
            "source_forecasts": forecasts, "catalogue": taxa,
            "informative_groups": informative_groups}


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


def verify(source_path, result_directory, report_path=None):
    directory = Path(result_directory)
    require((directory / "result.json").is_file(), "main result required before independent replay")
    derived = derive(source_path)
    main = json.loads((directory / "result.json").read_text())
    audit = Audit()
    files_checked = set()

    def table(name, keys):
        files_checked.add(name)
        return read_output_table(directory, name, keys)

    def document(name):
        files_checked.add(name)
        return json.loads((directory / name).read_text())

    audit.check(main, {"stage": "B60C", "primary_transfer_status": "SUPPORT_STOP",
                       "primary_transfer_adopted": False, "all_new_scores_descriptive": True,
                       "focal_endpoint": "regional_wing_Q_fixed8",
                       "claim_limits": {"local_coexistence_or_mean_cell_FD": False,
                           "abundance_weighted_FD": False, "measured_vertical_use": False,
                           "independent_FHD_effect": False, "resource_identity_or_causal_mechanism": False,
                           "independent_new_validation_data": False, "nectar_effect_scored": False,
                           "fruit_nectar_comparison": False, "B60A_or_B60B_rescue": False}}, "result")
    files_checked.add("result.json")
    support = document("support_census.json")
    expected_support = {"fruit": support_expected(derived["source_forecasts"]["fruit"],
                                                  derived["rosters"]["fruit"], derived["wing_rosters"]["fruit"], derived["catalogue"]),
                        "nectar_secondary_support_only": support_expected(derived["source_forecasts"]["nectar_secondary"],
                                                  derived["rosters"]["nectar_secondary"], derived["wing_rosters"]["nectar_secondary"], derived["catalogue"]),
                        "minimum_informative_geographic_groups": 8, "primary_status_before_scores": "SUPPORT_STOP"}
    audit.check(support, expected_support, "support_census")
    audit.check(main["support"], expected_support, "result.support")
    audit.check(main["species_coverage"], {"wing_of_composition_roster": 8 / 12, "wing_of_full_fruit_cohort": 8 / 14}, "species_coverage")

    receipts = document("source_receipts.json")
    audit.check(receipts, {"archive_artifact_id": 15977111477, "archive_bytes": 41876971,
                          "archive_sha256": ZIP_SHA, "members": MEMBER_SHA, "zip_crc": "PASS",
                          "b58h_artifact_id": 15972125669,
                          "b58h_archive_sha256": "ce6cabe2e7815b7575196962d7950d57d8e4c3a196609c022902b8aa31b6f937"}, "source_receipts")
    audit.check(main["source_receipts"], receipts, "result.source_receipts")
    original = document("original_raw_mse_replay.json")
    for tag, models in derived["original_mse"].items():
        source_rows = derived["source_forecasts"][tag]
        expected = {"status": "PASS", "groups": len({row["level2"] for row in source_rows}),
                    "species_fold_pairs": len({(row["bat"], row["level2"]) for row in source_rows})}
        for model, value in models.items():
            expected[model + "_MSE"] = value
            expected[model + "_expected"] = value
            for row in source_rows:
                audit.check(row[model + "_loss"], (row[model] - row["mapped_fraction"]) ** 2,
                            "immutable saved row loss:" + tag + ":" + row["area"] + ":" + row["bat"] + ":" + model)
        audit.check(original[tag], expected, "original_raw_mse_replay." + tag)
        audit.check(main["original_raw_mse_replay"][tag], expected, "result.original_raw_mse_replay." + tag)

    roster = derived["rosters"]["fruit"]
    wing = derived["wing_rosters"]["fruit"]
    all_fruit = derived["source_forecasts"]["fruit"]
    all_names = sorted({row["bat"] for row in all_fruit})
    scales = table("wing_standardization.csv", ("trait",))
    require(set(scales) == {(axis,) for axis in AXES}, "unexpected trait standardization rows")
    for axis, scale in derived["scales"].items():
        expected = {"trait": axis, "transform": "natural_log", "n": scale["n"],
                    "mean": scale["mean_log"], "population_sd": scale["sd_log"], "ddof": 0}
        audit.check(scales[(axis,)], expected, "wing_standardization." + axis)
        matching = [row for row in main["trait_scale"] if row["trait"] == axis]
        require(len(matching) == 1, "unique JSON trait scale")
        audit.check(matching[0], expected, "result.trait_scale." + axis)
    trait_rows = table("wing_trait_rows.csv", ("key",))
    require(set(trait_rows) == {(name,) for name in derived["scaling_taxa"]}, "trait scaling population differs")
    for name in derived["scaling_taxa"]:
        source = derived["catalogue"][name]
        expected = {"species": source["species"], "family": source["family"], "genus": source["genus"],
                    "in_fruit_full_cohort": name in all_names, "in_composition_roster": name in roster,
                    "in_wing_roster": name in wing}
        for axis in AXES:
            expected[axis] = float(source[axis])
            expected["log_" + axis] = math.log(float(source[axis]))
            expected["z_" + axis] = derived["z"][name][axis]
        audit.check(trait_rows[(name,)], expected, "wing_trait_rows." + name)
    distance_rows = table("wing_distance_matrix.csv", ("bat",))
    require(set(distance_rows) == {(name,) for name in wing}, "wing distance roster differs")
    for name in wing:
        for other in wing:
            expected = mean((derived["z"][name][axis] - derived["z"][other][axis]) ** 2 for axis in AXES)
            audit.check(distance_rows[(name,)][other], expected, "wing_distance." + name + ":" + other)
    roster_rows = table("fruit_roster.csv", ("key",))
    require(set(roster_rows) == {(name,) for name in all_names}, "full fruit roster differs")
    for name in all_names:
        audit.check(roster_rows[(name,)], {"composition_roster": name in roster, "wing_roster": name in wing}, "fruit_roster." + name)

    projection = table("projection_audit.csv", ("roster", "model"))
    require(len(projection) == 6, "projection audit must contain six rows")
    projection_expected = []
    for label, names in (("available_full_cohort_variable_roster", all_names),
                         ("composition_fixed12", roster), ("wing_fixed8", wing)):
        for model in MODELS:
            values = [row[model] for row in all_fruit if row["bat"] in names]
            below, above = [v for v in values if v < 0], [v for v in values if v > 1]
            expected = {"roster": label, "model": model, "n_values": len(values),
                        "below_zero_count": len(below), "above_one_count": len(above),
                        "below_zero_fraction": len(below) / len(values), "above_one_fraction": len(above) / len(values),
                        "added_at_lower_bound": -math.fsum(below),
                        "removed_at_upper_bound": math.fsum(value - 1 for value in above),
                        "raw_min": min(values), "raw_max": max(values)}
            audit.check(projection[(label, model)], expected, "projection_audit." + label + ":" + model)
            matching = [row for row in main["projection_audit"] if row["roster"] == label and row["model"] == model]
            require(len(matching) == 1, "unique JSON projection row")
            audit.check(matching[0], expected, "result.projection_audit." + label + ":" + model)
            projection_expected.append(expected)

    by_area = {row["area"]: row for row in derived["areas"]}
    source_by_area = {}
    for row in all_fruit:
        source_by_area.setdefault(row["area"], []).append(row)
    processed = table("processed_forecasts.csv.gz", ("area", "bat"))
    require(set(processed) == {(row["area"], row["bat"]) for row in all_fruit}, "processed forecast support mismatch")
    for source in all_fruit:
        area, name = source["area"], source["bat"]
        expected = {"level2": int(source["level2"]), "mapped_fraction": source["mapped_fraction"],
                    "composition_roster": name in roster, "wing_roster": name in wing}
        for model in MODELS:
            clipped = min(1.0, max(0.0, source[model]))
            expected[model] = source[model]
            expected[model + "_projected"] = clipped
            expected[model + "_raw_squared_error"] = (source[model] - source["mapped_fraction"]) ** 2
            expected[model + "_projected_squared_error"] = (clipped - source["mapped_fraction"]) ** 2
        for label, names, mass_suffix in (("composition", roster, "_mass"), ("wing", wing, "_wing_mass")):
            for model in ("observed", *MODELS):
                weight = source["mapped_fraction"] if model == "observed" else expected[model + "_projected"]
                total = by_area[area][model + mass_suffix]
                expected[label + "_p_" + model] = weight / total if name in names and total > 0 else None
        audit.check(processed[(area, name)], expected, "processed_forecasts." + area + ":" + name)

    area_rows = table("area_endpoints.csv", ("area",))
    require(set(area_rows) == {(name,) for name in by_area}, "area endpoint support mismatch")
    for area, values in by_area.items():
        full_count = len(source_by_area[area])
        expected = {"level2": int(values["level2"]), "composition_species": len(roster), "wing_species": len(wing),
                    "available_full_species": full_count, "full14_complete": full_count == 14,
                    "composition_positive_observed_species": values["observed_present_species"],
                    "wing_positive_observed_species": values["observed_present_wing_species"],
                    "composition_observed_empty": values["observed_mass"] == 0,
                    "wing_observed_empty": values["observed_wing_mass"] == 0}
        for model in ("observed", *MODELS):
            expected["composition_mass_" + model] = values[model + "_mass"]
            expected["wing_mass_" + model] = values[model + "_wing_mass"]
            expected["wing_Q_" + model] = values[model + "_Q"]
        for model in MODELS:
            expected["composition_mass_raw_" + model] = values[model + "_raw_mass"]
            expected["wing_mass_raw_" + model] = math.fsum(row[model] for row in source_by_area[area] if row["bat"] in wing)
            expected["mass_error_" + model] = values[model + "_mass_error"]
            expected["hellinger_error_" + model] = values[model + "_composition_error"]
            expected["wing_Q_error_" + model] = values[model + "_wing_Q_error"]
            expected["composition_degenerate_" + model] = values["observed_mass"] > 0 and values[model + "_mass"] <= 0
            expected["wing_degenerate_" + model] = values["observed_wing_mass"] > 0 and values[model + "_wing_mass"] <= 0
            for kind in ("raw", "projected"):
                expected["species_mse_" + kind + "_" + model] = values[model + "_" + kind + "_species_MSE"]
        audit.check(area_rows[(area,)], expected, "area_endpoints." + area)

    coverage = table("mass_coverage.csv", ("area", "weights"))
    require(len(coverage) == len(by_area) * 3, "mass coverage row count")
    for area, values in by_area.items():
        complete14 = len(source_by_area[area]) == 14
        for model in ("observed", *MODELS):
            total14 = (math.fsum(row["mapped_fraction"] if model == "observed" else min(1.0, max(0.0, row[model]))
                                for row in source_by_area[area]) if complete14 else None)
            expected = {"level2": int(values["level2"]), "wing_mass": values[model + "_wing_mass"],
                        "composition12_mass": values[model + "_mass"],
                        "wing_fraction_of_composition12_mass": values[model + "_wing_coverage"],
                        "full14_complete": complete14, "full14_mass": total14,
                        "wing_fraction_of_full14_mass": values[model + "_wing_mass"] / total14 if total14 is not None and total14 > 0 else None}
            audit.check(coverage[(area, model)], expected, "mass_coverage." + area + ":" + model)

    endpoint_map = {"mapped_mass_fixed12": "mapped_mass", "hellinger_composition_fixed12": "composition_hellinger",
                    "regional_wing_Q_fixed8": "wing_rao_q"}
    require(set(main["endpoint_summaries"]) == set(endpoint_map), "unexpected extra/new endpoints")
    group_rows = table("group_errors.csv", ("endpoint", "level2"))
    require(len(group_rows) == 33, "all endpoint/group combinations must be retained")
    expected_groups = {(row["endpoint"], row["level2"]): row for row in derived["groups"]}
    area_groups = sorted({row["level2"] for row in derived["areas"]})
    for main_name, local_name in endpoint_map.items():
        summary = derived["summaries"][local_name]
        expected = {"status": "PREDICTION_DEGENERACY" if summary["degenerate_areas"] else "DESCRIPTIVE",
                    "areas": summary["areas"], "groups": summary["groups"],
                    "degenerate_areas": len(summary["degenerate_areas"]), "CF_error": summary["CF"],
                    "CFR_error": summary["CFR"], "gain": summary["gain"],
                    "relative_error_reduction": summary["relative_error_reduction"],
                    "positive_groups": summary["positive_groups"],
                    "leave_one_group_gain_range": summary["leave_one_group_range"],
                    "p_value": None, "confidence_interval": None}
        audit.check(main["endpoint_summaries"][main_name], expected, "result.endpoint_summaries." + main_name)
        for group in area_groups:
            matching = [row for row in derived["areas"] if row["level2"] == group]
            value = expected_groups.get((local_name, group))
            failures = sum(area in summary["degenerate_areas"] for area in (row["area"] for row in matching))
            expected = {"all_areas": len(matching), "eligible_areas": value["areas"] if value else 0,
                        "degenerate_areas": failures,
                        "status": "NO_OBSERVED_WEIGHT" if value is None else ("PREDICTION_DEGENERACY" if failures else "DESCRIPTIVE"),
                        "CF_error": value["CF"] if value else None, "CFR_error": value["CFR"] if value else None,
                        "gain": value["gain"] if value else None}
            audit.check(group_rows[(main_name, group)], expected, "group_errors." + main_name + ":" + group)

    decomposition = table("zero_nonzero_mse_decomposition.csv", ("kind", "level2", "stratum"))
    require(len(decomposition) == 66, "decomposition must preserve all 11 group denominators")
    stratum_map = {"all": "all", "observed_roster_empty": "empty", "observed_roster_nonempty": "nonempty"}
    for kind in ("raw", "projected"):
        for group in area_groups:
            rows = [row for row in derived["areas"] if row["level2"] == group]
            for name, local in stratum_map.items():
                kept = [row for row in rows if local == "all" or (row["observed_mass"] == 0 if local == "empty" else row["observed_mass"] > 0)]
                sums = {model: math.fsum(row[model + "_" + kind + "_species_MSE"] for row in kept) for model in MODELS}
                expected = {"stratum_areas": len(kept), "group_all_areas": len(rows),
                            "CF_contribution": sums["CF"] / len(rows), "CFR_contribution": sums["CFR"] / len(rows),
                            "gain_contribution": (sums["CF"] - sums["CFR"]) / len(rows),
                            "CF_conditional_group_mse": sums["CF"] / len(kept) if kept else None,
                            "CFR_conditional_group_mse": sums["CFR"] / len(kept) if kept else None}
                audit.check(decomposition[(kind, group, name)], expected, "decomposition." + kind + ":" + group + ":" + name)
        for name, local in stratum_map.items():
            values = [row for row in derived["decomposition"] if row["processing"] == kind and row["stratum"] == local]
            require(len(values) == 1, "unique independent decomposition stratum")
            value = values[0]
            audit.check(main["fixed_roster_species_mse_decomposition"][kind]["strata"][name],
                        {"CF_contribution": value["CF"], "CFR_contribution": value["CFR"], "gain_contribution": value["gain"]},
                        "result.decomposition." + kind + ":" + name)
        totals = {row["stratum"]: row for row in derived["decomposition"] if row["processing"] == kind}
        for field in (*MODELS, "gain"):
            audit.check(totals["empty"][field] + totals["nonempty"][field], totals["all"][field], "independent additive decomposition." + kind + ":" + field)

    checks = document("numerical_checks.json")
    audit.check(checks, {"status": "PASS", "source_hashes": "PASS", "original_raw_mse": "PASS",
                        "fixed_12_species_by_58_area_rows": 696, "fixed_8_wing_species_by_58_area_rows": 464,
                        "no_models_fit": True, "no_random_draws": True}, "numerical_checks")
    for field in ("max_pair_variance_Q_abs_error", "max_decomposition_abs_error"):
        require(0 <= checks[field] <= 1e-12, "main numerical identity tolerance failed: " + field)
    audit.check(main["checks"], checks, "result.checks")
    manifest = document("output_manifest.json")
    require(manifest["stage"] == "B60C", "manifest stage")
    for name, expected_sha in manifest["files_sha256"].items():
        require(Path(name).name == name, "manifest path must be a basename")
        require(digest((directory / name).read_bytes()) == expected_sha, "output manifest hash mismatch: " + name)
    require(files_checked - {"output_manifest.json"} <= set(manifest["files_sha256"]), "verified outputs absent from main manifest")

    report = {"stage": "B60C", "status": "PASS", "independent_implementation": "Python standard-library scalar pair sums; no analysis-module import",
              "source_archive_sha256": ZIP_SHA, "independent_code_sha256": digest(Path(__file__).read_bytes()),
              "main_result_sha256": digest((directory / "result.json").read_bytes()),
              "primary_transfer_status": "SUPPORT_STOP", "informative_groups": list(map(int, derived["informative_groups"])),
              "checked_values": audit.checked_values, "checked_numeric_values": audit.numeric_values,
              "max_abs_error": audit.max_abs_error, "max_abs_error_context": audit.max_abs_error_context,
              "max_relative_scale_error": audit.max_relative_scale_error,
              "absolute_tolerance": 1e-11, "relative_tolerance": 1e-11,
              "maximum_scalar_pair_variance_identity_error": derived["maximum_variance_identity_error"],
              "verified_output_files": sorted(files_checked), "output_manifest_hashes_verified": len(manifest["files_sha256"]),
              "original_hierarchical_mse_replayed": True, "projection_audits_verified": True,
              "mass_coverage_audits_verified": True, "area_group_and_overall_scores_verified": True,
              "empty_nonempty_additive_decomposition_verified": True, "no_models_fit": True,
              "no_new_endpoints": True, "no_nectar_effect_scores": True, "no_random_draws": True}
    output = Path(report_path) if report_path is not None else directory / "b60c_independent_review.json"
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_zip", type=Path)
    parser.add_argument("result_directory", type=Path)
    parser.add_argument("--report", type=Path, default=None,
                        help="Write the audit receipt here without adding files to the result directory")
    args = parser.parse_args()
    verify(args.source_zip, args.result_directory, args.report)
