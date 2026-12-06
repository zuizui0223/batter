"""Read-only independent verification of EXT14 archived-source extraction.

No production import, fitting, resampling, or new uncertainty estimation.
Only source parsing, exact stored-value comparisons, and specified additions
and subtractions are permitted in this reader.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import statistics
import zipfile
from pathlib import Path

ARCHIVE_SHA = "21239b35813c27bc69813f263398b0e9f650f85fe17e262db934feb6471e4465"
ARCHIVE_BYTES = 50037
MEMBERS = {"result.json", "diet_only.json", "plant_family_null.csv", "plant_genus_null.csv"}
FULL_COMPONENTS = ("total", "plant", "vertebrate", "invertebrate", "unknown")
CONDITIONAL_COMPONENTS = ("total", "family", "genus_within_family", "species_within_genus")
REGIONS = ("Europe", "North_America", "East_Asia", "South_America", "Africa", "Australasia")
JOINT_STATUS = "JOINT_DRAWS_NOT_ARCHIVED"
FULL_UNITS = "F coefficient allocating log1p(mapped richness); common original total-response SD"
CONDITIONAL_UNITS = "F coefficient of known-species mean plant diet; original conditional-response SD"


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def read_json(raw):
    def reject(value):
        raise ValueError("Non-finite JSON literal: " + value)
    return json.loads(raw, parse_constant=reject)


class Audit:
    def __init__(self):
        self.checks = 0
        self.copied_numeric_values = 0
        self.max_arithmetic_error = 0.0
        self.rows = {}

    def require(self, condition, label):
        self.checks += 1
        if not condition:
            raise AssertionError(label)

    def exact_number(self, stored, source, label):
        value = float(stored)
        self.require(math.isfinite(value) and value == source, label)
        self.copied_numeric_values += 1

    def arithmetic(self, a, b, label):
        a, b = float(a), float(b)
        error = abs(a - b)
        self.max_arithmetic_error = max(self.max_arithmetic_error, error)
        self.require(math.isfinite(a) and math.isfinite(b) and error <= 1e-12, label)

    def csv(self, directory, filename):
        with (directory / filename).open(newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        self.rows[filename] = len(rows)
        return rows


def load_source(archive, audit):
    raw = archive.read_bytes()
    audit.require(len(raw) == ARCHIVE_BYTES, "Original archive byte count")
    audit.require(sha(raw) == ARCHIVE_SHA, "Original archive SHA256")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        audit.require(set(z.namelist()) == MEMBERS and len(z.namelist()) == 4, "Exact original members")
        audit.require(z.testzip() is None, "Original archive CRC")
        data = {name: z.read(name) for name in sorted(MEMBERS)}
    result = read_json(data["result.json"])
    diet = read_json(data["diet_only.json"])
    for key, value in diet.items():
        audit.require(result[key] == value, "Shared original JSON: " + key)
    audit.require(result["original_H1_H2_supported"] is False, "Original primary decision retained")
    audit.require(set(result["diet_all"]["plant_joint"]) == {"regions", "mean", "omit_region"}, "Plant joint is summary, not draw archive")
    for name in ("plant_family_null.csv", "plant_genus_null.csv"):
        rows = list(csv.DictReader(io.StringIO(data[name].decode())))
        audit.require(len(rows) == 1999, "Original separate conditional null row count: " + name)
        audit.require(set(rows[0]) == {"plant_residual"}, "Conditional null, not component bootstrap: " + name)
        audit.require(all(math.isfinite(float(row["plant_residual"])) for row in rows), "Finite original conditional null records")
    return result, {name: {"bytes": len(value), "sha256": sha(value)} for name, value in data.items()}


def association_expectations(tree, response, components):
    cells = sum(region["cells"] for region in tree["regions"].values())
    expected = {}
    for region, entry in tree["regions"].items():
        for index, component in enumerate(components):
            expected[(region, component)] = {
                "F": entry["F"][index],
                "ci95_lower": entry["ci95"][index][0],
                "ci95_upper": entry["ci95"][index][1],
                "cells": entry["cells"], "regions": 1,
                "positive_regions": None,
            }
    for component in components:
        entry = tree["mean"][response][component]
        expected[("global", component)] = {
            "F": entry["F"], "ci95_lower": entry["ci95"][0],
            "ci95_upper": entry["ci95"][1], "cells": cells,
            "regions": len(tree["regions"]), "positive_regions": entry["positive_regions"],
        }
    return expected


def check_associations(audit, output, filename, tree, response, components, source_prefix, units):
    expected = association_expectations(tree, response, components)
    rows = audit.csv(output, filename)
    keyed = {(row["scope"], row["component"]): row for row in rows}
    audit.require(len(keyed) == len(rows) and set(keyed) == set(expected), filename + ": exact keys")
    for key, values in expected.items():
        row = keyed[key]
        for field, value in values.items():
            if value is None:
                audit.require(row[field] == "", filename + ": undefined " + field)
            else:
                audit.exact_number(row[field], value, filename + ": " + str(key) + "/" + field)
        scope, component = key
        source_path = (f"result.json:{source_prefix}.mean.{response}.{component}" if scope == "global"
                       else f"result.json:{source_prefix}.regions.{scope}.F[{components.index(component)}]")
        audit.require(row["source_path"] == source_path, filename + ": exact source path")
        audit.require(row["units"] == units, filename + ": correct response units")
        audit.require(row["interval_scope"] == "original marginal pointwise 95% interval", filename + ": interval scope")
    for component in components:
        value = tree["mean"][response][component]
        index = components.index(component)
        regional = [entry["F"][index] for entry in tree["regions"].values()]
        audit.arithmetic(statistics.fmean(regional), value["F"], filename + ": original equal-window point mean")
        audit.require(sum(x > 0 for x in regional) == value["positive_regions"], filename + ": original positive-region census")
    return keyed


def source_full_points(source):
    tree = source["diet_all"]["diet"]
    result = {region: dict(zip(FULL_COMPONENTS, entry["F"])) for region, entry in tree["regions"].items()}
    result["global"] = {component: tree["mean"]["richness"][component]["F"] for component in FULL_COMPONENTS}
    return result


def source_point_label(plant, insect):
    a = 0 if plant == 0 else (1 if plant > 0 else -1)
    b = 0 if insect == 0 else (1 if insect > 0 else -1)
    if not a or not b:
        return "EXACT_ZERO_COMPONENT"
    return {(1, -1): "PLANT_POSITIVE_INVERTEBRATE_NEGATIVE", (-1, 1): "PLANT_NEGATIVE_INVERTEBRATE_POSITIVE",
            (1, 1): "BOTH_POSITIVE", (-1, -1): "BOTH_NEGATIVE"}[(a, b)]


def check_contrasts(audit, output, source, full_rows):
    rows = audit.csv(output, "trophic_point_contrasts.csv")
    actual = {row["scope"]: row for row in rows}
    expected = source_full_points(source)
    audit.require(len(rows) == 7 and len(actual) == 7 and set(actual) == set(expected), "Seven exact point-contrast keys")
    derivations = ("plant_plus_invertebrate", "plant_minus_invertebrate", "vertebrate_plus_unknown", "all_components_sum", "total_minus_component_sum")
    for scope, value in expected.items():
        row = actual[scope]
        p, i, v, u, total = [value[k] for k in ("plant", "invertebrate", "vertebrate", "unknown", "total")]
        component_sum = p + i + v + u
        point = {"plant_plus_invertebrate": p + i, "plant_minus_invertebrate": p - i,
                 "vertebrate_plus_unknown": v + u, "all_components_sum": component_sum,
                 "total_minus_component_sum": total - component_sum}
        for name, number in point.items():
            audit.arithmetic(row[name + "_F"], number, scope + ": direct original-source " + name)
            for side in ("lower", "upper"):
                audit.require(row[name + "_ci95_" + side] == "", scope + ": no derived interval " + name)
        audit.arithmetic(component_sum, total, scope + ": full source component closure")
        audit.arithmetic((p + i) + (v + u), total, scope + ": all components retained")
        for field in ("cells", "regions"):
            audit.require(row[field] == full_rows[(scope, "total")][field], scope + ": source support " + field)
        for name in ("total", "plant", "invertebrate"):
            audit.exact_number(row[name + "_F"], value[name], scope + ": source literal " + name)
        audit.require(row["sign_label"] == source_point_label(p, i), scope + ": literal sign label")
        audit.require(row["joint_direction_uncertainty"] == "" and row["uncertainty_status"] == JOINT_STATUS, scope + ": joint uncertainty undefined")
        audit.require(row["sign_label_scope"] == "literal point estimates only; not a joint-direction test", scope + ": sign interpretation")
        expected_columns = {"scope", "cells", "regions", "total_F", "plant_F", "invertebrate_F", "sign_label",
                            "joint_direction_uncertainty", "uncertainty_status", "sign_label_scope"}
        expected_columns |= {name + suffix for name in derivations for suffix in ("_F", "_ci95_lower", "_ci95_upper")}
        audit.require(set(row) == expected_columns, "Exact declared contrast columns")
    return actual


def check_support(audit, output, tree):
    rows = audit.csv(output, "conditional_support.csv")
    keyed = {row["scope"]: row for row in rows}
    audit.require(len(rows) == 6 and len(keyed) == 6 and set(keyed) == set(REGIONS), "Six exact support keys")
    for region in REGIONS:
        row = keyed[region]
        original = tree["regions_all"].get(region)
        admitted = region in tree["regions"]
        audit.require(row["source_listed"] == str(original is not None) and row["admitted"] == str(admitted), region + ": source versus admitted status")
        if original is None:
            audit.require(row["status"] == "NOT_REPORTED" and row["reason"] == "Absent from original regions_all; not a zero response", region + ": unreported is not zero")
            audit.require(row["cells"] == row["active_taxa"] == row["source_path"] == "", region + ": absent fields undefined")
        else:
            audit.require(row["status"] == original["status"] and row["reason"] == original.get("reason", ""), region + ": exact saved support status/reason")
            for field in ("cells", "active_taxa"):
                if field in original:
                    audit.exact_number(row[field], original[field], region + ": saved support " + field)
                else:
                    audit.require(row[field] == "", region + ": unarchived support " + field)
            audit.require(row["source_path"] == "result.json:conditional_plant_share.regions_all." + region, region + ": support source path")
        audit.require(row["support_note"] == "Original known richness >=5 and known coverage >=0.80 support; no new mask", region + ": original gate note")
    return keyed


def check_source_closures(audit, source):
    diet = source["diet_all"]["diet"]
    for group_name in ("plant_hierarchy", "plant_joint"):
        group = source["diet_all"][group_name]
        for region in REGIONS:
            values = group["regions"][region]["F"]
            other = diet["regions"][region]["F"]
            audit.arithmetic(sum(values[1:-1]), other[1], group_name + ": regional plant identity")
            audit.arithmetic(sum(values[1:]), other[0], group_name + ": regional total identity")
            audit.arithmetic(values[-1], sum(other[2:]), group_name + ": retained other components")
        mean = group["mean"]["richness"]
        names = list(mean)
        audit.arithmetic(sum(mean[n]["F"] for n in names[1:-1]), diet["mean"]["richness"]["plant"]["F"], group_name + ": mean plant identity")
        for index, name in enumerate(names):
            audit.arithmetic(statistics.fmean(group["regions"][r]["F"][index] for r in REGIONS), mean[name]["F"], group_name + ": original point mean")
    conditional = source["conditional_plant_share"]
    for region, values in conditional["regions"].items():
        audit.arithmetic(sum(values["F"][1:]), values["F"][0], region + ": conditional hierarchy")
    mean = conditional["mean"]["plant_share"]
    audit.arithmetic(sum(mean[k]["F"] for k in CONDITIONAL_COMPONENTS[1:]), mean["total"]["F"], "Conditional global hierarchy")
    audit.arithmetic(conditional["nulls"]["family"]["observed"][0], mean["genus_within_family"]["F"] + mean["species_within_genus"]["F"], "Saved family-null contrast definition")
    audit.arithmetic(conditional["nulls"]["genus"]["observed"][0], mean["species_within_genus"]["F"], "Saved genus-null contrast definition")


def verify(archive, output):
    audit = Audit()
    source, members = load_source(archive, audit)
    full = source["diet_all"]["diet"]
    conditional = source["conditional_plant_share"]
    audit.require(set(full["regions"]) == set(REGIONS), "Six full windows")
    audit.require(sum(v["cells"] for v in full["regions"].values()) == 3774, "Original full support")
    audit.require(set(conditional["regions"]) == {"North_America", "East_Asia", "South_America", "Africa"}, "Four conditional windows")
    audit.require(sum(v["cells"] for v in conditional["regions"].values()) == 3119, "Original conditional support")
    full_rows = check_associations(audit, output, "full_roster_associations.csv", full, "richness", FULL_COMPONENTS, "diet_all.diet", FULL_UNITS)
    conditional_rows = check_associations(audit, output, "conditional_plant_associations.csv", conditional, "plant_share", CONDITIONAL_COMPONENTS, "conditional_plant_share", CONDITIONAL_UNITS)
    audit.require(len(full_rows) == 35 and len(conditional_rows) == 20, "Fixed extracted row counts")
    contrasts = check_contrasts(audit, output, source, full_rows)
    support = check_support(audit, output, conditional)
    check_source_closures(audit, source)
    result = read_json((output / "result.json").read_bytes())
    audit.require(result["status"] == "COMPLETE" and result["prospective_hypothesis_test"] is False and result["independent_replication"] is False, "Post-outcome result status")
    audit.require(all(result[k] == 0 for k in ("new_fits", "new_bootstraps", "new_permutations", "new_tests")), "No new estimation or hypothesis tests")
    audit.require(result["original_H1_H2_supported"] is False, "Original primary result unchanged")
    audit.require(result["source_archive_sha256"] == ARCHIVE_SHA, "Result source pin")
    audit.require(result["full_roster"]["mean"] == full["mean"]["richness"], "Exact full mean JSON preservation")
    audit.require(result["conditional"]["mean"] == conditional["mean"]["plant_share"], "Exact conditional mean JSON preservation")
    audit.require(result["conditional"]["nulls"] == conditional["nulls"], "Exact complete original null summaries; no null recalculation")
    audit.require(result["conditional"]["source_status"] == conditional["status"], "Original conditional source status")
    audit.require(result["claims"]["joint_direction_uncertainty"] is None and result["claims"]["derived_contrast_uncertainty"] == JOINT_STATUS, "Claims retain missing joint uncertainty")
    expected_counts = {"full_roster_associations": 35, "conditional_plant_associations": 20, "trophic_point_contrasts": 7, "conditional_support": 6}
    audit.require(result["row_counts"] == expected_counts, "Result row census")
    for row in result["point_contrasts"]:
        csv_row = contrasts[row["scope"]]
        audit.require(set(row) == set(csv_row), "Point contrast JSON/CSV columns")
        for field, value in row.items():
            if value is None:
                audit.require(csv_row[field] == "", "Point contrast JSON null preserved in CSV")
            elif isinstance(value, (float, int)):
                audit.exact_number(csv_row[field], value, "Point contrast JSON/CSV literal equality")
            else:
                audit.require(csv_row[field] == value, "Point contrast JSON/CSV literal string equality")
    receipts = read_json((output / "source_receipts.json").read_bytes())
    audit.require(receipts["archive_sha256"] == ARCHIVE_SHA and receipts["archive_crc"] == "PASS", "Production source receipt pin")
    audit.require(receipts["members"] == members and receipts["exact_member_count"] == 4, "Complete original member hashes/bytes")
    audit.require(receipts["joint_richness_component_bootstrap_draws_archived"] is False and receipts["plant_joint_is_draw_matrix"] is False, "Archive availability accurately recorded")
    audit.require(receipts["shared_result_diet_only_summaries"] == "EXACTLY_EQUAL", "Shared summaries receipt")
    audit.require(result["script_sha256"] == receipts["script"]["sha256"], "Production script pin agreement")
    manifest = read_json((output / "output_manifest.json").read_bytes())
    audit.require(manifest["source_archive_sha256"] == ARCHIVE_SHA, "Output manifest source pin")
    expected_files = set(audit.rows) | {"result.json", "source_receipts.json"}
    audit.require(set(manifest["files"]) == expected_files, "Exact output manifest file set")
    for name, entry in manifest["files"].items():
        raw = (output / name).read_bytes()
        audit.require(entry == {"bytes": len(raw), "sha256": sha(raw)}, "Output file hash/bytes: " + name)
    audit.require(all(entry["ci95"][0] <= 0 <= entry["ci95"][1] for entry in full["mean"]["richness"].values()), "All five original full mean marginal intervals contain zero")
    return {"stage": "B59-EXT14 independent reader verification", "status": "PASS",
            "method": "Original ZIP and JSON read directly with Python standard library; exact archived-value equality; independent specified point arithmetic; no production import, fit, resampling, or new uncertainty estimate.",
            "checks": audit.checks, "copied_numeric_values_verified_exact": audit.copied_numeric_values,
            "maximum_copied_value_error": 0.0, "maximum_arithmetic_error": audit.max_arithmetic_error,
            "max_absolute_discrepancy": audit.max_arithmetic_error, "arithmetic_absolute_tolerance": 1e-12,
            "table_rows_verified": audit.rows, "source_archive_sha256": ARCHIVE_SHA, "source_members": members,
            "independent_script_sha256": sha(Path(__file__).read_bytes()), "production_script_sha256": result["script_sha256"],
            "output_manifest_sha256": sha((output / "output_manifest.json").read_bytes()),
            "full_roster_cells": 3774, "conditional_cells": 3119,
            "conditional_exclusions": {"Europe": "Source STOP: constant diet share; source counts absent", "Australasia": "Not present in source regions_all; not a zero response"},
            "missing_joint_uncertainty_preserved": True, "new_fits": 0, "new_uncertainty_estimates": 0}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--outputs", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    try:
        report = verify(args.archive, args.outputs)
    except Exception as error:
        args.report.write_text(json.dumps({"status": "FAILURE", "type": type(error).__name__, "message": str(error)}, indent=2) + "\n")
        raise
    args.report.write_text(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    print(json.dumps(report, ensure_ascii=False, indent=2))
