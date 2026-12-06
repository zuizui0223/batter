#!/usr/bin/env python3
"""Read the immutable B58E summaries without fitting or estimating uncertainty."""
from __future__ import annotations

import argparse
import copy
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import platform
import statistics
import zipfile


ARCHIVE_SHA256 = "21239b35813c27bc69813f263398b0e9f650f85fe17e262db934feb6471e4465"
MEMBER_SHA256 = {
    "result.json": "c9e35dee30ffe147a6a540b6bab91e0521212e8016667d5c0d28af2965bf7cfb",
    "diet_only.json": "b07a49e44630c9f0e624127ff5d2b32a033f83c8a5cdc87dcd20c035ed962399",
    "plant_family_null.csv": "9f51c4c0e1a793edd01f0d0b5109e35c3ab13b7bbd5a2b5e2ed80d0480ce3d27",
    "plant_genus_null.csv": "234bc6c023e837bd5d8e461c2fecd0bb07fb166e79be42c895a70b1aca5ee0fe",
}
REGIONS = ["Africa", "Australasia", "East_Asia", "Europe", "North_America", "South_America"]
CONDITIONAL_REGIONS = ["Africa", "East_Asia", "North_America", "South_America"]
FULL_COMPONENTS = ["total", "plant", "vertebrate", "invertebrate", "unknown"]
CONDITIONAL_COMPONENTS = ["total", "family", "genus_within_family", "species_within_genus"]
PLANT_HIERARCHY = ["total", "plant_family", "plant_genus_within_family",
                   "plant_species_within_genus", "other_diet_unknown"]
PLANT_JOINT = ["total", "Ar_Phyllostomidae", "Ar_Pteropodidae", "Ar_other",
               "nonAr_Phyllostomidae", "nonAr_Pteropodidae", "nonAr_other", "other_diet_unknown"]
FULL_UNITS = "F coefficient allocating log1p(mapped richness); common original total-response SD"
CONDITIONAL_UNITS = "F coefficient of known-species mean plant diet; original conditional-response SD"
UNCERTAINTY_STATUS = "JOINT_DRAWS_NOT_ARCHIVED"
TOLERANCE = 1e-12


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def finite(value: object, label: str) -> float:
    require(isinstance(value, (float, int)) and not isinstance(value, bool), f"{label}: not numeric")
    value = float(value)
    require(math.isfinite(value), f"{label}: nonfinite")
    return value


class Audit:
    def __init__(self) -> None:
        self.checks: list[dict] = []

    def close(self, label: str, actual: object, expected: object) -> None:
        left = finite(actual, label)
        right = finite(expected, label)
        error = abs(left - right)
        require(error <= TOLERANCE, f"{label}: absolute error {error:.17g} > {TOLERANCE}")
        self.checks.append({"name": label, "absolute_error": error})

    def result(self) -> dict:
        return {"status": "PASS", "absolute_tolerance": TOLERANCE,
                "checks": len(self.checks),
                "maximum_absolute_error": max((c["absolute_error"] for c in self.checks), default=0.0),
                "details": self.checks}


def read_source(path: Path) -> tuple[dict, dict]:
    data = path.read_bytes()
    digest = sha256(data)
    require(digest == ARCHIVE_SHA256, "Original B58E archive SHA256 mismatch")
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        require(len(archive.namelist()) == 4 and set(archive.namelist()) == set(MEMBER_SHA256),
                "Expected exactly the four original B58E members")
        require(archive.testzip() is None, "Original B58E archive CRC failure")
        members = {name: archive.read(name) for name in MEMBER_SHA256}
    for name, raw in members.items():
        require(sha256(raw) == MEMBER_SHA256[name], f"Original member SHA256 mismatch: {name}")
    result = json.loads(members["result.json"])
    diet_only = json.loads(members["diet_only.json"])
    require(set(diet_only) == {"stage", "original_H1_H2_supported", "diet_all", "conditional_plant_share"},
            "Unexpected diet-only summary keys")
    for key in diet_only:
        require(result[key] == diet_only[key], f"Shared result/diet-only summaries disagree: {key}")
    require(result["original_H1_H2_supported"] is False, "Original H1/H2 decision must remain false")
    null_files = {}
    for group in ["family", "genus"]:
        name = f"plant_{group}_null.csv"
        reader = csv.DictReader(io.StringIO(members[name].decode("utf-8-sig")))
        require(reader.fieldnames == ["plant_residual"], f"Unexpected null-file header: {name}")
        rows = list(reader)
        require(len(rows) == 1999, f"Unexpected source null row count: {name}")
        for row in rows:
            finite(float(row["plant_residual"]), name)
        null_files[name] = {"rows": len(rows), "columns": reader.fieldnames,
                            "meaning": "Saved conditional plant-composition permutation residuals; not richness-component bootstrap draws",
                            "new_null_statistic_calculated": False}
    receipts = {
        "source_artifact_id": 15970036152,
        "source_run_id": 47607681357,
        "archive_path": str(path.resolve()), "archive_sha256": digest,
        "archive_crc": "PASS", "exact_member_count": len(members),
        "members": {name: {"sha256": sha256(raw), "bytes": len(raw)} for name, raw in members.items()},
        "shared_result_diet_only_summaries": "EXACTLY_EQUAL",
        "saved_null_files": null_files,
        "joint_richness_component_bootstrap_draws_archived": False,
        "plant_joint_is_draw_matrix": False,
    }
    return result, receipts


def interval(values: list, label: str) -> tuple[float, float]:
    require(isinstance(values, list) and len(values) == 2, f"{label}: invalid interval shape")
    lower, upper = [finite(value, label) for value in values]
    require(lower <= upper, f"{label}: reversed interval")
    return lower, upper


def association_rows(group: dict, response: str, components: list[str], regions: list[str],
                     source_prefix: str, units: str, audit: Audit) -> list[dict]:
    require(set(group["regions"]) == set(regions), f"{source_prefix}: region set changed")
    require(set(group["mean"]) == {response}, f"{source_prefix}: response category changed")
    mean = group["mean"][response]
    require(list(mean) == components, f"{source_prefix}: source component names/order changed")
    rows = []
    cell_total = 0
    for region in regions:
        record = group["regions"][region]
        require(isinstance(record["cells"], int) and record["cells"] > 0, f"{region}: invalid support")
        require(len(record["F"]) == len(components) and len(record["ci95"]) == len(components),
                f"{source_prefix}/{region}: component shape changed")
        cell_total += record["cells"]
        for index, component in enumerate(components):
            lower, upper = interval(record["ci95"][index], f"{source_prefix}/{region}/{component}")
            rows.append({
                "scope": region, "component": component,
                "F": finite(record["F"][index], f"{region}/{component}"),
                "ci95_lower": lower, "ci95_upper": upper,
                "cells": record["cells"], "regions": 1, "positive_regions": None,
                "source_path": f"result.json:{source_prefix}.regions.{region}.F[{index}]",
                "units": units, "interval_scope": "original marginal pointwise 95% interval",
            })
        audit.close(f"{source_prefix}/{region}/additive", record["F"][0], math.fsum(record["F"][1:]))
    for index, component in enumerate(components):
        entry = mean[component]
        point = finite(entry["F"], f"{source_prefix}/mean/{component}")
        lower, upper = interval(entry["ci95"], f"{source_prefix}/mean/{component}")
        regional = [group["regions"][region]["F"][index] for region in regions]
        audit.close(f"{source_prefix}/mean/{component}", point, statistics.fmean(regional))
        require(entry["positive_regions"] == sum(value > 0 for value in regional),
                f"{source_prefix}/{component}: original literal positive-region count mismatch")
        rows.append({
            "scope": "global", "component": component, "F": point,
            "ci95_lower": lower, "ci95_upper": upper,
            "cells": cell_total, "regions": len(regions),
            "positive_regions": entry["positive_regions"],
            "source_path": f"result.json:{source_prefix}.mean.{response}.{component}",
            "units": units, "interval_scope": "original marginal pointwise 95% interval",
        })
    audit.close(f"{source_prefix}/mean/additive", mean[components[0]]["F"],
                math.fsum(mean[component]["F"] for component in components[1:]))
    return rows


def check_auxiliary_hierarchies(diet_all: dict, audit: Audit) -> None:
    """Verify saved hierarchy arithmetic; do not export additional ecological contrasts."""
    diet = diet_all["diet"]
    for key, names in [("plant_hierarchy", PLANT_HIERARCHY), ("plant_joint", PLANT_JOINT)]:
        group = diet_all[key]
        require(set(group["regions"]) == set(REGIONS), f"{key}: changed region set")
        mean = group["mean"]["richness"]
        require(list(mean) == names, f"{key}: changed component names/order")
        for region in REGIONS:
            values = group["regions"][region]["F"]
            require(len(values) == len(names), f"{key}/{region}: invalid shape")
            original = diet["regions"][region]["F"]
            audit.close(f"{key}/{region}/total", values[0], original[0])
            audit.close(f"{key}/{region}/plant", math.fsum(values[1:-1]), original[1])
            audit.close(f"{key}/{region}/other", values[-1], math.fsum(original[2:]))
            audit.close(f"{key}/{region}/additive", values[0], math.fsum(values[1:]))
        for index, component in enumerate(names):
            audit.close(f"{key}/mean/{component}", mean[component]["F"],
                        statistics.fmean(group["regions"][region]["F"][index] for region in REGIONS))
        original = diet["mean"]["richness"]
        audit.close(f"{key}/mean/total", mean["total"]["F"], original["total"]["F"])
        audit.close(f"{key}/mean/plant", math.fsum(mean[name]["F"] for name in names[1:-1]), original["plant"]["F"])
        audit.close(f"{key}/mean/other", mean["other_diet_unknown"]["F"],
                    math.fsum(original[name]["F"] for name in ["vertebrate", "invertebrate", "unknown"]))


def sign_label(plant: float, invertebrate: float) -> str:
    if plant == 0 or invertebrate == 0:
        return "EXACT_ZERO_COMPONENT"
    if plant > 0 and invertebrate < 0:
        return "PLANT_POSITIVE_INVERTEBRATE_NEGATIVE"
    if plant < 0 and invertebrate > 0:
        return "PLANT_NEGATIVE_INVERTEBRATE_POSITIVE"
    return "BOTH_POSITIVE" if plant > 0 else "BOTH_NEGATIVE"


def point_contrasts(rows: list[dict], audit: Audit) -> list[dict]:
    result = []
    for scope in REGIONS + ["global"]:
        source = {row["component"]: row for row in rows if row["scope"] == scope}
        values = {component: source[component]["F"] for component in FULL_COMPONENTS}
        total, plant, vertebrate, invertebrate, unknown = [values[key] for key in FULL_COMPONENTS]
        all_sum = math.fsum([plant, vertebrate, invertebrate, unknown])
        plant_invertebrate = math.fsum([plant, invertebrate])
        remainder = math.fsum([vertebrate, unknown])
        audit.close(f"contrast/{scope}/all_component_closure", total, all_sum)
        audit.close(f"contrast/{scope}/pair_plus_remainder", total, plant_invertebrate + remainder)
        audit.close(f"contrast/{scope}/remainder", total - plant_invertebrate, remainder)
        row = {
            "scope": scope, "cells": source["total"]["cells"], "regions": source["total"]["regions"],
            "total_F": total, "plant_F": plant, "invertebrate_F": invertebrate,
            "plant_plus_invertebrate_F": plant_invertebrate,
            "plant_minus_invertebrate_F": plant - invertebrate,
            "vertebrate_plus_unknown_F": remainder,
            "all_components_sum_F": all_sum,
            "total_minus_component_sum_F": total - all_sum,
            "sign_label": sign_label(plant, invertebrate),
        }
        for name in ["plant_plus_invertebrate", "plant_minus_invertebrate", "vertebrate_plus_unknown",
                     "all_components_sum", "total_minus_component_sum"]:
            row[f"{name}_ci95_lower"] = None
            row[f"{name}_ci95_upper"] = None
        row["joint_direction_uncertainty"] = None
        row["uncertainty_status"] = UNCERTAINTY_STATUS
        row["sign_label_scope"] = "literal point estimates only; not a joint-direction test"
        result.append(row)
    return result


def conditional_support(group: dict) -> list[dict]:
    require(set(group["regions_all"]) == set(CONDITIONAL_REGIONS + ["Europe"]),
            "Original conditional support/exclusion set changed")
    rows = []
    for region in REGIONS:
        present = region in group["regions_all"]
        source = group["regions_all"].get(region, {})
        admitted = region in group["regions"]
        if admitted:
            require(source == group["regions"][region] and source["status"] == "PASS",
                    f"{region}: conditional admitted summary mismatch")
        elif present:
            require(region == "Europe" and source["status"] == "STOP"
                    and source["reason"] == "constant diet share", "Changed original conditional exclusion")
        rows.append({
            "scope": region, "source_listed": present, "admitted": admitted,
            "status": source.get("status", "NOT_REPORTED"),
            "reason": source.get("reason", "" if admitted else "Absent from original regions_all; not a zero response"),
            "cells": source.get("cells"), "active_taxa": source.get("active_taxa"),
            "source_path": f"result.json:conditional_plant_share.regions_all.{region}" if present else "",
            "support_note": "Original known richness >=5 and known coverage >=0.80 support; no new mask",
        })
    return rows


def write_json(path: Path, value: dict) -> None:
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path: Path, rows: list[dict]) -> None:
    require(bool(rows), f"No rows for {path.name}")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-zip", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--protocol", type=Path)
    parser.add_argument("--protocol-commit")
    parser.add_argument("--code-commit")
    args = parser.parse_args()
    require(not args.out.exists() or not any(args.out.iterdir()), "Output directory must be absent or empty")
    source, receipts = read_source(args.source_zip)
    audit = Audit()
    require(set(source["diet_all"]) == {"diet", "plant_hierarchy", "plant_joint"}, "Changed diet summary sections")
    full = association_rows(source["diet_all"]["diet"], "richness", FULL_COMPONENTS, REGIONS,
                            "diet_all.diet", FULL_UNITS, audit)
    conditional = association_rows(source["conditional_plant_share"], "plant_share", CONDITIONAL_COMPONENTS,
                                   CONDITIONAL_REGIONS, "conditional_plant_share", CONDITIONAL_UNITS, audit)
    require(len(full) == 35 and len(conditional) == 20, "Incorrect association row counts")
    require(next(row["cells"] for row in full if row["scope"] == "global") == 3774,
            "Original full-roster support total changed")
    require(next(row["cells"] for row in conditional if row["scope"] == "global") == 3119,
            "Original conditional support total changed")
    check_auxiliary_hierarchies(source["diet_all"], audit)
    contrasts = point_contrasts(full, audit)
    require(len(contrasts) == 7, "Incorrect point-contrast row count")
    support = conditional_support(source["conditional_plant_share"])
    nulls = source["conditional_plant_share"]["nulls"]
    require(set(nulls) == {"family", "genus"}, "Changed original null-summary groups")
    cond_mean = source["conditional_plant_share"]["mean"]["plant_share"]
    for group in ["family", "genus"]:
        record = nulls[group]
        require(len(record["observed"]) == 1 and len(record["p_maxT"]) == 1,
                f"{group}: changed source null-summary dimension")
        probability = finite(record["p_maxT"][0], f"{group}/source_p")
        require(0 <= probability <= 1, f"{group}: invalid source p value")
        expected = cond_mean["species_within_genus"]["F"]
        if group == "family":
            expected += cond_mean["genus_within_family"]["F"]
        audit.close(f"conditional/{group}/source_null_observed", record["observed"][0], expected)

    protocol = None
    if args.protocol is not None:
        protocol = {"path": str(args.protocol.resolve()), "sha256": sha256(args.protocol.read_bytes()),
                    "commit": args.protocol_commit}
    script_path = Path(__file__).resolve()
    receipts["script"] = {"path": str(script_path), "sha256": sha256(script_path.read_bytes()),
                           "code_commit": args.code_commit}
    receipts["protocol"] = protocol
    receipts["software"] = {"python": platform.python_version(), "dependencies": "Python standard library only"}
    receipts["source_support"] = {"full_roster_cells": 3774, "full_roster_regions": REGIONS,
                                  "conditional_cells": 3119, "conditional_regions": CONDITIONAL_REGIONS,
                                  "conditional_exclusions": support}
    receipts["source_path_convention"] = "JSON object path after result.json:, followed by zero-based F array index where present"
    receipts["source_code_and_protocol"] = []
    for name in ["stage_b58e_diet_habitat.py", "STAGE_B58E_RESOURCE_HABITAT_PROTOCOL.md"]:
        path = script_path.parent / "sources" / name
        if path.exists():
            receipts["source_code_and_protocol"].append({"path": str(path), "sha256": sha256(path.read_bytes())})
    result = {
        "stage": "B59-EXT14", "status": "COMPLETE",
        "scope": "Post-outcome source-anchored ecological claim readout; original saved B58E coefficients and intervals",
        "prospective_hypothesis_test": False, "independent_replication": False,
        "new_fits": 0, "new_bootstraps": 0, "new_permutations": 0, "new_tests": 0,
        "original_H1_H2_supported": source["original_H1_H2_supported"],
        "source_archive_sha256": ARCHIVE_SHA256, "script_sha256": receipts["script"]["sha256"],
        "protocol": protocol, "code_commit": args.code_commit,
        "row_counts": {"full_roster_associations": len(full), "trophic_point_contrasts": len(contrasts),
                       "conditional_plant_associations": len(conditional), "conditional_support": len(support)},
        "full_roster": {"cells": 3774, "regions": REGIONS, "components": FULL_COMPONENTS,
                        "units": FULL_UNITS, "mean": copy.deepcopy(source["diet_all"]["diet"]["mean"]["richness"])},
        "point_contrasts": contrasts,
        "conditional": {"cells": 3119, "regions": CONDITIONAL_REGIONS, "components": CONDITIONAL_COMPONENTS,
                        "units": CONDITIONAL_UNITS, "source_status": source["conditional_plant_share"]["status"],
                        "mean": copy.deepcopy(cond_mean), "nulls": copy.deepcopy(nulls), "support": support},
        "claims": {
            "coefficient_additivity": "Verified arithmetic for the archived standardized total-response allocation",
            "opposing_response_directions": "Literal point-sign labels are retained; simultaneous direction uncertainty is not identified",
            "joint_direction_uncertainty": None,
            "derived_contrast_uncertainty": UNCERTAINTY_STATUS,
            "compensation_or_equivalence_to_zero": "Not established by an interval crossing zero or by a pointwise cancellation",
            "complete_richness_response": "All four components, including vertebrate and unknown classification, must be retained",
            "unknown_component": "Recording/classification status, not a biological strategy",
            "conditional_plant_association": "Retained as the original exploratory, four-region, different-cohort outcome",
            "cross_outcome_coefficient_difference": "Not calculated; the supports, denominators and response SD differ",
            "food_supply_vs_flight_space_mechanism": "Not identified by the archived range, diet and foliage measurements",
        },
        "verification": audit.result(),
    }
    args.out.mkdir(parents=True, exist_ok=True)
    write_csv(args.out / "full_roster_associations.csv", full)
    write_csv(args.out / "trophic_point_contrasts.csv", contrasts)
    write_csv(args.out / "conditional_plant_associations.csv", conditional)
    write_csv(args.out / "conditional_support.csv", support)
    write_json(args.out / "source_receipts.json", receipts)
    write_json(args.out / "result.json", result)
    output_names = ["full_roster_associations.csv", "trophic_point_contrasts.csv",
                    "conditional_plant_associations.csv", "conditional_support.csv", "source_receipts.json", "result.json"]
    manifest = {"stage": "B59-EXT14", "source_archive_sha256": ARCHIVE_SHA256,
                "files": {name: {"sha256": sha256((args.out / name).read_bytes()),
                                  "bytes": (args.out / name).stat().st_size} for name in output_names},
                "manifest_excludes_itself": True}
    write_json(args.out / "output_manifest.json", manifest)
    print(json.dumps({"status": "COMPLETE", "output": str(args.out.resolve()),
                      "row_counts": result["row_counts"], "numeric_checks": len(audit.checks),
                      "maximum_absolute_error": result["verification"]["maximum_absolute_error"],
                      "original_H1_H2_supported": result["original_H1_H2_supported"],
                      "new_fits": 0, "new_tests": 0}, indent=2))


if __name__ == "__main__":
    main()
