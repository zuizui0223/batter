#!/usr/bin/env python3
"""Reproduce the resource-candidate geographic support ceiling, without fitting.

Reads only mapped membership, stored area assignments, stored cohort support,
and the fixed TDWG area-to-level2 dictionary. Forecast model columns are not
read. This is an EXT13 source-novelty appendix, not a new ecological effect.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WORKSPACE = HERE.parent
HEAD = "b8ad1343c88a0c5296c724b5df4c698e0a5efc04"
BASE_URL = f"https://github.com/zuizui0223/batter/blob/{HEAD}/prospective/macro_layered_sdm/"
PARALLEL_HEAD = "4e530024d5cf8acbee2bdcdaf296ae06e517f4cf"
PARALLEL_DECISION = (f"https://github.com/zuizui0223/batter/blob/{PARALLEL_HEAD}/"
    "prospective/macro_layered_sdm/STAGE_B60E_GENUS_COMPOSITION_ATTRIBUTION_RESULT_DECISION.md")
GEOMETRY_URL = "https://raw.githubusercontent.com/tdwg/wgsrpd/52da7828aba9d461dd133c27b3bd7a4407161f54/geojson/level3.geojson"
PINS = {
    "b54_archive": "1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f",
    "atlas_archive": "61a9218aabe66fcf34ca5eaaae10a778d9167c0a3282016637db9ff26cb2c8d1",
    "all_bat_range_cache.npz": "dbd48912d0b181f71b1b1dfbc93c74e535af26e77143002af74aef259a05add8",
    "parent_botanical_area_crosswalk.csv": "ff0be4bab9fcaf52771cea5638477c4fdcbe2292d8f62bc0eb1b8b791bcf4d1e",
    "fruit_held_area_forecasts.csv.gz": "502c1124dfd071e0cf40eb5c8607b45d3f91990fb67b910d42860a5b6a8cc437",
    "geometry": "c172bcf6aba20e19477adc60aebf0023068f0175dca8480f0760b090dcf64840",
}


def sha(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def require(test: bool, message: str) -> None:
    if not bool(test):
        raise ValueError(message)


def norm(name: object) -> str:
    return " ".join(str(name).strip().casefold().replace("_", " ").split())


def archive(path: Path, pin: str, members: list[str], artifact_id: int) -> tuple[dict, dict]:
    raw = path.read_bytes()
    require(sha(raw) == pin, f"archive SHA256 mismatch: {path}")
    receipt = {"artifact_id": artifact_id, "local_path": str(path.resolve()),
               "sha256": pin, "bytes": len(raw), "used_members": {}}
    values = {}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None, f"ZIP CRC mismatch: {path}")
        for member in members:
            hits = [n for n in z.namelist() if n == member or n.endswith("/" + member)]
            require(len(hits) == 1, f"member not unique: {member}")
            value = z.read(hits[0])
            require(sha(value) == PINS[member], f"member SHA256 mismatch: {member}")
            values[member] = value
            receipt["used_members"][member] = {
                "archive_member_path": hits[0], "sha256": sha(value), "bytes": len(value)}
    return values, receipt


def run(b54_path: Path, atlas_path: Path, geometry_path: Path) -> dict:
    b54, b54_receipt = archive(b54_path, PINS["b54_archive"],
                               ["all_bat_range_cache.npz"], 15909063358)
    atlas, atlas_receipt = archive(atlas_path, PINS["atlas_archive"],
        ["parent_botanical_area_crosswalk.csv", "fruit_held_area_forecasts.csv.gz"], 15977111477)
    geo_raw = geometry_path.read_bytes()
    require(sha(geo_raw) == PINS["geometry"], "TDWG geometry SHA256 mismatch")
    require(hashlib.sha1(b"blob " + str(len(geo_raw)).encode() + b"\0" + geo_raw).hexdigest()
            == "91104e5159e31f88154833a51d3b0d1c9271083f", "TDWG git blob mismatch")
    props = [f["properties"] for f in json.loads(geo_raw)["features"]]
    area_group = {p["LEVEL3_COD"]: int(p["LEVEL2_COD"]) for p in props}
    area_name = {p["LEVEL3_COD"]: p["LEVEL3_NAM"] for p in props}
    require(len(area_group) == len(props) == 369, "TDWG property dictionary census")

    crosswalk = pd.read_csv(io.BytesIO(atlas["parent_botanical_area_crosswalk.csv"]),
                            keep_default_na=False)
    # No model-prediction columns enter this audit.
    forecasts = pd.read_csv(io.BytesIO(atlas["fruit_held_area_forecasts.csv.gz"]),
        compression="gzip", usecols=["bat", "area", "level2", "mapped_fraction"])
    with np.load(io.BytesIO(b54["all_bat_range_cache.npz"]), allow_pickle=False) as z:
        names = np.array([norm(s) for s in z["names"]])
        family = z["family"].astype(str)
        membership = np.unpackbits(z["packed"], axis=1, count=51120, bitorder="big")
    require(membership.shape == (1141, 51120) and len(set(names)) == 1141, "range census")
    index = {s: i for i, s in enumerate(names)}
    phyllo = family == "Phyllostomidae"
    require(int(phyllo.sum()) == 179, "whole-family upper-bound roster")
    require(len(crosswalk) == 1759 and crosswalk.parent_id.is_unique, "crosswalk census")
    require(crosswalk.area_status.value_counts().to_dict()
            == {"UNIQUE": 1645, "UNMAPPED": 113, "AMBIGUOUS": 1}, "area assignment status")
    parents = crosswalk[crosswalk.area_status.eq("UNIQUE")].copy()
    counts = parents.area.value_counts()
    areas63 = sorted(counts[counts.ge(5)].index)
    require(len(areas63) == 63 and int(counts.loc[areas63].sum()) == 1602, "primary area support")
    require(len(set(area_group[a] for a in areas63)) == 15, "primary level2 count")

    forecasts["bat"] = forecasts.bat.map(norm)
    require(len(forecasts) == 802 and not forecasts.duplicated(["bat", "area"]).any(), "forecast support rows")
    cohort14 = sorted(forecasts.bat.unique())
    held_areas = sorted(forecasts.area.unique())
    require(len(cohort14) == 14 and len(held_areas) == 58, "fixed historical cohort")
    require(set(held_areas) <= set(areas63), "held support subset")
    require(all(s in index and family[index[s]] == "Phyllostomidae" for s in cohort14), "exact normalized name/family matching")
    require(all(int(r.level2) == area_group[r.area] for r in forecasts.itertuples()), "stored group agrees with TDWG")

    area_rows = []
    mapped = {}
    for area in areas63:
        ids = parents.loc[parents.area.eq(area), "parent_id"].to_numpy(int)
        species_count = int((membership[phyllo][:, ids].sum(axis=1) > 0).sum())
        area_rows.append({"area": area, "area_name": area_name[area], "level2": area_group[area],
            "parent_count": len(ids), "original_held_area": area in held_areas,
            "whole_family_species_present": species_count, "whole_family_nonempty": species_count > 0})
        mapped[area] = membership[:, ids].mean(axis=1)
    # Integrity replay of mapped response, not a prediction-effect calculation.
    delta = max(abs(float(r.mapped_fraction) - float(mapped[r.area][index[r.bat]]))
                for r in forecasts.itertuples())
    require(delta <= 1e-12, "archived mapped fractions disagree with range/crosswalk")
    all_area = pd.DataFrame(area_rows)
    held = all_area[all_area.original_held_area]
    groups = []
    for group, q in held.groupby("level2", sort=True):
        groups.append({"level2": int(group), "areas": len(q),
            "whole_family_nonempty_areas": int(q.whole_family_nonempty.sum()),
            "maximum_species_in_an_area": int(q.whole_family_species_present.max()),
            "area_codes": sorted(q.area)})
    positive_groups = sorted({int(r["level2"]) for r in groups if r["whole_family_nonempty_areas"]})
    zero_groups = sorted({int(r["level2"]) for r in groups if not r["whole_family_nonempty_areas"]})
    require(positive_groups == [79, 80, 82, 83, 84, 85], "geographic support upper bound")
    require(zero_groups == [72, 73, 74, 75, 78], "zero geographic groups")
    require(int(held.whole_family_nonempty.sum()) == 28, "nonempty-area upper bound")

    response = forecasts.pivot(index="bat", columns="area", values="mapped_fraction")
    complete = response.notna().all(axis=1)
    complete12 = sorted(response.index[complete])
    observed_nonempty = sorted(response.loc[complete12].columns[(response.loc[complete12] > 0).any(axis=0)])
    require(len(complete12) == 12 and len(observed_nonempty) == 27, "B60D stored support replay")
    require(sorted({area_group[a] for a in observed_nonempty}) == positive_groups, "same six groups")
    unused = all_area[~all_area.original_held_area].to_dict("records")
    require([r["area"] for r in unused] == ["BRC", "CAL", "DOM", "NWM", "TEX"], "unused area roster")
    for r in unused:
        r["areas_in_this_level2_among_primary63"] = sum(area_group[a] == r["level2"] for a in areas63)
        r["excluded_from_original_cv_reason"] = "fewer than 3 primary botanical areas in held level2 group"
        require(r["areas_in_this_level2_among_primary63"] < 3, "unused-group area support")

    references = {
        "B58F_source": BASE_URL + "STAGE_B58F_SOURCE_DECISION.md",
        "B58G_protocol": BASE_URL + "STAGE_B58G_RESOURCE_GEOGRAPHY_PROTOCOL.md",
        "B58G_loader": BASE_URL + "stage_b58g_resource_geography.py",
        "B58H_protocol": BASE_URL + "STAGE_B58H_STRICT_RESOURCE_STRUCTURE_PROTOCOL.md",
        "B58R_expanded_roster": BASE_URL + "STAGE_B58R_RESOURCE_SHARING_GEOGRAPHY_RESULT_DECISION.md",
        "B58R_whole_group_exclusion_code": BASE_URL + "stage_b58r_resource_sharing_geography.py",
        "B60D_completed_composition": BASE_URL + "STAGE_B60D_SHARED_FOOD_CONDITIONAL_TRANSFER_RESULT_DECISION.md",
        "B60E_parallel_genus_attribution": PARALLEL_DECISION,
    }
    return {
        "audit": "EXT13 resource-candidate source-novelty appendix", "session_date_jst": "2026-12-06",
        "repository_head_reviewed": HEAD, "status": "SUPPORT_ONLY_CONFIRMED_DO_NOT_REOPEN_RESOURCE_BETA",
        "scope": {"source_support_only": True, "effect_test": False, "model_fit": False,
                  "new_prediction": False, "new_random_draws": False, "EXT13_primary_changed": False},
        "inputs": {"B54_range": b54_receipt, "B58V_atlas": atlas_receipt,
            "TDWG_level3": {"source_url": GEOMETRY_URL, "local_path": str(geometry_path.resolve()),
                "git_commit": "52da7828aba9d461dd133c27b3bd7a4407161f54",
                "git_blob": "91104e5159e31f88154833a51d3b0d1c9271083f",
                "sha256": sha(geo_raw), "bytes": len(geo_raw),
                "use": "properties only: LEVEL3_COD, LEVEL2_COD, LEVEL3_NAM; no new spatial assignment"}},
        "name_and_membership_rules": {
            "name_normalization": "strip, casefold, underscore to space, collapse whitespace; exact equality only",
            "family_selection": "exact stored B54 family == Phyllostomidae; no food-list or effect-based selection",
            "all_range_taxa": 1141, "whole_family_taxa": 179, "range_cells": 51120,
            "packed_membership_bitorder": "big", "whole_family_normalized_names": sorted(names[phyllo].tolist()),
            "archived_forecast_names_all_exactly_matched": True, "archived_forecast_names_all_in_family": True,
            "archived_forecast_cohort14": cohort14, "complete_forecast_cohort12": complete12,
            "resource_49_candidate_roster": "family restriction verified in pinned B58R code; individual 49-name list not recovered/retested here",
            "new_alias_matching": False, "unmapped_or_ambiguous_parents_filled": False},
        "original_support": {"crosswalk_rows": 1759, "unique_assigned_parents": 1645,
            "unique_areas": int(parents.area.nunique()), "primary_minimum_parents_per_area": 5,
            "primary_areas": 63, "primary_parents": 1602, "primary_level2_groups": 15,
            "minimum_test_areas_per_original_cv_group": 3, "held_areas": 58, "held_level2_groups": 11,
            "forecast_rows_read": 802, "complete12_nonempty_areas": 27, "complete12_nonempty_groups": positive_groups},
        "whole_family_upper_bound_on_original_held_support": {
            "nonempty_areas": 28, "nonempty_level2_groups": positive_groups, "nonempty_group_count": 6,
            "zero_level2_groups": zero_groups, "required_geographic_groups_unchanged": 8,
            "meets_eight_group_gate": False, "group_rows": groups,
            "extra_nonempty_areas_beyond_complete12": sorted(set(held.loc[held.whole_family_nonempty, "area"]) - set(observed_nonempty))},
        "unused_five_primary_areas": unused, "all_63_primary_area_support_rows": area_rows,
        "previously_completed_expansion": {
            "source": references["B58R_expanded_roster"], "candidate_bats": 49,
            "qualifying_co_mapped_bats": 25, "pairs": 249, "pair_area_rows": 1460,
            "areas": 27, "level2_groups": 6, "all_seven_arms_support_stop": True,
            "expanded_list_rules": "exclude unsafe and whole-held-level2 references; >=3 native IDs; >=80% name coverage; >=2 external references",
            "source_support_artifact": 15973899031,
            "source_support_zip_sha256": "e3065273a8952c3497be65e8199e0420205d46c7a8ad0ece94b8a3da51bba5bc",
            "result_artifact": 15973943908,
            "result_zip_sha256": "e1bfbf37db508e7db1f975a7d28bd8bcea2ccea36373674edc6818487ff887b7",
            "provenance": "historical counts transcribed from pinned decision/code, not newly scored",
            "F_preholdout25_equals_R_strict25_name_roster": "not asserted; exact roster equality was not checked"},
        "parallel_macro_update": {
            "head": PARALLEL_HEAD, "stage": "B60E", "decision_url": PARALLEL_DECISION,
            "decision_git_blob": "9f4d91ac4a499280951e160c5533c273881e86ce",
            "status": "completed exact descriptive attribution; broad transfer SUPPORT_STOP",
            "summary": "Partitions the known B60D squared-Hellinger composition gain, mainly into conditional species allocation within genera; six informative groups remain.",
            "inputs_and_target": "Saved B58H/B60D food-conditioned forecasts, fixed12 fruit-using species, 27 nonempty botanical areas; species-composition Hellinger loss.",
            "EXT13_distinction": "Uses the different frozen EXT12 held-species expected-wing-Rao-Q predictions and decomposes their MSE gains over species pairs and mean/covariance terms; it does not reuse the B60D composition contrast as a new endpoint.",
            "independent_new_biological_data_claim": False,
            "effect_on_this_source_support_audit": "none; original source pins, counts and upper bound unchanged"},
        "limits": [
            "The upper bound applies to original 58 held areas and original folds, not to every possible geographic redesign.",
            "All 179 family species are a conservative superset, including non-fruit species; 28 areas is not an achieved fruit-resource roster.",
            "Pair counts and alternative beta metrics do not create additional geographic groups.",
            "Adding the five unused primary areas would alter the original held-group minimum-area rule.",
            "Mapped range membership is potential mapped support, not occupancy, abundance, local coexistence or measured height.",
            "WCVP documented native checklist presence is not local fruit availability or true absence.",
            "Historical 49/25 expansion and B60D composition findings are retained; no new resource mechanism is tested.",
        ],
        "checks": {"archive_and_used_member_hashes": "PASS", "zip_crc": "PASS",
            "area_group_dictionary": "PASS", "name_and_family_matching": "PASS",
            "stored_mapped_fraction_replay_max_abs_error": float(delta), "support_counts": "PASS"},
        "references": references,
        "reproduction": {"script": Path(__file__).name, "script_sha256": sha(Path(__file__).read_bytes()),
            "command": "python3 ext13_work/reproduce_resource_support_audit.py",
            "libraries": {"numpy": np.__version__, "pandas": pd.__version__}},
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--b54", type=Path, default=WORKSPACE / "ext12_work/inputs/15909063358.zip")
    ap.add_argument("--atlas", type=Path, default=WORKSPACE / "ext12_work/inputs/15977111477.zip")
    ap.add_argument("--geometry", type=Path, default=HERE / "resource_support_sources/level3.geojson")
    ap.add_argument("--output", type=Path, default=HERE / "resource_support_audit.json")
    args = ap.parse_args()
    result = run(args.b54, args.atlas, args.geometry)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    print(json.dumps({"status": result["status"], "output": str(args.output),
        "upper_bound_nonempty_areas": 28, "upper_bound_groups": 6,
        "effect_test": False, "model_fit": False}, indent=2))
