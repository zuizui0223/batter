"""Source-only geography of the entire original archive, separate from B64C.

Read verified inert RData exports; never execute R code or calculate ecological
effects. Original labels, duplicate rows and unresolved coordinates are retained.
The 62-study S1 cohort is not enlarged by this supplementary source inventory.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
from shapely.geometry import Point, shape

RDATA_SHA = "d550c11c7c869e33e897af1f03b5dc01b274acb8b6cbc86ef3ed8c3a469a95ed"
GEO_SHA = "c172bcf6aba20e19477adc60aebf0023068f0175dca8480f0760b090dcf64840"
S1_NETWORK_SHA = "4e3b9d87494b48a63f9289bd371ece02ea770767835b741ee667b11ecf3aef12"
# Country constraints are used only to bound possible L2 coverage of otherwise
# unresolved points. They do not assign a point to an L3 polygon or certify its
# spatial precision. All possible Brazilian L3 units are retained.
COUNTRY_L3_CONSTRAINTS = {
    "Guatemala": ["GUA"],
    "Brazil": ["BZC", "BZE", "BZL", "BZN", "BZS"],
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_export(directory, name, receipt):
    raw = (directory / name).read_bytes()
    assert sha(raw) == receipt["outputs"][name]["sha256"], name
    return pd.read_csv(directory / name, dtype=str, keep_default_na=False)


def main(root, source, geometry, out):
    out.mkdir(parents=True, exist_ok=True)
    receipt = json.loads((source / "extraction_receipt.json").read_text())
    assert any(v["sha256"] == RDATA_SHA for v in receipt["inputs"].values())
    raw = geometry.read_bytes()
    assert sha(raw) == GEO_SHA, "unchanged B58F TDWG geometry"
    polygons, repairs, level2_by_level3 = [], [], {}
    for feature in json.loads(raw)["features"]:
        prop = feature["properties"]
        geom = shape(feature["geometry"])
        if not geom.is_valid:
            repairs.append(prop["LEVEL3_COD"])
            geom = shapely.make_valid(geom)
        assert geom.is_valid and not geom.is_empty
        polygons.append((prop["LEVEL3_COD"], str(prop["LEVEL2_COD"]), geom))
        level2_by_level3[prop["LEVEL3_COD"]] = str(prop["LEVEL2_COD"])

    s1path = root / "prospective/macro_layered_sdm/B64C_NETWORK_CENSUS.csv"
    assert sha(s1path.read_bytes()) == S1_NETWORK_SHA
    s1 = pd.read_csv(s1path, dtype=str, keep_default_na=False)
    fixed_nets, fixed_studies = set(s1["net.id"]), set(s1["study.id"])
    meta = read_export(source, "all_original_network_metadata.csv", receipt)
    assert len(meta) == 410 and meta["net.id"].is_unique
    references = read_export(source, "all_original_study_references_utf8.csv", receipt)
    assert len(references) == 247 and references["Study ID"].is_unique
    bibliography = references.set_index("Study ID").Reference.to_dict()

    assignments = []
    for r in meta.to_dict("records"):
        try:
            lon, lat = float(r["longitude"]), float(r["latitude"])
            valid = np.isfinite([lon, lat]).all() and abs(lon) <= 180 and abs(lat) <= 90
        except ValueError:
            valid = False
        hits = [(a, g) for a, g, p in polygons if valid and Point(lon, lat).within(p)]
        status = "INVALID_COORD" if not valid else "UNIQUE" if len(hits) == 1 else "UNMAPPED" if not hits else "AMBIGUOUS"
        assignments.append({"net.id": r["net.id"], "study.id": r["study.id"],
            "latitude": r["latitude"], "longitude": r["longitude"],
            "source_locality_id": r["locality.id"], "source_locality": r["locality"],
            "source_year_single_value": r["year"], "area_status": status,
            "area": hits[0][0] if len(hits) == 1 else "",
            "group": hits[0][1] if len(hits) == 1 else "",
            "in_fixed_s1_networks": r["net.id"] in fixed_nets,
            "in_fixed_s1_studies": r["study.id"] in fixed_studies,
            "original_citation": bibliography.get(r["study.id"], "")})
    geography = pd.DataFrame(assignments)
    metadata_by_network = geography.set_index("net.id")

    def country_guard(frame):
        mapped = set(frame.loc[frame.group.ne(""), "group"])
        possible, unresolved, unbounded = set(mapped), [], []
        for net in sorted(set(frame.loc[frame.area_status.ne("UNIQUE"), "net.id"])):
            record = metadata_by_network.loc[net]
            country = record.source_locality
            codes = COUNTRY_L3_CONSTRAINTS.get(country, [])
            groups = sorted({level2_by_level3[x] for x in codes})
            if not groups:
                unbounded.append(net)
            possible.update(groups)
            unresolved.append({"net.id": net, "source_country": country,
                "possible_country_L3_codes_not_point_assignment": codes,
                "possible_L2_from_reported_country": groups,
                "original_point_status_unchanged": record.area_status})
        return {"scope": "Exact frozen-roster Phyllostomidae records only",
            "conditional_on_original_country_labels_being_correct": True,
            "mapped_L2": sorted(mapped), "unresolved_point_country_constraints": unresolved,
            "country_constrained_possible_L2_union": sorted(possible),
            "country_constrained_L2_upper_bound": len(possible) if not unbounded else None,
            "networks_without_country_constraint": unbounded,
            "point_L3_assignments_or_precision_added": False,
            "independent_geographic_evidence_admitted": False}

    summaries, bat_nets = {}, set()
    for obj, expected in [("net_long0", 3040), ("net_long", 2091)]:
        name = obj + "_whole_original_exact_bat_positive.csv"
        data = read_export(source, name, receipt)
        assert len(data) == expected and pd.to_numeric(data.value).gt(0).all()
        assert data["net.id"].isin(meta["net.id"]).all()
        source_study = meta.set_index("net.id")["study.id"]
        assert data["net.id"].map(source_study).eq(data["study.id"]).all()
        data = data.merge(geography[["net.id", "area_status", "area", "group"]],
                          on="net.id", how="left", validate="many_to_one")
        bat_nets |= set(data["net.id"])
        scope_counts = {}
        for family, q in [("ALL_EXACT_BATS", data), *list(data.groupby("range_family", sort=True))]:
            nets = set(q["net.id"])
            scope_counts[family] = {
                "positive_source_rows": len(q),
                "unique_original_network_animal_plant_id_edges": len(q.drop_duplicates(["net.id", "animal.id", "plant.id"])),
                "source_rows_with_missing_accepted_plant": int(q["plant.accepted.species"].eq("").sum()),
                "exact_bat_labels": q.bat.nunique(), "original_network_ids": len(nets),
                "original_study_ids_not_independent_campaigns": q["study.id"].nunique(),
                "mapped_L3": sorted(set(q.loc[q.area.ne(""), "area"])),
                "mapped_L2": sorted(set(q.loc[q.group.ne(""), "group"])),
                "unresolved_geography_network_ids": sorted(set(q.loc[q.area_status.ne("UNIQUE"), "net.id"])),
                "networks_outside_fixed_s1": sorted(nets - fixed_nets),
                "studies_outside_fixed_s1": sorted(set(q["study.id"]) - fixed_studies),
            }
            if family == "Phyllostomidae":
                scope_counts[family]["country_constrained_geography_guard"] = country_guard(q)
                scope_counts[family]["fixed_s1_networks_country_guard"] = country_guard(
                    q[q["net.id"].isin(fixed_nets)])
        summaries[obj] = scope_counts
    geography[geography["net.id"].isin(bat_nets)].to_csv(out / "whole_original_bat_network_geography.csv", index=False)
    new_studies = set().union(*(set(summaries[x]["ALL_EXACT_BATS"]["studies_outside_fixed_s1"]) for x in summaries))
    references[references["Study ID"].isin(new_studies)].to_csv(out / "additional_original_study_citations.csv", index=False)
    result = {"status": "WHOLE_ORIGINAL_SOURCE_GEOGRAPHY_CENSUS_ONLY",
        "fixed_s1_cohort_expanded": False, "ecological_effects_scored": False,
        "field_independence_admitted": False, "geometry_sha256": GEO_SHA,
        "shapely_version": shapely.__version__, "geometry_repairs": sorted(repairs),
        "counts": summaries,
        "script_sha256": sha(Path(__file__).read_bytes()),
        "input_extraction_receipt_sha256": sha((source / "extraction_receipt.json").read_bytes()),
        "interpretation": "Mapped point geography is a source inventory, not verified sampling precision. Raw rows and original network/study IDs are not independent replicates. Exact historical animal labels may have unresolved modern taxonomic splits. The whole-original census stays separate from the fixed B64C cohort."}
    (out / "whole_original_geography_result.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--geometry", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    main(args.root, args.source, args.geometry, args.out)
