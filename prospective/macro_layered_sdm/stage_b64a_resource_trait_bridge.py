"""Source-qualified positive food records; no ecological effect scoring.

Usage: python stage_b64a_resource_trait_bridge.py INPUT_ARCHIVES OUTPUT
"""
from __future__ import annotations

import hashlib
import io
import json
import math
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

import pandas as pd

PINS = {
    "b63b_verified_remote.zip": "92ed76966a3f1253639a2f89620d77072e93dc4e98612bc2a72885cd617eb453",
    "b58p_expanded_support.zip": "36556223adb56c8d1ec31b9502014b25b77addcc8d389fe93260b9d29f45d6fb",
    "b58o_sources.zip": "b8f574471cbaad6b65ed59dc417ffa271315f589e5a04521036e647164beae72",
    "b58f.zip": "467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",
    "neobat.zip": "9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",
}
DIMENSIONS = {
    "FRDIAM": ("fruit_width_mm", "Mean_Fruit_width"),
    "FRLENG": ("fruit_length_mm", "Mean_Fruit_length"),
    "SDIAM": ("seed_width_mm", "Mean_Seed_width"),
    "SLENG": ("seed_length_mm", "Mean_Seed_length"),
}


def require(ok, message):
    if not bool(ok):
        raise ValueError(message)


def norm(value):
    return " ".join(str(value).strip().casefold().replace("_", " ").split())


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def number(value):
    try:
        out = float(value)
        return out if math.isfinite(out) else None
    except (ValueError, TypeError):
        return None


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n")


def close(a, b, message):
    require(math.isclose(float(a), float(b), rel_tol=2e-13, abs_tol=2e-13), message)


def read_archive(root, name):
    raw = (root / name).read_bytes()
    require(digest(raw) == PINS[name], "source SHA256: " + name)
    archive = zipfile.ZipFile(io.BytesIO(raw))
    require(archive.testzip() is None, "source CRC: " + name)
    names = [Path(k).name for k in archive.namelist() if not k.endswith("/")]
    require(len(names) == len(set(names)), "unique archive basenames: " + name)
    return {Path(k).name: archive.read(k) for k in archive.namelist() if not k.endswith("/")}


def read_csv(raw, **kwargs):
    return pd.read_csv(io.BytesIO(raw), dtype=str, keep_default_na=False, **kwargs)


def main(root, out):
    out.mkdir(parents=True, exist_ok=True)
    archives = {name: read_archive(root, name) for name in PINS}
    b = archives["b63b_verified_remote.zip"]
    t = archives["b58p_expanded_support.zip"]
    o = archives["b58o_sources.zip"]
    f = archives["b58f.zip"]
    n = archives["neobat.zip"]
    require(digest(o["Guerra2025_DatasetS2.xlsx"]) ==
            "2505d9df81bd803518c2edb248c6c530a178b9e90dfd506f389c1ac0aa3e5b9e", "Guerra S2 identity")
    links = read_csv(b["observed_area_food_links.csv"])
    evidence = read_csv(b["accepted_food_evidence.csv"])
    external = read_csv(b["external_list_membership.csv"])
    traits = read_csv(t["plant_log_traits.csv"])
    choices = read_csv(t["expanded_trait_provenance.csv"])
    original = read_csv(t["fruit_aggregate_receipt.csv"])
    additional = read_csv(t["additional_trait_aggregates.csv"])
    pizo_rows = read_csv(t["fruit_source_rows.csv"])
    resolution = read_csv(f["plant_name_resolution.csv"])
    sites = read_csv(n["NeoBat_Interactions_Sites.csv"], encoding="latin-1")
    raw_records = read_csv(n["NeoBat_Interactions_Records.csv"], encoding="latin-1")
    require(len(links) == 296 and len(evidence) == 386 and len(external) == 3209, "B63B counts")
    require(not links.duplicated(["group", "area", "bat", "accepted_id"]).any(), "unique regional food keys")
    require(not evidence.duplicated(["group", "reference_component", "SiteCode", "bat", "accepted_id"]).any(), "unique food evidence keys")
    require(len(traits) == 367 and traits.accepted_id.is_unique, "plant trait roster")
    require(len(choices) == 594 and not choices.duplicated(["accepted_id", "trait"]).any(), "selected source keys")
    require(sites.SiteCode.is_unique and len(sites) == 200 and raw_records.IDCode.is_unique, "NeoBat source keys")
    require(int(evidence.source_rows.astype(int).sum()) == 389, "original observed source row count")
    record_ids = [i for ids in evidence.original_IDCodes for i in ids.split("|")]
    require(len(record_ids) == len(set(record_ids)) == 389, "unmultiplied original records")
    require(set(record_ids) <= set(raw_records.IDCode), "original record IDs exist")
    mapped = resolution[resolution.status == "matched"]
    aliases = defaultdict(set)
    for row in mapped.itertuples():
        for key in (row.input_plant, row.accepted_name):
            aliases[norm(key)].add(row.accepted_id)
    lookup = {key: next(iter(ids)) for key, ids in aliases.items() if len(ids) == 1}
    catalogue = mapped.drop_duplicates("accepted_id").set_index("accepted_id")
    for row in links.itertuples():
        require(row.accepted_name == catalogue.loc[row.accepted_id, "accepted_name"], "plant name replay")
        require(norm(row.plant_family) == norm(catalogue.loc[row.accepted_id, "family"]), "plant family replay")
    guerra = pd.read_excel(io.BytesIO(o["Guerra2025_DatasetS2.xlsx"]),
                           sheet_name="Fruit_and_seed_traits", dtype=str, keep_default_na=False)
    require(len(guerra) == 2406, "Guerra source rows")
    guerra["accepted_id"] = guerra.WCVP_plant_species_name.map(norm).map(lookup)
    guerra = guerra[guerra.accepted_id.notna()].copy()
    require(guerra.accepted_id.is_unique, "unique matched Guerra source rows")
    guerra = guerra.set_index("accepted_id")
    traits = traits.set_index("accepted_id")
    original = original.set_index(["accepted_id", "trait"])
    additional = additional.set_index(["source", "accepted_id", "trait"])
    source_audit = []
    corrected = []
    replay_error = 0.0
    for choice in choices.itertuples(index=False):
        plant, axis, source = choice.accepted_id, choice.trait, choice.source
        log_value = float(choice.log_value)
        close(log_value, traits.loc[plant, axis], "selected log value")
        value = math.exp(log_value)
        require(value > 0 and math.isfinite(value), "positive compiled dimension")
        reference = url = notes = row_flag = ""
        source_rows = source_class = ""
        qualified = value
        status = "source_reported_species_compilation"
        if source == "Pizo":
            receipt = original.loc[(plant, axis)]
            replay = float(receipt.value)
            selected = pizo_rows[pizo_rows.accepted_id.eq(plant)]
            selected = selected[selected[axis].map(number).map(lambda v: v is not None and v > 0)]
            reference = " | ".join(sorted(set(selected.reference)))
            url = "https://doi.org/10.5281/zenodo.15476707"
            source_class = "source_equal_literature_compilation"
            source_rows = json.dumps(selected[["GEN_ sp.", "reference", axis]].to_dict("records"), ensure_ascii=False)
        elif source in ("Guerra", "Manu", "FRUBASE"):
            receipt = additional.loc[(source, plant, axis)]
            replay = float(receipt.value)
            if source == "Guerra":
                g = guerra.loc[plant]
                close(value, g[DIMENSIONS[axis][1]], "Guerra original numeric field")
                reference, url, notes = g.Source_Continuous, g.URL, g.Notes
                row_flag, source_class = g.Based_on_GenusAverage, g.Source_Quality.strip()
                source_rows = g.WCVP_plant_species_name
                flag = norm(row_flag)
                if flag == "yes":
                    require(plant == "2778713" and "seed trait values" in notes and
                            "other Drymonia species" in notes, "review any new genus-substitution source")
                    if axis in ("SDIAM", "SLENG"):
                        qualified = ""
                        status = "quarantined_genus_substitution_of_seed_trait"
                        corrected.append({"accepted_id": plant, "accepted_name": catalogue.loc[plant, "accepted_name"],
                                          "trait": axis, "historical_log_value": choice.log_value,
                                          "historical_value": value, "qualified_value": "", "reason": status,
                                          "observed_regional_links": int(links.accepted_id.eq(plant).sum()),
                                          "external_membership_rows": int(external.accepted_id.eq(plant).sum())})
                    else:
                        status = "fruit_value_retained_seed_only_substitution_flag"
                else:
                    require(flag == "no", "explicit non-substitution metadata")
                if source_class == "Photograph":
                    status = "photograph_derived_dimension"
            else:
                reference = "Nowak et al. 2019" if source == "Manu" else "FRUBASE source archive"
                url = "https://doi.org/10.5061/dryad.c0n737b" if source == "Manu" else ""
                source_class = "archived_source_aggregate"
                source_rows = receipt.to_json()
        else:
            raise ValueError("Unreviewed selected source: " + source)
        close(value, replay, "source aggregate replay")
        replay_error = max(replay_error, abs(value - replay))
        source_audit.append({"accepted_id": plant, "accepted_name": catalogue.loc[plant, "accepted_name"],
                            "axis": axis, "field": DIMENSIONS[axis][0], "unit": "mm",
                            "historical_log_value": choice.log_value, "historical_value": value,
                            "qualified_value": qualified,
                            "value_excluding_documented_photographs": qualified if source_class != "Photograph" else "",
                            "source": source, "source_class": source_class, "qualification": status,
                            "row_genus_average_flag": row_flag, "source_reference": reference,
                            "source_url": url, "source_notes": notes, "source_rows": source_rows,
                            "site_season_matched_measurement": False})
    for plant, row in traits.iterrows():
        log_value = number(row.HEIGHT)
        if log_value is None:
            continue
        value = math.exp(log_value)
        require(value > 0 and math.isfinite(value), "positive GIFT height")
        source_audit.append({"accepted_id": plant, "accepted_name": catalogue.loc[plant, "accepted_name"],
                            "axis": "HEIGHT", "field": "plant_max_vegetative_height_m", "unit": "m",
                            "historical_log_value": row.HEIGHT, "historical_value": value,
                            "qualified_value": value, "value_excluding_documented_photographs": "",
                            "source": "GIFT 3.2 trait 1.6.2", "source_class": "aggregated_species_maximum_vegetative_height",
                            "qualification": "plant_stature_only_actual_resource_height_unknown",
                            "row_genus_average_flag": "not_an_axis_in_this_source",
                            "source_reference": "B58I GIFT artifact15972305574 SHA2569869365a75a854b42265958207c8b5389a7090ec029f4fe9ae6af5af7335bb1b",
                            "source_url": "https://gift.uni-goettingen.de/api/extended/index3.2.php",
                            "source_notes": "Original aggregated Plant_height_max, m; not measured height at the food-record site.",
                            "source_rows": "", "site_season_matched_measurement": False})
    audit = pd.DataFrame(source_audit)
    require(len(audit) == 805 and not audit.duplicated(["accepted_id", "axis"]).any(), "all selected traits audited")
    require(len(corrected) == 2 and all(r["observed_regional_links"] == 0 for r in corrected), "explicit seed correction scope")
    audit.to_csv(out / "trait_source_audit.csv", index=False)
    pd.DataFrame(corrected).to_csv(out / "historical_seed_trait_correction.csv", index=False)
    feature_rows = []
    fields = [v[0] for v in DIMENSIONS.values()] + ["plant_max_vegetative_height_m"]
    by_plant = {p: d.set_index("field") for p, d in audit.groupby("accepted_id", sort=True)}
    for plant in traits.index:
        row = {"accepted_id": plant}
        for field in fields:
            source = by_plant.get(plant)
            if source is not None and field in source.index:
                selected = source.loc[field]
                row[field] = selected.qualified_value
                row[field + "_source"] = selected.source
                row[field + "_source_class"] = selected.source_class
                row[field + "_qualification"] = selected.qualification
                if field != "plant_max_vegetative_height_m":
                    row[field + "_excluding_documented_photographs"] = selected.value_excluding_documented_photographs
            else:
                row[field] = ""
                row[field + "_source"] = ""
                row[field + "_source_class"] = ""
                row[field + "_qualification"] = "unavailable_in_frozen_sources"
                if field != "plant_max_vegetative_height_m":
                    row[field + "_excluding_documented_photographs"] = ""
        row.update(actual_resource_height_m="", actual_feeding_height_m="",
                   actual_height_status="not_measured_in_linked_food_record",
                   record_interpretation="documented_positive_food_link_not_availability_or_absence")
        feature_rows.append(row)
    features = pd.DataFrame(feature_rows)
    linked = links.merge(features, on="accepted_id", how="left", validate="many_to_one", sort=False)
    observed = evidence.merge(features, on="accepted_id", how="left", validate="many_to_one", sort=False)
    context_fields = ["SiteCode", "Latitude", "Longitude", "Precision", "YearStart", "YearEnd", "Duration",
                      "SamplingEffort", "StudyType", "SamplingMethod", "SamplingSeason", "Elevation"]
    context = sites[context_fields].rename(columns={x: "original_site_" + x for x in context_fields if x != "SiteCode"})
    observed = observed.merge(context, on="SiteCode", how="left", validate="many_to_one", sort=False)
    require(len(linked) == len(links) and len(observed) == len(evidence), "no join multiplication")
    for table in (linked, observed):
        require(table.actual_resource_height_m.eq("").all() and table.actual_feeding_height_m.eq("").all(), "unknown heights never zero")
    linked.to_csv(out / "observed_resource_traits.csv", index=False)
    observed.to_csv(out / "source_evidence_with_traits.csv", index=False)
    domains = {
        "fruit_width": ["fruit_width_mm"], "seed_width": ["seed_width_mm"],
        "plant_max_vegetative_height": ["plant_max_vegetative_height_m"],
        "fruit_and_seed_width": ["fruit_width_mm", "seed_width_mm"],
        "fruit_seed_and_plant_max_height": ["fruit_width_mm", "seed_width_mm", "plant_max_vegetative_height_m"],
        "fruit_width_excluding_documented_photographs": ["fruit_width_mm_excluding_documented_photographs"],
        "actual_resource_height": ["actual_resource_height_m"],
        "actual_feeding_height": ["actual_feeding_height_m"],
    }
    def coverage(frame, stratum_type, stratum):
        rows = []
        for domain, cols in domains.items():
            mask = frame[cols].apply(lambda s: s.map(number).map(lambda v: v is not None and not pd.isna(v))).all(axis=1)
            rows.append({"stratum_type": stratum_type, "stratum": str(stratum), "domain": domain,
                         "links_total": len(frame), "links_with_value": int(mask.sum()),
                         "distinct_plants_total": int(frame.accepted_id.nunique()),
                         "distinct_plants_with_value": int(frame.loc[mask, "accepted_id"].nunique()),
                         "link_coverage": float(mask.mean()) if len(frame) else None})
        return rows
    coverage_rows = coverage(linked, "all", "all")
    for col in ("transfer_category", "bat", "area", "group"):
        for key, frame in linked.groupby(col, sort=True):
            coverage_rows.extend(coverage(frame, col, key))
    coverage_rows.extend(coverage(linked[linked.transfer_category != "known_species"], "novelty", "new_species"))
    pd.DataFrame(coverage_rows).to_csv(out / "coverage.csv", index=False)
    gate = {
        "stage": "B64A", "effect_scoring": False,
        "admit_positive_food_evidence_and_qualified_species_traits": True,
        "admit_measured_resource_height": False, "admit_measured_feeding_height": False,
        "admit_species_specific_vertical_sdm_calibration": False,
        "admit_food_absence_or_availability": False,
        "admit_new_independent_observation_claim": False,
        "prior_results_unchanged": ["B58P fruit-size and disjoint-portfolio decisions", "B58Q vertical-capture failure",
                                    "B58R broad-group support stop", "B63B unstable taxonomic identity transfer"],
        "original_macro_minimum_broad_groups": 8, "original_disjoint_minimum_focal_bats": 10,
        "historical_seed_substitution_values_quarantined": 2,
        "notes": "Separate fields exclude only documented Guerra photographs. Unflagged Pizo/Manu values are not certified nonphotographic or original specimen measurements. GIFT height is plant stature only."
    }
    write_json(out / "resource_use_gate.json", gate)
    result = {
        "stage": "B64A source-qualified observed resource traits", "effect_scoring": False,
        "status": "QUALIFIED_RESOURCE_LINKS_READY_ACTUAL_HEIGHT_UNOBSERVED",
        "input_archive_sha256": PINS,
        "regional_food_links": len(linked), "distinct_plants": int(linked.accepted_id.nunique()),
        "bats": int(linked.bat.nunique()), "areas": int(linked.area.nunique()), "broad_groups": int(linked.group.nunique()),
        "source_evidence_rows": len(observed), "original_source_records": len(record_ids),
        "trait_audit_values": len(audit), "quarantined_seed_values": corrected,
        "coverage": {r["domain"]: {k: v for k, v in r.items() if k not in ("stratum_type", "stratum", "domain")}
                     for r in coverage_rows if r["stratum_type"] == "all"},
        "maximum_source_aggregate_replay_error": replay_error,
        "artifact_sha256": {p.name: digest(p.read_bytes()) for p in sorted(out.iterdir()) if p.is_file() and p.name != "result.json"},
        "interpretation": "Compiled species attributes attached to positive food records; no new ecological effect, independent validation, or realized vertical position."
    }
    write_json(out / "result.json", result)
    print(json.dumps({k: result[k] for k in ("status", "regional_food_links", "distinct_plants", "bats", "areas", "broad_groups", "coverage")}, ensure_ascii=False))


if __name__ == "__main__":
    require(len(sys.argv) == 3, "usage: script INPUT_ARCHIVES OUTPUT")
    main(Path(sys.argv[1]), Path(sys.argv[2]))
