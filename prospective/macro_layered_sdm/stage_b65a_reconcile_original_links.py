#!/usr/bin/env python3
"""Reconcile fixed S1 links to original Fricke cells without effects or admission."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2, default=str) + "\n")


def read(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def mappings(table, source_column, target_column, source_name, split=False):
    mapping = defaultdict(set)
    rows = []
    for i, row in table.iterrows():
        labels = row[source_column].split(";") if split else [row[source_column]]
        for label in labels:
            label, target = label.strip(), row[target_column].strip()
            if not label or not target:
                continue
            mapping[label].add(target)
            rows.append({"source_workbook": source_name, "source_excel_row": i + 2,
                         "published_original_names": row[source_column], "original_name_token": label,
                         "published_target_name": target})
    for row in rows:
        row["original_name_target_count"] = len(mapping[row["original_name_token"]])
    return mapping, rows


def make_candidates(source, animal_map, plant_map, s1):
    s1_keys = set(zip(s1["net.id"], s1["study.id"], s1["animal.accepted.species"],
                      s1["WCVP_plant_species_name"]))
    s1_animals, s1_plants = set(s1["animal.accepted.species"]), set(s1["WCVP_plant_species_name"])
    candidates = defaultdict(list)
    for row in source.to_dict("records"):
        animal, plant = row["animal.accepted.species"].strip(), row["plant.accepted.species"].strip()
        animals = animal_map.get(animal, {animal} if animal in s1_animals else set())
        plants = plant_map.get(plant, {plant} if plant in s1_plants else set())
        for target_animal in animals:
            for target_plant in plants:
                key = row["net.id"], row["study.id"], target_animal, target_plant
                if key not in s1_keys:
                    continue
                copy = dict(row)
                copy.update({"mapped_s1_animal": target_animal, "mapped_s1_plant": target_plant,
                             "animal_mapping_target_count": len(animals), "plant_mapping_target_count": len(plants),
                             "animal_crosswalk_ambiguous": len(animals) != 1,
                             "plant_crosswalk_ambiguous": len(plants) != 1,
                             "source_exact_original_pair": animal == target_animal and plant == target_plant,
                             "animal_name_changed": animal != target_animal,
                             "plant_name_changed": plant != target_plant,
                             "original_numeric_value": float(row["value"]) if row["value"] else None})
                candidates[key].append(copy)
    return candidates


def reconcile(s1, candidates):
    records, match_rows = [], []
    for row in s1.to_dict("records"):
        key = row["net.id"], row["study.id"], row["animal.accepted.species"], row["WCVP_plant_species_name"]
        matches = candidates.get(key, [])
        positive = [r for r in matches if r["original_numeric_value"] is not None and r["original_numeric_value"] > 0]
        zero = [r for r in matches if r["original_numeric_value"] == 0]
        unambiguous = [r for r in positive if not r["animal_crosswalk_ambiguous"] and not r["plant_crosswalk_ambiguous"]]
        if unambiguous:
            status = "ORIGINAL_POSITIVE_UNAMBIGUOUS_CROSSWALK"
        elif positive:
            status = "ORIGINAL_POSITIVE_TAXONOMIC_CROSSWALK_AMBIGUOUS"
        elif zero:
            status = "ZERO_ONLY_UNDER_PUBLISHED_CROSSWALK_UNRESOLVED"
        elif matches:
            status = "ORIGINAL_MATCH_WITHOUT_POSITIVE_VALUE"
        else:
            status = "ORIGINAL_SOURCE_PAIR_UNMATCHED"
        result = dict(row)
        result.update({"original_source_status": status,
                       "original_candidate_rows": len(matches), "original_positive_candidate_rows": len(positive),
                       "original_zero_candidate_rows": len(zero), "original_positive_unambiguous_rows": len(unambiguous),
                       "positive_source_r_positions": ";".join(r["source_r_position"] for r in positive),
                       "positive_original_animals": ";".join(sorted({r["animal.accepted.species"] for r in positive})),
                       "positive_original_plants": ";".join(sorted({r["plant.accepted.species"] for r in positive})),
                       "positive_source_values": ";".join(sorted({r["value"] for r in positive})),
                       "has_exact_original_positive_pair": any(r["source_exact_original_pair"] for r in positive),
                       "has_positive_animal_name_change": any(r["animal_name_changed"] for r in positive),
                       "has_positive_plant_name_change": any(r["plant_name_changed"] for r in positive)})
        records.append(result)
        for match in matches:
            match_rows.append({"fixed_s1_excel_row": row["source_excel_row"], **match})
    return pd.DataFrame(records), pd.DataFrame(match_rows)


def run(root, out):
    extraction = json.loads((out / "extraction_receipt.json").read_text())
    consumed = ["fixed_s1_1917_links.csv", "all_original_network_metadata.csv"]
    for prefix in ["net_long0", "net_long"]:
        consumed.extend([prefix + suffix for suffix in ["_fixed_100_all_cells.csv.gz",
                         "_whole_original_exact_bat_positive.csv", "_whole_original_exact_bat_network_census.csv"]])
    for name in consumed:
        if digest(out / name) != extraction["outputs"][name]["sha256"]:
            raise ValueError("Extracted source hash mismatch: " + name)
    s1 = read(out / "fixed_s1_1917_links.csv")
    metadata = read(out / "all_original_network_metadata.csv")
    books = root / "prospective/macro_layered_sdm/sources/b64c"
    animals = pd.read_excel(books / "ELE-28-0-s003.xlsx", sheet_name="Frugivore_traits", dtype=str, keep_default_na=False)
    plants = pd.read_excel(books / "ELE-28-0-s005.xlsx", sheet_name="Fruit_and_seed_traits", dtype=str, keep_default_na=False)
    animal_map, animal_rows = mappings(animals, "All_Network_Names", "animal.accepted.species", "ELE-28-0-s003.xlsx", True)
    plant_map, plant_rows = mappings(plants, "Network_plant_species_name", "WCVP_plant_species_name", "ELE-28-0-s005.xlsx")
    pd.DataFrame(animal_rows).to_csv(out / "published_animal_name_crosswalk.csv", index=False)
    pd.DataFrame(plant_rows).to_csv(out / "published_plant_name_crosswalk.csv", index=False)
    summary = {"fixed_cohort": {"rows": len(s1), "networks": s1["net.id"].nunique(), "studies": s1["study.id"].nunique()},
               "unresolved_semantics": "Zero-only means zero under the published S3/S5 crosswalk only. Other original labels may be unrecorded orthographic/synonym variants; this is not a proven zero-contamination finding.",
               "animal_crosswalk_ambiguous_original_labels": {k: sorted(v) for k, v in animal_map.items() if len(v) > 1},
               "plant_crosswalk_ambiguous_original_labels": {k: sorted(v) for k, v in plant_map.items() if len(v) > 1},
               "sources": {}}
    for name in ["net_long0", "net_long"]:
        source = read(out / (name + "_fixed_100_all_cells.csv.gz"))
        candidates = make_candidates(source, animal_map, plant_map, s1)
        ledger, matches = reconcile(s1, candidates)
        ledger.to_csv(out / (name + "_s1_1917_reconciliation.csv"), index=False)
        matches.to_csv(out / (name + "_s1_source_cell_matches.csv"), index=False)
        ledger[~ledger.original_source_status.eq("ORIGINAL_POSITIVE_UNAMBIGUOUS_CROSSWALK")].to_csv(
            out / (name + "_s1_reconciliation_exceptions.csv"), index=False)
        original_bats = read(out / (name + "_whole_original_exact_bat_positive.csv"))
        network_count = read(out / (name + "_whole_original_exact_bat_network_census.csv"))
        network_count.merge(metadata, on="net.id", how="left", validate="one_to_one", suffixes=("", "_metanet")).to_csv(
            out / (name + "_whole_original_exact_bat_network_metadata.csv"), index=False)
        native = {}
        for col in [c for c in source if "native" in c.lower() or "origin" in c.lower() or "intro" in c.lower()]:
            if col in matches:
                p = matches[pd.to_numeric(matches["value"], errors="coerce").gt(0)]
                native[col] = p[col].value_counts(dropna=False).to_dict()
        summary["sources"][name] = {
            "fixed_ledger_status": ledger.original_source_status.value_counts().to_dict(),
            "positive_name_changes": {"animal": int(ledger.has_positive_animal_name_change.sum()),
                                      "plant": int(ledger.has_positive_plant_name_change.sum())},
            "positive_exact_original_pair_links": int(ledger.has_exact_original_positive_pair.sum()),
            "multiple_positive_source_rows": int((ledger.original_positive_candidate_rows > 1).sum()),
            "zero_and_positive_source_candidates": int(((ledger.original_zero_candidate_rows > 0) & (ledger.original_positive_candidate_rows > 0)).sum()),
            "original_status_fields_among_positive_matches": native,
            "whole_original_exact_bat_positive_rows": len(original_bats),
            "whole_original_exact_bat_unique_names": int(original_bats.bat.nunique()),
            "whole_original_exact_bat_networks": int(original_bats["net.id"].nunique()),
            "whole_original_exact_bat_studies": int(original_bats["study.id"].nunique()),
        }
    # Compare network-level original fields with all unique S1 values, preserving both.
    metadata_rows = []
    # Original Fricke naming is unusual: locality.id is the named site,
    # locality is the country. Preserve the explicit rename instead of inferring
    # that identically named S1 and RData columns mean the same thing.
    fields = {"study.id": "study.id", "latitude": "latitude", "longitude": "longitude",
              "locality": "locality.id", "country ": "locality", "year": "year"}
    by_net = metadata.set_index("net.id")
    for net_id, group in s1.groupby("net.id", sort=True):
        for s1_col, source_col in fields.items():
            values = sorted(set(group[s1_col]))
            original = str(by_net.loc[net_id, source_col]) if source_col in by_net else ""
            numeric = s1_col in {"latitude", "longitude", "year"}
            exact = len(values) == 1 and values[0] == original
            tolerance = False
            if numeric and len(values) == 1 and original and values[0]:
                try:
                    tolerance = abs(float(values[0]) - float(original)) <= 1e-6
                except ValueError:
                    pass
            metadata_rows.append({"net.id": net_id, "s1_field": s1_col, "original_field": source_col,
                                  "original_field_present": source_col in by_net, "original_value": original,
                                  "s1_unique_values": json.dumps(values, ensure_ascii=False),
                                  "exact_string_match": exact, "numeric_match_within_1e_minus_6": tolerance,
                                  "match": exact or tolerance})
    metadata_ledger = pd.DataFrame(metadata_rows)
    metadata_ledger.to_csv(out / "fixed_100_metadata_reconciliation.csv", index=False)
    summary["metadata_reconciliation"] = {"field_comparisons": len(metadata_ledger),
                                           "mismatches": int((~metadata_ledger["match"]).sum())}
    write_json(out / "reconciliation_result.json", summary)
    produced = {"published_animal_name_crosswalk.csv", "published_plant_name_crosswalk.csv",
                "fixed_100_metadata_reconciliation.csv", "reconciliation_result.json"}
    for prefix in ["net_long0", "net_long"]:
        for suffix in ["_s1_1917_reconciliation.csv", "_s1_source_cell_matches.csv", "_s1_reconciliation_exceptions.csv",
                       "_whole_original_exact_bat_network_metadata.csv"]:
            produced.add(prefix + suffix)
    write_json(out / "reconciliation_receipt.json", {
        "status": "SOURCE_RECONCILIATION_COMPLETE_NO_EFFECTS_NO_INDEPENDENCE_ADMISSION",
        "script_sha256": digest(__file__), "input_extraction_receipt_sha256": digest(out / "extraction_receipt.json"),
        "normalization": "published S3 semicolon alias tokens and S5 original labels, with whitespace strip only; ambiguity retained",
        "positive_definition": "original numeric value > 0; zero candidates never counted as positive",
        "outputs": {name: {"bytes": (out / name).stat().st_size, "sha256": digest(out / name)} for name in sorted(produced)}})
    print(json.dumps(summary, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--out", type=Path, default=HERE / "output")
    args = parser.parse_args()
    run(args.root.resolve(), args.out.resolve())
