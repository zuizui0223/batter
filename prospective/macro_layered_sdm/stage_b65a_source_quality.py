#!/usr/bin/env python3
"""Source row/label diagnostics from exported CSVs only; no effects or RData parse."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent


def read(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def run(out):
    report = {"scope": "Source data diagnostics only; no taxonomic alias is newly admitted.",
              "mixed_census_field_caution": "bat_unique in mixed all_cells/positive_cells is the count of normalized animal labels, including non-bats. Exact bat counts are only the explicitly named whole_original_exact_bat_positive subset.",
              "sources": {}}
    s1 = read(out / "net_long_s1_1917_reconciliation.csv")
    s1_key = ["net.id", "study.id", "animal.accepted.species", "WCVP_plant_species_name"]
    unique_s1 = s1.drop_duplicates(s1_key)
    s1[s1.duplicated(s1_key, keep=False)].to_csv(out / "fixed_s1_duplicate_key_rows.csv", index=False)
    report["fixed_s1_rows_vs_unique_keys"] = {"raw_rows": len(s1), "unique_interaction_keys": len(unique_s1),
        "duplicate_extra_rows": int(s1.duplicated(s1_key).sum()),
        "raw_row_status": s1.original_source_status.value_counts().to_dict(),
        "unique_key_status": unique_s1.original_source_status.value_counts().to_dict()}
    originals = {}
    for prefix in ["net_long0", "net_long"]:
        d = read(out / (prefix + "_whole_original_exact_bat_positive.csv"))
        originals[prefix] = d
        key = ["net.id", "animal.id", "plant.id"]
        duplicate = d[d.duplicated(key, keep=False)].copy()
        duplicate.to_csv(out / (prefix + "_original_exact_bat_duplicate_pair_rows.csv"), index=False)
        focal = read(out / (prefix + "_fixed_100_all_cells.csv.gz"))
        values = focal.groupby(key, dropna=False)["value"].agg(lambda s: sorted(set(s)))
        mixed_keys = values[values.apply(lambda s: "0.0" in s and "1.0" in s)].reset_index()
        mixed_keys.to_csv(out / (prefix + "_fixed_100_original_key_zero_positive_conflicts.csv"), index=False)
        matches = read(out / (prefix + "_s1_source_cell_matches.csv"))
        positives = matches[pd.to_numeric(matches["value"], errors="coerce").gt(0)]
        statuses = positives.groupby("fixed_s1_excel_row")["plant.native.status"].agg(lambda s: set(s))
        report["sources"][prefix] = {
            "original_positive_rows": len(d), "original_positive_unique_id_pairs": len(d.drop_duplicates(key)),
            "duplicate_id_pair_extra_rows": int(d.duplicated(key).sum()),
            "duplicate_id_pair_groups": int(duplicate[key].drop_duplicates().shape[0]),
            "missing_accepted_plant_rows": int(d["plant.accepted.species"].eq("").sum()),
            "fixed_100_original_keys_with_both_zero_and_positive": len(mixed_keys),
            "s1_links_with_original_positive_plant_status_introduced": sum("introduced" in v for v in statuses),
            "s1_links_with_both_native_and_introduced_original_positive_plant_status": sum({"native", "introduced"} <= v for v in statuses),
        }
    # Source-only difference: net.long's identified-bat rows are precisely those
    # with a nonmissing accepted plant in net.long0, including source duplicates.
    a, b = originals["net_long0"], originals["net_long"]
    keep = a[a["plant.accepted.species"].ne("")]
    original_cols = [c for c in a if c not in {"source_r_position", "source_r_rowname", "source_positive_value_gt_zero", "bat", "exact_roster_bat", "range_family"}]
    ca = Counter(map(tuple, keep[original_cols].itertuples(index=False, name=None)))
    cb = Counter(map(tuple, b[original_cols].itertuples(index=False, name=None)))
    report["exact_bat_net_long_vs_net_long0"] = {"retained_rows": len(keep), "missing_accepted_plant_rows_removed": len(a) - len(keep),
                                                "all_40_original_field_multiset_equal": ca == cb}
    if ca != cb:
        raise ValueError("Original net.long data differ beyond removal of unidentified plants")
    # Manual exception review retains raw positive candidates, not automatic aliases.
    candidates = {
        "Ficus ribes": ("Ficus scortechinii", "Unverified original label replacement candidate; absent from the published S5 original-name crosswalk."),
        "Solanum rude-pannum": ("Solanum rudepannum", "Observed hyphen difference; no new accepted taxon mapping admitted."),
        "Copaifera langsdorffii": ("Copaifera langsdorfii", "Observed one-f spelling difference; no new accepted taxon mapping admitted."),
    }
    exceptions = read(out / "net_long_s1_reconciliation_exceptions.csv")
    source = read(out / "net_long_fixed_100_all_cells.csv.gz")
    rows = []
    for row in exceptions.to_dict("records"):
        if "TAXONOMIC_CROSSWALK_AMBIGUOUS" in row["original_source_status"]:
            continue
        candidate, reason = candidates[row["WCVP_plant_species_name"]]
        matches = source[source["net.id"].eq(row["net.id"])
                         & source["animal.accepted.species"].eq(row["animal.accepted.species"])
                         & source["plant.accepted.species"].eq(candidate)]
        for match in matches.to_dict("records"):
            rows.append({"fixed_s1_excel_row": row["source_excel_row"], "S1_plant_name": row["WCVP_plant_species_name"],
                         "candidate_reason": reason, "alias_admitted": False, **match})
    pd.DataFrame(rows).to_csv(out / "unresolved_link_original_positive_candidates.csv", index=False)
    report["unresolved_original_label_candidates"] = {"S1_rows": len(set(r["fixed_s1_excel_row"] for r in rows)),
        "candidate_source_rows": len(rows), "all_candidate_values_positive": all(float(r["value"]) > 0 for r in rows),
        "new_aliases_admitted": 0, "zero_contamination_proven": False}
    outputs = [out / (prefix + suffix) for prefix in ["net_long0", "net_long"]
               for suffix in ["_original_exact_bat_duplicate_pair_rows.csv", "_fixed_100_original_key_zero_positive_conflicts.csv"]]
    outputs.append(out / "unresolved_link_original_positive_candidates.csv")
    outputs.append(out / "fixed_s1_duplicate_key_rows.csv")
    report["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    report["outputs"] = {p.name: {"bytes": p.stat().st_size, "sha256": hashlib.sha256(p.read_bytes()).hexdigest()} for p in outputs}
    (out / "source_quality_report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=HERE / "output")
    args = parser.parse_args()
    run(args.out.resolve())
