"""FG3 reference-qualified nomenclatural sensitivity; no ecological scoring."""
import argparse
import hashlib
import io
import json
import zipfile
from pathlib import Path

import pandas as pd

from fg3_resource_guild_support import GUILDS, SPECIES, audit, dump, ident, inputs, norm, require


RULES = [
    {"RefCode": "BPR158", "plant": "solanum grandiflorum", "authored_name": "Solanum grandiflorum Ruiz & Pav.", "taxon_authors": "Ruiz & Pav.", "ipni_id": "819358-1", "accepted_id": "3031918", "source_page": "450", "concept_status": "NOMENCLATURE_ONLY_VOUCHER_REDETERMINATION_NEEDED"},
    {"RefCode": "BPR158", "plant": "solanum asperum", "authored_name": "Solanum asperum Rich.", "taxon_authors": "Rich.", "ipni_id": "818335-1", "accepted_id": "3031520", "source_page": "450", "concept_status": "NOMENCLATURE_ONLY_NO_VOUCHER_REDETERMINATION"},
]
SOURCE_URL = "https://www.scielo.br/j/rbzool/a/GQ3CtvLySWqntgwzrgRgWLJ/?format=pdf&ilang=en&lang=pt"
ARTIFACT_PIN = "80ab9ae9910975f800114481515be41e47010c7ee023e1de4816ec718f3e823d"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    ledger, sites, native, names, records, refs, areas, unsafe, refgroups, _ = inputs(args.root)
    raw = (args.root / "fg3_sources.zip").read_bytes()
    require(hashlib.sha256(raw).hexdigest() == ARTIFACT_PIN, "FG3 source artifact SHA256")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        require(z.testzip() is None, "FG3 source CRC")
        metadata = pd.read_csv(io.BytesIO(z.read("candidate_name_metadata.csv")), dtype=str, keep_default_na=False)
        extra = pd.read_csv(io.BytesIO(z.read("candidate_native_areas.csv")), dtype=str, keep_default_na=False)
        original = json.loads(z.read("original_support.json"))
    metadata["plant_name_id"] = metadata.plant_name_id.map(ident)
    require(metadata.plant_name_id.is_unique, "candidate metadata IDs")
    revised = ledger.copy()
    affected = []
    for rule in RULES:
        q = metadata[(metadata.plant_name_id == rule["accepted_id"]) & (metadata.ipni_id == rule["ipni_id"]) & (metadata.taxon_authors == rule["taxon_authors"])]
        require(len(q) == 1 and q.taxon_status.iloc[0] == "Accepted", "authored accepted identity")
        require(norm(q.taxon_name.iloc[0]) == rule["plant"], "authored name identity")
        mask = (revised.RefCode == rule["RefCode"]) & (revised.plant == rule["plant"]) & (revised.Interaction == "Frugivory")
        require(mask.any() and (revised.loc[mask, "status"] == "ambiguous").all(), "reference-specific original ambiguity")
        require(revised.loc[mask, "candidate_ids"].map(lambda s: rule["accepted_id"] in s.split(";")).all(), "original candidate membership")
        require(rule["accepted_id"] in set(extra.accepted_id), "native botanical distribution available")
        revised.loc[mask, "status"] = "matched"
        revised.loc[mask, "accepted_id"] = rule["accepted_id"]
        revised.loc[mask, "accepted_name"] = q.taxon_name.iloc[0]
        affected.extend({"bat": row.bat, "RefCode": row.RefCode, "plant": row.plant, "accepted_id": rule["accepted_id"], "concept_status": rule["concept_status"]} for row in ledger.loc[mask].itertuples())
    changed = (revised != ledger).any(axis=1)
    expected = (ledger.RefCode == "BPR158") & ledger.plant.isin([r["plant"] for r in RULES]) & (ledger.Interaction == "Frugivory")
    require(changed.equals(expected), "only predeclared source rows changed")
    supplemental = extra[extra.accepted_id.isin([r["accepted_id"] for r in RULES])]
    combined = pd.concat([native, supplemental], ignore_index=True).drop_duplicates(["accepted_id", "area"])
    diagnostic = audit(revised, combined, areas, unsafe, refgroups)
    # This is a deliberately generous name-level check; it is not an approved
    # replacement of historically uncertain biological taxon concepts.
    for frame in ["core", "broad"]:
        require(diagnostic["frames"][frame]["status"] == "SOURCE_SUPPORT_STOP", "observed source-only status")
    raw_names = records.copy()
    raw_names["source_bat"] = raw_names.BatSpecies.map(norm)
    raw_names["current_bat"] = raw_names.CurrentBatSpecies.map(norm)
    alias = raw_names[raw_names.source_bat.isin(SPECIES) & (raw_names.source_bat != raw_names.current_bat)].copy()
    alias = alias.groupby(["source_bat", "current_bat", "RefCode"], as_index=False).agg(records=("IDCode", "size"), sites=("SiteCode", "nunique"))
    alias = alias.merge(refs, on="RefCode", validate="many_to_one")
    alias.to_csv(args.out / "historical_bat_name_changes.csv", index=False)
    evidence = [{**r, "source_url": SOURCE_URL, "primary_model_eligible": False, "reason": "Source authors recovered; modern voucher identity not independently verified. No cross-reference/global mapping."} for r in RULES]
    pd.DataFrame(evidence).to_csv(args.out / "authored_plant_evidence.csv", index=False)
    pd.DataFrame(affected).to_csv(args.out / "nomenclatural_diagnostic_changed_rows.csv", index=False)
    result = {"stage": "FG3 source-specific nomenclatural diagnostic", "effect_scoring": False, "primary_model_eligible": False,
              "source_artifact_sha256": ARTIFACT_PIN, "rule_count": len(RULES), "changed_rows": len(affected),
              "original_frames": original["frames"], "diagnostic": diagnostic,
              "historical_name_change_rows": len(alias), "source_names_with_changes": sorted(alias.source_bat.unique()),
              "decision": "PRIMARY_SOURCE_SUPPORT_STOP_PERSISTS_EVEN_WITH_TWO_AUTHORED_NAMES",
              "limitations": "Nomenclatural identification does not prove a historical biological taxon concept. This sensitivity is source-only and not an ecological effect. Original ledger unmodified; do not infer absent food or diet records from absent links."}
    (args.out / "nomenclatural_support_diagnostic.json").write_text(dump(result) + "\n")
    print("FG3_NOMENCLATURE", dump({k: v for k, v in result.items() if k != "diagnostic"}), flush=True)
    print("FG3_REVISED_FRAMES", dump(diagnostic["frames"]), flush=True)


if __name__ == "__main__":
    main()
