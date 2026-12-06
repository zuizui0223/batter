"""Independent, outcome-free FG6 layer after the separate source-author review.

Preserves all Munster-only output files. Repairs only BPR158 raw BPI2408/BPI2409.
"""
import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OLD = ROOT / "fg4_work"
sys.path.insert(0, str(OLD))
import fg3_resource_guild_support as source

MUNSTER = "MUNSTER2011_UFPR_1884_25960"
FOLDS = ["79", "80", "82", "83", "84", "85"]
SIX = {"canopy": ["artibeus obscurus", "artibeus lituratus", "chiroderma villosum"],
       "understory": ["rhinophylla pumilio", "carollia perspicillata", "carollia brevicauda"]}
SEVEN = {**SIX, "understory": SIX["understory"] + ["sturnira tildae"]}
HOLD = {"BPI0409", "BPI0656", "BPI1453", "BPI1454", "BPI1455", "BPI1933", "BPI1934", "BPI1935", "BPI1936", "BPI1938", "BPI1939", "BPI1942", "BPI1943"}

def read(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False)

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def write(rows, name):
    (rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows)).to_csv(HERE / name, index=False)

L, sites, native, names, raw, refs, areas, unsafe, refgroups, reads = source.inputs(OLD / "inputs")
piper = L.RefCode.eq("BPR125") & L.plant.eq("piper aduncum")
assert piper.sum() == 5
L.loc[piper, "status"] = "matched"
L.loc[piper, "accepted_id"] = "2559296"
L.loc[piper, "accepted_name"] = "Piper aduncum"
extra_path = OLD / "fg3_source_audit/candidate_native_areas.csv"
extra = read(extra_path)
extra.accepted_id = extra.accepted_id.map(source.ident)
native = pd.concat([native, extra[extra.accepted_id.eq("2559296")]], ignore_index=True).drop_duplicates(["accepted_id", "area"])
keys = ["bat", "plant", "Interaction", "RefCode", "SiteCode", "PlantFamily"]
rk = raw.assign(bat=raw.CurrentBatSpecies.map(source.norm), plant=raw.CurrentPlantSpecies.map(source.norm))
heldkeys = set(map(tuple, rk[rk.IDCode.isin(HOLD)][keys].to_numpy()))
drop = L[keys].apply(tuple, axis=1).isin(heldkeys)
assert drop.sum() == 13
L = L.loc[~drop].copy()

evidence_path = ROOT / "fg3_work/source_audit/authored_plant_evidence.csv"
ev = read(evidence_path)
ev = ev[ev.RefCode.eq("BPR158") & ev.plant.eq("solanum asperum")]
assert len(ev) == 1 and ev.iloc[0].authored_name == "Solanum asperum Rich." and ev.iloc[0].accepted_id == "3031520"
assert ev.iloc[0].primary_model_eligible == "False"  # Retain the historical hold, do not rewrite it.
candidate = read(OLD / "fg3_source_audit/candidate_exact_names.csv")
candidate.plant_name_id = candidate.plant_name_id.map(source.ident)
c = candidate[candidate.plant_name_id.eq("3031520")]
assert len(c) == 1 and c.iloc[0].taxon_status == "Accepted" and c.iloc[0].taxon_authors == "Rich."
asper_native = extra[extra.accepted_id.eq("3031520")]
assert len(asper_native) == 19 and asper_native.area.nunique() == 19
source_records = rk[rk.IDCode.isin({"BPI2408", "BPI2409"})].copy()
assert len(source_records) == 2 and source_records.RefCode.eq("BPR158").all()
assert source_records.plant.eq("solanum asperum").all() and source_records.Interaction.eq("Frugivory").all()
assert set(source_records.bat) == {"carollia perspicillata", "sturnira tildae"}
sourcekeys = set(map(tuple, source_records[keys].to_numpy()))
repair = L[keys].apply(tuple, axis=1).isin(sourcekeys)
assert repair.sum() == 2 and L.loc[repair, "status"].eq("ambiguous").all()
repair_receipt = L.loc[repair].merge(source_records[keys + ["IDCode", "PlantSpecies"]], on=keys, validate="one_to_one")
repair_receipt["previous_status"] = repair_receipt.status
repair_receipt["previous_accepted_id"] = repair_receipt.accepted_id
repair_receipt["new_status"] = "matched"
repair_receipt["new_accepted_id"] = "3031520"
repair_receipt["source_authored_name"] = "Solanum asperum Rich."
repair_receipt["source_page"] = ev.iloc[0].source_page
repair_receipt["source_url"] = ev.iloc[0].source_url
repair_receipt["historical_FG3_primary_eligible"] = False
repair_receipt["new_layer_basis"] = "FG6 source-scoped historical authored-name unit under FG4 compatibility rule; no modern voucher redetermination claimed"
repair_receipt["current_layer_accepted_by_independent_review"] = "fg6_work/roster_audit/PLANT_IDENTITY_REVIEW.md"
write(repair_receipt, "scoped_asperum_two_row_repair.csv")
write(asper_native, "scoped_asperum_native_areas.csv")
L.loc[repair, "status"] = "matched"
L.loc[repair, "accepted_id"] = "3031520"
L.loc[repair, "accepted_name"] = "Solanum asperum"
L.loc[repair, "accepted_name_exact"] = "True"

M = read(HERE / "munster2011_food_candidate_ledger.csv")
assert len(M) == 51 and M.accepted_id.ne("").sum() == 44
mn = read(HERE / "munster2011_resolved_native_areas.csv")
native = pd.concat([native, mn, asper_native], ignore_index=True).drop_duplicates(["accepted_id", "area"])
plants = {a: set(q.area) for a, q in native.groupby("accepted_id")}
refgroups[MUNSTER] = {"84"}
L = pd.concat([L, M], ignore_index=True)
bans = unsafe | {"BPR013", "BPR027"}
L = L[L.Interaction.eq("Frugivory") & ~L.RefCode.isin(bans)].copy()
species = sum(SEVEN.values(), [])
supports, sets = [], {}
for held in FOLDS:
    excluded = bans | {r for r, groups in refgroups.items() if held in groups}
    ext = L[~L.RefCode.isin(excluded)]
    assert not any(held in refgroups[r] for r in ext.RefCode)
    sets[held] = {}
    for bat in species:
        q = ext[ext.bat.eq(bat)]
        good = q[q.status.eq("matched") & q.accepted_id.isin(plants)]
        total, covered = q.plant.nunique(), good.plant.nunique()
        ids = set(good.accepted_id)
        coverage = covered / total if total else 0.
        sets[held][bat] = ids
        supports.append({"held_level2": held, "bat": bat, "accepted_native_taxa": len(ids), "original_names": total,
                         "resolved_original_names": covered, "coverage": coverage,
                         "qualifies": len(ids) >= 3 and coverage >= .8,
                         "unresolved_names": ";".join(sorted(set(q.plant)-set(good.plant))),
                         "accepted_ids": ";".join(sorted(ids)), "reference_count": q.RefCode.nunique(),
                         "references": ";".join(sorted(q.RefCode.unique()))})
support = pd.DataFrame(supports)
assert support.qualifies.all()
write(support, "scoped_asperum_seven_species_support.csv")
write(support[support.bat.eq("sturnira tildae")], "scoped_asperum_sturnira_tildae_support.csv")

output_info = {}
for tag, guilds in [("six", SIX), ("seven", SEVEN)]:
    cohort = sum(guilds.values(), [])
    rows, foodrows = [], []
    for frame, hi in [("core", 84), ("broad", 85)]:
        e = areas[areas.level2.astype(int).between(79, hi)].sort_values("area")
        for held in [g for g in FOLDS if int(g) <= hi]:
            foodsets = {b: sets[held][b] for b in cohort}
            union = set.union(*foodsets.values())
            excluded = bans | {r for r, groups in refgroups.items() if held in groups}
            ext = L[~L.RefCode.isin(excluded)]
            for bat, pp in foodsets.items():
                for aid in sorted(pp):
                    q = ext[ext.bat.eq(bat) & ext.status.eq("matched") & ext.accepted_id.eq(aid)]
                    foodrows.append({"frame": frame, "level2": held, "bat": bat, "accepted_id": aid,
                                     "supporting_refs": ";".join(sorted(q.RefCode.unique())),
                                     "food_set_native_taxa": len(pp)})
            for guild, bats in guilds.items():
                opposing = guilds["understory" if guild == "canopy" else "canopy"]
                for area in e.area:
                    r = {b: sum(area in plants[p] for p in pp) / len(pp) for b, pp in foodsets.items()}
                    background = sum(area in plants[p] for p in union) / len(union)
                    for bat in bats:
                        rows.append({"frame": frame, "held_level2": held, "area": area, "bat": bat, "guild": guild,
                                     "role": "held" if e.loc[e.area.eq(area), "level2"].iloc[0] == held else "train",
                                     "own_resource": r[bat], "opposing_resource": sum(r[b] for b in opposing) / len(opposing),
                                     "same_resource": sum(r[b] for b in bats if b != bat) / (len(bats)-1),
                                     "background_resource": background, "own_native_taxa": len(foodsets[bat]),
                                     "background_native_taxa": len(union)})
    resources = pd.DataFrame(rows)
    assert len(resources) == (1830 if tag == "six" else 2135)
    assert resources.role.eq("held").sum() == (318 if tag == "six" else 371)
    write(resources, f"scoped_asperum_{tag}_resource_design.csv")
    write(foodrows, f"scoped_asperum_{tag}_external_food_sets.csv")
    output_info[tag] = {"design_rows": len(resources), "held_rows": int(resources.role.eq("held").sum()),
                        "species_fold_sets": len(cohort) * 11, "food_set_rows": len(foodrows)}
    if tag == "six":
        previous = pd.read_csv(HERE / "fixed_six_resource_predictor_changes.csv", dtype={"held_level2": str})
        k = ["frame", "held_level2", "area", "bat", "guild", "role"]
        q = resources.merge(previous, on=k, validate="one_to_one")
        d = []
        for (frame, held, bat), a in q.groupby(["frame", "held_level2", "bat"]):
            row = {"frame": frame, "held_level2": held, "bat": bat}
            for term in ["own_resource", "opposing_resource", "same_resource", "background_resource"]:
                diff = (a[term]-a["after_"+term]).abs()
                row[term+"_changed_vs_Munster_only"] = bool(diff.gt(1e-14).any())
                row[term+"_max_abs_change_vs_Munster_only"] = float(diff.max())
            if held == "84":
                assert not any(row[t+"_changed_vs_Munster_only"] for t in ["own_resource", "opposing_resource", "same_resource", "background_resource"])
            d.append(row)
        write(d, "scoped_asperum_six_delta_from_munster_only.csv")

review_path = ROOT / "fg6_work/roster_audit/PLANT_IDENTITY_REVIEW.md"
root_review_path = ROOT / "fg6_work/plant_source_reassessment_receipt.json"
receipt = {"status": "SOURCE_SUPPORT_PASS", "reads_outcomes": False, "fits_performed": 0,
           "audit_script_sha256": sha(Path(__file__)), "shared_source_loader_sha256": sha(OLD / "fg3_resource_guild_support.py"),
           "scope": "separate historical authored-name layer; strict Munster-only outputs retained",
           "source_scoped_repairs": {"raw_IDs": ["BPI2408", "BPI2409"], "RefCode": "BPR158", "accepted_id": "3031520", "native_areas": 19},
           "old_authored_evidence_sha256": sha(evidence_path), "old_native_candidate_sha256": sha(extra_path),
           "new_independent_plant_review_sha256": sha(review_path) if review_path.exists() else None,
           "root_plant_source_reassessment_sha256": sha(root_review_path) if root_review_path.exists() else None,
           "munster_ledger_sha256": sha(HERE / "munster2011_food_candidate_ledger.csv"),
           "unresolved_plant_holds_preserved": ["Piper gaudichaudianum", "Solanum grandiflorum", "Solanum rudepannum"],
           "seven_species_all_six_food_gates": bool(support.qualifies.all()),
           "sturnira_tildae": support[support.bat.eq("sturnira tildae")].to_dict("records"),
           "designs": output_info, "modern_voucher_redetermination_claimed": False}
(HERE / "scoped_asperum_support_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
print(json.dumps(receipt, indent=2))
