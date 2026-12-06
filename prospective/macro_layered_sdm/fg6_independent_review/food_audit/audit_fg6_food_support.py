"""FG6 outcome-free food intake and whole-reference support audit.

No range responses, environmental values or saved model predictions are read.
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

FOLDS = ["79", "80", "82", "83", "84", "85"]
FG5 = ["artibeus obscurus", "artibeus lituratus", "chiroderma villosum", "rhinophylla pumilio", "carollia perspicillata", "carollia brevicauda"]
REFERENCE = "MUNSTER2011_UFPR_1884_25960"
LABEL_REFS = {"BPR013", "BPR027"}
HELD_RAW_IDS = {"BPI0409", "BPI0656", "BPI1453", "BPI1454", "BPI1455", "BPI1933", "BPI1934", "BPI1935", "BPI1936", "BPI1938", "BPI1939", "BPI1942", "BPI1943"}

def read(path, sep=","):
    return pd.read_csv(path, sep=sep, dtype=str, keep_default_na=False)

def shasum(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def write(rows, name):
    q = rows if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows)
    q.to_csv(HERE / name, index=False)

L, sites, native, names, raw, refs, areas, unsafe, refgroups, source_reads = source.inputs(OLD / "inputs")
# Exactly the original FG4 source-scoped repair; no generic homonym resolution.
piper = L.RefCode.eq("BPR125") & L.plant.eq("piper aduncum")
assert piper.sum() == 5
L.loc[piper, "status"] = "matched"
L.loc[piper, "accepted_id"] = "2559296"
L.loc[piper, "accepted_name"] = "Piper aduncum"
L.loc[piper, "accepted_name_exact"] = "True"
extra = read(OLD / "fg3_source_audit/candidate_native_areas.csv")
extra.accepted_id = extra.accepted_id.map(source.ident)
native = pd.concat([native, extra[extra.accepted_id.eq("2559296")]], ignore_index=True).drop_duplicates(["accepted_id", "area"])
# Preserve all thirteen original bat-concept holds, independently of outcomes.
keys = ["bat", "plant", "Interaction", "RefCode", "SiteCode", "PlantFamily"]
rawkey = raw.assign(bat=raw.CurrentBatSpecies.map(source.norm), plant=raw.CurrentPlantSpecies.map(source.norm))
hkey = set(map(tuple, rawkey[rawkey.IDCode.isin(HELD_RAW_IDS)][keys].to_numpy()))
drop = L[keys].apply(tuple, axis=1).isin(hkey)
assert drop.sum() == 13
L = L.loc[~drop].copy()
bans_global = unsafe | LABEL_REFS
baseline = L[L.Interaction.eq("Frugivory") & ~L.RefCode.isin(bans_global)].copy()

pair_path = OLD / "munster2011/table2_all_positive_named_pairs.tsv"
resolution_path = OLD / "munster2011_wcvp/wcvp_author_verified_resolution.tsv"
native_path = OLD / "munster2011_wcvp/wcvp_author_verified_native_areas.tsv"
pairs = read(pair_path, "\t")
resolution = read(resolution_path, "\t")
newnative = read(native_path, "\t")
assert len(pairs) == 51 and pairs.occurrence_count.astype(int).gt(0).all()
assert pairs.bat_species_source.nunique() == 7 and pairs.plant_binomial_source.nunique() == 11
assert pairs.country.eq("Brazil").all() and pairs.state.eq("Paraná").all()
assert pairs.whole_reference_food_geography.eq("single_reserve_all_sampling_sites_in_Parana_Brazil").all()
assert len(resolution) == 11 and resolution.source_binomial.is_unique
assert newnative[["introduced", "extinct", "location_doubtful"]].astype(float).eq(0).all().all()
resolved_native = pd.DataFrame({"accepted_id": newnative.plant_name_id.map(source.ident), "area": newnative.area_code_l3}).drop_duplicates()
assert len(resolved_native) == 101 and resolved_native.accepted_id.nunique() == 10
joined = pairs.merge(resolution, left_on="plant_binomial_source", right_on="source_binomial", validate="many_to_one")
joined["accepted_id"] = joined.selected_accepted_plant_name_id.map(source.ident)
assert joined.accepted_id.ne("").sum() == 44
assert set(joined.loc[joined.accepted_id.eq(""), "plant_binomial_source"]) == {"Piper gaudichaudianum"}
newrows = []
eligible_pairs = set(zip(baseline.loc[baseline.status.eq("matched"), "bat"], baseline.loc[baseline.status.eq("matched"), "accepted_id"]))
for r in joined.to_dict("records"):
    bat = source.norm(r["bat_species_source"])
    aid = r["accepted_id"]
    newrows.append({
        "input_row_id": f'MUNSTER2011_T2_R{r["source_row_index"]}_C{r["source_column_index"]}',
        "bat": bat, "bat_original": r["bat_species_source"], "plant": source.norm(r["plant_binomial_source"]),
        "plant_original_authored": r["plant_name_source"], "Interaction": "Frugivory",
        "RefCode": REFERENCE, "SiteCode": "MUNSTER2011_SALTO_MORATO", "area": "BZS", "whole_reference_level2": "84",
        "PlantFamily": r["plant_family_source"], "status": "matched" if aid else "unresolved_source_author",
        "accepted_id": aid, "accepted_name": r["selected_accepted_name"], "accepted_author": r["selected_accepted_author"],
        "occurrence_N_source": int(r["occurrence_count"]), "analysis_weight_rule": "unweighted_unique_food_taxon; source_N_not_weight",
        "source_url": r["source_url"], "source_page": r["source_printed_page"], "source_table": r["source_table"],
        "source_evidence_type": r["evidence_type"], "resolution_status": r["resolution_status"],
        "author_evidence_action": r["author_evidence_action"], "author_evidence_urls": r["author_evidence_urls"],
        "retain_in_original_name_coverage_denominator": True,
        "accepted_food_predictor_candidate": bool(aid), "in_fixed_FG5_cohort": bat in FG5,
        "bat_concept_action": "preserve_exact_original_unit; no synonym or split inference",
        "already_in_baseline_eligible_accepted_bat_plant_set": bool(aid and (bat, aid) in eligible_pairs),
        "excluded_when_held_level2": "84", "source_food_scope": "primary_Table2_positive_named_cells_only",
        "new_macro_outcomes_read": False,
    })
newledger = pd.DataFrame(newrows)
assert not newledger.duplicated(["bat", "plant"]).any()
write(newledger, "munster2011_food_candidate_ledger.csv")
write(resolved_native, "munster2011_resolved_native_areas.csv")

old_native_ids = set(native.accepted_id)
allnative = pd.concat([native, resolved_native], ignore_index=True).drop_duplicates()
new_native_ids = set(allnative.accepted_id)
# Distribution additions for an already cached ID may not silently disagree.
native_overlap = []
for aid in sorted(set(native.accepted_id) & set(resolved_native.accepted_id)):
    a = set(native.loc[native.accepted_id.eq(aid), "area"])
    b = set(resolved_native.loc[resolved_native.accepted_id.eq(aid), "area"])
    assert a == b, (aid, a ^ b)
    native_overlap.append({"accepted_id": aid, "same_strict_native_area_set": True, "native_areas": len(a)})

roster = read(OLD / "fg4_source_audit/delaval2005_complete_cf_uf_roster.csv")
candidate_units = sorted(set(roster.species_original.map(source.norm)) | set(newledger.bat) | set(FG5) |
                         {"dermanura gnoma", "mesophylla macconnelli", "vampyriscus brocki", "artibeus planirostris"})

def info(q, native_ids):
    good = q[q.status.eq("matched") & q.accepted_id.isin(native_ids)]
    total = q.plant.nunique()
    covered = good.plant.nunique()
    taxa = good.accepted_id.nunique()
    return {"original_names": int(total), "resolved_original_names": int(covered), "accepted_native_taxa": int(taxa),
            "coverage": covered / total if total else 0., "qualifies": bool(taxa >= 3 and total > 0 and covered / total >= .8),
            "reference_count": q.RefCode.nunique(), "references": ";".join(sorted(q.RefCode.unique())),
            "unresolved_names": ";".join(sorted(set(q.plant) - set(good.plant))),
            "accepted_ids": ";".join(sorted(good.accepted_id.unique()))}

old_support = json.loads((OLD / "fg4_results/source_support.json").read_bytes())
folds = []
for held in FOLDS:
    excluded = bans_global | {r for r, groups in refgroups.items() if held in groups}
    b = baseline[~baseline.RefCode.isin(excluded)]
    assert not any(held in refgroups[r] for r in b.RefCode)
    additions = newledger.iloc[0:0] if held == "84" else newledger
    c = pd.concat([b, additions], ignore_index=True)
    for bat in candidate_units:
        for arm, q, ids in [("frozen_FG4_food", b, old_native_ids), ("plus_primary_Munster_Table2", c, new_native_ids)]:
            counts = info(q[q.bat.eq(bat)], ids)
            if arm == "frozen_FG4_food" and bat in FG5:
                expected = old_support["by_group"][held]["species"][bat]
                assert counts["original_names"] == expected["original_names"]
                assert counts["accepted_native_taxa"] == expected["native_ids"]
                assert counts["coverage"] == expected["coverage"]
                assert counts["qualifies"] == expected["qualifies"]
            folds.append({"held_level2": held, "bat": bat, "arm": arm, "in_fixed_FG5_cohort": bat in FG5, **counts})
support = pd.DataFrame(folds)
write(support, "candidate_species_all_fold_food_support.csv")
write(support[support.bat.eq("sturnira tildae")], "sturnira_tildae_all_fold_food_support.csv")
complete = []
for (bat, arm), q in support.groupby(["bat", "arm"]):
    complete.append({"bat": bat, "arm": arm, "in_fixed_FG5_cohort": bat in FG5,
                     "passes_all_six_folds": bool(q.qualifies.all()), "min_coverage": float(q.coverage.min()),
                     "min_accepted_native_taxa": int(q.accepted_native_taxa.min()),
                     "failed_folds": ";".join(q.loc[~q.qualifies, "held_level2"]),
                     "roster_or_taxon_permission_implied": False})
write(complete, "candidate_food_support_summary.csv")

# Exact fixed-six food-set replay and source-only predictor differences.
GUILDS = {"canopy": FG5[:3], "understory": FG5[3:]}
saved_food = read(OLD / "fg4_results/external_food_sets.csv")
old_plants = {a: set(q.area) for a, q in native.groupby("accepted_id")}
new_plants = {a: set(q.area) for a, q in allnative.groupby("accepted_id")}
set_deltas, updated_sets, resource_rows = [], [], []
for frame, hi in [("core", 84), ("broad", 85)]:
    e = areas[areas.level2.astype(int).between(79, hi)].sort_values("area")
    for held in [g for g in FOLDS if int(g) <= hi]:
        before, after = {}, {}
        for bat in FG5:
            a = support[support.bat.eq(bat) & support.held_level2.eq(held) & support.arm.eq("frozen_FG4_food")].iloc[0]
            c = support[support.bat.eq(bat) & support.held_level2.eq(held) & support.arm.eq("plus_primary_Munster_Table2")].iloc[0]
            before[bat] = set(a.accepted_ids.split(";"))
            after[bat] = set(c.accepted_ids.split(";"))
            old = saved_food[saved_food.frame.eq(frame) & saved_food.level2.eq(held) & saved_food.bat.eq(bat)]
            assert before[bat] == set(old.accepted_id), (frame, held, bat)
            assert before[bat] <= after[bat]
            set_deltas.append({"frame": frame, "held_level2": held, "bat": bat,
                               "before_native_taxa": len(before[bat]), "after_native_taxa": len(after[bat]),
                               "added_accepted_ids": ";".join(sorted(after[bat]-before[bat])),
                               "food_set_changed": before[bat] != after[bat], "coverage_before": a.coverage,
                               "coverage_after": c.coverage, "unresolved_after": c.unresolved_names})
            for aid in sorted(after[bat]):
                updated_sets.append({"frame": frame, "level2": held, "bat": bat, "accepted_id": aid,
                                     "new_to_species_fold_food_set": aid not in before[bat]})
        unions = [set.union(*before.values()), set.union(*after.values())]
        for guild, bats in GUILDS.items():
            opposing = GUILDS["understory" if guild == "canopy" else "canopy"]
            for area in e.area:
                r0 = {b: sum(area in old_plants[p] for p in pp) / len(pp) for b, pp in before.items()}
                r1 = {b: sum(area in new_plants[p] for p in pp) / len(pp) for b, pp in after.items()}
                for bat in bats:
                    row = {"frame": frame, "held_level2": held, "area": area, "bat": bat, "guild": guild,
                           "role": "held" if e.loc[e.area.eq(area), "level2"].iloc[0] == held else "train"}
                    for prefix, resource, plantmap, bg in [("before", r0, old_plants, unions[0]), ("after", r1, new_plants, unions[1])]:
                        row[prefix + "_own_resource"] = resource[bat]
                        row[prefix + "_opposing_resource"] = sum(resource[b] for b in opposing) / len(opposing)
                        row[prefix + "_same_resource"] = sum(resource[b] for b in bats if b != bat) / (len(bats)-1)
                        row[prefix + "_background_resource"] = sum(area in plantmap[p] for p in bg) / len(bg)
                    resource_rows.append(row)
write(set_deltas, "fixed_six_food_set_changes.csv")
write(updated_sets, "fixed_six_updated_external_food_sets.csv")
resource = pd.DataFrame(resource_rows)
assert len(resource) == 1830
write(resource, "fixed_six_resource_predictor_changes.csv")
resource_changes = []
for (frame, held, bat), q in resource.groupby(["frame", "held_level2", "bat"]):
    r = {"frame": frame, "held_level2": held, "bat": bat}
    for term in ["own_resource", "opposing_resource", "same_resource", "background_resource"]:
        delta = (q["after_" + term] - q["before_" + term]).abs()
        r[term + "_changed"] = bool(delta.gt(1e-14).any())
        r[term + "_max_abs_change"] = float(delta.max())
    if held == "84":
        assert not any(r[t + "_changed"] for t in ["own_resource", "opposing_resource", "same_resource", "background_resource"])
    resource_changes.append(r)
write(resource_changes, "fixed_six_resource_change_summary.csv")

# Do not import NeoFrugivory's 83 Munster strings as if all were Table2 positives.
nf_path = OLD / "neofrugivory_audit/direct_primary_candidate_records.tsv"
nf = read(nf_path, "\t")
cells = read(OLD / "munster2011/table2_all_cells_audit.tsv", "\t")
positive_keys = set(zip(newledger.bat, newledger.plant))
nf_munster = nf[nf.Study.eq("Musnter_2011")].copy()
nf_munster["bat_normalized_only"] = nf_munster.Animal_sp_paper.map(source.norm)
nf_munster["plant_normalized_only"] = nf_munster.Plant_sp_paper.map(source.norm)
nf_munster["matches_positive_primary_Table2_exact_names"] = [(b, p) in positive_keys for b, p in zip(nf_munster.bat_normalized_only, nf_munster.plant_normalized_only)]
zero_keys = {(source.norm(r.bat_species_source), source.norm(r.plant_binomial_source)) for r in cells.itertuples()
             if r.source_item_category == "named_plant_species" and r.occurrence_count == "0"}
nf_munster["zero_in_primary_Table2_exact_names"] = [(b, p) in zero_keys for b, p in zip(nf_munster.bat_normalized_only, nf_munster.plant_normalized_only)]
nf_munster["primary_Table2_status"] = ["positive_named_cell" if a else "zero_named_cell" if b else "no_exact_positive_or_zero_named_cell_match"
                                      for a, b in zip(nf_munster.matches_positive_primary_Table2_exact_names, nf_munster.zero_in_primary_Table2_exact_names)]
nf_munster["use_rule"] = "use reconstructed primary table; unmatched NF records not automatically false or admitted"
write(nf_munster, "neofrugivory_munster_primary_overlap.csv")
other = nf[nf.Study.ne("Musnter_2011")].copy()
other["FG6_intake_status"] = "held_not_primary_verified; no accepted plant IDs assigned by this audit"
write(other, "other_direct_primary_candidates_held.csv")
sources = []
for (study, code), q in nf.groupby(["Study", "joined_ref_code"]):
    sources.append({"Study": study, "reference_code": code, "NF_rows": len(q), "raw_bat_names": ";".join(sorted(q.Animal_sp_paper.unique())),
                    "reference_countries": ";".join(sorted(q.nf_reference_Country.unique())),
                    "status": "primary_Table2_reconstructed_separately" if study == "Musnter_2011" else "primary_verification_required",
                    "full_reference_geography_required": True, "new_source_rows_admitted_to_fit": 0})
write(sources, "direct_candidate_source_queue.csv")

by_bat = []
for bat, q in newledger.groupby("bat"):
    good = q[q.accepted_food_predictor_candidate]
    by_bat.append({"bat": bat, "primary_positive_named_links": len(q), "author_resolved_links": len(good),
                   "unresolved_links_retained_in_denominator": len(q)-len(good), "in_fixed_FG5_cohort": bat in FG5,
                   "already_in_baseline_eligible_accepted_food_set": int(good.already_in_baseline_eligible_accepted_bat_plant_set.sum()),
                   "new_accepted_food_pairs_globally": int((~good.already_in_baseline_eligible_accepted_bat_plant_set).sum()),
                   "held84_additions": 0})
write(by_bat, "munster2011_candidate_census_by_bat.csv")
receipt = {"status": "INPUT_AUDIT_COMPLETE", "reads_outcomes": False, "new_models_fitted": 0,
           "audit_script_sha256": shasum(Path(__file__)), "shared_source_loader_sha256": shasum(OLD / "fg3_resource_guild_support.py"),
           "source_inputs": {str(p.relative_to(ROOT)): shasum(p) for p in [pair_path, resolution_path, native_path, nf_path]},
           "baseline_input_pins": source.PINS, "baseline_read_allowlist_receipt": source_reads,
           "baseline_food_support_matches_FG4_six_species": True,
           "primary_Table2_named_positive_pairs": 51, "author_resolved_pairs": 44, "unresolved_pairs_in_coverage_denominator": 7,
           "unresolved_plant": "Piper gaudichaudianum Kunth", "resolved_accepted_plants": 10, "strict_native_rows": 101,
           "fixed_FG5_six_primary_positive_pairs": int(newledger.in_fixed_FG5_cohort.sum()),
           "fixed_FG5_six_resolved_pairs": int((newledger.in_fixed_FG5_cohort & newledger.accepted_food_predictor_candidate).sum()),
           "whole_reference_geography": {"site": "Salto Morato, Parana, Brazil", "WGSRPD_area": "BZS", "WGSRPD_level2": "84", "all_Munster_rows_excluded_when_held": "84"},
           "native_overlap_checks": native_overlap,
           "NF_Munster_raw_rows": 83, "NF_Munster_positive_Table2_exact_name_pairs": int(nf_munster.matches_positive_primary_Table2_exact_names.sum()),
           "NF_Munster_zero_Table2_exact_name_pairs": int(nf_munster.zero_in_primary_Table2_exact_names.sum()),
           "other_NF_direct_candidate_rows_held": len(other),
           "NF_not_new_independent_evidence": {"NeoBat_derived_rows": 1752, "Bredt_secondary_rows": 343, "Stevenson_secondary_rows": 15},
           "no_bat_synonyms_or_splits_resolved": True,
           "fixed_six_food_update_all_fold_gate": bool(support[support.arm.eq("plus_primary_Munster_Table2") & support.in_fixed_FG5_cohort].qualifies.all()),
           "sturnira_tildae_expansion_gate": bool(support[support.arm.eq("plus_primary_Munster_Table2") & support.bat.eq("sturnira tildae")].qualifies.all()),
           "fixed_six_food_sets_changed": int(pd.DataFrame(set_deltas).food_set_changed.sum()),
           "fixed_six_food_sets_total": len(set_deltas), "fixed_six_source_only_resource_rows": len(resource),
           "fixed_six_resource_sets_changed": {t: int(pd.DataFrame(resource_changes)[t + "_changed"].sum()) for t in ["own_resource", "opposing_resource", "same_resource", "background_resource"]}}
(HERE / "food_support_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
print(json.dumps(receipt, indent=2))
