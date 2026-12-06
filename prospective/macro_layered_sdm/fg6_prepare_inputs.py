"""Build FG6 frozen designs without reading any bat response or model score."""
import argparse
import hashlib
import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
SOURCE_SHA = "2c79fdbd1d7bafc0e71f9a48b4882edd8ea411c4750d11fb8f2b6aff176a87f0"
FG4_SHA = "e7a02e36ed0403221c2caf20cdbcc74b17a59801fe953f2f7212382e5078352a"
FG5_SHA = "8d69a8ebfe59466e11614ef2fc712f072db4e52cf75d093e44db01f929b5b739"
LATER_SHA = "42a8fa34d2bfef2cb88d50e877a6aaeccc374d7a339c531a96023c05f6f53340"
NATIVE_SHA = "34c5d540ca85a3ab10ae34ec35f7cc5c2d311ba40e1739d8a1188f5cde76adfa"
NAMES_SHA = "95513a36437bdc657aae5be601fb971d05f680ab35af931c7e03308448cc6efe"
BASE = ["bio1", "bio4", "bio5", "bio6", "bio12", "bio15", "within_entropy", "between_js", "horizontal_entropy", "RH98", "npp", "x", "y"]
RES = ["own_resource", "opposing_resource", "same_resource", "background_resource"]
SIX = {"canopy": ["artibeus obscurus", "artibeus lituratus", "chiroderma villosum"],
       "understory": ["rhinophylla pumilio", "carollia perspicillata", "carollia brevicauda"]}
SEVEN = {**SIX, "understory": SIX["understory"] + ["sturnira tildae"]}
ARMS = {"munster6": SIX, "updated6": SIX, "expanded7": SEVEN}
FOLDS = {"core": ["79", "80", "82", "83", "84"], "broad": ["79", "80", "82", "83", "84", "85"]}
HELD_IDS = {"BPI0409", "BPI0656", "BPI1453", "BPI1454", "BPI1455", "BPI1933", "BPI1934", "BPI1935", "BPI1936", "BPI1938", "BPI1939", "BPI1942", "BPI1943"}
PIPER_IDS = {"BPI2094", "BPI2110", "BPI2121", "BPI2148", "BPI2159"}
ASPERUM_IDS = {"BPI2408", "BPI2409"}
MUNSTER = "MUNSTER2011_UFPR_1884_25960"
REFERENCE_FILES = {
    "fixed_six_resource_predictor_changes.csv": "c4975b9355d89355d9dfdd05fd5eea011789e0679dc03f516e3d2f9b92abb516",
    "scoped_asperum_six_resource_design.csv": "8381efe731813f43d21c32959221dde3274149fe6499a399de23f012da486073",
    "scoped_asperum_seven_resource_design.csv": "ac8a93cf174b7132b7fcaab69be6f599d36e7ee70a1e74c242ffb243de80264f",
    "scoped_asperum_six_external_food_sets.csv": "c17a8b54ef28225f0c4377d432e0edd657aa6291038eb686e4bf3e844ca773f1",
    "scoped_asperum_seven_external_food_sets.csv": "7bbafa3cbe0a8f88e4fd2fc9ef7dadbdf466635c275be11753ab880d15d108fe",
}

def require(x, name):
    if not bool(x):
        raise ValueError(name)

def sha(x):
    return hashlib.sha256(x).hexdigest()

def dump(x):
    return json.dumps(x, indent=2, allow_nan=False, default=lambda x: x.item() if isinstance(x, np.generic) else str(x))

def csv(b, **kwargs):
    return pd.read_csv(io.BytesIO(b), **kwargs)

def strings(b, sep=","):
    return csv(b, sep=sep, dtype=str, keep_default_na=False)

def archive(p, digest):
    b = p.read_bytes()
    require(sha(b) == digest, p.name + " SHA256")
    z = zipfile.ZipFile(io.BytesIO(b))
    require(z.testzip() is None, p.name + " CRC")
    return z

def main(root, out):
    out.mkdir(parents=True, exist_ok=True)
    require(sha((HERE / "fg3_resource_guild_support.py").read_bytes()) == SOURCE_SHA, "frozen source loader")
    import fg3_resource_guild_support as source
    L, sites, native, names, raw, refs, area_meta, unsafe, refgroups, reads = source.inputs(root)
    z4 = archive(root / "fg4.zip", FG4_SHA)
    # These are deliberately the only FG4/FG5 tables opened here.
    old_support = json.loads(z4.read("source_support.json"))
    old_food = strings(z4.read("external_food_sets.csv"))
    E = csv(z4.read("area_predictors.csv"), dtype={"area": str, "level2": str})
    z5 = archive(root / "fg5.zip", FG5_SHA)
    frozen5 = csv(z5.read("frozen_design_replay.csv"), dtype={"held_level2": str, "area_level2": str}, float_precision="round_trip")
    require(len(E) == 63 and len(frozen5) == 1830, "frozen design census")
    require(old_support["fixed_cohort"] == SIX, "old six")
    require(E[["area", "level2", "parent_n"]].astype(str).equals(area_meta[["area", "level2", "parent_n"]]), "geographic metadata")
    require(np.isfinite(E[BASE + ["rel_half"]].to_numpy()).all(), "finite predictors")

    # Reconstruct the exact FG4 source changes, without importing its fit code.
    piper = L.RefCode.eq("BPR125") & L.plant.eq("piper aduncum")
    pr = raw.RefCode.eq("BPR125") & raw.CurrentPlantSpecies.map(source.norm).eq("piper aduncum")
    require(piper.sum() == 5 and set(raw.loc[pr, "IDCode"]) == PIPER_IDS, "old five source repairs")
    require(L.loc[piper, "status"].eq("ambiguous").all(), "old Piper status")
    L.loc[piper, ["status", "accepted_id", "accepted_name", "accepted_name_exact"]] = ["matched", "2559296", "Piper aduncum", "True"]
    extra_raw = (HERE / "fg3_source_audit/candidate_native_areas.csv").read_bytes()
    require(sha(extra_raw) == NATIVE_SHA, "old native extraction")
    extra = strings(extra_raw)
    extra.accepted_id = extra.accepted_id.map(source.ident)
    native = pd.concat([native, extra[extra.accepted_id.eq("2559296")]], ignore_index=True).drop_duplicates(["accepted_id", "area"])
    keys = ["bat", "plant", "Interaction", "RefCode", "SiteCode", "PlantFamily"]
    rawkey = raw.assign(bat=raw.CurrentBatSpecies.map(source.norm), plant=raw.CurrentPlantSpecies.map(source.norm))
    held_keys = set(map(tuple, rawkey[rawkey.IDCode.isin(HELD_IDS)][keys].to_numpy()))
    drop = L[keys].apply(tuple, axis=1).isin(held_keys)
    require(drop.sum() == 13, "all prior taxon holds")
    L = L.loc[~drop].copy()
    bans = unsafe | {"BPR013", "BPR027"}
    require(sorted(unsafe) == old_support["unsafe_refs"], "old unsafe references")
    L = L[L.Interaction.eq("Frugivory") & ~L.RefCode.isin(bans)].copy()

    # Independently reconstruct every positive named primary-table cell.
    later = archive(root / "later.zip", LATER_SHA)
    P = strings(later.read("munster2011/table2_all_positive_named_pairs.tsv"), "\t")
    W = strings(later.read("munster2011_wcvp/wcvp_author_verified_resolution.tsv"), "\t")
    N = strings(later.read("munster2011_wcvp/wcvp_author_verified_native_areas.tsv"), "\t")
    require(len(P) == 51 and P.occurrence_count.astype(int).gt(0).all(), "all positive named cells")
    require(P.bat_species_source.nunique() == 7 and P.plant_binomial_source.nunique() == 11, "primary table species census")
    require(P.country.eq("Brazil").all() and P.state.eq("Paraná").all(), "entire new source geography")
    require(P.whole_reference_food_geography.eq("single_reserve_all_sampling_sites_in_Parana_Brazil").all(), "entire reserve")
    require(N[["introduced", "extinct", "location_doubtful"]].astype(float).eq(0).all().all(), "new fixed strict native flags")
    new_native = pd.DataFrame({"accepted_id": N.plant_name_id.map(source.ident), "area": N.area_code_l3}).drop_duplicates()
    require(len(new_native) == 101 and new_native.accepted_id.nunique() == 10, "new native census")
    for aid in set(native.accepted_id) & set(new_native.accepted_id):
        require(set(native.loc[native.accepted_id.eq(aid), "area"]) == set(new_native.loc[new_native.accepted_id.eq(aid), "area"]), "unchanged overlapping native taxon " + aid)
    q = P.merge(W, left_on="plant_binomial_source", right_on="source_binomial", validate="many_to_one")
    new = []
    for r in q.to_dict("records"):
        aid = source.ident(r["selected_accepted_plant_name_id"])
        new.append({"input_row_id": f'MUNSTER2011_T2_R{r["source_row_index"]}_C{r["source_column_index"]}',
                    "bat": source.norm(r["bat_species_source"]), "plant": source.norm(r["plant_binomial_source"]),
                    "plant_original_authored": r["plant_name_source"], "Interaction": "Frugivory", "RefCode": MUNSTER,
                    "SiteCode": "MUNSTER2011_SALTO_MORATO", "area": "BZS", "PlantFamily": r["plant_family_source"],
                    "status": "matched" if aid else "unresolved_source_author", "accepted_id": aid,
                    "accepted_name": r["selected_accepted_name"], "source_count_not_weight": int(r["occurrence_count"]),
                    "source_url": r["source_url"], "source_table": "2", "source_page": "27"})
    new = pd.DataFrame(new)
    require(new.accepted_id.ne("").sum() == 44 and not new.duplicated(["bat", "plant"]).any(), "resolved primary-table census")
    require(set(new.loc[new.accepted_id.eq(""), "plant"]) == {"piper gaudichaudianum"}, "unresolved authored name retained")
    require(not ((new.bat == "sturnira tildae") & (new.plant == "rubus rosifolius")).any(), "no zero-cell transcription error")
    new.to_csv(out / "munster_primary_ledger.csv", index=False)
    refgroups = {**refgroups, MUNSTER: {"84"}}
    native_m = pd.concat([native, new_native], ignore_index=True).drop_duplicates(["accepted_id", "area"])
    lm = pd.concat([L, new], ignore_index=True).fillna("")

    # Explicit FG6 reassessment, applied to both rows from the whole source.
    name_raw = (HERE / "fg3_source_audit/candidate_exact_names.csv").read_bytes()
    require(sha(name_raw) == NAMES_SHA, "fixed name metadata")
    candidate = strings(name_raw)
    candidate.plant_name_id = candidate.plant_name_id.map(source.ident)
    match = candidate[(candidate.taxon_name == "Solanum asperum") & (candidate.taxon_authors == "Rich.")]
    require(len(match) == 1 and match.iloc[0].plant_name_id == "3031520" and match.iloc[0].ipni_id == "818335-1" and match.iloc[0].taxon_status == "Accepted", "unique exact authored identity")
    a_raw = rawkey.RefCode.eq("BPR158") & rawkey.plant.eq("solanum asperum") & rawkey.Interaction.eq("Frugivory")
    require(set(rawkey.loc[a_raw, "IDCode"]) == ASPERUM_IDS, "two raw source IDs")
    amask = lm.RefCode.eq("BPR158") & lm.plant.eq("solanum asperum") & lm.Interaction.eq("Frugivory")
    require(amask.sum() == 2 and lm.loc[amask, "status"].eq("ambiguous").all(), "two original ambiguities")
    require(set(lm.loc[amask, "bat"]) == {"carollia perspicillata", "sturnira tildae"}, "symmetric source rule")
    require(lm.loc[amask, "candidate_ids"].map(lambda x: "3031520" in x.split(";")).all(), "existing candidate inclusion")
    lu = lm.copy(deep=True)
    lu.loc[amask, ["status", "accepted_id", "accepted_name", "accepted_name_exact"]] = ["matched", "3031520", "Solanum asperum", "True"]
    require(lu.loc[~amask].equals(lm.loc[~amask]), "no unrelated source mutation")
    a_native = extra[extra.accepted_id.eq("3031520")]
    require(len(a_native) == 19, "19 frozen native areas")
    native_u = pd.concat([native_m, a_native], ignore_index=True).drop_duplicates(["accepted_id", "area"])
    rawkey.loc[a_raw].to_csv(out / "scoped_asperum_source_rows.csv", index=False)
    native_u.to_csv(out / "native_areas.csv", index=False)
    lu.to_csv(out / "updated_source_ledger.csv", index=False)

    all_rows, food_rows, support_rows, changes = [], [], [], []
    resource_error = 0.
    reference_by_arm = {
        "munster6": "fixed_six_resource_predictor_changes.csv",
        "updated6": "scoped_asperum_six_resource_design.csv",
        "expanded7": "scoped_asperum_seven_resource_design.csv"}
    reference_food = {"updated6": "scoped_asperum_six_external_food_sets.csv", "expanded7": "scoped_asperum_seven_external_food_sets.csv"}
    for f, pin in REFERENCE_FILES.items():
        require(sha((HERE / "food_audit" / f).read_bytes()) == pin, "independent reference " + f)
    # Baseline food identities are replayed without reading baseline outcomes.
    for frame, folds in FOLDS.items():
        for held in folds:
            excluded = bans | {r for r, gs in refgroups.items() if held in gs}
            for bat in sum(SIX.values(), []):
                good = L[L.bat.eq(bat) & ~L.RefCode.isin(excluded) & L.status.eq("matched") & L.accepted_id.isin(set(native.accepted_id))]
                old_ids = set(old_food.loc[old_food.frame.eq(frame) & old_food.level2.eq(held) & old_food.bat.eq(bat), "accepted_id"])
                require(set(good.accepted_id) == old_ids, "old food replay")
    for arm, guilds in ARMS.items():
        ledger, nat = (lm, native_m) if arm == "munster6" else (lu, native_u)
        plant_areas = {p: set(t.area) for p, t in nat.groupby("accepted_id")}
        arm_rows, arm_food = [], []
        for frame, folds in FOLDS.items():
            hi = 84 if frame == "core" else 85
            env = E[E.level2.astype(int).between(79, hi)].sort_values("area")
            require(len(env) == old_support["frames"][frame]["areas"], "same areas")
            for held in folds:
                excluded = bans | {r for r, gs in refgroups.items() if held in gs}
                l = ledger[~ledger.RefCode.isin(excluded) & ledger.bat.isin(sum(guilds.values(), []))]
                require(not any(held in refgroups[r] for r in l.RefCode), "whole-reference exclusion")
                sets = {}
                for guild, bats in guilds.items():
                    for bat in bats:
                        q = l[l.bat.eq(bat)]
                        good = q[q.status.eq("matched") & q.accepted_id.isin(plant_areas)]
                        n, covered, taxa = q.plant.nunique(), good.plant.nunique(), good.accepted_id.nunique()
                        require(n > 0 and taxa >= 3 and covered * 5 >= n * 4, "fixed support gate " + arm + frame + held + bat)
                        support_rows.append({"arm": arm, "frame": frame, "held_level2": held, "guild": guild, "bat": bat,
                                             "original_names": n, "resolved_original_names": covered, "coverage": covered / n,
                                             "accepted_native_taxa": taxa, "unresolved_names": ";".join(sorted(set(q.plant) - set(good.plant))),
                                             "all_refs": ";".join(sorted(q.RefCode.unique())), "qualifies": True})
                        sets[bat] = set(good.accepted_id)
                        for aid, p in good.groupby("accepted_id"):
                            arm_food.append({"arm": arm, "frame": frame, "level2": held, "bat": bat, "accepted_id": aid,
                                             "supporting_refs": ";".join(sorted(p.RefCode.unique())), "food_set_native_taxa": taxa})
                union = set.union(*sets.values())
                own = {s: np.array([sum(a in plant_areas[p] for p in ids) / len(ids) for a in env.area]) for s, ids in sets.items()}
                bg = np.array([sum(a in plant_areas[p] for p in union) / len(union) for a in env.area])
                for guild, bats in guilds.items():
                    other = guilds["understory" if guild == "canopy" else "canopy"]
                    opp = np.mean([own[s] for s in other], axis=0)
                    for bat in bats:
                        same = np.mean([own[s] for s in bats if s != bat], axis=0)
                        for j, a in enumerate(env.to_dict("records")):
                            arm_rows.append({"arm": arm, "frame": frame, "held_level2": held, "role": "held" if a["level2"] == held else "train",
                                             "area": a["area"], "area_level2": a["level2"], "bat": bat, "guild": guild,
                                             "parent_n": int(a["parent_n"]), **{c: a[c] for c in BASE + ["rel_half"]},
                                             "own_resource": own[bat][j], "opposing_resource": opp[j], "same_resource": same[j],
                                             "background_resource": bg[j], "own_native_taxa": len(sets[bat]), "background_native_taxa": len(union)})
        D = pd.DataFrame(arm_rows)
        keys = ["frame", "held_level2", "area", "bat"]
        ref = csv((HERE / "food_audit" / reference_by_arm[arm]).read_bytes(), dtype={"held_level2": str})
        if arm == "munster6":
            ref = ref.rename(columns={"after_" + c: c for c in RES})
        a, b = D.set_index(keys).sort_index(), ref.set_index(keys).sort_index()
        require(a.index.equals(b.index), "independent full-design keys " + arm)
        err = float(np.max(np.abs(a[RES].to_numpy() - b[RES].to_numpy())))
        require(err < 1e-12 and a["role"].equals(b["role"]) and a["guild"].equals(b["guild"]), "independent resources " + arm)
        resource_error = max(resource_error, err)
        F = pd.DataFrame(arm_food)
        if arm in reference_food:
            q = strings((HERE / "food_audit" / reference_food[arm]).read_bytes())
            k = ["frame", "level2", "bat", "accepted_id"]
            require(F.set_index(k).sort_index()[["supporting_refs"]].equals(q.set_index(k).sort_index()[["supporting_refs"]]), "independent food IDs and full refs " + arm)
        if arm != "expanded7":
            old = frozen5.set_index(keys).sort_index()
            require(a.index.equals(old.index), "same-six design keys")
            cf_error = float(np.max(np.abs(a[BASE + ["rel_half"]].to_numpy() - old[BASE + ["rel_half"]].to_numpy())))
            require(cf_error == 0, "exact fixed CF predictors")
            h = a.index.get_level_values("held_level2") == "84"
            require(np.array_equal(a.loc[h, RES].to_numpy(), old.loc[h, RES].to_numpy()), "held84 same-six exact resource negative control")
        changes.append({"arm": arm, "design_rows": len(D), "held_rows": int(D.role.eq("held").sum()), "food_rows": len(F), "independent_resource_max_abs_error": err,
                        "species": guilds, "new_response_values_read": False})
        all_rows.extend(arm_rows)
        food_rows.extend(arm_food)
    design = pd.DataFrame(all_rows)
    require(len(design) == 5795 and design.role.eq("held").sum() == 1007, "complete three-arm census")
    design.to_csv(out / "design.csv", index=False)
    pd.DataFrame(food_rows).to_csv(out / "external_food_sets.csv", index=False)
    pd.DataFrame(support_rows).to_csv(out / "species_fold_support.csv", index=False)
    (out / "reference_geography.json").write_text(dump({r: sorted(g) for r, g in sorted(refgroups.items())}) + "\n")
    receipt = {"stage": "FG6 frozen input support", "status": "PASS", "new_response_values_read": False, "new_models_fitted": 0,
               "cohorts": ARMS, "arms": changes, "source_pins": {**source.PINS, "fg4.zip": FG4_SHA, "fg5.zip": FG5_SHA, "later.zip": LATER_SHA},
               "whole_reference_exclusions": True, "label_refs": ["BPR013", "BPR027"], "unsafe_refs": sorted(unsafe),
               "new_reference": {"id": MUNSTER, "level2": ["84"], "positive_named_links": 51, "resolved_links": 44, "unresolved_links_kept": 7},
               "source_scoped_asperum_raw_ids": sorted(ASPERUM_IDS), "asperum_native_rows": 19,
               "independent_resource_max_abs_error": resource_error, "same_six_CF_and_held84_resource_values_exact": True,
               "support_rule": ">=3 native taxa and resolved_original_names*5 >= original_names*4 in all fixed folds",
               "independent_reference_sha256": REFERENCE_FILES,
               "scope": "Historical operational source names; no modern voucher recertification. S.grandiflorum compatibility hold and Piper partial-author hold retained."}
    (out / "source_support.json").write_text(dump(receipt) + "\n")
    manifest = {"preparer_sha256": sha(Path(__file__).read_bytes()), "source_loader_sha256": SOURCE_SHA,
                "new_response_values_read": False, "input_pins": receipt["source_pins"],
                "files": {p.name: {"bytes": p.stat().st_size, "sha256": sha(p.read_bytes())} for p in sorted(out.iterdir()) if p.is_file() and p.name != "manifest.json"}}
    (out / "manifest.json").write_text(dump(manifest) + "\n")
    print(dump({"status": "PASS", "new_response_values_read": False, "arms": changes, "independent_resource_max_abs_error": resource_error}))

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    main(args.root, args.out)
