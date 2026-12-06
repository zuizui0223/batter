"""Independently replay FG6 source-only inputs; never import fitting code."""
import ast
import hashlib
import io
import json
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
WORK = HERE.parent
ROOT = WORK.parent
OUT = WORK / "frozen_inputs"
SIX = {"canopy": ["artibeus obscurus", "artibeus lituratus", "chiroderma villosum"],
       "understory": ["rhinophylla pumilio", "carollia perspicillata", "carollia brevicauda"]}
SEVEN = {**SIX, "understory": SIX["understory"] + ["sturnira tildae"]}
ARMS = {"munster6": SIX, "updated6": SIX, "expanded7": SEVEN}
FOLDS = {"core": ["79", "80", "82", "83", "84"], "broad": ["79", "80", "82", "83", "84", "85"]}
CF = ["bio1", "bio4", "bio5", "bio6", "bio12", "bio15", "within_entropy", "between_js", "horizontal_entropy", "RH98", "npp", "x", "y", "rel_half"]
RES = ["own_resource", "opposing_resource", "same_resource", "background_resource"]
MUNSTER = "MUNSTER2011_UFPR_1884_25960"
HELD_IDS = {"BPI0409", "BPI0656", "BPI1453", "BPI1454", "BPI1455", "BPI1933", "BPI1934", "BPI1935", "BPI1936", "BPI1938", "BPI1939", "BPI1942", "BPI1943"}
KEYS = ["bat", "plant", "Interaction", "RefCode", "SiteCode", "PlantFamily"]
EXPECTED_FILES = {"design.csv", "external_food_sets.csv", "munster_primary_ledger.csv", "native_areas.csv", "reference_geography.json", "scoped_asperum_source_rows.csv", "source_support.json", "species_fold_support.csv", "updated_source_ledger.csv"}

def sha(b):
    return hashlib.sha256(b).hexdigest()

def norm(x):
    return " ".join(str(x).replace("_", " ").strip().casefold().split())

def ident(x):
    x = str(x).strip()
    return x[:-2] if x.endswith(".0") and x[:-2].isdigit() else x

def table(b, sep=",", encoding="utf-8"):
    return pd.read_csv(io.BytesIO(b), sep=sep, dtype=str, keep_default_na=False, encoding=encoding)

def archive(path, pin):
    raw = Path(path).read_bytes()
    assert sha(raw) == pin, path
    return zipfile.ZipFile(io.BytesIO(raw))

manifest = json.loads((OUT / "manifest.json").read_bytes())
assert set(manifest["files"]) == EXPECTED_FILES
for name, meta in manifest["files"].items():
    b = (OUT / name).read_bytes()
    assert len(b) == meta["bytes"] and sha(b) == meta["sha256"], name
preparer = (WORK / "fg6_prepare_inputs.py").read_bytes()
assert sha(preparer) == manifest["preparer_sha256"]
assert sha((WORK / "fg3_resource_guild_support.py").read_bytes()) == manifest["source_loader_sha256"]
# Static read-scope review complements the frozen helper's source-table allowlist.
tree = ast.parse(preparer)
zip_reads = sorted(n.args[0].value for n in ast.walk(tree) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute)
                   and n.func.attr == "read" and n.args and isinstance(n.args[0], ast.Constant) and isinstance(n.args[0].value, str))
assert zip_reads == sorted(["source_support.json", "external_food_sets.csv", "area_predictors.csv", "frozen_design_replay.csv",
                            "munster2011/table2_all_positive_named_pairs.tsv", "munster2011_wcvp/wcvp_author_verified_resolution.tsv",
                            "munster2011_wcvp/wcvp_author_verified_native_areas.tsv"])
assert b"np.load(" not in preparer and b"from fg4_expanded_guild_macro" not in preparer

z58 = archive(ROOT / "fg4_work/inputs/b58f.zip", "467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e")
zn = archive(ROOT / "fg4_work/inputs/neobat.zip", "9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1")
z4 = archive(ROOT / "fg4_work/inputs/fg4_verified.zip", "e7a02e36ed0403221c2caf20cdbcc74b17a59801fe953f2f7212382e5078352a")
zl = archive(ROOT / "fg4_work/FG4_later_intake.zip", "42a8fa34d2bfef2cb88d50e877a6aaeccc374d7a339c531a96023c05f6f53340")
L = table(z58.read("resource_source_ledger.csv"))
sites = table(z58.read("site_botanical_area.csv"))
native0 = table(z58.read("plant_native_areas.csv"))
raw = table(zn.read("NeoBat_Interactions_Records.csv"), encoding="latin-1")
old_support = json.loads(z4.read("source_support.json"))
E = pd.read_csv(io.BytesIO(z4.read("area_predictors.csv")), dtype={"area": str, "level2": str})
groups = json.loads((ROOT / "fg4_work/inputs/area_groups.json").read_bytes())
assert sha(json.dumps(groups, sort_keys=True, separators=(",", ":")).encode()) == "e7a56a8d0838b73b6697897e3b347c66cb8aa3b9d88e280df282477a6071f2cf"
site_lookup = sites.set_index("SiteCode").to_dict("index")
refgroups, unsafe = defaultdict(set), set()
for r in raw[["RefCode", "SiteCode"]].to_dict("records") + sites[["RefCode", "SiteCode"]].to_dict("records"):
    s = site_lookup[r["SiteCode"]]
    if s["area_status"] != "UNIQUE":
        unsafe.add(r["RefCode"])
    else:
        refgroups[r["RefCode"]].add(groups[s["area"]])
assert sorted(unsafe) == old_support["unsafe_refs"]
refgroups[MUNSTER] = {"84"}
assert {r: sorted(g) for r, g in refgroups.items()} == json.loads((OUT / "reference_geography.json").read_bytes())
bans = unsafe | {"BPR013", "BPR027"}
raw["bat"] = raw.CurrentBatSpecies.map(norm)
raw["plant"] = raw.CurrentPlantSpecies.map(norm)
holdkeys = {tuple(x) for x in raw[raw.IDCode.isin(HELD_IDS)][KEYS].to_numpy()}
keep = [tuple(x) not in holdkeys for x in L[KEYS].to_numpy()]
assert sum(not x for x in keep) == 13
L = L.loc[keep].copy()
p = L.RefCode.eq("BPR125") & L.plant.eq("piper aduncum")
assert p.sum() == 5
L.loc[p, ["status", "accepted_id", "accepted_name", "accepted_name_exact"]] = ["matched", "2559296", "Piper aduncum", "True"]
L = L[L.Interaction.eq("Frugivory") & ~L.RefCode.isin(bans)].copy()
extra = table((ROOT / "fg3_work/source_audit/candidate_native_areas.csv").read_bytes())
extra.accepted_id = extra.accepted_id.map(ident)
native0 = pd.concat([native0, extra[extra.accepted_id.eq("2559296")]], ignore_index=True).drop_duplicates(["accepted_id", "area"])

P = table(zl.read("munster2011/table2_all_positive_named_pairs.tsv"), "\t")
W = table(zl.read("munster2011_wcvp/wcvp_author_verified_resolution.tsv"), "\t")
N = table(zl.read("munster2011_wcvp/wcvp_author_verified_native_areas.tsv"), "\t")
assert len(P) == 51 and P.occurrence_count.astype(int).gt(0).all()
assert P.whole_reference_food_geography.eq("single_reserve_all_sampling_sites_in_Parana_Brazil").all()
assert N[["introduced", "extinct", "location_doubtful"]].astype(float).eq(0).all().all()
M = []
for r in P.merge(W, left_on="plant_binomial_source", right_on="source_binomial", validate="many_to_one").to_dict("records"):
    aid = ident(r["selected_accepted_plant_name_id"])
    M.append({"input_row_id": f'MUNSTER2011_T2_R{r["source_row_index"]}_C{r["source_column_index"]}',
              "bat": norm(r["bat_species_source"]), "plant": norm(r["plant_binomial_source"]), "plant_original_authored": r["plant_name_source"],
              "Interaction": "Frugivory", "RefCode": MUNSTER, "SiteCode": "MUNSTER2011_SALTO_MORATO", "area": "BZS",
              "PlantFamily": r["plant_family_source"], "status": "matched" if aid else "unresolved_source_author",
              "accepted_id": aid, "accepted_name": r["selected_accepted_name"], "source_count_not_weight": r["occurrence_count"],
              "source_url": r["source_url"], "source_table": "2", "source_page": "27"})
M = pd.DataFrame(M)
actual_m = table((OUT / "munster_primary_ledger.csv").read_bytes())
assert Counter(map(tuple, M[actual_m.columns].to_numpy())) == Counter(map(tuple, actual_m.to_numpy()))
assert M.status.eq("matched").sum() == 44
assert M.loc[M.status.ne("matched"), "plant"].eq("piper gaudichaudianum").all()
nat_m = pd.concat([native0, pd.DataFrame({"accepted_id": N.plant_name_id.map(ident), "area": N.area_code_l3})], ignore_index=True).drop_duplicates(["accepted_id", "area"])
lm = pd.concat([L, M], ignore_index=True).fillna("")
lu = lm.copy(deep=True)
amask = lu.RefCode.eq("BPR158") & lu.plant.eq("solanum asperum") & lu.Interaction.eq("Frugivory")
assert amask.sum() == 2 and set(lu.loc[amask, "bat"]) == {"carollia perspicillata", "sturnira tildae"}
original_ids = raw[raw.RefCode.eq("BPR158") & raw.plant.eq("solanum asperum") & raw.Interaction.eq("Frugivory")]
assert set(original_ids.IDCode) == {"BPI2408", "BPI2409"}
assert set(map(tuple, original_ids[KEYS].to_numpy())) == set(map(tuple, lu.loc[amask, KEYS].to_numpy()))
assert lu.loc[amask, "status"].eq("ambiguous").all()
lu.loc[amask, ["status", "accepted_id", "accepted_name", "accepted_name_exact"]] = ["matched", "3031520", "Solanum asperum", "True"]
assert lu.loc[~amask].equals(lm.loc[~amask])
nat_u = pd.concat([nat_m, extra[extra.accepted_id.eq("3031520")]], ignore_index=True).drop_duplicates(["accepted_id", "area"])
assert len(extra[extra.accepted_id.eq("3031520")]) == 19
actual_l = table((OUT / "updated_source_ledger.csv").read_bytes())
assert set(actual_l.columns) == set(lu.columns)
expected_l = lu[actual_l.columns].copy()
compared_l = actual_l.copy()
# Pandas concatenation renders new integer source counts as "N.0" in the
# combined ledger. Canonicalize this metadata only; counts never weight a fit.
for q in [expected_l, compared_l]:
    q["source_count_not_weight"] = q.source_count_not_weight.map(ident)
assert Counter(map(tuple, expected_l.to_numpy())) == Counter(map(tuple, compared_l.to_numpy()))
actual_n = table((OUT / "native_areas.csv").read_bytes())
assert set(map(tuple, nat_u[["accepted_id", "area"]].to_numpy())) == set(map(tuple, actual_n[["accepted_id", "area"]].to_numpy()))

D = pd.read_csv(OUT / "design.csv", dtype={"held_level2": str, "area_level2": str}, float_precision="round_trip")
F = table((OUT / "external_food_sets.csv").read_bytes())
S = table((OUT / "species_fold_support.csv").read_bytes())
assert len(D) == 5795 and D.role.eq("held").sum() == 1007
assert len(F) == 7428 and len(S) == 209
dk = ["arm", "frame", "held_level2", "area", "bat"]
fk = ["arm", "frame", "level2", "bat", "accepted_id"]
sk = ["arm", "frame", "held_level2", "bat"]
assert not D.duplicated(dk).any() and not F.duplicated(fk).any() and not S.duplicated(sk).any()
DD, FF, SS = D.set_index(dk), F.set_index(fk), S.set_index(sk)
assert not {"observed", "response", "species_area_mapped_fraction", "prediction", "eta"}.intersection(D.columns)
expected_design, expected_food, expected_support = set(), set(), set()
resource_error, environment_error, coverage_error = 0., 0., 0.
arm_summary = []
denominator_checks = 0
for arm, guilds in ARMS.items():
    ledger, native = (lm, nat_m) if arm == "munster6" else (lu, nat_u)
    plant_areas = {p: set(q.area) for p, q in native.groupby("accepted_id")}
    species = sum(guilds.values(), [])
    assert set(D.loc[D.arm.eq(arm), "bat"]) == set(species)
    for frame, folds in FOLDS.items():
        e = E[E.level2.astype(int).between(79, 84 if frame == "core" else 85)]
        for held in folds:
            q = ledger[ledger.bat.isin(species) & ~ledger.RefCode.map(lambda r: held in refgroups[r])]
            sets = {}
            for guild, bats in guilds.items():
                for bat in bats:
                    l = q[q.bat.eq(bat)]
                    good = l[l.status.eq("matched") & l.accepted_id.isin(plant_areas)]
                    total, covered = l.plant.nunique(), good.plant.nunique()
                    sets[bat] = set(good.accepted_id)
                    assert len(sets[bat]) >= 3 and covered * 5 >= total * 4
                    key = (arm, frame, held, bat)
                    expected_support.add(key)
                    got = SS.loc[key]
                    assert got["guild"] == guild and got.qualifies == "True"
                    assert int(got.original_names) == total and int(got.resolved_original_names) == covered
                    assert int(got.accepted_native_taxa) == len(sets[bat])
                    assert got.unresolved_names == ";".join(sorted(set(l.plant)-set(good.plant)))
                    assert got.all_refs == ";".join(sorted(l.RefCode.unique()))
                    coverage_error = max(coverage_error, abs(float(got.coverage)-covered/total))
                    if held != "84" and bat in set(M.bat):
                        assert "piper gaudichaudianum" in set(l.plant)
                        denominator_checks += 1
                    for aid in sets[bat]:
                        key = (arm, frame, held, bat, aid)
                        expected_food.add(key)
                        got = FF.loc[key]
                        sr = set(good.loc[good.accepted_id.eq(aid), "RefCode"])
                        assert got.supporting_refs == ";".join(sorted(sr))
                        assert int(got.food_set_native_taxa) == len(sets[bat])
                        assert all(held not in refgroups[r] for r in sr)
                        assert not sr.intersection(bans)
            union = set.union(*sets.values())
            for a in e.to_dict("records"):
                own = {b: sum(a["area"] in plant_areas[p] for p in ids) / len(ids) for b, ids in sets.items()}
                bg = sum(a["area"] in plant_areas[p] for p in union) / len(union)
                for guild, bats in guilds.items():
                    opposite = guilds["understory" if guild == "canopy" else "canopy"]
                    for bat in bats:
                        key = (arm, frame, held, a["area"], bat)
                        expected_design.add(key)
                        got = DD.loc[key]
                        assert got.guild == guild and got.area_level2 == a["level2"] and int(got.parent_n) == int(a["parent_n"])
                        assert got.role == ("held" if a["level2"] == held else "train")
                        assert int(got.own_native_taxa) == len(sets[bat]) and int(got.background_native_taxa) == len(union)
                        values = [own[bat], sum(own[b] for b in opposite)/len(opposite), sum(own[b] for b in bats if b != bat)/(len(bats)-1), bg]
                        resource_error = max(resource_error, max(abs(float(got[r])-v) for r, v in zip(RES, values)))
                        environment_error = max(environment_error, max(abs(float(got[c])-float(a[c])) for c in CF))
    z = D[D.arm.eq(arm)]
    arm_summary.append({"arm": arm, "cohorts": guilds, "design_rows": len(z), "held_rows": int(z.role.eq("held").sum()),
                        "food_rows": int(F.arm.eq(arm).sum()), "species_fold_support_rows": int(S.arm.eq(arm).sum())})
assert set(DD.index) == expected_design and set(FF.index) == expected_food and set(SS.index) == expected_support
assert resource_error <= 1e-12 and environment_error <= 1e-12 and coverage_error <= 1e-15

# Saved FG5 design is an input-only file, not a prediction/response table.
z5 = archive(ROOT / "fg5_work/inputs/fg5_verified.zip", "8d69a8ebfe59466e11614ef2fc712f072db4e52cf75d093e44db01f929b5b739")
old5 = pd.read_csv(io.BytesIO(z5.read("frozen_design_replay.csv")), dtype={"held_level2": str}, float_precision="round_trip")
k = ["frame", "held_level2", "area", "bat"]
old5 = old5.set_index(k).sort_index()
negative_controls = []
for arm in ["munster6", "updated6"]:
    q = D[D.arm.eq(arm)].set_index(k).sort_index()
    assert q.index.equals(old5.index)
    assert np.array_equal(q[CF].to_numpy(), old5[CF].to_numpy())
    held84 = q.index.get_level_values("held_level2") == "84"
    assert np.array_equal(q.loc[held84, RES].to_numpy(), old5.loc[held84, RES].to_numpy())
    negative_controls.append({"arm": arm, "all_CF_exact_to_FG5": True, "held84_resources_exact_to_FG5": True})

receipt = {"status": "PASS", "read_responses_or_model_outputs": False, "models_fitted": 0,
           "frozen_preparer_sha256": manifest["preparer_sha256"], "frozen_manifest_sha256": sha((OUT / "manifest.json").read_bytes()),
           "auditor_sha256": sha(Path(__file__).read_bytes()), "all_frozen_file_hashes_match": True,
           "explicit_preparer_archive_reads": zip_reads, "source_loader_sha256": manifest["source_loader_sha256"],
           "source_ledger_rows": len(actual_l), "root_updated_source_ledger_independently_reconstructed": True,
           "raw_source_repairs": ["BPI2408", "BPI2409"], "unrelated_source_rows_unchanged": True,
           "old_Carollia_holds_preserved": 13, "old_Piper_repairs_preserved": 5,
           "unsafe_references_excluded": len(unsafe), "guild_label_references_excluded": ["BPR013", "BPR027"],
           "all_reference_geographies_independently_reconstructed": True,
           "all_food_refs_external_to_held_group": True, "unresolved_Munster_name_denominator_checks": denominator_checks,
           "all_food_and_design_keys_match": True, "support_thresholds_unchanged_and_all_pass": True,
           "resource_max_abs_difference": resource_error, "environment_max_abs_difference": environment_error,
           "coverage_max_abs_difference": coverage_error, "arms": arm_summary, "negative_controls": negative_controls,
           "cohort_specific_background_union_and_comparator_means_verified": True,
           "caveats": ["Expanded7 changes comparator/background pools as well as adding a species; its held84 predictors are not required to equal fixed6.",
                       "Source ledger retains some historical cached flags such as has_native_area from the original intake; admission and predictors correctly use the validated current native-ID table, not those cached flags.",
                       "This is an input audit, not an audit of any subsequent fit, response extraction, ecological inference or new source-voucher identification."]}
(HERE / "frozen_input_audit_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
print(json.dumps(receipt, indent=2))
