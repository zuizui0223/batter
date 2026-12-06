"""FG3 source-only support and taxonomy audit. No bat outcomes are read."""
import argparse
import hashlib
import io
import json
import re
import zipfile
from pathlib import Path

import pandas as pd

PINS = {
    "b58f.zip": "467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",
    "neobat.zip": "9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",
    "fg1.zip": "c3e8975deea6b4cf3ad35c560dc445a5df016605a358e823137e677b81c4f884",
}
GUILDS = {
    "canopy": ["platyrrhinus helleri", "vampyriscus brocki", "uroderma bilobatum", "artibeus planirostris", "artibeus lituratus", "artibeus obscurus"],
    "understory": ["rhinophylla pumilio", "carollia castanea", "sturnira tildae", "carollia perspicillata"],
}
SPECIES = sum(GUILDS.values(), [])


def require(value, message):
    if not bool(value):
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def blob(data):
    return hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()


def norm(value):
    return " ".join(str(value).strip().casefold().replace("_", " ").split())


def ident(value):
    if pd.isna(value):
        return ""
    value = str(value).strip()
    return value[:-2] if value.endswith(".0") and value[:-2].isdigit() else value


def dump(value):
    return json.dumps(value, indent=2, allow_nan=False, default=lambda x: x.item() if hasattr(x, "item") else str(x))


def inputs(root):
    archives = {}
    members_read = []
    for name, pin in PINS.items():
        raw = (root / name).read_bytes()
        require(sha(raw) == pin, name + " SHA256")
        archives[name] = zipfile.ZipFile(io.BytesIO(raw))
        require(archives[name].testzip() is None, name + " CRC")

    def read(archive, member, encoding="utf-8", usecols=None):
        # An allowlist makes a source-only run unable to read outcome members.
        allowed = {
            "b58f.zip": {"resource_source_ledger.csv", "site_botanical_area.csv", "plant_native_areas.csv", "plant_name_resolution.csv"},
            "neobat.zip": {"NeoBat_Interactions_Records.csv", "NeoBat_Interactions_References.csv", "neobat_binomial_interactions.csv"},
            "fg1.zip": {"area_predictors.csv"},
        }
        require(member in allowed[archive], "outcome/member read prohibited")
        if archive == "fg1.zip":
            require(usecols == ["area", "level2", "parent_n"], "only geographic support columns")
        members_read.append({"archive": archive, "member": member, "usecols": usecols})
        return pd.read_csv(io.BytesIO(archives[archive].read(member)), dtype=str, keep_default_na=False, encoding=encoding, usecols=usecols)

    ledger = read("b58f.zip", "resource_source_ledger.csv")
    sites = read("b58f.zip", "site_botanical_area.csv")
    native = read("b58f.zip", "plant_native_areas.csv")
    names = read("b58f.zip", "plant_name_resolution.csv")
    records = read("neobat.zip", "NeoBat_Interactions_Records.csv", "latin-1")
    refs = read("neobat.zip", "NeoBat_Interactions_References.csv", "latin-1")
    binomial = read("neobat.zip", "neobat_binomial_interactions.csv")
    areas = read("fg1.zip", "area_predictors.csv", usecols=["area", "level2", "parent_n"])
    require((len(ledger), len(sites), len(records), len(refs), len(areas)) == (1840, 200, 2571, 169, 63), "source census")
    require(sites.SiteCode.is_unique and refs.RefCode.is_unique and areas.area.is_unique, "source keys")
    keys = ["bat", "plant", "Interaction", "RefCode", "SiteCode", "PlantFamily"]
    require(ledger[keys].equals(binomial[keys]), "exact source row replay")
    require(set(ledger.RefCode) <= set(refs.RefCode), "reference coverage")
    if (root / "level3.geojson").exists():
        raw = (root / "level3.geojson").read_bytes()
        require(blob(raw) == "91104e5159e31f88154833a51d3b0d1c9271083f", "geometry git blob")
        groups = {str(x["properties"]["LEVEL3_COD"]): str(x["properties"]["LEVEL2_COD"]) for x in json.loads(raw)["features"]}
    else:
        groups = json.loads((root / "area_groups.json").read_text())
    require(sha(json.dumps(groups, sort_keys=True, separators=(",", ":")).encode()) == "e7a56a8d0838b73b6697897e3b347c66cb8aa3b9d88e280df282477a6071f2cf", "canonical area group map")
    require(all(groups[a] == g for a, g in zip(areas.area, areas.level2)), "saved area groups")
    k = pd.concat([records[["RefCode", "SiteCode"]], sites[["RefCode", "SiteCode"]]], ignore_index=True).drop_duplicates()
    k = k.merge(sites[["SiteCode", "area", "area_status"]], on="SiteCode", how="left", validate="many_to_one")
    require(k.area_status.notna().all(), "all raw reference site keys")
    unsafe = set(k.loc[k.area_status != "UNIQUE", "RefCode"])
    safe = k[k.area_status == "UNIQUE"]
    require(set(safe.area) <= set(groups), "reference group coverage")
    refgroups = {r: {groups[a] for a in q.area} for r, q in safe.groupby("RefCode")}
    return ledger, sites, native, names, records, refs, areas, unsafe, refgroups, members_read


def audit(ledger, native, areas, unsafe, refgroups):
    lists = ledger[(ledger.Interaction == "Frugivory") & ledger.bat.isin(SPECIES) & ~ledger.RefCode.isin(unsafe)]
    native_ids = set(native.accepted_id)

    def info(q):
        good = q[(q.status == "matched") & q.accepted_id.isin(native_ids)]
        total = q.plant.nunique()
        cov = good.plant.nunique() / total if total else 0.0
        n = good.accepted_id.nunique()
        return {"native_ids": n, "original_names": total, "coverage": cov, "refs": q.RefCode.nunique(), "qualifies": n >= 3 and cov >= .8}

    by_group = {}
    for g in sorted(set(areas.level2)):
        bans = unsafe | {r for r, gs in refgroups.items() if g in gs}
        ext = lists[~lists.RefCode.isin(bans)]
        require(not any(g in refgroups[r] for r in ext.RefCode), "whole held group leakage")
        detail = {s: info(ext[ext.bat == s]) for s in SPECIES}
        counts = {}
        for guild, sp in GUILDS.items():
            admitted = [s for s in sp if detail[s]["qualifies"]]
            counts[guild] = {"species": admitted, "n": len(admitted), "genera": len({s.split()[0] for s in admitted})}
        by_group[g] = {"banned_refs": len(bans), "species": detail, "guild_support": counts,
                       "both_guilds_pass": all(x["n"] >= 3 and x["genera"] >= 2 for x in counts.values())}
    frames = {}
    for name, hi in [("core", 84), ("broad", 85)]:
        a = areas[areas.level2.astype(int).between(79, hi)]
        eligible = sorted(g for g, n in a.groupby("level2").size().items() if n >= 3 and len(a) - n >= 15 and a.loc[a.level2 != g, "level2"].nunique() >= 3)
        complete = {guild: [s for s in sp if all(by_group[g]["species"][s]["qualifies"] for g in eligible)] for guild, sp in GUILDS.items()}
        held = int(a.level2.isin(eligible).sum())
        passed = len(a) >= 24 and len(eligible) >= 4 and held >= .8 * len(a) and all(len(sp) >= 3 and len({s.split()[0] for s in sp}) >= 2 for sp in complete.values())
        frames[name] = {"status": "SOURCE_SUPPORT_PASS" if passed else "SOURCE_SUPPORT_STOP", "areas": len(a), "parents": int(a.parent_n.astype(int).sum()),
                        "groups": sorted(a.level2.unique()), "eligible_folds": eligible, "held_areas": held,
                        "support_folds": [g for g in eligible if by_group[g]["both_guilds_pass"]],
                        "fixed_species_all_eligible_folds": complete, "group_counts": a.groupby("level2").size().to_dict()}
    return {"global_native_support": {s: info(lists[lists.bat == s]) for s in SPECIES}, "frames": frames,
            "by_group": {g: q for g, q in by_group.items() if 79 <= int(g) <= 85}}


def candidate_audit(root, out, names, ledger):
    import pyreadr
    pins = {
        "wcvp_names.rda": (50703420, "f86957610091162870dfce97b5686d06e0f9b488", "162f17d95d59fb1f36dbb8b2b123c65f6286db6f41a75cbc9126c69227180aad"),
        "wcvp_distributions.rda": (8592108, "6c5fcbdf42590e87e10db204e548712fdbc04769", "bedc27fcb829c1847561fcb0d97d71d2b5e8b96d6d5e85e8a639d59fdcb71069"),
    }
    for name, (size, gitpin, shapin) in pins.items():
        raw = (root / name).read_bytes()
        require(len(raw) == size and blob(raw) == gitpin and sha(raw) == shapin, name + " immutable source")
    n = pyreadr.read_r(str(root / "wcvp_names.rda"))["wcvp_names"]
    require(len(n) == 1448984, "WCVP name census")
    n["_id"] = n.plant_name_id.map(ident)
    n["_aid"] = n.accepted_plant_name_id.map(ident)
    n["_key"] = n.taxon_name.map(norm)
    missing = ledger[(ledger.bat.isin(SPECIES)) & (ledger.Interaction == "Frugivory") & (ledger.status != "matched")]
    targets = set(missing.plant) | {"solanum rude-pannum"}
    raw = n[n._key.isin(targets)].copy()
    ids = set(raw._id) | set(raw._aid)
    for s in names.loc[names.input_plant.isin(targets), "candidate_ids"]:
        ids.update(s.split(";"))
    rows = n[n._id.isin(ids)].copy()
    raw.drop(columns=["_id", "_aid", "_key"]).to_csv(out / "candidate_exact_names.csv", index=False)
    rows.drop(columns=["_id", "_aid", "_key"]).to_csv(out / "candidate_name_metadata.csv", index=False)
    accepted = rows[rows.taxon_status.astype(str).str.casefold().eq("accepted") & rows.taxon_rank.astype(str).str.casefold().eq("species")]
    q = pyreadr.read_r(str(root / "wcvp_distributions.rda"))["wcvp_distributions"]
    require(len(q) == 1995338, "WCVP distribution census")
    q["accepted_id"] = q.plant_name_id.map(ident)
    q = q[q.accepted_id.isin(accepted._id)].copy()
    for col in ["introduced", "extinct", "location_doubtful"]:
        q[col] = pd.to_numeric(q[col], errors="coerce")
    q["area"] = q.area_code_l3.astype(str).str.strip().str.upper()
    q = q[q.introduced.eq(0) & q.extinct.eq(0) & q.location_doubtful.eq(0) & q.area.str.fullmatch("[A-Z]{3}")]
    q[["accepted_id", "area"]].drop_duplicates().to_csv(out / "candidate_native_areas.csv", index=False)
    return {"status": "EXTRACTED_NO_ASSIGNMENT", "target_names": sorted(targets), "exact_name_rows": len(raw), "metadata_rows": len(rows), "accepted_species_candidates": len(accepted), "native_area_rows": len(q[["accepted_id", "area"]].drop_duplicates()), "metadata_columns": list(n.columns[:-3])}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--wcvp", action="store_true")
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    ledger, sites, native, names, records, refs, areas, unsafe, refgroups, members_read = inputs(args.root)
    result = audit(ledger, native, areas, unsafe, refgroups)
    years = pd.to_numeric(refs.Year, errors="raise")
    matches = refs[refs.apply(lambda row: bool(re.search(r"marques|palmeirim|654862|150811012", " ".join(row), re.I)), axis=1)]
    result.update(stage="FG3 source support", effect_scoring=False, reads_outcomes=False,
                  source_census={"references": len(refs), "raw_records": len(records), "ledger_rows": len(ledger), "sites": len(sites)},
                  reference_year_range=[int(years.min()), int(years.max())], classification_source_temporally_absent=bool(years.max() < 2012),
                  classification_source_search=matches.to_dict("records"), unsafe_reference_ids=sorted(unsafe), input_sha256=PINS, members_read=members_read,
                  limitations="Name resolution coverage is not diet sampling completeness. Guild is genus-confounded. No outcomes or ecological effects were scored.")
    missing = ledger[(ledger.bat.isin(SPECIES)) & (ledger.Interaction == "Frugivory") & (ledger.status != "matched")]
    missing.merge(refs, on="RefCode", validate="many_to_one").to_csv(args.out / "missing_source_records.csv", index=False)
    refs[refs.RefCode.isin(missing.RefCode)].to_csv(args.out / "source_recovery_queue.csv", index=False)
    if args.wcvp:
        result["taxonomy_candidates"] = candidate_audit(args.root, args.out, names, ledger)
    (args.out / "original_support.json").write_text(dump(result) + "\n")
    print("FG3_SUPPORT", dump({k: v for k, v in result.items() if k not in {"by_group", "members_read"}}), flush=True)


if __name__ == "__main__":
    main()
