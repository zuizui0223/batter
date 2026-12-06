"""B65A provenance-agnostic support upper bounds, without ecological scores.

Usage: python support_census.py PROJECT_ROOT OUTPUT --provenance-ledger FILE
Requires pandas, numpy, openpyxl and shapely. Inputs are the frozen B64C positive
link census, S1 workbook, B58F/B63B/B64A archives and B58F TDWG geometry.
No source study is admitted as independent by this script.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import io
import itertools
import json
from pathlib import Path
import re
import zipfile

import numpy as np
import pandas as pd
from shapely import make_valid
from shapely.geometry import Point, shape

PINS = {
    "b58f.zip": "467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",
    "b63b_verified_remote.zip": "92ed76966a3f1253639a2f89620d77072e93dc4e98612bc2a72885cd617eb453",
    "b64a_final_remote.zip": "1b538c1ec42d8c63f14e255d79488f5feca86201a89d6a4b6e6ea717557330e0",
}
LINK_SHA = "866e7905456e1b4cd0a745408938bb9a384738ccd54163c6cb600df1aa854048"
S1_SHA = "b3af55811f77e43e3c40fd79daa534733cced4c269c86de840fca34d03dbf6b1"
S2_SHA = "2505d9df81bd803518c2edb248c6c530a178b9e90dfd506f389c1ac0aa3e5b9e"
GEOMETRY_BLOB = "91104e5159e31f88154833a51d3b0d1c9271083f"
DOMAINS = {"fruit": ["FRDIAM"], "seed": ["SDIAM"], "height": ["HEIGHT"],
           "fruit_seed": ["FRDIAM", "SDIAM"], "joint": ["FRDIAM", "SDIAM", "HEIGHT"]}


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def norm(value):
    return " ".join(str(value).strip().casefold().replace("_", " ").split())


def binomial(value):
    return bool(re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+", value)) and not value.endswith(
        (" sp", " spp", " cf", " aff", " indet"))


def dumps(value):
    return json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False,
                      default=lambda x: x.item() if isinstance(x, np.generic) else str(x))


def csv(raw):
    return pd.read_csv(io.BytesIO(raw), dtype=str, keep_default_na=False)


def archive(root, name):
    raw = (root / "recovered" / name).read_bytes()
    assert sha(raw) == PINS[name], name
    z = zipfile.ZipFile(io.BytesIO(raw))
    assert z.testzip() is None
    return {Path(p).name: z.read(p) for p in z.namelist() if not p.endswith("/")}


def counts(frame):
    return {"link_rows": len(frame), "bats": frame.bat.nunique(),
            "bat_genera": frame.bat.map(lambda x: x.split()[0]).nunique(),
            "study_ids_not_independent_refs": frame.study_id.nunique(),
            "networks": len(frame[["study_id", "network_id"]].drop_duplicates()),
            "accepted_plant_ids": frame.loc[frame.accepted_id.ne(""), "accepted_id"].nunique(),
            "unique_L3": frame.loc[frame.area.ne(""), "area"].nunique(),
            "unique_L2": frame.loc[frame.group.ne(""), "group"].nunique()}


def pair_support(rows, b58p_matching_gate=True):
    bats = {r[k] for r in rows for k in ("bat_a", "bat_b")}
    refs = {r["study_id"] for r in rows}
    genera = {b.split()[0] for b in bats}
    out = {"pair_site_rows": len(rows), "bats": len(bats), "bat_genera": len(genera),
            "study_ids_not_independent_refs": len(refs),
            "networks": len({(r["study_id"], r["network_id"]) for r in rows}),
            "unique_bat_pairs": len({tuple(sorted([r["bat_a"], r["bat_b"]])) for r in rows}),
            "unique_L3": len({r["area"] for r in rows if r["area"]}),
            "unique_L2": len({r["group"] for r in rows if r["group"]}),
            "independence_admitted": False}
    if b58p_matching_gate:
        out["passes_count_upper_bound_10refs_10bats_20pairs_5genera"] = (
            len(refs) >= 10 and len(bats) >= 10 and len(rows) >= 20 and len(genera) >= 5)
    return out


def main(root, out, provenance_path):
    out.mkdir(parents=True, exist_ok=True)
    f, b, a = [archive(root, name) for name in PINS]
    linkpath = root / "prospective/macro_layered_sdm/B64C_EXTERNAL_BAT_FOOD_LINKS.csv"
    raw = linkpath.read_bytes()
    assert sha(raw) == LINK_SHA
    data = csv(raw).rename(columns={"study.id": "study_id", "net.id": "network_id"})
    assert len(data) == 1917 and data.bat.nunique() == 92
    assert data.source_excel_row.is_unique
    provenance_raw = provenance_path.read_bytes()
    provenance = csv(provenance_raw)
    assert provenance.study_id.is_unique and set(data.study_id) == set(provenance.study_id)
    excluded_publications = set(provenance.loc[
        provenance.admission_status.eq("EXCLUDE_CONFIRMED_PUBLICATION_OVERLAP"), "study_id"])
    assert len(excluded_publications) == 18
    citation_component = {study: min(q.study_id) for _, q in provenance.groupby("citation_identity_key")
                          for study in q.study_id}
    alias_groups = [sorted(q.study_id) for _, q in provenance.groupby("citation_identity_key") if len(q) > 1]
    assert alias_groups == [["Castano 2018", "Lozano-Rios 2013"]]
    data["confirmed_publication_overlap"] = data.study_id.isin(excluded_publications)
    data["citation_component"] = data.study_id.map(citation_component)
    names = csv(f["plant_name_resolution.csv"])
    oldledger = csv(f["resource_source_ledger.csv"])
    oldfruit = oldledger[oldledger.Interaction.eq("Frugivory")]
    assert len(oldfruit) == 1346 and oldfruit.bat.nunique() == 59
    original_bats = set(oldfruit.bat)
    native = csv(f["plant_native_areas.csv"])
    current = csv(f["plant_current_areas.csv"])
    aliases = defaultdict(set)
    for r in names[names.status.eq("matched")].itertuples():
        for name in (r.input_plant, r.accepted_name):
            aliases[norm(name)].add(r.accepted_id)
    lookup = {k: next(iter(v)) for k, v in aliases.items() if len(v) == 1}
    accepted = names[names.status.eq("matched")].drop_duplicates("accepted_id").set_index("accepted_id")
    assert len(accepted) == 367
    s2path = root / "prospective/macro_layered_sdm/sources/b64c/ELE-28-0-s005.xlsx"
    s2bytes = s2path.read_bytes()
    assert sha(s2bytes) == S2_SHA
    s2 = pd.read_excel(io.BytesIO(s2bytes), sheet_name="Fruit_and_seed_traits",
                       dtype=str, keep_default_na=False)
    assert len(s2) == s2.Network_plant_species_name.nunique() == s2.WCVP_plant_species_name.nunique() == 2406
    original_name = dict(zip(s2.WCVP_plant_species_name.map(norm), s2.Network_plant_species_name))
    assert len(original_name) == 2406
    data["plant_accepted_source"] = data.WCVP_plant_species_name.map(norm)
    data["original_network_plant_name"] = data.plant_accepted_source.map(original_name)
    assert data.original_network_plant_name.notna().all()
    data["plant"] = data.original_network_plant_name.map(norm)
    data["qualified_binomial"] = data.plant.map(binomial)
    data["accepted_id"] = data.plant_accepted_source.map(lookup).fillna("")
    data.loc[~data.qualified_binomial, "accepted_id"] = ""
    data["frozen_mapping_status"] = np.where(data.accepted_id.ne(""), "EXACT_FROZEN_ID",
                                   np.where(data.qualified_binomial, "UNRESOLVED_FROZEN_ROSTER", "NONBINOMIAL"))
    data["has_any_native_information"] = data.accepted_id.isin(set(native.accepted_id))
    data["has_any_current_information"] = data.accepted_id.isin(set(current.accepted_id))
    data["in_original_B58P_bat_roster"] = data.bat.isin(original_bats)
    data["plant_family"] = data.accepted_id.map(accepted.family).fillna("")
    data["plant_genus"] = data.accepted_id.map(accepted.accepted_name).fillna("").map(
        lambda s: norm(s).split()[0] if s else "")

    s1path = root / "prospective/macro_layered_sdm/sources/b64c/ELE-28-0-s001.xlsx"
    sr = s1path.read_bytes()
    assert sha(sr) == S1_SHA
    s1 = pd.read_excel(io.BytesIO(sr), sheet_name="Network_Plant_Frugivore_Complet",
                       dtype=str, keep_default_na=False).rename(columns={"study.id": "study_id", "net.id": "network_id"})
    assert len(s1) == 16090
    gpath = root / "recovered/b64_network_sources/level3.geojson"
    gr = gpath.read_bytes()
    assert hashlib.sha1(b"blob " + str(len(gr)).encode() + b"\0" + gr).hexdigest() == GEOMETRY_BLOB
    polygons = []
    repairs = []
    for entry in json.loads(gr)["features"]:
        prop = entry["properties"]
        geom = shape(entry["geometry"])
        if not geom.is_valid:
            repairs.append(prop["LEVEL3_COD"])
            geom = make_valid(geom)
        assert geom.is_valid and not geom.is_empty
        polygons.append((prop["LEVEL3_COD"], str(prop["LEVEL2_COD"]), geom))
    coordinates = []
    for lat, lon in s1[["latitude", "longitude"]].drop_duplicates().itertuples(index=False):
        try:
            x, y = float(lon), float(lat)
            valid = np.isfinite([x, y]).all() and abs(x) <= 180 and abs(y) <= 90
        except ValueError:
            valid = False
        hits = [(area, group) for area, group, geom in polygons if valid and Point(x, y).within(geom)]
        status = "INVALID_COORD" if not valid else "UNIQUE" if len(hits) == 1 else "UNMAPPED" if not hits else "AMBIGUOUS"
        coordinates.append({"latitude": lat, "longitude": lon, "area_status": status,
                            "area": hits[0][0] if len(hits) == 1 else "", "group": hits[0][1] if len(hits) == 1 else ""})
    geo = pd.DataFrame(coordinates)
    s1 = s1.merge(geo, on=["latitude", "longitude"], how="left", validate="many_to_one")
    data = data.merge(geo, on=["latitude", "longitude"], how="left", validate="many_to_one")
    bad_studies = set(s1.loc[s1.area_status.ne("UNIQUE"), "study_id"])
    data["whole_study_published_geography_unique"] = ~data.study_id.isin(bad_studies)
    npairs = set(zip(native.accepted_id, native.area))
    cpairs = set(zip(current.accepted_id, current.area))
    assert npairs <= cpairs
    data["local_native_listing"] = [(p, area) in npairs for p, area in zip(data.accepted_id, data.area)]
    data["local_current_listing"] = [(p, area) in cpairs for p, area in zip(data.accepted_id, data.area)]
    data["checklist_status"] = [
        "UNRESOLVED_PLANT" if not p else "GEOGRAPHY_UNKNOWN" if not area else
        "NATIVE_LISTING" if (p, area) in npairs else "CURRENT_NOT_NATIVE_LISTING" if (p, area) in cpairs
        else "NO_CURRENT_LISTING_NOT_PROOF_OF_ABSENCE"
        for p, area in zip(data.accepted_id, data.area)
    ]
    data["independence_admitted"] = False
    geo.to_csv(out / "coordinate_geography_upper_bound.csv", index=False)

    traitaudit = csv(a["trait_source_audit.csv"])
    assert len(traitaudit) == 805 and not traitaudit.duplicated(["accepted_id", "axis"]).any()
    goodtraits = traitaudit[traitaudit.qualified_value.ne("")]
    traitids = {domain: set.intersection(*[set(goodtraits.loc[goodtraits.axis.eq(axis), "accepted_id"])
                                          for axis in axes]) for domain, axes in DOMAINS.items()}
    assert "2778713" not in traitids["seed"] and "2778713" in traitids["fruit"]
    for domain, ids in traitids.items():
        data["has_" + domain] = data.accepted_id.isin(ids)
    data.to_csv(out / "raw_link_mapping_trait_geography.csv", index=False)
    mapping = data.groupby(["plant", "accepted_id", "frozen_mapping_status"], dropna=False).agg(
        source_link_rows=("source_excel_row", "size"), bats=("bat", "nunique"),
        studies=("study_id", "nunique"), networks=("network_id", "nunique")).reset_index()
    mapping.to_csv(out / "plant_mapping_upper_bound.csv", index=False)
    network_meta = {}
    for key, q in data.groupby(["study_id", "network_id"], sort=True):
        network_meta[key] = {"area": next(iter(set(q.area))) if len(set(q.area)) == 1 else "",
                             "group": next(iter(set(q.group))) if len(set(q.group)) == 1 else ""}
    # B58P eligibility is trait-domain coverage, not local native-list coverage.
    # The original denominator excludes nonbinomials but retains unresolved species names.
    audit_rows, all_pairs, all_anchors = [], [], []
    functional = {}
    domains = [
        ("fixed_B64C_Phyllostomidae_external_domain", data.range_family.eq("Phyllostomidae"), False),
        ("original_NeoBat_59_names_intersection_diagnostic", data.in_original_B58P_bat_roster, False),
        ("Phyllostomidae_exclude_18_publications_collapse_citation_alias_upper_bound",
         data.range_family.eq("Phyllostomidae") & ~data.confirmed_publication_overlap, True),
        ("same_taxon_exclude_18_publications_collapse_citation_alias_upper_bound",
         data.in_original_B58P_bat_roster & ~data.confirmed_publication_overlap, True),
        ("Phyllostomidae_exclude_18_publications_keep_ambiguous_aliases_separate_upper_bound",
         data.range_family.eq("Phyllostomidae") & ~data.confirmed_publication_overlap, False),
        ("same_taxon_exclude_18_publications_keep_ambiguous_aliases_separate_upper_bound",
         data.in_original_B58P_bat_roster & ~data.confirmed_publication_overlap, False),
    ]
    for scope, mask, collapse in domains:
        primary = data[data.qualified_binomial & mask].copy()
        primary["original_study_id"] = primary.study_id
        if collapse:
            primary["study_id"] = primary.citation_component
        functional[scope] = {}
        for domain, ids in traitids.items():
            nets = []
            for (study, network), q in primary.groupby(["study_id", "network_id"], sort=True):
                lists = {}
                unit_rows = []
                for bat, d in q.groupby("bat", sort=True):
                    good = d[d.accepted_id.isin(ids)]
                    plants = set(good.accepted_id)
                    den = d.plant.nunique()
                    cover = good.plant.nunique() / den
                    eligible = len(plants) >= 3 and cover >= .5
                    unit_rows.append({"scope": scope, "domain": domain, "study_id": study, "network_id": network, "bat": bat,
                                      "original_study_ids": "|".join(sorted(set(d.original_study_id))),
                                      "qualified_original_names": den, "known_trait_ids": len(plants),
                                      "covered_original_names": good.plant.nunique(), "trait_name_coverage": cover,
                                      "trait3_cov50": eligible, "independence_admitted": False})
                    if eligible:
                        lists[bat] = plants
                for row in unit_rows:
                    row["has_second_eligible_bat_same_network"] = len(lists) >= 2
                audit_rows.extend(unit_rows)
                if len(lists) < 2:
                    continue
                meta = {"area": next(iter(set(q.area))) if len(set(q.area)) == 1 else "",
                        "group": next(iter(set(q.group))) if len(set(q.group)) == 1 else ""}
                nets.append({"study_id": study, "network_id": network, "lists": lists, **meta})
            pairs = []
            for net in nets:
                for bat_a, bat_b in itertools.combinations(sorted(net["lists"]), 2):
                    pairs.append({"scope": scope, "domain": domain, "study_id": net["study_id"], "network_id": net["network_id"],
                                  "bat_a": bat_a, "bat_b": bat_b, "area": net["area"], "group": net["group"],
                                  "bat_predictor_filter_applied": False, "independence_admitted": False})
            all_pairs.extend(pairs)
            refs = defaultdict(lambda: defaultdict(set))
            for net in nets:
                for bat, plants in net["lists"].items():
                    refs[net["study_id"]][bat].update(plants)
            bybat = defaultdict(list)
            for study, lists in refs.items():
                for bat in lists:
                    bybat[bat].append(study)
            modes = {}
            for mode in ("disjoint", "all", "remove_shared", "genus"):
                anchors = []
                for bat, studies in sorted(bybat.items()):
                    for ref_a, ref_b in itertools.permutations(sorted(studies), 2):
                        A, B = refs[ref_a][bat], refs[ref_b][bat]
                        alternatives = []
                        for other, C in sorted(refs[ref_b].items()):
                            if other == bat or (mode == "genus" and other.split()[0] != bat.split()[0]):
                                continue
                            aa, bb, cc = A, B, C
                            if mode in ("disjoint", "genus") and (aa & bb or aa & cc):
                                continue
                            if mode == "remove_shared":
                                aa, bb, cc = A - (B | C), B - A, C - A
                            if min(map(len, [aa, bb, cc])) < 3:
                                continue
                            alternatives.append({"comparison_bat": other, "A": "|".join(sorted(aa)),
                                                 "B": "|".join(sorted(bb)), "C": "|".join(sorted(cc))})
                        if alternatives:
                            anchor = {"scope": scope, "domain": domain, "mode": mode, "bat": bat, "ref_a": ref_a, "ref_b": ref_b,
                                      "alternative_count": len(alternatives), "alternatives": alternatives,
                                      "independence_admitted": False}
                            anchors.append(anchor)
                            all_anchors.append({**{k: v for k, v in anchor.items() if k != "alternatives"},
                                                "alternatives": json.dumps(alternatives, ensure_ascii=False)})
                focal = {r["bat"] for r in anchors}
                studyset = {r[k] for r in anchors for k in ("ref_a", "ref_b")}
                genera = {bat.split()[0] for bat in focal}
                modes[mode] = {"anchors": len(anchors), "alternatives": sum(r["alternative_count"] for r in anchors),
                               "focal_bats": len(focal), "focal_genera": len(genera),
                               "study_ids_not_independent_refs": len(studyset),
                               "passes_count_upper_bound_20anchors_10bats_10refs_5genera":
                                   len(anchors) >= 20 and len(focal) >= 10 and len(studyset) >= 10 and len(genera) >= 5,
                               "independence_admitted": False}
            functional[scope][domain] = {"qualified_trait_ids_in_frozen_roster": len(ids), "networks": len(nets),
                                  "matching_before_bat_predictor_filter": pair_support(pairs),
                                  "portfolio": modes}
    pd.DataFrame(audit_rows).to_csv(out / "b58p_network_bat_trait_support.csv", index=False)
    pd.DataFrame(all_pairs).to_csv(out / "b58p_pair_support_before_predictor_filter.csv", index=False)
    pd.DataFrame(all_anchors).to_csv(out / "b58p_portfolio_anchor_support.csv", index=False)
    gate_rows = []
    for scope, domain_info in functional.items():
        for domain, result in domain_info.items():
            p = result["matching_before_bat_predictor_filter"]
            m = result["portfolio"]["disjoint"]
            gate_rows.append({"scope": scope, "domain": domain, "primary_domain": domain == "fruit",
                "estimand": "B58P_within_site_matching_before_predictor_filter",
                "pair_site_rows": p["pair_site_rows"], "ordered_anchor_rows": "",
                "bats": p["bats"], "bat_genera": p["bat_genera"],
                "reference_units_not_independence_admitted": p["study_ids_not_independent_refs"],
                "passes_count_upper_bound": p["passes_count_upper_bound_10refs_10bats_20pairs_5genera"],
                "bat_predictor_filter_applied": False, "independence_admitted": False, "effect_scoring": False})
            gate_rows.append({"scope": scope, "domain": domain, "primary_domain": domain == "fruit",
                "estimand": "B58P_cross_reference_strict_disjoint_MMD",
                "pair_site_rows": "", "ordered_anchor_rows": m["anchors"],
                "bats": m["focal_bats"], "bat_genera": m["focal_genera"],
                "reference_units_not_independence_admitted": m["study_ids_not_independent_refs"],
                "passes_count_upper_bound": m["passes_count_upper_bound_20anchors_10bats_10refs_5genera"],
                "bat_predictor_filter_applied": "not_applicable", "independence_admitted": False, "effect_scoring": False})
    pd.DataFrame(gate_rows).to_csv(out / "support_gate_counts.csv", index=False)
    alias_guard = {}
    for prefix, collapse_scope, separate_scope in [
        ("Phyllostomidae", "Phyllostomidae_exclude_18_publications_collapse_citation_alias_upper_bound",
         "Phyllostomidae_exclude_18_publications_keep_ambiguous_aliases_separate_upper_bound"),
        ("same_taxon", "same_taxon_exclude_18_publications_collapse_citation_alias_upper_bound",
         "same_taxon_exclude_18_publications_keep_ambiguous_aliases_separate_upper_bound"),
    ]:
        alias_guard[prefix] = {domain: functional[collapse_scope][domain] == functional[separate_scope][domain]
                               for domain in DOMAINS}
    assert all(ok for bydomain in alias_guard.values() for ok in bydomain.values())
    (out / "citation_alias_support_guard.json").write_text(dumps({
        "support_equal_under_collapsed_and_separate_alias_conventions": alias_guard,
        "strict_primary_generous_bound": functional[
            "Phyllostomidae_exclude_18_publications_keep_ambiguous_aliases_separate_upper_bound"]["fruit"]["portfolio"]["disjoint"],
        "independence_admitted": False, "effect_scoring": False}) + "\n")

    # B63B is a separate Phyllostomidae-only taxonomic endpoint. It does not impose
    # B58P trait coverage or calculate any trait/genus overlap outcomes here.
    support = csv(b["external_list_support.csv"])
    membership = csv(b["external_list_membership.csv"])
    assert not support.duplicated(["group", "bat"]).any()
    admitted = set(map(tuple, support.loc[support.admitted.str.casefold().eq("true"), ["group", "bat"]].to_numpy()))
    assert set(map(tuple, membership[["group", "bat"]].drop_duplicates().to_numpy())) == admitted
    for (group, bat), m in membership.groupby(["group", "bat"]):
        s = support[support.group.eq(group) & support.bat.eq(bat)].iloc[0]
        assert m.accepted_id.nunique() == int(s.list_size) >= 3
        assert float(s.coverage) >= .8 and int(s.external_refs) >= 2
        assert set(m.accepted_id) <= set(native.accepted_id)
    data["B63B_frozen_external_list_admitted"] = [(g, bat) in admitted for g, bat in zip(data.group, data.bat)]
    base = (data.range_family.eq("Phyllostomidae") & data.accepted_id.ne("")
            & data.area_status.eq("UNIQUE") & data.B63B_frozen_external_list_admitted)
    tax = {}
    tax_pairs, tax_units = [], []
    for label, mask in [("point_unique_upper_bound", base),
                        ("whole_study_unique_geography_upper_bound", base & data.whole_study_published_geography_unique)]:
        q = data[mask]
        units = []
        for (study, network, bat), d in q.groupby(["study_id", "network_id", "bat"], sort=True):
            units.append({"scope": label, "study_id": study, "network_id": network, "bat": bat,
                          "area": d.area.iloc[0], "group": d.group.iloc[0],
                          "accepted_food_ids": d.accepted_id.nunique(), "source_rows": len(d),
                          "precision_verified": False, "independence_admitted": False})
        tax_units.extend(units)
        pairs = []
        u = pd.DataFrame(units)
        for (study, network), d in u.groupby(["study_id", "network_id"], sort=True):
            for aa, bb in itertools.combinations(sorted(d.bat), 2):
                pairs.append({"scope": label, "study_id": study, "network_id": network,
                              "bat_a": aa, "bat_b": bb, "area": d.area.iloc[0], "group": d.group.iloc[0],
                              "precision_verified": False, "independence_admitted": False})
        tax_pairs.extend(pairs)
        tax[label] = {"links": counts(q), "bat_network_units": len(units), "same_network_pairs": pair_support(pairs, b58p_matching_gate=False)}
    data.to_csv(out / "raw_link_mapping_trait_geography.csv", index=False)
    pd.DataFrame(tax_units).to_csv(out / "b63b_taxonomic_unit_upper_bound.csv", index=False)
    pd.DataFrame(tax_pairs).to_csv(out / "b63b_taxonomic_pair_upper_bound.csv", index=False)
    summary = {
        "stage": "B65A_PROVENANCE_AGNOSTIC_SUPPORT_UPPER_BOUND", "effect_scoring": False,
        "independent_sources_admitted": 0,
        "inputs": {"archive_sha256": PINS, "b64c_link_sha256": LINK_SHA, "s1_sha256": S1_SHA, "s2_sha256": S2_SHA,
                   "geometry_git_blob": GEOMETRY_BLOB, "geometry_sha256": sha(gr), "geometry_bytes": len(gr),
                   "provenance_ledger_sha256": sha(provenance_raw)},
        "publication_exclusion_upper_bound": {"confirmed_same_publication_study_ids": sorted(excluded_publications),
            "excluded_raw_link_rows": int(data.confirmed_publication_overlap.sum()),
            "excluded_networks": data.loc[data.confirmed_publication_overlap, "network_id"].nunique(),
            "citation_alias_groups_collapsed_for_reference_units_only": alias_groups,
            "remaining_all_study_id_census": counts(data[~data.confirmed_publication_overlap]),
            "remaining_Phyllostomidae_census": counts(data[data.range_family.eq("Phyllostomidae") & ~data.confirmed_publication_overlap]),
            "remaining_campaigns_are_unresolved_not_admitted": True},
        "data_scope": {"all_exact_bats": counts(data),
                       "Phyllostomidae": counts(data[data.range_family.eq("Phyllostomidae")]),
                       "original_B58P_bat_roster_in_fixed_B64C": counts(data[data.in_original_B58P_bat_roster]),
                       "frozen_plant_id_matched": counts(data[data.accepted_id.ne("")]),
                       "qualified_binomial_source_rows": int(data.qualified_binomial.sum()),
                       "original_vs_accepted_qualified_flag_differences": int((data.qualified_binomial != data.plant_accepted_source.map(binomial)).sum()),
                       "frozen_plant_name_counts": mapping.groupby("frozen_mapping_status").size().to_dict(),
                       "coordinate_status_link_rows": data.area_status.value_counts().to_dict(),
                       "full_S1_unsafe_study_ids": sorted(bad_studies), "geometry_repair_codes": repairs},
        "functional_B58P_primary_thresholds": {"known_trait_ids": 3, "qualified_original_name_coverage": .5,
                                               "network_minimum_bats": 2},
        "functional_B58P": functional, "taxonomic_B63B": tax,
        "functional_reference_unit_by_scope": {scope: "identical full-citation component, with original networks separate"
                                                if collapse else "raw study.id, not certified independent"
                                                for scope, _, collapse in domains},
        "unresolved_citation_alias_upper_bound_guard": alias_guard,
        "limits": [
            "Study IDs are counted as if distinct; this is an upper bound, not source independence admission.",
            "All primary upper bounds are conditional on the fixed B64C S1 cohort, not the entire original Fricke archive.",
            "Functional external-domain upper bound uses fixed B64C Phyllostomidae only; the original 59-name intersection is separately a same-taxon diagnostic, not an original B58P gate. No Pteropodidae expansion is used.",
            "Raw upper bounds keep study IDs distinct; separate publication-excluded upper bounds collapse identical citation aliases for reference union only. Their sites/networks and original study IDs remain separate.",
            "Publication-excluded bounds remove only the 18 confirmed matching publications and retain all other unresolved campaigns as potentially independent, never admitted. This is deliberately generous.",
            "The maximally generous publication-excluded guard also retains the two citation-collision IDs separately; all support counts equal the citation-collapsed version, so the strict MMD stop does not rely on resolving that collision.",
            "Same network is only a provisional same-site unit; exact campaign/site metadata and precision require separate review.",
            "Matching pair census has no COMBINE mass/B57 wing filter; frozen B58P ZIP contains eligibility receipts, not full bat predictor tables.",
            "B58P original denominator is distinct qualified binomial plant names including unresolved species; genus-only names are excluded.",
            "Original network plant names are recovered through the S2 one-to-one name crosswalk; S1 omits other original Fricke links, so complete-source denominators may be larger.",
            "B58P strict disjointness is tested on its fixed trait-qualified accepted-ID portfolios, not every unknown dietary plant.",
            "B58P native/current listing is context only; adding it as a trait eligibility rule would alter the original estimand.",
            "B63B uses only Phyllostomidae with unchanged frozen outside-L2 NeoBat lists; source aliases/precision are not yet admitted.",
            "B58P matching, B58P disjoint MMD, B63B taxonomy transfer and B58R geographic retention are distinct estimands.",
            "The 8-L2 macro gate belongs to B58R, whose full support also requires 24 L3, 15 bats and 50 mapped co-occurrence pairs; network counts do not recreate that endpoint.",
            "Finite B64A-qualified species traits are not direct site-season measurements. Documented Drymonia seed substitution is excluded.",
            "No functional distances, genus overlap success, fitted models, permutation results, or ecological effects were computed.",
        ],
    }
    (out / "support_upper_bound.json").write_text(dumps(summary) + "\n")
    print(dumps({"scope": summary["data_scope"], "functional_B58P": functional, "taxonomic_B63B": tax}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project_root", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--provenance-ledger", type=Path, required=True)
    args = parser.parse_args()
    main(args.project_root, args.output, args.provenance_ledger)
