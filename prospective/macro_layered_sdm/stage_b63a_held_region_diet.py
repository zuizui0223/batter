"""B63A: reference-disjoint observed diet audit; no ecological effect fitting."""
from __future__ import annotations

import argparse
from collections import defaultdict
import hashlib
import io
import json
from pathlib import Path
import re
import unicodedata
import zipfile

import numpy as np
import pandas as pd

PINS = {
    "b62a": "87465494d8a994bbd929f15b4af7d5c75cb61658e72e5be07dc5819a92f08dd6",
    "b62b": "c34ec3a200ba0072f380b2dfb7f0a35400fd6282c5ce7e57cb59ec873c53ed7f",
    "b58f": "467114e1d6abe6761d1854ff30f9e14261f86163ed23e452c25fb013ef7f6c3e",
    "neobat": "9f79221e5b1b06bafe8c61be28f669d680f05d931fdb8258a6fdd7f84f991bf1",
    "b59b": "dd9fc2cdfc14991409e7feced1b74a3aa267da30cbc3c267c1532cc04a86be90",
    "b59c": "91a1ad349c8185155aba6c8db1a341923adc9f191b4ba9f44959dc2a25d05450",
}
PROTOCOL_COMMIT = "4477b1e549f126f42f4f7ac29831909a10caab22"


def require(ok, message):
    if not bool(ok):
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def norm(value):
    return " ".join(str(value).strip().casefold().replace("_", " ").split())


def binomial(value):
    return bool(re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+", value)) and not value.endswith(
        (" sp", " spp", " cf", " aff", " indet")
    )


def bibliokey(value):
    return " ".join(re.sub(r"[^\w\s]", " ", unicodedata.normalize("NFKC", value).casefold()).split())


def boolv(series):
    value = series.astype(str).str.casefold()
    require(value.isin(["true", "false"]).all(), "explicit boolean")
    return value.eq("true")


def joined(values):
    return "|".join(sorted(set(str(v) for v in values)))


def json_text(value):
    return json.dumps(
        value, indent=2, ensure_ascii=False, allow_nan=False,
        default=lambda v: v.item() if isinstance(v, np.generic) else str(v),
    )


def readzip(root, name):
    data = (root / (name + ".zip")).read_bytes()
    require(sha(data) == PINS[name], name + " archive hash")
    z = zipfile.ZipFile(io.BytesIO(data))
    require(z.testzip() is None, name + " CRC")
    return z


def member(z, name):
    paths = [p for p in z.namelist() if p.endswith(name)]
    require(len(paths) == 1, name + " unique archive member")
    return z.read(paths[0])


def csv(z, name, **kwargs):
    return pd.read_csv(io.BytesIO(member(z, name)), **kwargs)


def string_csv(z, name, **kwargs):
    return csv(z, name, dtype=str, keep_default_na=False, **kwargs)


def sets_by(table, key, value):
    return {str(k): set(q[value]) for k, q in table.groupby(key)}


def original_weights(q):
    require(len(q) > 0, "weight support")
    weight = (
        1.0 / q.group.nunique()
        / q.groupby("group").area.transform("nunique")
        / q.groupby(["group", "area"]).parent_id.transform("size")
    )
    require(np.isclose(weight.sum(), 1, atol=1e-12), "original weight closure")
    return weight


def observed_metrics(local, full, rows):
    """Evaluate positive accepted records, retaining reference components."""
    observed = set(rows.accepted_id)
    missed = observed - local
    role = {
        p: ("predicted_native" if p in local else
            "external_known_native_filtered" if p in full else "absent_external_list")
        for p in observed
    }
    require(local <= full, "nested fixed portfolios")
    require(
        len(observed & local) + len((observed & full) - local) + len(observed - full)
        == len(observed),
        "observed set decomposition",
    )
    nref = rows.groupby("accepted_id").reference_component.nunique().to_dict()
    alt = rows[rows.accepted_id.isin(missed)]
    out = {
        "observed_ids": observed,
        "missed_ids": missed,
        "roles": role,
        "observed_plants": len(observed),
        "observed_refs": rows.reference_component.nunique(),
        "predicted_plants_observed": len(observed & local),
        "native_filter_misses": len((observed & full) - local),
        "external_list_misses": len(observed - full),
        "missed_plants": len(missed),
        "native_missed_plants": alt.loc[alt.checklist_status.eq("native"), "accepted_id"].nunique(),
        "current_only_missed_plants": alt.loc[
            alt.checklist_status.eq("current_not_native"), "accepted_id"
        ].nunique(),
        "unlisted_missed_plants": alt.loc[
            alt.checklist_status.eq("no_current_listing"), "accepted_id"
        ].nunique(),
        "alternative_refs": alt.reference_component.nunique(),
        "replicated_alternative_plants": sum(nref[p] >= 2 for p in missed),
        "local_observed_set_coverage": len(observed & local) / len(observed) if observed else None,
        "full_observed_set_coverage": len(observed & full) / len(observed) if observed else None,
    }
    return out


def self_test():
    rows = pd.DataFrame([
        ("p", "ref_a", "native"),
        ("q", "ref_b", "native"),
        ("q", "ref_b", "native"),  # duplicate is not a second reference
        ("r", "ref_c", "current_not_native"),
        ("r", "ref_d", "current_not_native"),
        ("s", "ref_d", "no_current_listing"),
    ], columns=["accepted_id", "reference_component", "checklist_status"])
    m = observed_metrics({"p"}, {"p", "r"}, rows)
    require(m["observed_plants"] == 4 and m["missed_plants"] == 3, "synthetic unique plants")
    require(m["native_filter_misses"] == 1 and m["external_list_misses"] == 2, "synthetic causes")
    require(m["replicated_alternative_plants"] == 1, "duplicate reference is not replication")
    require(m["native_missed_plants"] == 1 and m["current_only_missed_plants"] == 1, "scope distinction")
    require(m["local_observed_set_coverage"] == .25 and m["full_observed_set_coverage"] == .5,
            "synthetic positive-record coverage")
    empty = observed_metrics({"p"}, {"p", "r"}, rows.iloc[:0])
    require(empty["local_observed_set_coverage"] is None and empty["missed_plants"] == 0,
            "no observations is unvalidated, not full recall")
    sole = observed_metrics({"p"}, {"p", "r"}, rows.iloc[:1])
    require(sole["missed_plants"] == 0 and sole["observed_plants"] == 1,
            "sole observed does not establish exclusivity")
    return 7


def main(root, out):
    out.mkdir(parents=True, exist_ok=True)
    checks = {"synthetic_checks": self_test(), "archive_sha256": PINS}
    zs = {n: readzip(root, n) for n in PINS}
    cells = csv(zs["b62a"], "cell_resource_loss_scenarios.csv", dtype={"group": str, "area": str})
    pats = csv(zs["b62a"], "cell_patterns.csv", dtype={"group": str, "area": str})
    edges = string_csv(zs["b62a"], "area_bat_resource_edges.csv")
    receipt = json.loads(member(zs["b62a"], "result.json"))
    prior_identity = csv(zs["b62b"], "plant_single_loss_identity.csv", dtype=str)
    require(pats.pattern_id.is_unique and not cells.duplicated(["lineage", "parent_id"]).any(),
            "frozen pattern/cell identities")
    require(not edges.duplicated(["lineage", "area", "bat", "plant_id"]).any(), "unique frozen edges")
    edges["native_present"] = boolv(edges.native_present)
    properties = string_csv(zs["b59b"], "botanical_area_properties.csv")
    require(properties.LEVEL3_COD.is_unique, "unique botanical regions")
    l2 = dict(zip(properties.LEVEL3_COD, properties.LEVEL2_COD.map(lambda x: str(int(float(x))))))
    area_names = dict(zip(properties.LEVEL3_COD, properties.LEVEL3_NAM))
    require(cells.area.map(l2).eq(cells.group).all(), "frozen area-group identity")
    plant_res = string_csv(zs["b58f"], "plant_name_resolution.csv")
    old_res = string_csv(zs["b59b"], "plant_resolution.csv")
    name_pairs = pd.concat([
        plant_res[plant_res.status.eq("matched")][["accepted_id", "accepted_name"]],
        old_res[old_res.name_status.eq("matched")][["accepted_id", "accepted_name"]],
    ]).drop_duplicates()
    require((name_pairs.groupby("accepted_id").accepted_name.nunique() == 1).all(), "accepted names consistent")
    plant_names = dict(zip(name_pairs.accepted_id, name_pairs.accepted_name))
    fullsets, localsets = {}, {}
    for key, q in edges.groupby(["lineage", "area", "bat"], sort=True):
        fullsets[key] = set(q.plant_id)
        localsets[key] = set(q.loc[q.native_present, "plant_id"])
        require(q.group.nunique() == 1 and q.group.iloc[0] == l2[key[1]], "edge geography")

    patmap = {int(r.pattern_id): r for r in pats.itertuples()}
    exposure = defaultdict(float)
    cellcount = defaultdict(int)
    checks["lineage_replay"] = {}
    for lineage, q in cells[cells.local_bats >= 2].groupby("lineage"):
        q = q.reset_index(drop=True)
        w = original_weights(q)
        for i, row in enumerate(q.itertuples()):
            pat = patmap[int(row.pattern_id)]
            species = pat.species.split("|")
            require(pat.lineage == lineage and pat.area == row.area and pat.group == row.group,
                    "pattern geography")
            require(len(species) == row.local_bats and len(species) == len(set(species)), "pattern bats")
            loc = [localsets[(lineage, row.area, bat)] for bat in species]
            require(all(loc), "positive frozen local sets")
            require(np.isclose(sum(len(s) for s in loc) / len(loc), row.local_mean_breadth, atol=1e-12),
                    "cell breadth replay")
            require(np.isclose(sum(len(s) == 1 for s in loc) / len(loc),
                               row.local_single_resource_fraction, atol=1e-12), "cell singleton replay")
            for bat in species:
                key = (lineage, row.area, bat)
                exposure[key] += float(w.iloc[i]) / len(species)
                cellcount[key] += 1
        expected = receipt["scenarios"][lineage]["multi_bat_primary"]
        require(len(q) == expected["cells"] and q.area.nunique() == expected["areas"]
                and q.group.nunique() == expected["groups"], "primary census replay")
        observed_mass = sum(a for k, a in exposure.items() if k[0] == lineage and len(localsets[k]) == 1)
        require(np.isclose(observed_mass, expected["mean"]["local_single_resource_fraction"], atol=1e-12),
                "original singleton exposure replay")
        checks["lineage_replay"][lineage] = {
            "cells": len(q), "areas": q.area.nunique(), "groups": q.group.nunique(),
            "singleton_exposure": observed_mass,
        }
    portfolios = []
    for key, alpha in sorted(exposure.items()):
        lineage, area, bat = key
        local, full = localsets[key], fullsets[key]
        sole = next(iter(local)) if len(local) == 1 else ""
        portfolios.append({
            "unit_id": f"{lineage}:{area}:{bat}",
            "lineage": lineage, "group": l2[area], "area": area, "area_name": area_names[area],
            "bat": bat, "primary_cells": cellcount[key], "alpha": alpha,
            "local_breadth": len(local), "full_breadth": len(full), "singleton": len(local) == 1,
            "sole_plant_id": sole, "sole_plant_name": plant_names.get(sole, ""),
            "local_ids": joined(local), "full_ids": joined(full),
            "observation_scope": "NEW_WORLD_L3_AUDIT" if lineage == "new_world"
                else "NOT_SCORED_L3_GEOGRAPHY_UNRESOLVED",
        })
    portfolios = pd.DataFrame(portfolios)
    require(np.allclose(portfolios.groupby("lineage").alpha.sum(), 1, atol=1e-12), "bat exposure closure")
    require(portfolios.unit_id.is_unique, "unit identity")
    singleton_mass = portfolios[portfolios.singleton].groupby(
        ["lineage", "sole_plant_id"]
    ).alpha.sum().to_dict()
    require(not prior_identity.duplicated(["lineage", "plant_id"]).any(), "B62B plant identities unique")
    prior_positive = set()
    for plant in prior_identity.itertuples():
        key = (plant.lineage, plant.plant_id)
        weight = float(plant.weighted_complete_loss_if_removed)
        require(np.isclose(singleton_mass.get(key, 0), weight, atol=1e-12, rtol=0),
                "B62B per-plant complete-loss exposure replay")
        if weight > 0:
            prior_positive.add(key)
    require(set(singleton_mass) == prior_positive, "all B62B sole-plant identities retained")
    checks["b62b_plant_identities_replayed"] = len(prior_identity)
    checks["b62b_positive_sole_plant_identities"] = len(prior_positive)
    portfolios.to_csv(out / "frozen_portfolios.csv", index=False)
    portfolios[portfolios.singleton].to_csv(out / "singleton_candidates.csv", index=False)

    # Only predictor reconstruction and source metadata are used before this point.
    nw = string_csv(zs["b58f"], "resource_source_ledger.csv")
    site = string_csv(zs["b58f"], "site_botanical_area.csv")
    raw = string_csv(zs["neobat"], "NeoBat_Interactions_Records.csv", encoding="latin-1")
    rawsites = string_csv(zs["neobat"], "NeoBat_Interactions_Sites.csv", encoding="latin-1")
    refs = string_csv(zs["neobat"], "NeoBat_Interactions_References.csv", encoding="latin-1")
    extracted = string_csv(zs["neobat"], "neobat_binomial_interactions.csv")
    require(len(nw) == len(extracted) == 1840 and len(raw) == 2571 and len(site) == 200,
            "original source census")
    require(raw.IDCode.is_unique and site.SiteCode.is_unique and refs.RefCode.is_unique,
            "original source identities")
    require(set(raw.RefCode) <= set(refs.RefCode), "every raw reference has bibliography")
    raw["bat"] = raw.CurrentBatSpecies.map(norm)
    raw["plant"] = raw.CurrentPlantSpecies.map(norm)
    strict = raw.bat.map(binomial) & raw.plant.map(binomial)
    replay_cols = ["bat", "plant", "Interaction", "RefCode", "SiteCode", "PlantFamily"]
    reconstructed = raw.loc[strict, replay_cols].sort_values(replay_cols).reset_index(drop=True)
    require(reconstructed.equals(extracted.sort_values(replay_cols).reset_index(drop=True)),
            "1840-row raw strict-binomial extraction replay")
    require(nw[replay_cols].sort_values(replay_cols).reset_index(drop=True).equals(reconstructed),
            "frozen resource ledger raw linkage replay")
    checks["raw_binomial_replayed"] = len(reconstructed)

    rr = pd.concat([raw[["RefCode", "SiteCode"]], site[["RefCode", "SiteCode"]]]).drop_duplicates()
    rr = rr.merge(site[["SiteCode", "area", "area_status"]], on="SiteCode", validate="many_to_one", how="left")
    require(rr.area_status.notna().all(), "reference geography complete")
    unsafe = set(rr.loc[rr.area_status.ne("UNIQUE"), "RefCode"])
    ng = {r: {l2[a] for a in q.area} for r, q in rr[rr.area_status.eq("UNIQUE")].groupby("RefCode")}
    native = string_csv(zs["b58f"], "plant_native_areas.csv")
    current = string_csv(zs["b58f"], "plant_current_areas.csv")
    require(not native.duplicated(["accepted_id", "area"]).any()
            and not current.duplicated(["accepted_id", "area"]).any(), "plant distribution unique")
    native_map = sets_by(native, "accepted_id", "area")
    native_pairs = set(zip(native.accepted_id, native.area))
    current_pairs = set(zip(current.accepted_id, current.area))
    require(native_pairs <= current_pairs, "native/current nesting")
    nw["bat"] = nw.bat.map(norm)
    nw = nw[nw.Interaction.eq("Frugivory") & ~nw.RefCode.isin(unsafe)
            & nw.range_family.eq("Phyllostomidae") & boolv(nw.bat_range_match)].copy()
    require(set(nw.RefCode) <= set(ng), "safe reference source keys")
    refs["bibliographic_key"] = refs.Reference.map(bibliokey)
    require(refs.bibliographic_key.ne("").all(), "nonempty bibliographic identity")
    alias = {}
    alias_rows = []
    for key, q in refs.groupby("bibliographic_key"):
        component = min(q.RefCode)
        for r in q.itertuples():
            alias[r.RefCode] = component
            alias_rows.append({"RefCode": r.RefCode, "reference_component": component,
                               "alias_count": len(q), "Reference": r.Reference})
    pd.DataFrame(alias_rows).to_csv(out / "reference_alias_audit.csv", index=False)
    checks["exact_bibliographic_alias_components"] = int(sum(q.RefCode.nunique() > 1
                                                   for _, q in refs.groupby("bibliographic_key")))
    train_refs, train_components = {}, {}
    ext_lists = {}
    source_audit = []
    edge_replayed = 0
    for group in sorted(set(edges.loc[edges.lineage.eq("new_world"), "group"])):
        ban = unsafe | {r for r, gs in ng.items() if group in gs}
        external = nw[~nw.RefCode.isin(ban)]
        require(not any(group in ng[r] for r in external.RefCode), "whole-L2 reference separation")
        train_refs[group] = set(external.RefCode)
        train_components[group] = {alias[r] for r in external.RefCode}
        for bat, t in external.groupby("bat"):
            good = t[t.status.eq("matched") & t.accepted_id.isin(native_map)]
            ids = set(good.accepted_id)
            coverage = good.plant.nunique() / t.plant.nunique()
            refs_n = good.RefCode.nunique()
            admitted = len(ids) >= 3 and coverage >= .8 and refs_n >= 2
            source_audit.append({"group": group, "bat": bat, "list_size": len(ids),
                                 "coverage": coverage, "external_refs": refs_n, "admitted": admitted})
            if admitted:
                ext_lists[(group, bat)] = ids
    for key, full in fullsets.items():
        if key[0] != "new_world":
            continue
        group, bat = l2[key[1]], key[2]
        require(ext_lists.get((group, bat)) == full, "archived external list exact replay")
        require({p for p in full if key[1] in native_map[p]} == localsets[key], "archived native subset replay")
        edge_replayed += 1
    checks["new_world_area_bat_lists_replayed"] = edge_replayed
    checks["unsafe_source_references"] = len(unsafe)
    pd.DataFrame(source_audit).to_csv(out / "external_list_replay.csv", index=False)

    # Empirical validation begins. Do not filter responses to native plants.
    units = portfolios[portfolios.lineage.eq("new_world")].copy()
    unit_by_key = {(r.area, r.bat): r.unit_id for r in units.itertuples()}
    unit_lookup = {r.unit_id: r for r in units.itertuples()}
    observed = raw[raw.Interaction.eq("Frugivory")].copy()
    observed = observed.merge(
        site[["SiteCode", "area", "area_status", "Precision"]],
        on="SiteCode", validate="many_to_one", how="left",
    ).merge(
        plant_res, left_on="plant", right_on="input_plant", validate="many_to_one", how="left",
    )
    require(len(observed) == int(raw.Interaction.eq("Frugivory").sum()), "raw joins do not multiply observations")
    observed = observed.fillna("")
    observed["group"] = observed.area.map(l2).fillna("")
    observed["reference_component"] = observed.RefCode.map(alias)
    observed["unit_id"] = [unit_by_key.get((a, b), "") for a, b in zip(observed.area, observed.bat)]
    observed["candidate_portfolio"] = observed.unit_id.ne("")
    observed["precise"] = observed.Precision.map(norm).eq("precise")
    observed["strict_plant_binomial"] = observed.plant.map(binomial)
    observed["matched_accepted"] = (
        observed.status.eq("matched") & observed.accepted_id.ne("") & observed.strict_plant_binomial
    )
    observed["unsafe_reference"] = observed.RefCode.isin(unsafe)
    observed["alias_collision"] = [
        bool(g in train_components and comp in train_components[g])
        for g, comp in zip(observed.group, observed.reference_component)
    ]
    observed["safe_unique_admitted"] = (
        observed.candidate_portfolio & observed.area_status.eq("UNIQUE")
        & ~observed.unsafe_reference & ~observed.alias_collision
    )
    observed["primary_admitted"] = observed.safe_unique_admitted & observed.precise
    for row in observed[observed.safe_unique_admitted].itertuples():
        require(row.group in ng[row.RefCode] and row.RefCode not in train_refs[row.group],
                "observed reference excluded from prediction")
        require(row.reference_component not in train_components[row.group], "alias source separation")
    observed["checklist_status"] = [
        "unresolved" if not good else
        "native" if (p, a) in native_pairs else
        "current_not_native" if (p, a) in current_pairs else "no_current_listing"
        for p, a, good in zip(observed.accepted_id, observed.area, observed.matched_accepted)
    ]
    observed["admission_reason"] = [
        "outside_frozen_primary_portfolios" if not candidate else
        "geography_not_unique" if geo != "UNIQUE" else
        "unsafe_whole_reference" if unsafe_ref else
        "bibliographic_alias_collision" if collision else
        "all_unique_sensitivity_only" if not precise else "primary_precise"
        for candidate, geo, unsafe_ref, collision, precise in zip(
            observed.candidate_portfolio, observed.area_status, observed.unsafe_reference,
            observed.alias_collision, observed.precise)
    ]
    observed.to_csv(out / "raw_observation_admission.csv", index=False)
    checks["admission_counts"] = observed.admission_reason.value_counts().to_dict()
    checks["primary_accepted_source_rows"] = int((observed.primary_admitted & observed.matched_accepted).sum())
    refs_text = dict(zip(refs.RefCode, refs.Reference))
    site_lookup = rawsites.set_index("SiteCode")
    evidence_rows, outcome_rows = [], []
    for scope, mask in [
        ("primary_precise", observed.primary_admitted),
        ("all_unique_sensitivity", observed.safe_unique_admitted),
    ]:
        source = observed[mask].copy()
        accepted = source[source.matched_accepted].copy()
        source_groups = {u: q for u, q in source.groupby("unit_id")}
        accepted_groups = {u: q for u, q in accepted.groupby("unit_id")}
        for unit in units.itertuples():
            source_unit = source_groups.get(unit.unit_id, source.iloc[:0])
            accepted_unit = accepted_groups.get(unit.unit_id, accepted.iloc[:0])
            key = (unit.lineage, unit.area, unit.bat)
            local, full = localsets[key], fullsets[key]
            m = observed_metrics(local, full, accepted_unit)
            obs_ids, missed_ids, roles = (m.pop(k) for k in ["observed_ids", "missed_ids", "roles"])
            sole_seen = bool(unit.singleton and unit.sole_plant_id in obs_ids)
            if not obs_ids:
                status = "NO_ACCEPTED_RECORDS" if len(source_unit) else "NO_ADMISSIBLE_OBSERVATIONS"
            elif unit.singleton:
                status = "ALTERNATIVE_RECORDED" if missed_ids else "SOLE_RECORDED_EXCLUSIVITY_UNTESTED"
            else:
                status = "OBSERVED_MISSES" if missed_ids else "NO_OBSERVED_MISS"
            raw_unit = observed[observed.unit_id.eq(unit.unit_id)]
            row = {
                "scope": scope, **unit._asdict(), "status": status,
                "raw_focal_area_records": len(raw_unit),
                "raw_focal_area_refs": raw_unit.reference_component.nunique(),
                "admitted_source_records": len(source_unit),
                "admitted_source_plant_names": source_unit.plant.nunique(),
                "matched_source_records": len(accepted_unit),
                "unresolved_source_records": int((~source_unit.matched_accepted).sum()),
                "plant_name_resolution": accepted_unit.plant.nunique() / source_unit.plant.nunique()
                    if len(source_unit) else None,
                "observed_sites": accepted_unit.SiteCode.nunique(),
                **m, "sole_plant_observed": sole_seen,
                "observed_plant_ids": joined(obs_ids), "observed_alternative_ids": joined(missed_ids),
                "observed_alternative_names": joined(plant_names[p] for p in missed_ids),
            }
            row.pop("Index", None)
            outcome_rows.append(row)
            for (plant_id, component), records in accepted_unit.groupby(["accepted_id", "reference_component"]):
                refcodes = sorted(set(records.RefCode))
                evidence_rows.append({
                    "scope": scope, "unit_id": unit.unit_id, "lineage": unit.lineage,
                    "group": unit.group, "area": unit.area, "area_name": unit.area_name, "bat": unit.bat,
                    "singleton": unit.singleton, "sole_plant_id": unit.sole_plant_id,
                    "sole_plant_name": unit.sole_plant_name,
                    "accepted_id": plant_id, "accepted_name": plant_names[plant_id],
                    "prediction_role": roles[plant_id],
                    "checklist_status": records.checklist_status.iloc[0],
                    "reference_component": component, "ref_codes": joined(refcodes),
                    "original_references": " | ".join(refs_text[r] for r in refcodes),
                    "source_IDCodes": joined(records.IDCode), "SiteCodes": joined(records.SiteCode),
                    "precision_labels": joined(records.Precision),
                    "original_plant_names": joined(records.CurrentPlantSpecies),
                    "localities": joined(site_lookup.loc[s, "Locality"] for s in records.SiteCode),
                    "countries": joined(site_lookup.loc[s, "Country"] for s in records.SiteCode),
                    "sampling_methods": joined(site_lookup.loc[s, "SamplingMethod"] for s in records.SiteCode),
                    "source_rows": len(records),
                })
    outcomes = pd.DataFrame(outcome_rows)
    evidence_cols = [
        "scope", "unit_id", "lineage", "group", "area", "area_name", "bat", "singleton",
        "sole_plant_id", "sole_plant_name", "accepted_id", "accepted_name", "prediction_role",
        "checklist_status", "reference_component", "ref_codes", "original_references",
        "source_IDCodes", "SiteCodes", "precision_labels", "original_plant_names", "localities",
        "countries", "sampling_methods", "source_rows",
    ]
    evidence = pd.DataFrame(evidence_rows, columns=evidence_cols)
    require(not evidence.duplicated(["scope", "unit_id", "accepted_id", "reference_component"]).any(),
            "accepted evidence unique per unit/plant/reference")
    outcomes.to_csv(out / "unit_observed_outcomes.csv", index=False)
    evidence.to_csv(out / "validation_evidence.csv", index=False)

    def summarize(scope, singleton_only, min_refs=1):
        q = outcomes[outcomes.scope.eq(scope)]
        if singleton_only:
            q = q[q.singleton]
        tested = q[q.observed_refs >= min_refs]
        e = evidence[evidence.scope.eq(scope) & evidence.unit_id.isin(tested.unit_id)]
        total_mass = float(q.alpha.sum())
        tested_mass = float(tested.alpha.sum())
        alt = tested[tested.missed_plants > 0]
        native_alt = tested[tested.native_missed_plants > 0]
        outsum = {
            "target_units": len(q), "target_bats": q.bat.nunique(), "target_areas": q.area.nunique(),
            "target_groups": q.group.nunique(), "target_original_exposure": total_mass,
            "testable_units": len(tested), "testable_bats": tested.bat.nunique(),
            "testable_areas": tested.area.nunique(), "testable_groups": tested.group.nunique(),
            "testable_reference_components": e.reference_component.nunique(),
            "testable_original_exposure": tested_mass,
            "fraction_target_exposure_testable": tested_mass / total_mass if total_mass else None,
            "units_with_observed_miss": len(alt), "units_with_native_observed_miss": len(native_alt),
            "units_with_same_alternative_in_two_refs": int((tested.replicated_alternative_plants > 0).sum()),
            "units_with_alternatives_from_two_refs": int((tested.alternative_refs >= 2).sum()),
            "units_predicted_sole_reobserved": int(tested.sole_plant_observed.sum()),
            "units_only_predicted_sole_reobserved": int(tested.status.eq("SOLE_RECORDED_EXCLUSIVITY_UNTESTED").sum()),
            "observed_miss_conditional_unit_fraction": len(alt) / len(tested) if len(tested) else None,
            "native_observed_miss_conditional_unit_fraction": len(native_alt) / len(tested) if len(tested) else None,
            "observed_miss_fraction_original_target_exposure":
                float(alt.alpha.sum()) / total_mass if total_mass else None,
            "native_observed_miss_fraction_original_target_exposure":
                float(native_alt.alpha.sum()) / total_mass if total_mass else None,
            "status_counts_all_targets": q.status.value_counts().to_dict(),
            "accepted_unit_plant_links": len(e[["unit_id", "accepted_id"]].drop_duplicates()),
        }
        for col in ["local_observed_set_coverage", "full_observed_set_coverage"]:
            outsum[col + "_equal_unit"] = float(tested[col].mean()) if len(tested) else None
            outsum[col + "_original_exposure_conditional"] = (
                float(np.dot(tested.alpha, tested[col]) / tested_mass) if tested_mass else None
            )
        for key, group in e.drop_duplicates(["unit_id", "accepted_id"]).groupby(
            ["prediction_role", "checklist_status"]
        ):
            outsum.setdefault("observed_link_causes", {})["/".join(key)] = len(group)
        return outsum

    old = portfolios[portfolios.lineage.eq("old_world")]
    result = {
        "stage": "B63A", "protocol_commit": PROTOCOL_COMMIT, "effect_fitting": False,
        "status": "HELD_REGION_POSITIVE_DIET_AUDIT_COMPLETE",
        "integrity": checks,
        "new_world": {
            scope: {
                "singleton_primary_endpoint": summarize(scope, True),
                "all_positive_portfolio_context": summarize(scope, False),
                "singleton_two_reference_sensitivity": summarize(scope, True, 2),
                "all_positive_two_reference_sensitivity": summarize(scope, False, 2),
            } for scope in ["primary_precise", "all_unique_sensitivity"]
        },
        "old_world": {
            "status": "NOT_SCORED_L3_GEOGRAPHY_UNRESOLVED",
            "all_positive_units": len(old), "singleton_units": int(old.singleton.sum()),
            "singleton_bats": old.loc[old.singleton, "bat"].nunique(),
            "singleton_areas": old.loc[old.singleton, "area"].nunique(),
            "singleton_groups": old.loc[old.singleton, "group"].nunique(),
            "singleton_original_exposure": float(old.loc[old.singleton, "alpha"].sum()),
            "reason": "Existing country/region crosswalk gives possible L2, not source-confirmed L3.",
        },
        "interpretation": (
            "Positive held-reference diet records within the same compilation and target L3; "
            "observed alternatives diagnose incomplete portfolios, with native scope separated. "
            "No non-observation is treated as non-use or exclusive dependence. No direct diet "
            "switching, simultaneous availability, cell-level resource occurrence, plant abundance, "
            "functional replacement, survival or height/access inference. No p-values or lineage comparison."
        ),
        "output_sha256": {},
    }
    primary = outcomes[outcomes.scope.eq("primary_precise") & outcomes.singleton]
    singleton_readout = primary[
        ["unit_id", "group", "area", "area_name", "bat", "sole_plant_name", "alpha", "status",
         "observed_plants", "observed_refs", "sole_plant_observed", "missed_plants",
         "native_missed_plants", "replicated_alternative_plants", "observed_alternative_names"]
    ].sort_values(["status", "area", "bat"])
    singleton_readout.to_csv(out / "singleton_primary_readout.csv", index=False)
    for path in sorted(out.glob("*.csv")):
        result["output_sha256"][path.name] = sha(path.read_bytes())
    (out / "result.json").write_text(json_text(result), encoding="utf8")
    print("B63A_RESULT", json.dumps(result, ensure_ascii=False, allow_nan=False,
                                  default=lambda v: v.item() if isinstance(v, np.generic) else str(v)), flush=True)
    print("B63A_SINGLETON_OBSERVED", json.dumps(
        singleton_readout[singleton_readout.observed_refs > 0].to_dict("records"),
        ensure_ascii=False, allow_nan=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path, nargs="?")
    parser.add_argument("out", type=Path, nargs="?")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        print("B63A_SELF_TEST", self_test())
    else:
        require(args.root is not None and args.out is not None, "root and output paths required")
        main(args.root, args.out)

