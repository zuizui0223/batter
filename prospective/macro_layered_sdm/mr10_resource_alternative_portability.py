#!/usr/bin/env python3
"""MR10: fixed-pool geographic portability of documented resource coverage.

Descriptive only. The frozen protocol, exact input hashes, full exclusion audit,
and independent verification accompany this script. No source models are fit.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
from collections import defaultdict
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd

INPUT_HASHES = {
    "pair_area_audit.csv": "bc5980dceb2de8db6ff9852450e9f89935731a53defcac8f2dc08c609dd88821",
    "area_summary.csv": "d35a9c7564fd29c6987aa72e6375cb80d302afd22b60397b67994cc2bf1503c3",
    "mr4.zip": "8df8bd1801f38e9221697f91503ffc0c1bcc87e4dfb16df7aeaa835d03ee6afb",
}
PROTOCOL_COMMIT = "9e4edfdaa8d8a3b4dd397fc4352c9298c59b02d7"
TOL = 1e-12
CHECKS = {}


def check(name, condition, detail=None):
    if not bool(condition):
        raise AssertionError(f"{name}: {detail}")
    CHECKS[name] = {"status": "PASS", "detail": detail}


def parse_bool(s):
    if s.dtype == bool:
        return s
    values = s.astype(str).str.lower()
    if not values.isin(["true", "false"]).all():
        raise ValueError("unexpected Boolean source representation")
    return values.eq("true")


def idset(value):
    return tuple(sorted(x for x in str(value).split("|") if x))


def fingerprint(value):
    return hashlib.sha256("|".join(idset(value)).encode()).hexdigest()


def invariant(records, key_columns, value_columns, name):
    frame = pd.DataFrame(records)
    if frame.empty:
        check(name, True, {"records": 0})
        return
    counts = frame.groupby(key_columns, dropna=False)[value_columns].nunique(dropna=False)
    check(name, counts.le(1).all().all(), {
        "records": len(frame), "keys": len(counts),
        "mismatch_keys": int(counts.gt(1).any(axis=1).sum()),
    })


def load_inputs(input_dir):
    for name, expected in INPUT_HASHES.items():
        actual = hashlib.sha256((input_dir / name).read_bytes()).hexdigest()
        check(f"input_sha256_{name}", actual == expected, actual)
    pairs = pd.read_csv(input_dir / "pair_area_audit.csv", dtype={"group": str, "area": str})
    for c in ["both_nonempty", "wing_supported"]:
        pairs[c] = parse_bool(pairs[c])
    check("b61b_pair_area_unique", not pairs.duplicated(["lineage", "group", "area", "a", "b"]).any())
    check("b61b_source_rows", len(pairs) == 1620, len(pairs))
    check("b61b_both_nonempty_mask", (pairs.both_nonempty == ((pairs.a_native_present > 0) & (pairs.b_native_present > 0))).all())
    check("b61b_intersection_bounds", ((pairs.shared_present >= 0) & (pairs.shared_present <= pairs[["a_native_present", "b_native_present"]].min(axis=1))).all())
    check("b61b_union_exact", (pairs.union_present == pairs.a_native_present + pairs.b_native_present - pairs.shared_present).all())
    ok = pairs.both_nonempty
    max_err = float((pairs.loc[ok, "regional_jaccard"] - pairs.loc[ok, "shared_present"] / pairs.loc[ok, "union_present"]).abs().max())
    check("b61b_jaccard_replay", max_err < TOL, {"max_abs_error": max_err})
    local_rows, list_rows, wing_rows = [], [], []
    for r in pairs.itertuples(index=False):
        for species, n, full_n in [(r.a, r.a_native_present, r.a_list), (r.b, r.b_native_present, r.b_list)]:
            local_rows.append(dict(lineage=r.lineage, group=r.group, area=r.area, species=species, n=int(n)))
            list_rows.append(dict(lineage=r.lineage, group=r.group, species=species, full_n=int(full_n)))
        if r.wing_supported:
            wing_rows.append(dict(lineage=r.lineage, a=r.a, b=r.b, distance=round(float(r.wing_distance), 12)))
    invariant(local_rows, ["lineage", "group", "area", "species"], ["n"], "b61b_local_count_invariance")
    invariant(list_rows, ["lineage", "group", "species"], ["full_n"], "b61b_reference_size_invariance")
    invariant(wing_rows, ["lineage", "a", "b"], ["distance"], "b61b_wing_distance_invariance")
    areas = pd.read_csv(input_dir / "area_summary.csv", dtype={"group": str, "area": str})
    area_names = {(r.lineage, r.area): r.area_name for r in areas.itertuples(index=False)}
    archived = {}
    with zipfile.ZipFile(input_dir / "mr4.zip") as z:
        check("mr4_zip_crc", z.testzip() is None)
        for lineage in ["new_world", "old_world"]:
            raw = pd.read_csv(z.open(f"{lineage}_all_pair_area_contrasts.csv"), keep_default_na=False,
                              dtype={"group1": str, "group2": str, "area1": str, "area2": str})
            for c in ["cross_group", "eligible", "both_food"]:
                raw[c] = parse_bool(raw[c])
            cross = raw.loc[raw.cross_group].copy()
            for c in ["J1", "J2", "a_n", "b_n", "a_n1", "b_n1", "a_n2", "b_n2"]:
                cross[c] = pd.to_numeric(cross[c], errors="coerce")
            check(f"mr4_{lineage}_pair_area_unique", not cross.duplicated(["group1", "group2", "area1", "area2", "a", "b"]).any())
            check(f"mr4_{lineage}_source_rows", len(cross) == {"new_world": 5061, "old_world": 165}[lineage], len(cross))
            check(f"mr4_{lineage}_both_food_requires_eligibility", (~cross.both_food | cross.eligible).all())
            list_records, local_records = [], []
            max_integer_error = max_j_error = 0.0
            replay_count = 0
            for r in cross.loc[cross.eligible].itertuples(index=False):
                for species, ids, full_n, n1, n2 in [(r.a, r.a_ids, r.a_n, r.a_n1, r.a_n2), (r.b, r.b_ids, r.b_n, r.b_n1, r.b_n2)]:
                    check_value = len(idset(ids)) == int(full_n)
                    if not check_value:
                        raise AssertionError("MR4 reference ID count mismatch")
                    list_records.append(dict(stratum=r.gpair, species=species, ids="|".join(idset(ids))))
                    for group, area, n in [(r.group1, r.area1, n1), (r.group2, r.area2, n2)]:
                        if not np.isfinite(n) or n < 0 or n != round(n):
                            raise AssertionError("invalid MR4 local count")
                        local_records.append(dict(stratum=r.gpair, group=group, area=area, species=species, n=int(n)))
                for side in [1, 2]:
                    na, nb, j = getattr(r, f"a_n{side}"), getattr(r, f"b_n{side}"), getattr(r, f"J{side}")
                    if na + nb == 0:
                        continue
                    exact = j * (na + nb) / (1.0 + j)
                    shared = int(round(exact))
                    max_integer_error = max(max_integer_error, abs(shared - exact))
                    if not (0 <= shared <= min(na, nb)):
                        raise AssertionError("invalid MR4 reconstructed intersection")
                    replay = shared / (na + nb - shared)
                    max_j_error = max(max_j_error, abs(replay - j))
                    replay_count += 1
            invariant(list_records, ["stratum", "species"], ["ids"], f"mr4_{lineage}_external_id_invariance")
            invariant(local_records, ["stratum", "group", "area", "species"], ["n"], f"mr4_{lineage}_local_count_invariance")
            check(f"mr4_{lineage}_integer_reconstruction", max_integer_error < 1e-10, {"max_abs_error": max_integer_error, "n_local_replays": replay_count})
            check(f"mr4_{lineage}_jaccard_replay", max_j_error < TOL, {"max_abs_error": max_j_error})
            archived[lineage] = cross
    return pairs, archived, area_names


def case_key(domain, lineage, scope, group1, area1, group2, area2, focal):
    return "::".join([domain, lineage, scope, group1, area1, group2, area2, focal])


def build_candidates(pairs, archived, names):
    candidates, details, area_audit = [], [], []

    def add_area(domain, lineage, scope, g1, a1, g2, a2, source_focals, domain_edges, edges, source_edge_count):
        stratum = g1 if scope == "within" else f"{g1}|{g2}"
        base = dict(domain=domain, lineage=lineage, scope=scope, stratum=stratum,
                    group1=g1, area1=a1, area1_name=names.get((lineage, a1), a1),
                    group2=g2, area2=a2, area2_name=names.get((lineage, a2), a2),
                    area_pair=f"{g1}:{a1}|{g2}:{a2}")
        source_focals = sorted(source_focals)
        domain_focals = {s for edge in domain_edges for s in edge}
        retained_focals = {s for edge in edges for s in edge}
        area_audit.append(dict(**base, source_pair_count=source_edge_count, domain_pair_count=len(domain_edges),
                               retained_pair_count=len(edges), candidate_focals=len(source_focals),
                               domain_supported_focals=len(source_focals) if scope == "within" else len(set(source_focals) & domain_focals),
                               retained_focals=len(set(source_focals) & retained_focals),
                               no_common_retained_edge=(len(edges) == 0)))
        for focal in source_focals:
            cid = case_key(domain, lineage, scope, g1, a1, g2, a2, focal)
            alternatives = sorted((b if a == focal else a, (a, b)) for a, b in edges if focal in (a, b))
            rows = []
            for alternative, edge in alternatives:
                e = edges[edge]
                pos, other = ("a", "b") if focal == edge[0] else ("b", "a")
                n1, n2 = int(e[f"{pos}_n1"]), int(e[f"{pos}_n2"])
                alt_n1, alt_n2 = int(e[f"{other}_n1"]), int(e[f"{other}_n2"])
                if min(n1, n2, alt_n1, alt_n2) < 1:
                    raise AssertionError("nonempty mask failed in retained edge")
                row = dict(case_id=cid, **base, focal=focal, alternative=alternative,
                           focal_n1=n1, focal_n2=n2, alternative_n1=alt_n1, alternative_n2=alt_n2,
                           shared_1=int(e["shared_1"]), shared_2=int(e["shared_2"]),
                           coverage_1=e["shared_1"] / n1, coverage_2=e["shared_2"] / n2,
                           jaccard_1=float(e["J1"]), jaccard_2=float(e["J2"]),
                           co1=int(e["co1"]), co2=int(e["co2"]),
                           focal_full_n=int(e[f"{pos}_n"]), alternative_full_n=int(e[f"{other}_n"]),
                           focal_reference_sha256=e.get(f"{pos}_hash", ""),
                           alternative_reference_sha256=e.get(f"{other}_hash", ""),
                           wing_distance=e["wing_distance"])
                rows.append(row)
                details.append(row)
            if rows:
                if len({(r["focal_n1"], r["focal_n2"], r["focal_full_n"], r["focal_reference_sha256"]) for r in rows}) != 1:
                    raise AssertionError("focal denominator/reference differs across alternatives")
                n1, n2 = rows[0]["focal_n1"], rows[0]["focal_n2"]
            else:
                n1 = n2 = np.nan
            candidates.append(dict(case_id=cid, **base, focal=focal,
                                   domain_supported=(focal in domain_focals) if scope == "cross" else True,
                                   n_alternatives=len(alternatives), alternatives="|".join(x[0] for x in alternatives),
                                   focal_n1=n1, focal_n2=n2,
                                   small_focal_resource=(min(n1, n2) <= 2) if rows else False,
                                   rankable=(len(alternatives) >= 2),
                                   representative_support=(len(alternatives) >= 3 and min(n1, n2) >= 3)))

    for domain in ["resource", "wing"]:
        selected = pairs.loc[pairs.both_nonempty & ((pairs.wing_supported) if domain == "wing" else True)]
        lookup = {(r.lineage, r.group, r.area, r.a, r.b): r for r in selected.itertuples(index=False)}
        for (lineage, group), subset in selected.groupby(["lineage", "group"], sort=True):
            by_area = {area: {(r.a, r.b): r for r in f.itertuples(index=False)} for area, f in subset.groupby("area", sort=True)}
            for a1, a2 in itertools.combinations(sorted(by_area), 2):
                one, two = by_area[a1], by_area[a2]
                focals1 = {s for edge in one for s in edge}
                focals2 = {s for edge in two for s in edge}
                common = sorted(set(one) & set(two))
                edges = {}
                for edge in common:
                    r1, r2 = one[edge], two[edge]
                    if (r1.a_list, r1.b_list) != (r2.a_list, r2.b_list):
                        raise AssertionError("within-group reference sizes differ")
                    edges[edge] = dict(a_n1=r1.a_native_present, b_n1=r1.b_native_present,
                                       a_n2=r2.a_native_present, b_n2=r2.b_native_present,
                                       shared_1=r1.shared_present, shared_2=r2.shared_present,
                                       J1=r1.regional_jaccard, J2=r2.regional_jaccard,
                                       a_n=r1.a_list, b_n=r1.b_list,
                                       co1=r1.co_parent_count, co2=r2.co_parent_count,
                                       wing_distance=float(r1.wing_distance))
                add_area(domain, lineage, "within", group, a1, group, a2, focals1 & focals2,
                         common, edges, len(common))
        for lineage, cross in archived.items():
            for (g1, g2, a1, a2), frame in cross.groupby(["group1", "group2", "area1", "area2"], sort=True):
                source_focals = set(frame.a) | set(frame.b)
                domain_edges, edges = [], {}
                for r in frame.itertuples(index=False):
                    key1, key2 = (lineage, g1, a1, r.a, r.b), (lineage, g2, a2, r.a, r.b)
                    if key1 not in lookup or key2 not in lookup:
                        continue
                    domain_edges.append((r.a, r.b))
                    if not (r.eligible and r.both_food):
                        continue
                    shared1 = int(round(r.J1 * (r.a_n1 + r.b_n1) / (1 + r.J1)))
                    shared2 = int(round(r.J2 * (r.a_n2 + r.b_n2) / (1 + r.J2)))
                    edges[(r.a, r.b)] = dict(a_n1=r.a_n1, b_n1=r.b_n1, a_n2=r.a_n2, b_n2=r.b_n2,
                                               shared_1=shared1, shared_2=shared2, J1=r.J1, J2=r.J2,
                                               a_n=r.a_n, b_n=r.b_n, a_hash=fingerprint(r.a_ids), b_hash=fingerprint(r.b_ids),
                                               co1=r.co1, co2=r.co2, wing_distance=float(lookup[key1].wing_distance))
                add_area(domain, lineage, "cross", g1, a1, g2, a2, source_focals, domain_edges, edges, len(frame))
    candidate_frame, detail_frame, area_frame = pd.DataFrame(candidates), pd.DataFrame(details), pd.DataFrame(area_audit)
    check("candidate_unit_unique", not candidate_frame.case_id.duplicated().any())
    check("directed_alternative_unique", not detail_frame.duplicated(["case_id", "alternative"]).any())
    check("candidate_detail_count", candidate_frame.n_alternatives.sum() == len(detail_frame))
    invariant(details, ["case_id"], ["focal_n1", "focal_n2", "focal_full_n", "focal_reference_sha256"], "fixed_focal_denominator_reference")
    expected = {
        ("resource", "new_world", "within"): (427, 422, 416, 53),
        ("resource", "old_world", "within"): (204, 132, 64, 77),
        ("wing", "new_world", "within"): (288, 284, 284, 50),
        ("wing", "old_world", "within"): (137, 67, 24, 57),
        ("resource", "new_world", "cross"): (1749, 1506, 1340, 301),
        ("resource", "old_world", "cross"): (223, 48, 0, 92),
        ("wing", "new_world", "cross"): (1749, 1229, 1037, 301),
        ("wing", "old_world", "cross"): (223, 48, 0, 92),
    }
    support = []
    for key, frame in candidate_frame.groupby(["domain", "lineage", "scope"], sort=True):
        aa = area_frame.loc[(area_frame[["domain", "lineage", "scope"]] == key).all(axis=1)]
        observed = (len(frame), int(frame.rankable.sum()), int((frame.n_alternatives >= 3).sum()), len(aa))
        check("support_" + "_".join(key), observed == expected[key], {"actual": observed, "expected": expected[key]})
        check("area_candidate_stage_" + "_".join(key),
              (int(aa.candidate_focals.sum()), int(aa.domain_supported_focals.sum()), int(aa.retained_focals.sum())) ==
              (len(frame), int(frame.domain_supported.sum()), int((frame.n_alternatives > 0).sum())),
              "Area audit and focal candidate audit agree at source/domain/retained stages.")
        support.append(dict(domain=key[0], lineage=key[1], scope=key[2], source_candidate_cases=len(frame),
                            domain_supported_cases=int(frame.domain_supported.sum()),
                            no_common_alternative_cases=int((frame.n_alternatives == 0).sum()),
                            one_common_alternative_cases=int((frame.n_alternatives == 1).sum()),
                            rankable_cases=int(frame.rankable.sum()), at_least_three_alternative_cases=int((frame.n_alternatives >= 3).sum()),
                            source_area_pairs=len(aa), empty_area_pairs=int(aa.no_common_retained_edge.sum()),
                            source_focals=frame.focal.nunique(), source_strata=aa.stratum.nunique(),
                            retained_pair_area_comparisons=int(aa.retained_pair_count.sum())))
    return candidate_frame, detail_frame, area_frame, pd.DataFrame(support)


def analysis_weights(frame, weighting):
    """Weights on exactly the supplied support, with no independent-sample claim."""
    if frame.empty:
        return pd.Series(dtype=float, index=frame.index)
    if weighting == "focal_first":
        nf = frame.focal.nunique()
        ns = frame.groupby("focal").stratum.transform("nunique")
        nc = frame.groupby(["focal", "stratum"]).case_id.transform("size")
        weights = 1.0 / (nf * ns * nc)
    elif weighting == "geography_first":
        ns = frame.stratum.nunique()
        na = frame.groupby("stratum").area_pair.transform("nunique")
        nf = frame.groupby(["stratum", "area_pair"]).case_id.transform("size")
        weights = 1.0 / (ns * na * nf)
    else:
        raise ValueError(weighting)
    if not np.isclose(weights.sum(), 1, atol=1e-12, rtol=0):
        raise AssertionError("analysis weights do not sum to one")
    return weights


def endpoint_status(keys):
    if not len(keys):
        return "no_alternatives"
    if np.max(keys) == 0:
        return "all_zero"
    if len(set(keys)) == 1:
        return "flat_positive"
    return "varying"


def clean_loss(value):
    if abs(value) <= TOL:
        return 0.0
    if value < 0 or value > 1 + TOL:
        raise AssertionError(f"loss out of bounds: {value}")
    return float(value)


def score_cases(candidates, details):
    candidates = candidates.copy()
    candidates["original_candidate_weight"] = np.nan
    for _, frame in candidates.groupby(["domain", "lineage", "scope"], sort=True):
        candidates.loc[frame.index, "original_candidate_weight"] = analysis_weights(frame, "focal_first")
    grouped = {cid: f.sort_values("alternative") for cid, f in details.groupby("case_id", sort=False)}
    metric_rows = []
    max_uniform_minus_conservative = 0.0
    for c in candidates.itertuples(index=False):
        frame = grouped.get(c.case_id, pd.DataFrame())
        alternatives = frame.alternative.tolist() if len(frame) else []
        for metric in ["coverage", "jaccard"]:
            row = c._asdict()
            row["metric"] = metric
            x = frame[f"{metric}_1"].to_numpy(float) if len(frame) else np.array([])
            y = frame[f"{metric}_2"].to_numpy(float) if len(frame) else np.array([])
            kx = frame.shared_1.to_numpy(int) if metric == "coverage" and len(frame) else np.round(x, 12)
            ky = frame.shared_2.to_numpy(int) if metric == "coverage" and len(frame) else np.round(y, 12)
            status1, status2 = endpoint_status(kx), endpoint_status(ky)
            informative = bool(c.rankable and status1 == "varying" and status2 == "varying")
            row.update(endpoint_status_1=status1, endpoint_status_2=status2, is_informative=informative,
                       representative_eligible=bool(informative and c.representative_support))
            if not len(frame):
                row.update(top_set_1="", top_set_2="", n_top_1=0, n_top_2=0,
                           max_score_1=np.nan, max_score_2=np.nan, top_sets_equal=None,
                           top_sets_disjoint=None, strict_switch=None, material_switch=None,
                           switch_class="insufficient_alternatives", top_tie=None,
                           conservative_loss_1_to_2=np.nan, conservative_loss_2_to_1=np.nan,
                           conservative_loss_mean=np.nan, uniform_tie_loss_1_to_2=np.nan,
                           uniform_tie_loss_2_to_1=np.nan, uniform_tie_loss_mean=np.nan,
                           wing_top_set="", wing_reference_discriminating=None)
                metric_rows.append(row)
                continue
            ix, iy = np.flatnonzero(kx == np.max(kx)), np.flatnonzero(ky == np.max(ky))
            tx, ty = {alternatives[i] for i in ix}, {alternatives[i] for i in iy}
            cons12 = clean_loss(np.max(y) - np.max(y[ix]))
            cons21 = clean_loss(np.max(x) - np.max(x[iy]))
            uniform12 = clean_loss(np.max(y) - np.mean(y[ix]))
            uniform21 = clean_loss(np.max(x) - np.mean(x[iy]))
            disjoint = not bool(tx & ty)
            if disjoint != (cons12 > TOL and cons21 > TOL):
                raise AssertionError("strict-switch/conservative-loss equivalence failed")
            if min(uniform12 - cons12, uniform21 - cons21) < -TOL:
                raise AssertionError("uniform tie loss less than conservative loss")
            max_uniform_minus_conservative = max(max_uniform_minus_conservative, uniform12 - cons12, uniform21 - cons21)
            switch_class = ("insufficient_alternatives" if not c.rankable else
                            "noninformative" if not informative else
                            "strict_switch" if disjoint else "unchanged" if tx == ty else "overlap_change")
            row.update(top_set_1="|".join(sorted(tx)), top_set_2="|".join(sorted(ty)),
                       n_top_1=len(tx), n_top_2=len(ty), max_score_1=float(np.max(x)), max_score_2=float(np.max(y)),
                       top_sets_equal=(tx == ty), top_sets_disjoint=disjoint,
                       strict_switch=disjoint if informative else None,
                       material_switch=bool(disjoint and cons12 >= 0.05 - TOL and cons21 >= 0.05 - TOL) if informative else None,
                       switch_class=switch_class, top_tie=(len(tx) > 1 or len(ty) > 1),
                       conservative_loss_1_to_2=cons12, conservative_loss_2_to_1=cons21,
                       conservative_loss_mean=(cons12 + cons21) / 2,
                       uniform_tie_loss_1_to_2=uniform12, uniform_tie_loss_2_to_1=uniform21,
                       uniform_tie_loss_mean=(uniform12 + uniform21) / 2)
            if c.domain == "wing":
                distance = frame.wing_distance.to_numpy(float)
                if not np.isfinite(distance).all():
                    raise AssertionError("missing wing distance in wing-domain pool")
                kd = np.round(distance, 12)
                iw = np.flatnonzero(kd == np.min(kd))
                tw = {alternatives[i] for i in iw}
                row.update(wing_top_set="|".join(sorted(tw)), wing_reference_discriminating=(len(set(kd)) > 1),
                           wing_overlap_1=bool(tw & tx), wing_overlap_2=bool(tw & ty),
                           wing_overlap_both=bool(tw & tx and tw & ty),
                           wing_score_mean_1=float(np.mean(x[iw])), wing_score_mean_2=float(np.mean(y[iw])),
                           wing_score_max_1=float(np.max(x[iw])), wing_score_max_2=float(np.max(y[iw])),
                           wing_conservative_gap_1=clean_loss(np.max(x) - np.max(x[iw])),
                           wing_conservative_gap_2=clean_loss(np.max(y) - np.max(y[iw])))
            else:
                row.update(wing_top_set="", wing_reference_discriminating=None)
            metric_rows.append(row)
    result = pd.DataFrame(metric_rows)
    common = result.groupby("case_id").is_informative.all()
    result["common_metric_informative"] = result.case_id.map(common)
    check("metric_case_unique", not result.duplicated(["case_id", "metric"]).any())
    check("metric_case_count", len(result) == len(candidates) * 2, len(result))
    check("strict_switch_loss_equivalence", True, {"nonempty_metric_cases": int((result.n_alternatives > 0).sum())})
    check("uniform_loss_lower_bound", True, {"max_uniform_minus_conservative": max_uniform_minus_conservative})
    check("coverage_integer_top_sets", True, "Primary top sets and flat masks use integer intersections.")
    invariant(result.loc[result.domain == "wing"].to_dict("records"), ["case_id"],
              ["wing_top_set", "wing_reference_discriminating"], "wing_reference_metric_invariance")
    return candidates, result


SUBSETS = {
    "informative": "is_informative",
    "representative": "representative_eligible",
    "common_informative": "common_metric_informative",
}


def weighted_stat(frame, weights, column):
    if frame.empty:
        return np.nan
    values = frame[column].astype(float)
    if not np.isfinite(values).all():
        raise AssertionError(f"missing {column} in supported summary")
    return float((values * weights).sum())


def summary_values(frame, weights):
    if frame.empty:
        return {k: np.nan for k in ["strict_switch_rate", "overlap_change_rate", "unchanged_rate", "material_switch_rate",
                                    "conservative_loss_mean", "uniform_tie_loss_mean", "small_focal_resource_rate", "top_tie_rate",
                                    "wing_reference_discriminating_rate", "wing_overlap_both_rate"]}
    values = {
        "strict_switch_rate": weighted_stat(frame, weights, "strict_switch"),
        "overlap_change_rate": float((frame.switch_class.eq("overlap_change") * weights).sum()),
        "unchanged_rate": float((frame.switch_class.eq("unchanged") * weights).sum()),
        "material_switch_rate": weighted_stat(frame, weights, "material_switch"),
        "conservative_loss_mean": weighted_stat(frame, weights, "conservative_loss_mean"),
        "uniform_tie_loss_mean": weighted_stat(frame, weights, "uniform_tie_loss_mean"),
        "small_focal_resource_rate": weighted_stat(frame, weights, "small_focal_resource"),
        "top_tie_rate": weighted_stat(frame, weights, "top_tie"),
        "wing_reference_discriminating_rate": weighted_stat(frame, weights, "wing_reference_discriminating") if frame.domain.iloc[0] == "wing" else np.nan,
        "wing_overlap_both_rate": weighted_stat(frame, weights, "wing_overlap_both") if frame.domain.iloc[0] == "wing" else np.nan,
    }
    if abs(sum(values[k] for k in ["strict_switch_rate", "overlap_change_rate", "unchanged_rate"]) - 1) > TOL:
        raise AssertionError("switch class weight closure")
    return values


def make_summaries(candidates, metric_cases, support):
    rows, species_rows, exclusions = [], [], []
    for subset in SUBSETS:
        for weighting in ["focal_first", "geography_first"]:
            metric_cases[f"weight_{subset}_{weighting}"] = 0.0
    for (domain, lineage, scope, metric), frame in metric_cases.groupby(["domain", "lineage", "scope", "metric"], sort=True):
        base = dict(domain=domain, lineage=lineage, scope=scope, metric=metric)
        original_rankable_mass = float(frame.loc[frame.rankable, "original_candidate_weight"].sum())
        if abs(frame.original_candidate_weight.sum() - 1) > TOL:
            raise AssertionError("original candidate weights do not sum to one")
        for (ncat, s1, s2), excluded in frame.assign(alternative_support=np.where(frame.n_alternatives == 0, "zero", np.where(frame.n_alternatives == 1, "one", "at_least_two"))).groupby(["alternative_support", "endpoint_status_1", "endpoint_status_2"], sort=True):
            exclusions.append(dict(**base, alternative_support=ncat, endpoint_status_1=s1, endpoint_status_2=s2,
                                   n_cases=len(excluded), original_candidate_weight=float(excluded.original_candidate_weight.sum()),
                                   is_informative=bool(excluded.is_informative.all())))
        for subset, col in SUBSETS.items():
            selected = frame.loc[frame[col]].copy()
            mass = float(selected.original_candidate_weight.sum())
            for weighting in ["focal_first", "geography_first"]:
                weights = analysis_weights(selected, weighting)
                metric_cases.loc[selected.index, f"weight_{subset}_{weighting}"] = weights
                record = dict(**base, subset=subset, weighting=weighting,
                              source_candidate_cases=len(frame), rankable_cases=int(frame.rankable.sum()),
                              original_rankable_weight=original_rankable_mass,
                              n_cases=len(selected), n_focals=selected.focal.nunique(), n_strata=selected.stratum.nunique(),
                              n_area_pairs=selected.area_pair.nunique(),
                              original_candidate_weight_retained=mass,
                              rankable_weight_retained=mass / original_rankable_mass if original_rankable_mass else np.nan,
                              raw_strict_switch_cases=int(selected.strict_switch.eq(True).sum()),
                              raw_material_switch_cases=int(selected.material_switch.eq(True).sum()),
                              raw_overlap_change_cases=int(selected.switch_class.eq("overlap_change").sum()),
                              raw_unchanged_cases=int(selected.switch_class.eq("unchanged").sum()),
                              **summary_values(selected, weights))
                rows.append(record)
                if weighting == "focal_first":
                    for focal, focal_frame in selected.groupby("focal", sort=True):
                        focal_weights = analysis_weights(focal_frame, "focal_first")
                        source_focal = frame.loc[frame.focal == focal]
                        focal_mass = float(focal_frame.original_candidate_weight.sum() / source_focal.original_candidate_weight.sum())
                        species_rows.append(dict(**base, subset=subset, focal=focal, n_cases=len(focal_frame),
                                                 n_strata=focal_frame.stratum.nunique(),
                                                 source_focal_candidate_cases=len(source_focal),
                                                 source_focal_weight_retained=focal_mass,
                                                 **summary_values(focal_frame, focal_weights)))
    summary = pd.DataFrame(rows)
    check("summary_cells", len(summary) == 96, len(summary))
    check("summary_positive_supported_counts", (summary.n_cases.eq(0) == summary.strict_switch_rate.isna()).all())
    check("source_candidate_weight_closure", True, "Each domain x lineage x scope sums to 1 before exclusions.")
    check("analysis_weight_closure", True, "Every nonempty subset and weighting sums to 1; three switch classes partition it.")
    check("no_old_world_cross_representative", summary.loc[(summary.lineage == "old_world") & (summary.scope == "cross") & (summary.subset == "representative"), "n_cases"].eq(0).all())
    return metric_cases, summary, pd.DataFrame(species_rows), pd.DataFrame(exclusions)


def json_clean(value):
    if isinstance(value, dict):
        return {str(k): json_clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_clean(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, (float, np.floating)) and not math.isfinite(value):
        return None
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    pairs, archived, names = load_inputs(args.input_dir)
    candidates, details, area_audit, support = build_candidates(pairs, archived, names)
    candidates, metric_cases = score_cases(candidates, details)
    metric_cases, summary, focal_summary, exclusions = make_summaries(candidates, metric_cases, support)
    frames = {
        "source_support_audit.csv": support, "area_pair_audit.csv": area_audit,
        "candidate_cases.csv": candidates, "directed_alternatives.csv": details,
        "metric_cases.csv": metric_cases, "summary.csv": summary,
        "focal_species_summary.csv": focal_summary, "exclusion_audit.csv": exclusions,
    }
    output_hashes = {}
    for name, frame in frames.items():
        path = args.output_dir / name
        frame.to_csv(path, index=False, float_format="%.17g", lineterminator="\n")
        output_hashes[name] = dict(sha256=hashlib.sha256(path.read_bytes()).hexdigest(), rows=len(frame), bytes=path.stat().st_size)
    result = {
        "analysis": "MR10", "protocol_commit": PROTOCOL_COMMIT, "date_jst": "2026-12-06",
        "question": "Geographic portability of the highest documented focal-resource coverage alternative within fixed comparison pools",
        "primary_metric": "coverage = shared local recorded resource count / focal local recorded resource count",
        "secondary_metric": "jaccard = shared local count / local union count",
        "input_sha256": INPUT_HASHES, "support": support.to_dict("records"),
        "summary": summary.to_dict("records"), "checks": CHECKS, "outputs": output_hashes,
        "interpretation_limits": [
            "Descriptive documented native-checklist resource opportunities; not realized feeding or compensation.",
            "Source and target areas share fixed focal, alternative pool and external reference diets only within each comparison.",
            "Reference IDs are directly checked for archived cross-group lists; within-group identity follows inherited fixed-list construction and size/local-count invariance.",
            "Repeated species and area comparisons are not independent samples; no inferential p-values or confidence intervals.",
            "Coverage favors broader/completely documented alternatives and does not adjust observation effort or list degree.",
            "Flat coverage cases remain noninformative even when Jaccard varies.",
            "The wing domain has a different candidate pool and supplies only a fixed reference identity.",
            "All earlier morphology, functional-equivalence and predictive-inference support decisions remain unchanged.",
        ],
    }
    (args.output_dir / "result.json").write_text(json.dumps(json_clean(result), ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"status": "PASS", "checks": len(CHECKS), "outputs": {k: v["rows"] for k, v in output_hashes.items()},
                      "headlines": json_clean(summary.loc[(summary.domain == "resource") & (summary.metric == "coverage") & (summary.weighting == "focal_first") & summary.subset.isin(["informative", "representative"])].to_dict("records"))}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
