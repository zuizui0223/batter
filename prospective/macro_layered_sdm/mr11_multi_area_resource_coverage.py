#!/usr/bin/env python3
"""MR11: fixed candidate identity across the complete supported area set.

This is a descriptive analysis of recorded resource opportunities. It does not
fit or rerun a source model, and does not estimate actual compensation.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

PROTOCOL_COMMIT = "3756b01bcc1e60e1d25926a0ace331ea0b776112"
INPUT_HASHES = {
    "pair_area_audit.csv": "bc5980dceb2de8db6ff9852450e9f89935731a53defcac8f2dc08c609dd88821",
    "area_summary.csv": "d35a9c7564fd29c6987aa72e6375cb80d302afd22b60397b67994cc2bf1503c3",
}
TOL = 1e-12
CHECKS = {}


def check(name, condition, detail=None):
    if not bool(condition):
        raise AssertionError(f"{name}: {detail}")
    CHECKS[name] = {"status": "PASS", "detail": detail}


def invariant(frame, keys, columns, name):
    counts = frame.groupby(keys, dropna=False)[columns].nunique(dropna=False)
    check(name, counts.le(1).all().all(), {
        "records": len(frame), "keys": len(counts), "mismatch_keys": int(counts.gt(1).any(axis=1).sum())})


def load_inputs(input_dir):
    for name, sha in INPUT_HASHES.items():
        actual = hashlib.sha256((input_dir / name).read_bytes()).hexdigest()
        check("input_sha256_" + name, sha == actual, actual)
    pairs = pd.read_csv(input_dir / "pair_area_audit.csv", dtype={"group": str, "area": str})
    for col in ["both_nonempty", "wing_supported"]:
        if pairs[col].dtype != bool:
            values = pairs[col].astype(str).str.lower()
            check("source_boolean_" + col, values.isin(["true", "false"]).all())
            pairs[col] = values.eq("true")
    check("source_pair_area_unique", not pairs.duplicated(["lineage", "group", "area", "a", "b"]).any())
    check("source_row_count", len(pairs) == 1620, len(pairs))
    check("nonempty_mask", (pairs.both_nonempty == ((pairs.a_native_present > 0) & (pairs.b_native_present > 0))).all())
    check("intersection_bounds", ((pairs.shared_present >= 0) & (pairs.shared_present <= pairs[["a_native_present", "b_native_present"]].min(axis=1))).all())
    check("union_identity", (pairs.union_present == pairs.a_native_present + pairs.b_native_present - pairs.shared_present).all())
    resource = pairs.loc[pairs.both_nonempty].copy()
    err = float((resource.regional_jaccard - resource.shared_present / resource.union_present).abs().max())
    check("jaccard_replay", err < TOL, {"max_abs_error": err})
    source = []
    for r in resource.itertuples(index=False):
        for focal, alternative, n, alt_n, full_n, full_alt_n in [
            (r.a, r.b, r.a_native_present, r.b_native_present, r.a_list, r.b_list),
            (r.b, r.a, r.b_native_present, r.a_native_present, r.b_list, r.a_list),
        ]:
            source.append(dict(lineage=r.lineage, group=r.group, area=r.area, focal=focal, alternative=alternative,
                               focal_n=int(n), alternative_n=int(alt_n), shared=int(r.shared_present), union=int(r.union_present),
                               focal_full_n=int(full_n), alternative_full_n=int(full_alt_n),
                               coverage=float(r.shared_present / n), jaccard=float(r.regional_jaccard),
                               wing_supported=bool(r.wing_supported), wing_distance=float(r.wing_distance),
                               co_parent_count=int(r.co_parent_count)))
    source = pd.DataFrame(source)
    invariant(source, ["lineage", "group", "area", "focal"], ["focal_n", "focal_full_n"], "source_focal_local_count_invariance")
    invariant(source, ["lineage", "group", "focal"], ["focal_full_n"], "source_focal_reference_size_invariance")
    invariant(source.loc[source.wing_supported].assign(rounded_wing=lambda x: x.wing_distance.round(12)),
              ["lineage", "focal", "alternative"], ["rounded_wing"], "source_wing_distance_invariance")
    areas = pd.read_csv(input_dir / "area_summary.csv", dtype={"group": str, "area": str})
    names = {(r.lineage, r.area): r.area_name for r in areas.itertuples(index=False)}
    return source, names


def build_cohorts(source, names):
    cohorts, area_rows, detail_rows = [], [], []
    for (lineage, group, focal), sf in source.groupby(["lineage", "group", "focal"], sort=True):
        area_ids = sorted(sf.area.unique())
        by_area = {area: {r.alternative: r for r in f.itertuples(index=False)} for area, f in sf.groupby("area", sort=True)}
        source_union = sorted(set(sf.alternative))
        source_id = "::".join([lineage, group, focal])
        for domain in ["resource", "wing"]:
            partners = {area: {alt for alt, r in by_area[area].items() if domain == "resource" or r.wing_supported} for area in area_ids}
            common = sorted(set.intersection(*(partners[area] for area in area_ids)))
            domain_union = set.union(*(partners[area] for area in area_ids))
            cid = domain + "::" + source_id
            local_counts = [next(iter(by_area[a].values())).focal_n for a in area_ids]
            base = dict(cohort_id=cid, source_cohort_id=source_id, domain=domain, lineage=lineage, group=group, focal=focal)
            cohorts.append(dict(**base, source_areas="|".join(area_ids), n_source_areas=len(area_ids),
                                 n_domain_supported_areas=sum(bool(partners[a]) for a in area_ids),
                                 common_alternatives="|".join(common), n_common_alternatives=len(common),
                                 source_alternatives_union="|".join(source_union), n_source_alternatives_union=len(source_union),
                                 n_domain_alternatives_union=len(domain_union),
                                 focal_full_n=int(sf.focal_full_n.iloc[0]), focal_local_n_min=min(local_counts),
                                 focal_local_n_max=max(local_counts), small_resource_cohort=(min(local_counts) <= 2),
                                 rankable=(len(area_ids) >= 3 and len(common) >= 2),
                                 representative_support=(len(area_ids) >= 3 and len(common) >= 3 and min(local_counts) >= 3)))
            for area in area_ids:
                first = next(iter(by_area[area].values()))
                area_base = dict(**base, area=area, area_name=names.get((lineage, area), area),
                                 n_source_partners=len(by_area[area]), n_domain_partners=len(partners[area]),
                                 n_common_alternatives=len(common), focal_n=first.focal_n, focal_full_n=first.focal_full_n)
                area_rows.append(area_base)
                for alternative in common:
                    r = by_area[area][alternative]
                    detail_rows.append(dict(**base, area=area, area_name=names.get((lineage, area), area),
                                            alternative=alternative, focal_n=r.focal_n, alternative_n=r.alternative_n,
                                            shared=r.shared, union=r.union, focal_full_n=r.focal_full_n,
                                            alternative_full_n=r.alternative_full_n, coverage=r.coverage, jaccard=r.jaccard,
                                            wing_distance=r.wing_distance, co_parent_count=r.co_parent_count))
    c, a, d = pd.DataFrame(cohorts), pd.DataFrame(area_rows), pd.DataFrame(detail_rows)
    check("cohort_key_unique", not c.cohort_id.duplicated().any())
    check("area_key_unique", not a.duplicated(["cohort_id", "area"]).any())
    check("detail_key_unique", not d.duplicated(["cohort_id", "area", "alternative"]).any())
    invariant(c, ["source_cohort_id"], ["source_areas", "n_source_areas", "focal_full_n", "focal_local_n_min", "focal_local_n_max"], "identical_resource_wing_source_geography")
    check("source_cohort_counts", c.groupby(["domain", "lineage"]).size().to_dict() == {
        ("resource", "new_world"): 78, ("resource", "old_world"): 29,
        ("wing", "new_world"): 78, ("wing", "old_world"): 29})
    expected = {("resource", "new_world"): (56, 54), ("resource", "old_world"): (8, 2),
                ("wing", "new_world"): (33, 33), ("wing", "old_world"): (5, 1)}
    support_rows = []
    for (domain, lineage), f in c.groupby(["domain", "lineage"], sort=True):
        actual = (int(f.rankable.sum()), int(((f.n_source_areas >= 3) & (f.n_common_alternatives >= 3)).sum()))
        check(f"frozen_structural_support_{domain}_{lineage}", actual == expected[(domain, lineage)], {"actual": actual, "expected": expected[(domain, lineage)]})
        support_rows.append(dict(domain=domain, lineage=lineage, source_cohorts=len(f), source_focals=f.focal.nunique(),
                                 source_groups=f.group.nunique(), source_cohort_areas=int(f.n_source_areas.sum()),
                                 at_least_three_area_cohorts=int((f.n_source_areas >= 3).sum()),
                                 no_common_alternative_cohorts=int((f.n_common_alternatives == 0).sum()),
                                 one_common_alternative_cohorts=int((f.n_common_alternatives == 1).sum()),
                                 rankable_cohorts=int(f.rankable.sum()),
                                 three_area_three_alternative_cohorts=actual[1],
                                 common_alternative_area_records=int((f.n_source_areas * f.n_common_alternatives).sum())))
    check("fixed_pool_matrix_complete", int((c.n_source_areas * c.n_common_alternatives).sum()) == len(d))
    invariant(d, ["cohort_id", "area"], ["focal_n", "focal_full_n"], "fixed_pool_local_denominator")
    invariant(d, ["cohort_id", "alternative"], ["alternative_full_n"], "fixed_pool_partner_reference_size")
    return c, a, d, pd.DataFrame(support_rows)


def weights(frame, order):
    if frame.empty:
        return pd.Series(index=frame.index, dtype=float)
    if order == "focal_first":
        w = 1.0 / (frame.focal.nunique() * frame.groupby("focal").cohort_id.transform("size"))
    elif order == "geography_first":
        w = 1.0 / (frame.group.nunique() * frame.groupby("group").cohort_id.transform("size"))
    else:
        raise ValueError(order)
    if abs(w.sum() - 1) > TOL:
        raise AssertionError("weights fail closure")
    return w


def area_status(keys):
    if len(keys) == 0:
        return "no_common_alternatives"
    if np.max(keys) == 0:
        return "all_zero"
    return "flat_positive" if len(set(keys)) == 1 else "varying"


def pipe(items):
    return "|".join(sorted(items))


def score_cohorts(cohorts, details):
    cohorts = cohorts.copy()
    cohorts["original_weight"] = np.nan
    for _, f in cohorts.groupby(["domain", "lineage"], sort=True):
        cohorts.loc[f.index, "original_weight"] = weights(f, "focal_first")
    invariant(cohorts, ["source_cohort_id"], ["original_weight"], "identical_resource_wing_original_weight")
    matrices = {cid: f for cid, f in details.groupby("cohort_id", sort=False)}
    metric_rows, area_rows, candidate_rows = [], [], []
    objectives_checked = 0
    for c in cohorts.itertuples(index=False):
        areas = c.source_areas.split("|")
        alternatives = c.common_alternatives.split("|") if c.common_alternatives else []
        frame = matrices.get(c.cohort_id, pd.DataFrame())
        for metric in ["coverage", "jaccard"]:
            row = c._asdict()
            row["metric"] = metric
            meta = {k: row[k] for k in ["cohort_id", "source_cohort_id", "domain", "lineage", "group", "focal", "metric"]}
            if not alternatives:
                for area in areas:
                    area_rows.append(dict(**meta, area=area, status="no_common_alternatives", n_top=0,
                                          top_set="", area_optimum_score=np.nan, n_common_alternatives=0))
                row.update(n_varying_areas=0, n_all_zero_areas=0, n_flat_positive_areas=0,
                           flat_area_fraction=np.nan, is_informative=False, representative_eligible=False,
                           all_areas_informative=False, support_status="fewer_than_three_source_areas" if len(areas) < 3 else "fewer_than_two_common_alternatives",
                           joint_top_set="", n_joint_top=0, joint_optimum=None, raw_class="no_common_alternatives",
                           all_top_sets_identical=None, all_pairs_shared=None, all_pairs_shared_but_no_joint=None,
                           n_area_pairs=len(areas) * (len(areas) - 1) // 2, n_disjoint_area_pairs=None,
                           pairwise_disjoint_fraction=np.nan, n_informative_area_pairs=0,
                           informative_pairwise_disjoint_fraction=np.nan,
                           minimum_mean_loss=np.nan, minimum_worst_loss=np.nan,
                           minimum_mean_set="", minimum_worst_set="", mean_area_optimum_score=np.nan,
                           min_area_optimum_score=np.nan, max_area_optimum_score=np.nan, best_fixed_mean_score=np.nan,
                           minimum_mean_set_worst_loss_min=np.nan, minimum_mean_set_worst_loss_max=np.nan,
                           minimum_worst_set_mean_loss_min=np.nan, minimum_worst_set_mean_loss_max=np.nan,
                           wing_top_set="", wing_reference_discriminating=None, wing_joint_overlap=None,
                           wing_mean_loss_best=np.nan, wing_mean_loss_uniform=np.nan,
                           wing_worst_loss_best=np.nan, wing_worst_loss_uniform=np.nan)
                metric_rows.append(row)
                continue
            values = frame.pivot(index="area", columns="alternative", values=metric).reindex(index=areas, columns=alternatives).to_numpy(float)
            if not np.isfinite(values).all() or np.min(values) < 0 or np.max(values) > 1:
                raise AssertionError("incomplete or invalid fixed candidate score matrix")
            if metric == "coverage":
                keys = frame.pivot(index="area", columns="alternative", values="shared").reindex(index=areas, columns=alternatives).to_numpy(int)
            else:
                keys = np.round(values, 12)
            statuses = [area_status(v) for v in keys]
            top_indices = [np.flatnonzero(v == np.max(v)) for v in keys]
            tops = [{alternatives[j] for j in ix} for ix in top_indices]
            maxima = np.max(values, axis=1)
            for ar, status, top, maximum in zip(areas, statuses, tops, maxima):
                area_rows.append(dict(**meta, area=ar, status=status, top_set=pipe(top), n_top=len(top),
                                      area_optimum_score=float(maximum), n_common_alternatives=len(alternatives)))
            joint = set.intersection(*tops)
            identical = all(top == tops[0] for top in tops)
            pair_indices = list(itertools.combinations(range(len(areas)), 2))
            n_disjoint = sum(not (tops[i] & tops[j]) for i, j in pair_indices)
            informative_pairs = [(i, j) for i, j in pair_indices if statuses[i] == statuses[j] == "varying"]
            informative_disjoint = sum(not (tops[i] & tops[j]) for i, j in informative_pairs)
            all_pairs_shared = n_disjoint == 0
            higher_order = bool(not joint and all_pairs_shared)
            if len(alternatives) <= 2 and higher_order:
                raise AssertionError("pairwise intersection without joint intersection is impossible for <=2 candidates")
            raw_class = ("all_top_sets_identical" if identical else "changing_sets_with_joint" if joint else
                         "all_pairs_shared_but_no_joint" if higher_order else "no_joint_with_disjoint_pair")
            losses = maxima[:, None] - values
            losses[np.abs(losses) <= TOL] = 0.0
            if (losses < 0).any() or (losses > 1 + TOL).any():
                raise AssertionError("regret bounds failed")
            mean_losses, worst_losses = np.mean(losses, axis=0), np.max(losses, axis=0)
            minimum_mean, minimum_worst = float(np.min(mean_losses)), float(np.min(worst_losses))
            mean_keys, worst_keys = np.round(mean_losses, 12), np.round(worst_losses, 12)
            mean_indices = np.flatnonzero(mean_keys == np.min(mean_keys))
            worst_indices = np.flatnonzero(worst_keys == np.min(worst_keys))
            if not (bool(joint) == (minimum_mean <= TOL) == (minimum_worst <= TOL)):
                raise AssertionError("joint optimum / zero minimum regret equivalence failed")
            if not (0 <= minimum_mean <= minimum_worst + TOL <= 1 + 2 * TOL):
                raise AssertionError("minimum objective ordering failed")
            best_fixed_mean_score = float(np.max(np.mean(values, axis=0)))
            if abs(best_fixed_mean_score - (float(np.mean(maxima)) - minimum_mean)) > TOL:
                raise AssertionError("best fixed mean score decomposition failed")
            objectives_checked += 1
            for j, alternative in enumerate(alternatives):
                candidate_rows.append(dict(**meta, alternative=alternative,
                                           n_source_areas=len(areas), mean_score=float(np.mean(values[:, j])),
                                           min_score=float(np.min(values[:, j])), max_score=float(np.max(values[:, j])),
                                           mean_loss=float(mean_losses[j]), worst_loss=float(worst_losses[j]),
                                           n_top_areas=sum(alternative in top for top in tops),
                                           joint_optimal=(alternative in joint), minimum_mean_optimal=(j in mean_indices),
                                           minimum_worst_optimal=(j in worst_indices)))
            n_varying = statuses.count("varying")
            informative = bool(c.rankable and n_varying >= 3)
            status = ("fewer_than_three_source_areas" if len(areas) < 3 else
                      "fewer_than_two_common_alternatives" if len(alternatives) < 2 else
                      "fewer_than_three_varying_areas" if n_varying < 3 else "informative")
            row.update(n_varying_areas=n_varying, n_all_zero_areas=statuses.count("all_zero"),
                       n_flat_positive_areas=statuses.count("flat_positive"),
                       flat_area_fraction=(len(areas) - n_varying) / len(areas), is_informative=informative,
                       representative_eligible=bool(informative and c.representative_support),
                       all_areas_informative=bool(informative and n_varying == len(areas)), support_status=status,
                       joint_top_set=pipe(joint), n_joint_top=len(joint), joint_optimum=bool(joint),
                       raw_class=raw_class, all_top_sets_identical=identical, all_pairs_shared=all_pairs_shared,
                       all_pairs_shared_but_no_joint=higher_order,
                       n_area_pairs=len(pair_indices), n_disjoint_area_pairs=n_disjoint,
                       pairwise_disjoint_fraction=n_disjoint / len(pair_indices) if pair_indices else np.nan,
                       n_informative_area_pairs=len(informative_pairs),
                       informative_pairwise_disjoint_fraction=informative_disjoint / len(informative_pairs) if informative_pairs else np.nan,
                       minimum_mean_loss=minimum_mean, minimum_worst_loss=minimum_worst,
                       minimum_mean_set=pipe(alternatives[j] for j in mean_indices),
                       minimum_worst_set=pipe(alternatives[j] for j in worst_indices),
                       mean_area_optimum_score=float(np.mean(maxima)), min_area_optimum_score=float(np.min(maxima)),
                       max_area_optimum_score=float(np.max(maxima)), best_fixed_mean_score=best_fixed_mean_score,
                       minimum_mean_set_worst_loss_min=float(np.min(worst_losses[mean_indices])),
                       minimum_mean_set_worst_loss_max=float(np.max(worst_losses[mean_indices])),
                       minimum_worst_set_mean_loss_min=float(np.min(mean_losses[worst_indices])),
                       minimum_worst_set_mean_loss_max=float(np.max(mean_losses[worst_indices])))
            if c.domain == "wing":
                distance = frame.groupby("alternative").wing_distance.first().reindex(alternatives).to_numpy(float)
                if not np.isfinite(distance).all():
                    raise AssertionError("missing wing reference in wing domain")
                distance_keys = np.round(distance, 12)
                wing_indices = np.flatnonzero(distance_keys == np.min(distance_keys))
                wing_top = {alternatives[j] for j in wing_indices}
                row.update(wing_top_set=pipe(wing_top), wing_reference_discriminating=(len(set(distance_keys)) > 1),
                           wing_joint_overlap=bool(wing_top & joint),
                           wing_mean_loss_best=float(np.min(mean_losses[wing_indices])),
                           wing_mean_loss_uniform=float(np.mean(mean_losses[wing_indices])),
                           wing_worst_loss_best=float(np.min(worst_losses[wing_indices])),
                           wing_worst_loss_uniform=float(np.mean(worst_losses[wing_indices])))
            else:
                row.update(wing_top_set="", wing_reference_discriminating=None, wing_joint_overlap=None,
                           wing_mean_loss_best=np.nan, wing_mean_loss_uniform=np.nan,
                           wing_worst_loss_best=np.nan, wing_worst_loss_uniform=np.nan)
            metric_rows.append(row)
    m, a, p = pd.DataFrame(metric_rows), pd.DataFrame(area_rows), pd.DataFrame(candidate_rows)
    m["common_informative"] = m.cohort_id.map(m.groupby("cohort_id").is_informative.all())
    check("metric_cohort_count", len(m) == 428, len(m))
    check("metric_cohort_unique", not m.duplicated(["cohort_id", "metric"]).any())
    check("metric_area_unique", not a.duplicated(["cohort_id", "metric", "area"]).any())
    check("metric_candidate_unique", not p.duplicated(["cohort_id", "metric", "alternative"]).any())
    check("area_records_match_source_geography", len(a) == int(cohorts.n_source_areas.sum()) * 2)
    check("objective_and_joint_identities", True, {"nonempty_metric_cohorts": objectives_checked})
    check("higher_order_requires_at_least_three_alternatives", True)
    check("all_score_maxima_use_common_pool", True)
    invariant(m.loc[m.domain == "wing"], ["cohort_id"], ["wing_top_set", "wing_reference_discriminating"], "wing_reference_metric_invariance")
    return cohorts, m, a, p


SUBSETS = {
    "informative": "is_informative",
    "representative": "representative_eligible",
    "all_areas_informative": "all_areas_informative",
    "common_informative": "common_informative",
}


def summarize_values(frame, w):
    scalar_columns = {
        "joint_optimum_rate": "joint_optimum",
        "minimum_mean_loss_mean": "minimum_mean_loss",
        "minimum_worst_loss_mean": "minimum_worst_loss",
        "mean_area_optimum_score": "mean_area_optimum_score",
        "best_fixed_mean_score": "best_fixed_mean_score",
        "flat_area_fraction_mean": "flat_area_fraction",
        "small_resource_cohort_rate": "small_resource_cohort",
        "informative_pairwise_disjoint_fraction_mean": "informative_pairwise_disjoint_fraction",
    }
    values = {}
    for key, col in scalar_columns.items():
        if frame.empty:
            values[key] = np.nan
        else:
            v = frame[col].astype(float)
            if not np.isfinite(v).all():
                raise AssertionError("missing supported summary value: " + col)
            values[key] = float((v * w).sum())
    for label in ["all_top_sets_identical", "changing_sets_with_joint", "no_joint_with_disjoint_pair", "all_pairs_shared_but_no_joint"]:
        values[label + "_rate"] = float((frame.raw_class.eq(label) * w).sum()) if len(frame) else np.nan
    if len(frame):
        if abs(sum(values[label + "_rate"] for label in ["all_top_sets_identical", "changing_sets_with_joint", "no_joint_with_disjoint_pair", "all_pairs_shared_but_no_joint"]) - 1) > TOL:
            raise AssertionError("joint-set classes fail weight closure")
        if abs(values["joint_optimum_rate"] - values["all_top_sets_identical_rate"] - values["changing_sets_with_joint_rate"]) > TOL:
            raise AssertionError("joint-set class identity failed")
        if abs(values["best_fixed_mean_score"] - values["mean_area_optimum_score"] + values["minimum_mean_loss_mean"]) > TOL:
            raise AssertionError("summary score/regret decomposition failed")
    return values


def make_summaries(metric_cohorts):
    rows, focal_rows, exclusion_rows = [], [], []
    for subset in SUBSETS:
        for order in ["focal_first", "geography_first"]:
            metric_cohorts[f"weight_{subset}_{order}"] = 0.0
    for (domain, lineage, metric), full in metric_cohorts.groupby(["domain", "lineage", "metric"], sort=True):
        base = dict(domain=domain, lineage=lineage, metric=metric)
        if abs(full.original_weight.sum() - 1) > TOL:
            raise AssertionError("original candidate weight closure failed")
        rankable_mass = float(full.loc[full.rankable, "original_weight"].sum())
        for (status, na, nv), f in full.groupby(["support_status", "n_source_areas", "n_varying_areas"], sort=True):
            exclusion_rows.append(dict(**base, support_status=status, n_source_areas=na, n_varying_areas=nv,
                                       n_cohorts=len(f), original_weight=float(f.original_weight.sum())))
        for subset, mask in SUBSETS.items():
            selected = full.loc[full[mask]].copy()
            original_mass = float(selected.original_weight.sum())
            for order in ["focal_first", "geography_first"]:
                w = weights(selected, order)
                metric_cohorts.loc[selected.index, f"weight_{subset}_{order}"] = w
                all_areas = set(a for value in selected.source_areas for a in value.split("|"))
                rows.append(dict(**base, subset=subset, weighting=order, source_cohorts=len(full),
                                 rankable_cohorts=int(full.rankable.sum()), original_rankable_weight=rankable_mass,
                                 n_cohorts=len(selected), n_focals=selected.focal.nunique(), n_groups=selected.group.nunique(),
                                 n_unique_areas=len(all_areas), n_cohort_areas=int(selected.n_source_areas.sum()),
                                 original_weight_retained=original_mass,
                                 rankable_weight_retained=original_mass / rankable_mass if rankable_mass else np.nan,
                                 raw_joint_optimum_cohorts=int(selected.joint_optimum.eq(True).sum()),
                                 raw_no_joint_cohorts=int(selected.joint_optimum.eq(False).sum()),
                                 raw_higher_order_cohorts=int(selected.all_pairs_shared_but_no_joint.eq(True).sum()),
                                 **summarize_values(selected, w)))
                if order == "focal_first":
                    for focal, f in selected.groupby("focal", sort=True):
                        source_focal = full.loc[full.focal == focal]
                        fw = weights(f, "focal_first")
                        focal_rows.append(dict(**base, subset=subset, focal=focal, n_cohorts=len(f),
                                               n_cohort_areas=int(f.n_source_areas.sum()),
                                               source_focal_cohorts=len(source_focal),
                                               original_focal_weight_retained=float(f.original_weight.sum() / source_focal.original_weight.sum()),
                                               **summarize_values(f, fw)))
    summary = pd.DataFrame(rows)
    check("summary_grid", len(summary) == 64, len(summary))
    check("empty_summary_masks", (summary.n_cohorts.eq(0) == summary.joint_optimum_rate.isna()).all())
    check("analysis_weight_and_class_closure", True, "Every nonempty selected subset closes under both weighting orders.")
    check("summary_actual_score_loss_identity", True)
    return metric_cohorts, summary, pd.DataFrame(focal_rows), pd.DataFrame(exclusion_rows)


def clean_json(value):
    if isinstance(value, dict):
        return {str(k): clean_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean_json(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, (float, np.floating)) and not math.isfinite(value):
        return None
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    source, names = load_inputs(args.input_dir)
    cohorts, area_support, alternatives, support = build_cohorts(source, names)
    cohorts, metrics, area_metrics, candidate_metrics = score_cohorts(cohorts, alternatives)
    metrics, summary, focal_summary, exclusions = make_summaries(metrics)
    frames = {
        "source_support_audit.csv": support, "cohort_support.csv": cohorts,
        "area_support.csv": area_support, "alternative_area_scores.csv": alternatives,
        "metric_area_scores.csv": area_metrics, "candidate_metrics.csv": candidate_metrics,
        "metric_cohorts.csv": metrics, "summary.csv": summary,
        "focal_species_summary.csv": focal_summary, "exclusion_audit.csv": exclusions,
    }
    output_hashes = {}
    for name, frame in frames.items():
        path = args.output_dir / name
        frame.to_csv(path, index=False, float_format="%.17g", lineterminator="\n")
        output_hashes[name] = {"sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "bytes": path.stat().st_size, "rows": len(frame)}
    result = {
        "analysis": "MR11", "date_jst": "2026-12-06", "protocol_commit": PROTOCOL_COMMIT,
        "parent_result_commit": "64733d15b984ba1afffdffed42273cc99fd5e01c",
        "primary_question": "Existence of a common resource-coverage maximizer and the best attainable cost of fixing one candidate across the complete supported area set within L2",
        "input_sha256": INPUT_HASHES, "source_support": support.to_dict("records"),
        "summary": summary.to_dict("records"), "checks": CHECKS, "outputs": output_hashes,
        "interpretation_limits": [
            "All comparisons use each cohort's fixed common candidate pool; local maxima exclude area-specific noncommon candidates.",
            "All source areas are resource-supported documented opportunities within one L2, not the entire focal distribution.",
            "Wing and resource domains share the same original cohort/geography denominator but have different candidate pools.",
            "Flat areas stay in the intersection and equal-area losses; primary support requires at least three varying areas.",
            "Minimum-mean and minimum-worst losses are separate in-sample optimality bounds, potentially choosing different candidates.",
            "Zero regret does not imply high absolute coverage, realized diet overlap or functional compensation.",
            "Repeated cohorts are not independent samples; no p-values, confidence intervals, new materiality threshold or old-model refit.",
            "Primary K and secondary Jaccard represent different resource questions; all prior inference gates remain unchanged.",
        ],
    }
    (args.output_dir / "result.json").write_text(json.dumps(clean_json(result), indent=2, ensure_ascii=False, allow_nan=False) + "\n")
    headlines = summary[(summary.domain == "resource") & (summary.metric == "coverage") & (summary.weighting == "focal_first") & summary.subset.isin(["informative", "representative"])]
    print(json.dumps(clean_json({"status": "PASS", "checks": len(CHECKS), "output_rows": {k: v["rows"] for k, v in output_hashes.items()}, "headlines": headlines.to_dict("records")}), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
