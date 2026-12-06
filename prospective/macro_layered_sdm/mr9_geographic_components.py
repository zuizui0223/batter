"""MR9: exact descriptive components of geographic matched-pair disparity.

Usage: python mr9_geographic_components.py FROZEN_INPUT_DIRECTORY OUTPUT_DIRECTORY
No previous model, null or significance test is fitted.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import itertools
import json
import platform
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd


PROTOCOL = "ae57fb794c6ef99b0e4521bf546e2c0548595876"
PARENT = "44a827e5812860c0a9e6d0fa8809dbb6e4ca4462"
PINS = {
    "pair_area_audit.csv": "bc5980dceb2de8db6ff9852450e9f89935731a53defcac8f2dc08c609dd88821",
    "matched_pair_area.csv": "d049b5cf0a153860b426af4d071f5cc76f7497742a4e37dd04ab4dedf8117666",
    "area_summary.csv": "d35a9c7564fd29c6987aa72e6375cb80d302afd22b60397b67994cc2bf1503c3",
    "fixed_list_contrast_audit.csv": "b4f2d7eae36878d1ad0aba4c2957307c306c35e9403312ef1ecf88431f7126a8",
    "mr4.zip": "8df8bd1801f38e9221697f91503ffc0c1bcc87e4dfb16df7aeaa835d03ee6afb",
}
TOL = 1e-12
KEY = ["a", "b"]
ROW_KEY = ["lineage", "group", "area", "a", "b"]


def req(value, message):
    if not bool(value):
        raise ValueError(message)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def boolean(series):
    x = series.astype(str).str.lower()
    req(x.isin(["true", "false"]).all(), "explicit boolean")
    return x.eq("true")


def close(x, y, label, tolerance=1e-10):
    req(np.allclose(x, y, rtol=0, atol=tolerance, equal_nan=True), label)


def clean(value):
    return 0.0 if abs(value) < TOL else float(value)


def load_inputs(root):
    for name, expected in PINS.items():
        req(digest((root / name).read_bytes()) == expected, name + " SHA256")
    kw = {"dtype": {"group": str, "area": str}}
    p = pd.read_csv(root / "pair_area_audit.csv", **kw)
    m = pd.read_csv(root / "matched_pair_area.csv", **kw)
    a = pd.read_csv(root / "area_summary.csv", **kw)
    z = pd.read_csv(root / "fixed_list_contrast_audit.csv", dtype={"group1": str, "group2": str, "area1": str, "area2": str})
    for d in [p, m]:
        for col in ["matched", "both_nonempty", "wing_supported"]:
            d[col] = boolean(d[col])
        req(not d.duplicated(ROW_KEY).any(), "unique MR8 pair-area keys")
        req((d.co_parent_count > 0).all(), "positive mapped weights")
    for col in ["cross_group", "eligible", "both_food", "endpoint1_in_atlas", "endpoint2_in_atlas", "both_endpoints_in_atlas", "retained"]:
        z[col] = boolean(z[col])
    req(len(p) == 1620 and len(m) == 521 and len(a) == 462 and len(z) == 5226, "frozen MR8 input census")
    x = p[p.matched].set_index(ROW_KEY).sort_index()
    y = m.set_index(ROW_KEY).sort_index()
    req(x.index.equals(y.index), "archived matched roster replay")
    for col in ["co_parent_count", "wing_distance", "resource_distance", "full_jaccard"]:
        close(x[col], y[col], "archived matched values " + col)
    req(m.matched.all() and np.isfinite(m[["wing_distance", "resource_distance"]]).all().all(), "matched metrics finite")
    req(m.resource_distance.between(0, 1).all(), "resource distance bounds")
    req(p.loc[~p.both_nonempty, "resource_distance"].isna().all(), "undefined missing-food distances")
    for col in ["a_list", "b_list", "shared_list", "full_jaccard", "wing_distance"]:
        span = m.groupby(["lineage", "group", "a", "b"])[col].agg(lambda v: v.max() - v.min())
        req(span.max() < TOL, "constant within-group source " + col)
    for (lineage, area), v in m.groupby(["lineage", "area"]):
        w = v.co_parent_count / v.co_parent_count.sum()
        r = a[(a.lineage == lineage) & (a.area == area)]
        req(len(r) == 1, "area summary unique join")
        for col in ["wing_distance", "resource_distance"]:
            close(float(w @ v[col]), float(r[col].iloc[0]), "MR8 original area mean replay")
    return p, m, a, z


def primitives(v1, v2, q1, q2, alpha1, alpha2, total1, total2, exclusive1, exclusive2):
    """Symmetric product rule, preserving the original shared opportunity mass."""
    close(q1.sum(), 1, "common endpoint1 weight closure")
    close(q2.sum(), 1, "common endpoint2 weight closure")
    abar = (alpha1 + alpha2) / 2
    mean1, mean2 = float(q1 @ v1), float(q2 @ v2)
    context = float(abar * ((q1 + q2) / 2) @ (v2 - v1))
    weight = float(abar * ((v1 + v2) / 2) @ (q2 - q1))
    composition = float((total2 - total1) - abar * (mean2 - mean1))
    alternate = float(exclusive2 - exclusive1 + ((mean1 + mean2) / 2) * (alpha2 - alpha1))
    close(context + weight, abar * (mean2 - mean1), "common mean change closure")
    close(context + weight + composition, total2 - total1, "full mean change closure")
    close(composition, alternate, "independent composition identity")
    return np.array([context, weight, composition]), mean1, mean2


def checked_components(v1, v2, q1, q2, alpha1, alpha2, total1, total2, exclusive1, exclusive2):
    r, mean1, mean2 = primitives(v1, v2, q1, q2, alpha1, alpha2, total1, total2, exclusive1, exclusive2)
    reversed_r, _, _ = primitives(v2, v1, q2, q1, alpha2, alpha1, total2, total1, exclusive2, exclusive1)
    close(r, -reversed_r, "endpoint swap antisymmetry")
    shift = 7.25
    shifted_r, _, _ = primitives(v1 + shift, v2 + shift, q1, q2, alpha1, alpha2,
                                 total1 + shift, total2 + shift,
                                 exclusive1 + shift * (1 - alpha1), exclusive2 + shift * (1 - alpha2))
    close(r, shifted_r, "distance-origin invariance")
    if abs(alpha1 - 1) < TOL and abs(alpha2 - 1) < TOL:
        close(r[2], 0, "identical-roster zero composition")
    if np.max(abs(q1 - q2)) < TOL:
        close(r[1], 0, "identical-weight zero weight component")
    return [clean(v) for v in r], mean1, mean2


def annotate_components(row, values, total_difference, scope):
    names = ["context", "weight", "composition"] if scope == "within_group" else ["context", "weight"]
    for name in ["context", "weight", "composition"]:
        row[name] = values[["context", "weight", "composition"].index(name)] if name in names else np.nan
    mags = np.array([abs(row[name]) for name in names])
    summed = float(mags.sum())
    row["sum_absolute_components"] = summed
    row["cancellation"] = max(0.0, min(1.0, 1 - abs(total_difference) / summed)) if summed > TOL else np.nan
    if mags.max(initial=0) <= TOL:
        row["largest_component"] = "all_zero"
    else:
        winners = [name for name, mag in zip(names, mags) if abs(mag - mags.max()) <= TOL]
        row["largest_component"] = winners[0] if len(winners) == 1 else "tie:" + "+".join(winners)
    close(sum(row[name] for name in names), total_difference, "exported component closure")
    return row


def calculate_within(p, m, a):
    rows, details, losses = [], [], []
    names = a.drop_duplicates("area").set_index("area").area_name.to_dict()
    source = p.set_index(ROW_KEY)
    for (lineage, group), data in m.groupby(["lineage", "group"], sort=True):
        for area1, area2 in itertools.combinations(sorted(data.area.unique()), 2):
            d1 = data[data.area == area1].set_index(KEY).sort_index()
            d2 = data[data.area == area2].set_index(KEY).sort_index()
            common = sorted(set(d1.index) & set(d2.index))
            id_ = "|".join(["within_group", lineage, group, area1, area2])
            p1 = d1.co_parent_count / d1.co_parent_count.sum()
            p2 = d2.co_parent_count / d2.co_parent_count.sum()
            alpha1, alpha2 = (float(p1.loc[common].sum()), float(p2.loc[common].sum())) if common else (0.0, 0.0)
            bats = set(s for pair in common for s in pair)
            meta = dict(scope="within_group", contrast_id=id_, lineage=lineage, group_key=group,
                        group1=group, group2=group, area1=area1, area2=area2,
                        area_name1=names[area1], area_name2=names[area2], n_pairs1=len(d1), n_pairs2=len(d2),
                        n_common_pairs=len(common), n_common_bats=len(bats), alpha1=alpha1, alpha2=alpha2,
                        original_co1=int(d1.co_parent_count.sum()), original_co2=int(d2.co_parent_count.sum()),
                        common_co1=int(d1.loc[common, "co_parent_count"].sum()) if common else 0,
                        common_co2=int(d2.loc[common, "co_parent_count"].sum()) if common else 0,
                        n_eff1=np.nan, n_eff2=np.nan, single_pair=len(common) == 1,
                        representative=bool(len(common) >= 5 and len(bats) >= 4 and min(alpha1, alpha2) >= .5 - TOL),
                        same_roster=set(d1.index) == set(d2.index), identical_roster_weights=False,
                        status="COMPUTED" if common else "NO_SHARED_PAIR")
            for endpoint, here, there, here_weights, other in [(1, d1, d2, p1, area2), (2, d2, d1, p2, area1)]:
                for s, t in sorted(set(here.index) - set(there.index)):
                    key = (lineage, group, other, s, t)
                    if key not in source.index:
                        reason = "NO_MAPPED_CO_PAIR_IN_OTHER_AREA"
                    else:
                        r = source.loc[key]
                        req(r.wing_supported, "wing support cannot change across areas")
                        req(not r.both_nonempty and not r.matched, "unshared pair must lack local recorded food")
                        reason = "DOCUMENTED_LOCAL_FOOD_INCOMPLETE"
                    losses.append(dict(contrast_id=id_, lineage=lineage, group=group, area1=area1, area2=area2,
                                       endpoint=endpoint, a=s, b=t, reason=reason,
                                       co_count=int(here.loc[(s, t), "co_parent_count"]),
                                       original_endpoint_weight=float(here_weights.loc[(s, t)])))
            if common:
                q1 = (p1.loc[common] / alpha1).to_numpy(float)
                q2 = (p2.loc[common] / alpha2).to_numpy(float)
                meta.update(n_eff1=float(1 / (q1 @ q1)), n_eff2=float(1 / (q2 @ q2)),
                            identical_roster_weights=bool(meta["same_roster"] and np.max(abs(q1 - q2)) < TOL))
                for i, pair in enumerate(common):
                    r1, r2 = d1.loc[pair], d2.loc[pair]
                    details.append(dict(contrast_id=id_, scope="within_group", lineage=lineage, group_key=group,
                                        area1=area1, area2=area2, a=pair[0], b=pair[1], co1=int(r1.co_parent_count), co2=int(r2.co_parent_count),
                                        q1=float(q1[i]), q2=float(q2[i]), alpha1=alpha1, alpha2=alpha2,
                                        wing1=float(r1.wing_distance), wing2=float(r2.wing_distance),
                                        resource1=float(r1.resource_distance), resource2=float(r2.resource_distance)))
            for metric, column in [("resource", "resource_distance"), ("wing", "wing_distance")]:
                total1, total2 = float(p1 @ d1[column]), float(p2 @ d2[column])
                row = dict(meta, metric=metric, mean1=total1, mean2=total2, delta=clean(total2 - total1),
                           common_mean1=np.nan, common_mean2=np.nan, context=np.nan, weight=np.nan, composition=np.nan,
                           sum_absolute_components=np.nan, cancellation=np.nan, largest_component="undefined")
                if common:
                    v1 = d1.loc[common, column].to_numpy(float)
                    v2 = d2.loc[common, column].to_numpy(float)
                    exclusive1 = total1 - float(p1.loc[common] @ d1.loc[common, column])
                    exclusive2 = total2 - float(p2.loc[common] @ d2.loc[common, column])
                    components, mean1, mean2 = checked_components(v1, v2, q1, q2, alpha1, alpha2, total1, total2, exclusive1, exclusive2)
                    if metric == "wing":
                        close(v1, v2, "fixed wing distance at both endpoints")
                        close(components[0], 0, "wing context is structurally zero")
                    row.update(common_mean1=mean1, common_mean2=mean2)
                    annotate_components(row, components, total2 - total1, "within_group")
                rows.append(row)
    output = pd.DataFrame(rows)
    support = output[output.metric == "resource"]
    req(support.groupby("lineage").size().to_dict() == {"new_world": 50, "old_world": 57}, "within candidate support replay")
    req(support.groupby("lineage").n_common_pairs.sum().to_dict() == {"new_world": 714, "old_world": 112}, "within common pair support replay")
    req(support[support.status == "NO_SHARED_PAIR"].lineage.value_counts().to_dict() == {"old_world": 4}, "no-common support replay")
    loss = pd.DataFrame(losses)
    req(loss.groupby("lineage").size().to_dict() == {"new_world": 269, "old_world": 78}, "unshared support census")
    return output, pd.DataFrame(details), loss


def replay_mr4(root, z, m):
    keys = ["lineage", "a", "b", "group1", "group2", "area1", "area2"]
    with zipfile.ZipFile(root / "mr4.zip") as archive:
        req(archive.testzip() is None, "MR4 archive CRC")
        originals = []
        for lineage in ["new_world", "old_world"]:
            name = lineage + "_all_pair_area_contrasts.csv"
            raw = pd.read_csv(archive.open(name), dtype={"group1": str, "group2": str, "area1": str, "area2": str}, keep_default_na=False)
            for col in ["cross_group", "eligible", "both_food"]:
                raw[col] = boolean(raw[col])
            for col in ["J1", "J2", "full_J", "a_n", "b_n"]:
                raw[col] = pd.to_numeric(raw[col], errors="coerce")
            raw = raw[raw.cross_group].copy()
            raw["lineage"] = lineage
            for r in raw[raw.eligible].itertuples():
                a_ids, b_ids = set(r.a_ids.split("|")) - {""}, set(r.b_ids.split("|")) - {""}
                shared, private = set(r.shared_ids.split("|")) - {""}, set(r.private_ids.split("|")) - {""}
                req(a_ids & b_ids == shared and (a_ids | b_ids) - shared == private, "MR4 common-list ID identities")
                req(len(a_ids) == r.a_n and len(b_ids) == r.b_n, "MR4 common list sizes")
                close(len(shared) / len(a_ids | b_ids), r.full_J, "MR4 common full-list overlap")
            originals.append(raw)
    raw = pd.concat(originals, ignore_index=True).set_index(keys).sort_index()
    current = z.set_index(keys).sort_index()
    req(raw.index.equals(current.index) and raw.index.is_unique, "MR4 archived contrast keys")
    for col in ["co1", "co2", "J1", "J2", "full_J"]:
        close(raw[col].astype(float), current[col].astype(float), "MR4 archived value replay " + col)
    for col in ["eligible", "both_food", "cross_group"]:
        req(raw[col].equals(current[col]), "MR4 archived flag replay " + col)
    matched_keys = set(m[ROW_KEY].itertuples(index=False, name=None))
    e1 = [(r.lineage, r.group1, r.area1, r.a, r.b) in matched_keys for r in z.itertuples()]
    e2 = [(r.lineage, r.group2, r.area2, r.a, r.b) in matched_keys for r in z.itertuples()]
    req(np.array_equal(e1, z.endpoint1_in_atlas) and np.array_equal(e2, z.endpoint2_in_atlas), "MR8 fixed-list endpoint masks")
    req(np.array_equal(np.asarray(e1) & np.asarray(e2) & z.eligible & z.both_food, z.retained), "MR8 fixed-list retained mask")


def calculate_cross(z, m, a):
    rows, details = [], []
    names = a.drop_duplicates("area").set_index("area").area_name.to_dict()
    wing = m.groupby(["lineage", "a", "b"]).wing_distance.first()
    for (lineage, g1, g2, area1, area2), candidates in z.groupby(["lineage", "group1", "group2", "area1", "area2"], sort=True):
        v = candidates[candidates.retained].sort_values(KEY)
        req(not v.duplicated(KEY).any(), "unique common-list pair per area comparison")
        group = g1 + "|" + g2
        id_ = "|".join(["archived_cross_group", lineage, group, area1, area2])
        bats = set(v.a) | set(v.b)
        meta = dict(scope="archived_cross_group", contrast_id=id_, lineage=lineage, group_key=group,
                    group1=g1, group2=g2, area1=area1, area2=area2,
                    area_name1=names[area1], area_name2=names[area2], n_pairs1=len(v), n_pairs2=len(v),
                    n_original_candidate_pairs=len(candidates), n_common_pairs=len(v), n_common_bats=len(bats),
                    alpha1=1.0 if len(v) else np.nan, alpha2=1.0 if len(v) else np.nan,
                    original_co1=np.nan, original_co2=np.nan,
                    common_co1=int(v.co1.sum()), common_co2=int(v.co2.sum()), n_eff1=np.nan, n_eff2=np.nan,
                    single_pair=len(v) == 1, representative=bool(len(v) >= 5 and len(bats) >= 4),
                    same_roster=True if len(v) else False, identical_roster_weights=False,
                    status="COMPUTED" if len(v) else "NO_RETAINED_ARCHIVED_PAIR")
        if len(v):
            req((v[["co1", "co2"]] > 0).all().all(), "positive archived-window weights")
            q1, q2 = v.co1.to_numpy(float) / v.co1.sum(), v.co2.to_numpy(float) / v.co2.sum()
            w = np.array([wing.loc[(lineage, r.a, r.b)] for r in v.itertuples()])
            close(w, v.wing_distance.to_numpy(), "archived fixed-wing replay")
            meta.update(n_eff1=float(1 / (q1 @ q1)), n_eff2=float(1 / (q2 @ q2)),
                        identical_roster_weights=bool(np.max(abs(q1 - q2)) < TOL))
            r1, r2 = 1 - v.J1.to_numpy(float), 1 - v.J2.to_numpy(float)
            req(np.isfinite([r1, r2]).all() and np.min([r1, r2]) >= -TOL and np.max([r1, r2]) <= 1 + TOL, "common-list resource bounds")
            for i, r in enumerate(v.itertuples()):
                details.append(dict(contrast_id=id_, scope="archived_cross_group", lineage=lineage, group_key=group,
                                    area1=area1, area2=area2, a=r.a, b=r.b, co1=int(r.co1), co2=int(r.co2),
                                    q1=float(q1[i]), q2=float(q2[i]), alpha1=1.0, alpha2=1.0,
                                    wing1=float(w[i]), wing2=float(w[i]), resource1=float(r1[i]), resource2=float(r2[i])))
        for metric in ["resource", "wing"]:
            row = dict(meta, metric=metric, mean1=np.nan, mean2=np.nan, delta=np.nan,
                       common_mean1=np.nan, common_mean2=np.nan, context=np.nan, weight=np.nan, composition=np.nan,
                       sum_absolute_components=np.nan, cancellation=np.nan, largest_component="undefined")
            if len(v):
                x, y = (r1, r2) if metric == "resource" else (w, w)
                d1, d2 = float(q1 @ x), float(q2 @ y)
                values, c1, c2 = checked_components(x, y, q1, q2, 1, 1, d1, d2, 0, 0)
                close(values[2], 0, "no cross-window composition estimand")
                if metric == "wing":
                    close(values[0], 0, "cross-window fixed-wing context zero")
                row.update(mean1=d1, mean2=d2, delta=clean(d2 - d1), common_mean1=c1, common_mean2=c2)
                annotate_components(row, values, d2 - d1, "archived_cross_group")
            rows.append(row)
    output = pd.DataFrame(rows)
    support = output[output.metric == "resource"]
    req(support.groupby("lineage").size().to_dict() == {"new_world": 301, "old_world": 92}, "MR4 candidate area-pair census")
    evaluated = support[support.status == "COMPUTED"]
    req(evaluated.groupby("lineage").size().to_dict() == {"new_world": 291, "old_world": 30}, "cross-window retained area pairs")
    req(evaluated.groupby("lineage").n_common_pairs.sum().to_dict() == {"new_world": 2333, "old_world": 62}, "cross-window retained pair contrasts")
    return output, pd.DataFrame(details)


def strata_weights(d):
    w = 1.0 / d.groupby("group_key").contrast_id.transform("size") / d.group_key.nunique()
    close(w.sum(), 1, "comparison-stratum weight closure")
    return w


def summarize(all_rows, details):
    rows = all_rows.copy()
    component_rows, group_rows, results = [], [], {}
    for (scope, lineage, metric), candidates in rows.groupby(["scope", "lineage", "metric"], sort=True):
        names = ["context", "weight", "composition"] if scope == "within_group" else ["context", "weight"]
        evaluated = candidates[candidates.status == "COMPUTED"]
        original_w = strata_weights(candidates)
        rows.loc[candidates.index, "candidate_weight"] = original_w
        targets = {"primary": evaluated, "equal_area": evaluated,
                   "representative": evaluated[evaluated.representative]}
        if scope == "within_group":
            targets["identical_roster_weights"] = evaluated[evaluated.identical_roster_weights]
        out = dict(candidate_contrasts=len(candidates), candidate_strata=candidates.group_key.nunique(),
                   stratum_unit="L2 group" if scope == "within_group" else "L2 group pair", targets={})
        for target, d in targets.items():
            retained = float(original_w.loc[d.index].sum())
            if d.empty:
                record = dict(status="NO_SUPPORTED_SENSITIVITY", n_contrasts=0, n_groups=0, n_pairs=0, n_bats=0,
                              original_weight_retained=0.0, mean_absolute_delta=None, cancellation_ratio=None)
                for component in names:
                    component_rows.append(dict(scope=scope, lineage=lineage, metric=metric, target=target, component=component,
                                               mean_absolute=np.nan, absolute_fraction=np.nan, **record))
                out["targets"][target] = record
                continue
            w = pd.Series(1.0 / len(d), index=d.index) if target == "equal_area" else strata_weights(d)
            rows.loc[d.index, target + "_weight"] = w
            abs_means = {name: float(w @ d[name].abs()) for name in names}
            net_abs = float(w @ d.delta.abs())
            total = sum(abs_means.values())
            req(total + 1e-10 >= net_abs, "aggregate component triangle inequality")
            cancellation = max(0.0, min(1.0, 1 - net_abs / total)) if total > TOL else None
            dd = details[details.contrast_id.isin(set(d.contrast_id))]
            pairs = dd[KEY].drop_duplicates()
            record = dict(status="COMPUTED", n_contrasts=len(d), n_groups=d.group_key.nunique(),
                          n_pairs=len(pairs), n_bats=len(set(dd.a) | set(dd.b)),
                          original_weight_retained=retained, mean_absolute_delta=net_abs,
                          mean_absolute_components=abs_means, cancellation_ratio=cancellation,
                          n_single_pair=int(d.single_pair.sum()), n_same_roster=int(d.same_roster.sum()),
                          n_identical_roster_weights=int(d.identical_roster_weights.sum()),
                          common_mass_min=float(d[["alpha1", "alpha2"]].min().min()),
                          mean_absolute_component_fraction={k: v / total if total > TOL else None for k, v in abs_means.items()},
                          largest_absolute_component_weight={k: float(w[d.largest_component == k].sum()) for k in sorted(d.largest_component.unique())})
            out["targets"][target] = record
            flat = {k: record[k] for k in ["status", "n_contrasts", "n_groups", "n_pairs", "n_bats", "original_weight_retained", "mean_absolute_delta", "cancellation_ratio"]}
            for component in names:
                component_rows.append(dict(scope=scope, lineage=lineage, metric=metric, target=target, component=component,
                                           mean_absolute=abs_means[component], absolute_fraction=abs_means[component] / total if total > TOL else np.nan, **flat))
            for group, v in d.groupby("group_key", sort=True):
                for component in names:
                    group_rows.append(dict(scope=scope, lineage=lineage, metric=metric, target=target, group_key=group,
                                           component=component, n_contrasts=len(v), mean_absolute=float(v[component].abs().mean()),
                                           mean_absolute_delta=float(v.delta.abs().mean())))
        results.setdefault(scope, {}).setdefault(lineage, {})[metric] = out
    return rows, pd.DataFrame(component_rows), pd.DataFrame(group_rows), results


def dump_default(value):
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(type(value).__name__)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_directory", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    out = args.output_directory
    out.mkdir(parents=True, exist_ok=True)
    p, m, a, z = load_inputs(args.input_directory)
    within, within_detail, losses = calculate_within(p, m, a)
    replay_mr4(args.input_directory, z, m)
    cross, cross_detail = calculate_cross(z, m, a)
    details = pd.concat([within_detail, cross_detail], ignore_index=True)
    req(not details.duplicated(["contrast_id", "a", "b"]).any(), "unique common pair contrast details")
    rows, summary, groups, result = summarize(pd.concat([within, cross], ignore_index=True), details)
    export = {
        "within_area_pair_components.csv": rows[rows.scope == "within_group"],
        "archived_cross_area_pair_components.csv": rows[rows.scope == "archived_cross_group"],
        "common_pair_detail.csv": details,
        "unshared_pair_audit.csv": losses,
        "component_summary.csv": summary,
        "group_component_summary.csv": groups,
    }
    for name, d in export.items():
        d.to_csv(out / name, index=False, float_format="%.15g", lineterminator="\n")
    loss_summary = losses.groupby(["lineage", "reason"]).agg(repeated_endpoint_pair_rows=("reason", "size"), repeated_co_count=("co_count", "sum")).reset_index().to_dict("records")
    report = dict(stage="MR9", status="GEOGRAPHIC_COMPONENTS_COMPUTED", date_jst="2026-12-06", protocol_commit=PROTOCOL,
                  parent_commit=PARENT, analysis_sha256=digest(Path(__file__).read_bytes()), input_sha256=PINS,
                  runtime=dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__),
                  results=result, unshared_pair_reasons=loss_summary,
                  source_gates_reopened=False, p_values_computed=False, prior_models_refitted=False,
                  output_csv_sha256={name: digest((out / name).read_bytes()) for name in export},
                  checks=["input hashes", "MR8 area means", "within-group external-list invariance", "MR4 source keys/list identities and endpoint masks", "weight closure", "mass-aware component closure", "independent composition formula", "endpoint swap antisymmetry", "origin invariance", "fixed-wing zero context", "identical-roster zero composition", "identical-weight zero weight", "all unsupported candidates retained"],
                  limits=["Exact descriptive accounting, not causal mechanisms or explained variance.",
                          "Composition includes pair membership, food eligibility and common-mass changes.",
                          "Resources are documented native-listed opportunity, not observed diet or measured food functional equivalence.",
                          "Cross-group supplement uses original MR4 window and weights; it does not decompose full MR8 means.",
                          "Repeated pairs and areas are dependent; n_eff is weight concentration.",
                          "No new inference gate, SDM, vertical calibration or significance test."])
    (out / "result.json").write_text(json.dumps(report, indent=2, allow_nan=False, default=dump_default) + "\n")
    print(json.dumps({"status": report["status"], "results": result, "unshared_pair_reasons": loss_summary}, indent=2, allow_nan=False, default=dump_default))


if __name__ == "__main__":
    main()
