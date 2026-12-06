"""MR8 descriptive matched wing/resource atlas; no new fitted effect or null.

Usage: python mr8_matched_geography_atlas.py INPUT_DIRECTORY OUTPUT_DIRECTORY
Inputs: b61b.zip, mr4.zip, level3.geojson. All sources are cryptographically pinned.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import platform
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd


PROTOCOL_COMMIT = "5604ac0e779f654b5848efa9019908b87a412640"
PINS = {
    "b61b.zip": "47c8c9b602ba65e91621fbcffc42da5231812c2423ddee76c3f199cabad13899",
    "mr4.zip": "8df8bd1801f38e9221697f91503ffc0c1bcc87e4dfb16df7aeaa835d03ee6afb",
}
GEO_BLOB = "91104e5159e31f88154833a51d3b0d1c9271083f"
TOL = 1e-12
PAIR_KEY = ["a", "b"]
ROW_KEY = ["lineage", "group", "area", "a", "b"]


def require(condition, message):
    if not bool(condition):
        raise ValueError(message)


def sha256(raw):
    return hashlib.sha256(raw).hexdigest()


def git_blob(raw):
    return hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest()


def archive(root, name):
    raw = (root / name).read_bytes()
    require(sha256(raw) == PINS[name], name + " archive SHA256")
    z = zipfile.ZipFile(io.BytesIO(raw))
    require(z.testzip() is None, name + " archive CRC")
    return z


def member(z, name):
    matches = [n for n in z.namelist() if n == name or n.endswith("/" + name)]
    require(len(matches) == 1, name + " unique archive member")
    return z.read(matches[0])


def table(z, name, **kwargs):
    return pd.read_csv(io.BytesIO(member(z, name)), **kwargs)


def bool_column(series):
    values = series.astype(str).str.casefold()
    require(values.isin(["true", "false"]).all(), "explicit boolean values")
    return values.eq("true")


def finite_unit(values, label):
    a = np.asarray(values, float)
    require(np.isfinite(a).all() and ((a >= -TOL) & (a <= 1 + TOL)).all(), label)


def count_rows(d):
    return {
        "rows": len(d), "bats": len(set(d.a) | set(d.b)),
        "pairs": len(d[PAIR_KEY].drop_duplicates()),
        "areas": d.area.nunique(), "groups": d.group.nunique(),
        "co_incidences": int(d.co_parent_count.sum()),
    }


def geo_weights(d, equal_pair_in_area=False):
    """One lineage: equal L2, then equal L3, then co-parent incidence."""
    require(len(d) > 0, "nonempty geographic weights")
    if equal_pair_in_area:
        w = 1.0 / d.groupby(["group", "area"]).a.transform("size")
    else:
        w = d.co_parent_count / d.groupby(["group", "area"]).co_parent_count.transform("sum")
    w = w / d.groupby("group").area.transform("nunique") / d.group.nunique()
    require(abs(w.sum() - 1) < TOL, "geographic weight closure")
    return w


def unique_pair_weights(d):
    """Different target: equal unique pair, then its equal groups and areas."""
    n_pairs = len(d[PAIR_KEY].drop_duplicates())
    w = 1.0 / d.groupby(PAIR_KEY + ["group"]).area.transform("size")
    w = w / d.groupby(PAIR_KEY).group.transform("nunique") / n_pairs
    require(abs(w.sum() - 1) < TOL, "unique-pair weight closure")
    pair_sums = w.groupby([d.a, d.b]).sum()
    require(np.allclose(pair_sums, 1.0 / n_pairs, rtol=0, atol=TOL), "equal unique pairs")
    return w


def percentile_rank(series):
    out = pd.Series(np.nan, index=series.index, dtype=float)
    valid = series.notna()
    n = int(valid.sum())
    if n >= 2:
        # Equivalent weighted means can differ by floating-point roundoff.
        # Preserve ties at the 1e-12 numerical precision used for source replay.
        out.loc[valid] = (series[valid].round(12).rank(method="average") - 1) / (n - 1)
    return out


def metric_means(d, w):
    require(d.index.equals(w.index), "metric weight index alignment")
    return {k: float(w @ d[k]) for k in ["wing_distance", "resource_distance", "full_resource_distance"]}


def write_csv(out, name, d):
    d.to_csv(out / name, index=False, float_format="%.15g", lineterminator="\n")


def json_default(value):
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(type(value).__name__)


def process_sources(root):
    b = archive(root, "b61b.zip")
    meta = json.loads(member(b, "result.json"))
    require(meta["stage"] == "B61B_SUPPORT" and not meta["effect_scoring"], "B61B frozen stage")
    for name, key in [("pair_area.csv", "pair_sha"), ("trait_vectors.csv", "traits_sha")]:
        require(sha256(member(b, name)) == meta[key], name + " member SHA256")
    d = table(b, "pair_area.csv", dtype={"group": str, "area": str})
    t = table(b, "trait_vectors.csv").set_index("name")
    parents = table(b, "eligible_global_parents.csv", dtype={"group": str, "area": str})
    for name in ["both_nonempty", "one_nonempty", "neither_nonempty", "wing_supported"]:
        d[name] = bool_column(d[name])
    require(len(d) == 1620 and not d.duplicated(ROW_KEY).any(), "frozen pair-area census/keys")
    require((d.a < d.b).all() and (d.co_parent_count > 0).all(), "ordered pairs/positive weights")
    require(len(t) == 1141 and t.index.is_unique, "source trait taxonomy")
    require(len(parents) == 12888 and parents.parent_id.is_unique, "frozen parent census")
    require(parents.area.nunique() == 231 and parents.group.nunique() == 44, "global geometry census")
    require(parents.groupby("area").group.nunique().eq(1).all(), "area nests in group")
    require(parents.groupby("area").size().ge(5).all(), "eligible area minimum")
    require(set(d.area) <= set(parents.area), "pair-area geography coverage")
    area_group = parents.drop_duplicates("area").set_index("area").group
    require(d.area.map(area_group).equals(d.group), "pair-area groups replay")

    axes = t[["AR", "WL_N_m2"]].to_numpy(float)
    measured = np.isfinite(axes).all(axis=1) & (axes > 0).all(axis=1)
    require(int(measured.sum()) == 264, "measured wing source count")
    logs = np.log(axes[measured])
    standardized = (logs - logs.mean(axis=0)) / logs.std(axis=0)
    require(np.allclose(t.loc[measured, ["wing_1", "wing_2"]], standardized, rtol=0, atol=2e-12), "frozen wing standardization replay")
    require(t.loc[~measured, ["wing_1", "wing_2"]].isna().all().all(), "no wing imputation")
    wing_taxa = set(t.index[measured])
    require(d.wing_supported.equals(d.a.isin(wing_taxa) & d.b.isin(wing_taxa)), "wing support replay")
    require(d.both_nonempty.equals((d.a_native_present > 0) & (d.b_native_present > 0)), "both-food flag replay")
    require(d.one_nonempty.equals((d.a_native_present > 0) ^ (d.b_native_present > 0)), "one-food flag replay")
    require(d.neither_nonempty.equals((d.a_native_present == 0) & (d.b_native_present == 0)), "empty-food flag replay")
    require((d.union_present == d.a_native_present + d.b_native_present - d.shared_present).all(), "regional union identity")
    require((d.shared_present <= d[["a_native_present", "b_native_present"]].min(axis=1)).all(), "regional intersection bound")
    require(np.allclose(d.full_jaccard, d.shared_list / (d.a_list + d.b_list - d.shared_list), rtol=0, atol=TOL), "full Jaccard count replay")
    known = d.union_present > 0
    require(np.allclose(d.loc[known, "regional_jaccard"], d.loc[known, "shared_present"] / d.loc[known, "union_present"], rtol=0, atol=TOL), "regional Jaccard count replay")
    require(d.loc[~known, "regional_jaccard"].isna().all(), "empty union is undefined")
    finite_unit(d.full_jaccard, "full overlap finite bounds")
    finite_unit(d.loc[known, "regional_jaccard"], "regional overlap finite bounds")

    x = t[["wing_1", "wing_2"]]
    delta = x.loc[d.a].to_numpy() - x.loc[d.b].to_numpy()
    d["wing_distance"] = np.sqrt(np.sum(delta ** 2, axis=1) / 2)
    d["resource_distance"] = np.where(d.both_nonempty, 1 - d.regional_jaccard, np.nan)
    d["full_resource_distance"] = 1 - d.full_jaccard
    d["matched"] = d.both_nonempty & d.wing_supported
    require(d.loc[d.matched, ["wing_distance", "resource_distance"]].notna().all().all(), "same complete metric roster")
    require(d.loc[~d.both_nonempty, "resource_distance"].isna().all(), "no empty-food distance substitution")
    for _, q in d[d.wing_supported].groupby(["lineage", "a", "b"]):
        require(q.wing_distance.max() - q.wing_distance.min() < TOL, "species-pair wing invariance")
    for lineage, expected in [("new_world", (1506, 1437, 453)), ("old_world", (114, 109, 68))]:
        q = d[d.lineage == lineage]
        require((len(q), int(q.both_nonempty.sum()), int(q.matched.sum())) == expected, lineage + " frozen support replay")

    raw = (root / "level3.geojson").read_bytes()
    require(git_blob(raw) == GEO_BLOB, "pinned TDWG geometry bytes")
    features = json.loads(raw)["features"]
    properties = {str(f["properties"]["LEVEL3_COD"]): f["properties"] for f in features}
    require(len(properties) == len(features) == 369, "TDWG polygon code census")
    require(set(parents.area) <= set(properties), "TDWG name join")
    for r in parents[["area", "group"]].drop_duplicates().itertuples():
        require(str(int(properties[r.area]["LEVEL2_COD"])) == r.group, "TDWG group join")
    return d, t, parents, properties, meta


def build_atlas(d, parents, properties):
    rows, summaries, pair_rows = [], {}, []
    pmeta = parents.groupby(["group", "area"]).size()
    d = d.copy()
    d["original_opportunity_weight"] = np.nan
    d["matched_geography_weight"] = np.nan
    d["matched_unique_pair_weight"] = np.nan
    d["matched_area_weight"] = np.nan
    for lineage, q in d.groupby("lineage", sort=True):
        base_w = geo_weights(q)
        m = q[q.matched]
        matched_w = geo_weights(m)
        pair_w = unique_pair_weights(m)
        d.loc[q.index, "original_opportunity_weight"] = base_w
        d.loc[m.index, "matched_geography_weight"] = matched_w
        d.loc[m.index, "matched_unique_pair_weight"] = pair_w
        d.loc[m.index, "matched_area_weight"] = m.co_parent_count / m.groupby(["group", "area"]).co_parent_count.transform("sum")
        both_weight = float(base_w[q.both_nonempty].sum())
        matched_weight = float(base_w[q.matched].sum())
        summaries[lineage] = {
            "all_candidate": count_rows(q), "both_food": count_rows(q[q.both_nonempty]), "matched": count_rows(m),
            "original_geography_weight_retained": {
                "both_food": both_weight, "both_food_and_wing": matched_weight,
                "wing_given_both_food": matched_weight / both_weight,
                "empty_food_loss": 1 - both_weight, "missing_wing_after_food_loss": both_weight - matched_weight,
            },
            "primary_equal_group_area_incidence": metric_means(m, matched_w),
            "sensitivity_equal_group_area_pair": metric_means(m, geo_weights(m, True)),
            "sensitivity_equal_unique_pair_group_area": metric_means(m, pair_w),
        }
        for (group, area), parent_count in pmeta.items():
            all_area = q[q.area == area]
            v = m[m.area == area]
            total = int(all_area.co_parent_count.sum())
            food = int(all_area.loc[all_area.both_nonempty, "co_parent_count"].sum())
            complete = int(v.co_parent_count.sum())
            n_bats = len(set(v.a) | set(v.b))
            row = {
                "lineage": lineage, "group": group, "area": area, "area_name": properties[area]["LEVEL3_NAM"],
                "eligible_global_parent_count": int(parent_count),
                "n_candidate_pairs": len(all_area), "n_both_food_pairs": int(all_area.both_nonempty.sum()),
                "n_pairs": len(v), "n_bats": n_bats, "all_co_incidences": total,
                "both_food_co_incidences": food, "co_incidences": complete,
                "food_coverage_of_all_opportunity": food / total if total else np.nan,
                "coverage_of_all_opportunity": complete / total if total else np.nan,
                "wing_coverage_given_food": complete / food if food else np.nan,
                "n_eff": complete ** 2 / float((v.co_parent_count ** 2).sum()) if complete else np.nan,
                "thin_support": bool(len(v) and (len(v) < 5 or n_bats < 4)),
                "single_pair": len(v) == 1,
                "area_status": "MATCHED" if len(v) else ("NO_MATCHED_PAIR" if len(all_area) else "NO_CANDIDATE_PAIR"),
            }
            for name in ["wing_distance", "resource_distance", "full_resource_distance"]:
                row[name] = float(v.co_parent_count @ v[name] / complete) if complete else np.nan
                row[name + "_equal_pair"] = float(v[name].mean()) if complete else np.nan
            rows.append(row)
        for (a, b), v in m.groupby(PAIR_KEY, sort=True):
            # Across L2 groups this resource variation also includes reference-list changes.
            row = {"lineage": lineage, "a": a, "b": b, "areas": v.area.nunique(), "groups": v.group.nunique(),
                   "wing_distance": float(v.wing_distance.iloc[0]),
                   "wing_spread": float(v.wing_distance.max() - v.wing_distance.min()),
                   "resource_min": float(v.resource_distance.min()), "resource_max": float(v.resource_distance.max()),
                   "resource_mean_equal_group_area": float((pair_w.loc[v.index] / pair_w.loc[v.index].sum()) @ v.resource_distance),
                   "resource_range_cross_group_lists_may_differ": float(v.resource_distance.max() - v.resource_distance.min()),
                   "external_list_caveat": "Lists vary across held groups; cross-group range is not a pure geography effect."}
            pair_rows.append(row)
    areas = pd.DataFrame(rows)
    for lineage, v in areas.groupby("lineage", sort=True):
        for metric in ["wing", "resource"]:
            areas.loc[v.index, metric + "_rank"] = percentile_rank(v[metric + "_distance"])
            areas.loc[v.index, metric + "_rank_equal_pair"] = percentile_rank(v[metric + "_distance_equal_pair"])
        areas.loc[v.index, "rank_gap"] = areas.loc[v.index, "resource_rank"] - areas.loc[v.index, "wing_rank"]
        areas.loc[v.index, "rank_gap_equal_pair"] = areas.loc[v.index, "resource_rank_equal_pair"] - areas.loc[v.index, "wing_rank_equal_pair"]
        ok = areas.loc[v.index].query("n_pairs > 0").copy()
        require(len(ok) == 27, lineage + " matched area count")
        finite_unit(ok[["wing_rank", "resource_rank"]], "rank finite bounds")
        require(ok.n_eff.ge(1 - TOL).all() and (ok.n_eff <= ok.n_pairs + TOL).all(), "weight concentration bounds")
        require(np.allclose(ok.coverage_of_all_opportunity, ok.food_coverage_of_all_opportunity * ok.wing_coverage_given_food, rtol=0, atol=TOL), "coverage factorization")
        rank_delta = ok.rank_gap_equal_pair - ok.rank_gap
        sign_flip = (ok.rank_gap * ok.rank_gap_equal_pair < -TOL)
        clear = ok[~ok.thin_support].copy()
        summaries[lineage]["area_map"] = {
            "areas": len(ok), "thin_areas": int(ok.thin_support.sum()), "single_pair_areas": int(ok.single_pair.sum()),
            "n_eff_median": float(ok.n_eff.median()), "n_eff_min": float(ok.n_eff.min()), "n_eff_max": float(ok.n_eff.max()),
            "coverage_all_opportunity_min": float(ok.coverage_of_all_opportunity.min()),
            "coverage_all_opportunity_median": float(ok.coverage_of_all_opportunity.median()),
            "rank_gap_abs_at_least_half": int((ok.rank_gap.abs() >= .5 - TOL).sum()),
            "rank_gap_abs_at_least_half_non_thin": int((clear.rank_gap.abs() >= .5 - TOL).sum()),
            "equal_pair_weight_sensitivity": {
                "strict_sign_reversals": int(sign_flip.sum()),
                "mean_absolute_rank_gap_shift": float(rank_delta.abs().mean()),
                "max_absolute_rank_gap_shift": float(rank_delta.abs().max()),
                "areas_with_reversal": ok.loc[sign_flip, "area"].tolist(),
            },
        }
        cols = ["area", "area_name", "n_pairs", "n_bats", "n_eff", "coverage_of_all_opportunity", "wing_distance", "resource_distance", "wing_rank", "resource_rank", "rank_gap", "rank_gap_equal_pair", "thin_support"]
        summaries[lineage]["largest_rank_gaps_non_thin_display_only"] = {
            "resource_higher": clear[clear.rank_gap > TOL].sort_values(["rank_gap", "area"], ascending=[False, True]).head(3)[cols].to_dict("records"),
            "wing_higher": clear[clear.rank_gap < -TOL].sort_values(["rank_gap", "area"], ascending=[True, True]).head(3)[cols].to_dict("records"),
        }
    return d, areas, pd.DataFrame(pair_rows), summaries


def contrast_weights(d, mode="pair"):
    require(len(d) > 0, "nonempty contrast weights")
    if mode == "pair":
        w = 1.0 / d.groupby(PAIR_KEY).a.transform("size") / len(d[PAIR_KEY].drop_duplicates())
    else:
        w = 1.0 / d.groupby(["gpair", "apair"]).a.transform("size")
        w = w / d.groupby("gpair").apair.transform("nunique") / d.gpair.nunique()
    require(abs(w.sum() - 1) < TOL, "contrast weight closure")
    return w


def contrast_counts(d):
    return {"rows": len(d), "pairs": len(d[PAIR_KEY].drop_duplicates()), "bats": len(set(d.a) | set(d.b)),
            "areas": len(set(d.area1) | set(d.area2)), "groups": len(set(d.group1) | set(d.group2)),
            "area_pairs": d.apair.nunique(), "group_pairs": d.gpair.nunique()}


def contrast_stats(d, w):
    return {
        "mean_absolute_J_change": float(w @ d.abs_delta_j),
        "nonzero_change_weight": float(w @ (d.abs_delta_j > TOL)),
        "change_at_least_point_one_weight": float(w @ (d.abs_delta_j >= .1 - TOL)),
        "zero_nonzero_switch_weight": float(w @ d.zero_nonzero_switch),
    }


def fixed_list_diagnostic(root, d, t):
    z = archive(root, "mr4.zip")
    meta = json.loads(member(z, "result.json"))
    require(meta["stage"] == "MR4", "MR4 archive identity")
    all_rows, summaries = [], {}
    for lineage, m in d[d.matched].groupby("lineage", sort=True):
        p = table(z, lineage + "_all_pair_area_contrasts.csv", dtype={"group1": str, "group2": str, "area1": str, "area2": str}, keep_default_na=False)
        for c in ["cross_group", "eligible", "both_food"]:
            p[c] = bool_column(p[c])
        for c in ["J1", "J2", "full_J", "a_n", "b_n", "a_n1", "b_n1", "a_n2", "b_n2"]:
            p[c] = pd.to_numeric(p[c], errors="coerce")
        p = p[p.cross_group].copy()
        require(not p.duplicated(PAIR_KEY + ["group1", "group2", "area1", "area2"]).any(), "unique MR4 cross-group contrasts")
        require(len(p) == (5061 if lineage == "new_world" else 165), lineage + " MR4 candidate replay")
        keys = set(zip(m.a, m.b, m.group, m.area))
        p["endpoint1_in_atlas"] = [(r.a, r.b, r.group1, r.area1) in keys for r in p.itertuples()]
        p["endpoint2_in_atlas"] = [(r.a, r.b, r.group2, r.area2) in keys for r in p.itertuples()]
        p["both_endpoints_in_atlas"] = p.endpoint1_in_atlas & p.endpoint2_in_atlas
        p["retained"] = p.both_endpoints_in_atlas & p.eligible & p.both_food
        p["lineage"] = lineage
        p["original_candidate_pair_weight"] = contrast_weights(p)
        p["original_both_food_pair_weight"] = np.nan
        original_food = p[p.eligible & p.both_food]
        p.loc[original_food.index, "original_both_food_pair_weight"] = contrast_weights(original_food)
        # List equality is encoded by one list per species for both endpoints.
        for r in p[p.eligible].itertuples():
            a_ids, b_ids = set(r.a_ids.split("|")) - {""}, set(r.b_ids.split("|")) - {""}
            shared, private = set(r.shared_ids.split("|")) - {""}, set(r.private_ids.split("|")) - {""}
            require(len(a_ids) == r.a_n and len(b_ids) == r.b_n, "MR4 common-list sizes")
            require(a_ids & b_ids == shared and (a_ids | b_ids) - shared == private, "MR4 common-list identities")
            require(len(shared) == r.shared_n and len(private) == r.private_n, "MR4 list intersection counts")
            require(abs(len(shared) / len(a_ids | b_ids) - r.full_J) < TOL, "MR4 full-list Jaccard replay")
        food = p[p.eligible & p.both_food]
        finite_unit(food[["J1", "J2"]], "MR4 both-food overlaps")
        require((food[["a_n1", "b_n1", "a_n2", "b_n2"]] > 0).all().all(), "MR4 nonempty endpoint food")
        p["abs_delta_j"] = np.where(p.eligible & p.both_food, abs(p.J2 - p.J1), np.nan)
        p["zero_nonzero_switch"] = np.where(p.eligible & p.both_food, (p.J1 <= TOL) ^ (p.J2 <= TOL), False)
        p["wing_distance"] = np.nan
        p["retained_pair_weight"] = np.nan
        r = p[p.retained].copy()
        if len(r):
            x = t[["wing_1", "wing_2"]]
            dist = np.sqrt(np.sum((x.loc[r.a].to_numpy() - x.loc[r.b].to_numpy()) ** 2, axis=1) / 2)
            require(np.isfinite(dist).all(), "fixed-list matched wing values")
            lookup = m.set_index(["a", "b", "group", "area"]).wing_distance
            for endpoint in [1, 2]:
                endpoint_dist = [lookup.loc[(u.a, u.b, getattr(u, "group" + str(endpoint)), getattr(u, "area" + str(endpoint)))] for u in r.itertuples()]
                require(np.allclose(dist, endpoint_dist, rtol=0, atol=TOL), "fixed-list endpoint wing invariance")
            p.loc[r.index, "wing_distance"] = dist
            p.loc[r.index, "retained_pair_weight"] = contrast_weights(r)
        masks = [
            ("original_cross_group_candidates", np.ones(len(p), dtype=bool)),
            ("both_atlas_endpoints", p.both_endpoints_in_atlas),
            ("endpoints_and_common_list", p.both_endpoints_in_atlas & p.eligible),
            ("retained_both_food", p.retained),
        ]
        stages = {name: {**contrast_counts(p[mask]), "original_candidate_pair_weight": float(p.loc[mask, "original_candidate_pair_weight"].sum())} for name, mask in masks}
        summaries[lineage] = {
            "stages": stages,
            "original_both_food_domain": contrast_counts(original_food),
            "original_both_food_weight_retained": float(p.loc[p.retained, "original_both_food_pair_weight"].sum()),
            "primary_equal_unique_pair_comparison": contrast_stats(r, contrast_weights(r)) if len(r) else None,
            "secondary_equal_group_pair_area_pair_bat_pair": contrast_stats(r, contrast_weights(r, "geo")) if len(r) else None,
            "pairs_with_any_nonzero_change": int(r.groupby(PAIR_KEY).abs_delta_j.max().gt(TOL).sum()) if len(r) else 0,
            "max_absolute_J_change": float(r.abs_delta_j.max()) if len(r) else None,
            "wing_change_all_retained_contrasts": 0.0 if len(r) else None,
            "status": "DESCRIPTIVE_ARCHIVED_CONTRASTS" if len(r) else "NO_MATCHED_CONTRASTS",
        }
        # Keep the already audited lists in the archive; this audit records all keys and losses.
        all_rows.append(p.drop(columns=["shared_ids", "private_ids", "a_ids", "b_ids"]))
    return pd.concat(all_rows, ignore_index=True), summaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input_directory", type=Path)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    out = args.output_directory
    out.mkdir(parents=True, exist_ok=True)
    d, t, parents, properties, source_meta = process_sources(args.input_directory)
    d, areas, pairs, summary = build_atlas(d, parents, properties)
    contrasts, contrast_summary = fixed_list_diagnostic(args.input_directory, d, t)
    write_csv(out, "pair_area_audit.csv", d.sort_values(ROW_KEY))
    write_csv(out, "matched_pair_area.csv", d[d.matched].sort_values(ROW_KEY))
    write_csv(out, "area_summary.csv", areas.sort_values(["lineage", "group", "area"]))
    write_csv(out, "pair_summary.csv", pairs.sort_values(["lineage", "a", "b"]))
    write_csv(out, "fixed_list_contrast_audit.csv", contrasts.sort_values(["lineage", "a", "b", "group1", "group2", "area1", "area2"]))
    matched_taxa = sorted(set(d.loc[d.matched, "a"]) | set(d.loc[d.matched, "b"]))
    write_csv(out, "matched_trait_vectors.csv", t.loc[matched_taxa, ["family", "genus", "AR", "WL_N_m2", "wing_1", "wing_2"]].reset_index())
    hashes = {p.name: sha256(p.read_bytes()) for p in sorted(out.glob("*.csv"))}
    result = {
        "stage": "MR8", "status": "DESCRIPTIVE_ATLAS_COMPUTED", "date_jst": "2026-12-06",
        "protocol_commit": PROTOCOL_COMMIT,
        "analysis_sha256": sha256(Path(__file__).read_bytes()),
        "input_sha256": PINS, "geometry_git_blob": GEO_BLOB,
        "rank_numerical_ties": "Average ranks after rounding area means to 12 decimal places; raw means retained.",
        "runtime": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__},
        "map_parent_census": {k: source_meta[k] for k in ["global_cells", "cell_status", "eligible_cells", "eligible_areas", "eligible_groups"]},
        "unchanged_source_inference_support": source_meta["support"]["wing"],
        "lineages": summary, "fixed_list_cross_group_diagnostic": contrast_summary,
        "output_csv_sha256": hashes,
        "checks": ["input SHA256 and archive CRC", "frozen pair and trait member hashes", "exact source support census", "frozen trait standardization", "Jaccard count identities", "unique matched keys and geography", "metric and rank bounds", "trait pair invariance", "weight closure and coverage factorization", "MR4 common-list identities and endpoint invariance"],
        "limits": [
            "Matched pair disparities only, not full-community functional diversity or measured food functional distance.",
            "Native mapped range co-membership and documented native checklist opportunity, not local presence or actual diet.",
            "Atlas external diet lists differ across held L2 groups. Pure fixed-list geography is confined to each MR4 two-area contrast.",
            "Rank differences are within-lineage cartographic ranks, not effect sizes. Hatch thresholds are display rules, not inferential gates.",
            "Repeated species, pairs and areas are dependent. n_eff is a concentration measure, not an independent sample size.",
            "No effect fit, null, p-value, whole-community prediction, vertical calibration or reopened support claim.",
        ],
    }
    (out / "result.json").write_text(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False, default=json_default) + "\n")
    print(json.dumps({"status": result["status"], "lineages": summary, "fixed_list": contrast_summary}, indent=2, default=json_default, allow_nan=False))


if __name__ == "__main__":
    main()
