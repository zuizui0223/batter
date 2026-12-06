#!/usr/bin/env python3
"""B60F: source-pinned presentation of completed B60C/D/E results.

No new forecasts, estimands, fitted models, inferential tests, or independent units.
Usage: python stage_b60f_resource_prediction_synthesis.py C.zip D.zip E.zip OUT
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import io
import json
import math
import os
from pathlib import Path
import shutil
import sys
import zipfile

SOURCES = {
    "B60C": {"artifact_id": 15986602221, "bytes": 124417,
             "sha256": "6cb8b7112178e73ad31714d8f04c7ca64d0a1a87483fa074f8d92c2d71cf6223",
             "result_sha256": "cddd7513004cdee9b64c8a7905b61cb522346065645e75cdd84e80956fb7fd6f",
             "manifest_entries": 17},
    "B60D": {"artifact_id": 15986724165, "bytes": 208148,
             "sha256": "4f7f8e5c19fe27157f0c30aec90dd5ca8720765ac9046877651cc84698c261b8",
             "result_sha256": "4e9c0a0e8bf8679e02f2490d761b228382f298e429a272a49f9c10d15d49c17b",
             "manifest_entries": 20},
    "B60E": {"artifact_id": 15987612986, "bytes": 102586,
             "sha256": "ce7446378a3f04bd02b79fa935dd31b8648c6bbb2f65c9e4f829bc7b796cb8f4",
             "result_sha256": "024ac95bcf2f7b4a6db0769bdf4fd519fe1dcc28170a8d9ee236727768a69824",
             "manifest_entries": 18},
}
ENDPOINTS = ("mapped_mass_fixed12", "hellinger_composition_fixed12", "regional_wing_Q_fixed8")
MODELS = {"CF": "CF", "CF_background": "B", "CFR": "R", "CF_both_R_background": "BR"}
COMPONENTS = ("total_gain", "genus_gain", "within_gain", "conditional_profile_gain", "overlap_weight_gain", "genus_support_transition_gain")
ADDITIVE = ("genus_gain", "conditional_profile_gain", "overlap_weight_gain", "genus_support_transition_gain")
GROUPS = (72, 73, 74, 75, 78, 79, 80, 82, 83, 84, 85)
INFORMATIVE = (79, 80, 82, 83, 84, 85)
TOL = 1e-11
COMPARISONS = (
    ("B60C", "own_food_vs_no_resource", "provenance", "CF", "CFR"),
    ("B60D", "own_food_given_shared", "focal", "CF_background", "CF_both_R_background"),
    ("B60D", "own_food_replaces_shared", "diagnostic", "CF_background", "CFR"),
)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def number(s):
    if s in (None, ""):
        return None
    x = float(s)
    require(math.isfinite(x), "Non-finite numeric value")
    return x


def finite_tree(x, key="root"):
    if isinstance(x, float):
        require(math.isfinite(x), f"Non-finite value at {key}")
    elif isinstance(x, dict):
        for k, v in x.items():
            finite_tree(v, f"{key}/{k}")
    elif isinstance(x, list):
        for k, v in enumerate(x):
            finite_tree(v, f"{key}/{k}")


def read_archive(path, stage):
    payload = Path(path).read_bytes()
    expected = SOURCES[stage]
    require(len(payload) == expected["bytes"], f"{stage}: archive size")
    require(sha(payload) == expected["sha256"], f"{stage}: archive SHA256")
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        require(z.testzip() is None, f"{stage}: CRC")
        entries = [i for i in z.infolist() if not i.is_dir()]
        names = [Path(i.filename).name for i in entries]
        require(len(names) == len(set(names)), f"{stage}: duplicate basenames")
        members = {Path(i.filename).name: z.read(i) for i in entries}
    manifest = json.loads(members["output_manifest.json"])["files_sha256"]
    require(len(manifest) == expected["manifest_entries"], f"{stage}: manifest size")
    require(set(members) == set(manifest) | {"output_manifest.json"}, f"{stage}: manifest coverage")
    for name, digest in manifest.items():
        require(sha(members[name]) == digest, f"{stage}: member {name}")
    require(sha(members["result.json"]) == expected["result_sha256"], f"{stage}: result hash")
    result = json.loads(members["result.json"])
    finite_tree(result)
    require(json.loads(members["numerical_checks.json"])["status"] == "PASS", f"{stage}: source checks")
    receipt = dict(expected, zip_crc="PASS", unique_basenames=True, manifest_entries_verified=len(manifest))
    return members, result, receipt


def rows(members, filename):
    return list(csv.DictReader(io.StringIO(members[filename].decode("utf-8"))))


class Checks:
    def __init__(self):
        self.values = 0
        self.numeric = 0
        self.max_abs_difference = 0.0
        self.max_scaled_difference = 0.0
        self.sections = {}

    def compare(self, actual, expected, section):
        self.values += 1
        self.sections[section] = self.sections.get(section, 0) + 1
        if actual is None or expected is None:
            require(actual is expected, f"{section}: undefined mismatch")
        elif isinstance(actual, (int, float)) and not isinstance(actual, bool):
            require(isinstance(expected, (int, float)), f"{section}: numeric type")
            require(math.isfinite(actual) and math.isfinite(expected), f"{section}: nonfinite")
            self.numeric += 1
            diff = abs(actual - expected)
            scaled = diff / max(1.0, abs(actual), abs(expected))
            self.max_abs_difference = max(self.max_abs_difference, diff)
            self.max_scaled_difference = max(self.max_scaled_difference, scaled)
            require(scaled <= TOL, f"{section}: {actual} != {expected}")
        else:
            require(actual == expected, f"{section}: {actual!r} != {expected!r}")

    def result(self):
        return {"status": "PASS", "values_checked": self.values, "numeric_values_checked": self.numeric,
                "maximum_absolute_difference": self.max_abs_difference,
                "maximum_scaled_difference": self.max_scaled_difference,
                "scaled_tolerance": TOL, "sections": self.sections,
                "scope": "Cross-stage alignment and re-aggregation of existing scores; no new endpoint scores"}


def avg(x):
    require(bool(x), "Cannot average an empty group")
    return math.fsum(x) / len(x)


def summarize_gains(vals, summary, check, section, e=False):
    require(bool(vals), f"{section}: no gains")
    check.compare(avg(vals), summary["mean_gain" if e else "gain"], section)
    check.compare(len(vals), summary["groups"], section)
    cutoff = 1e-12 if e else 0.0
    check.compare(sum(x > cutoff for x in vals), summary["positive_groups"], section)
    if e:
        check.compare(sum(x < -cutoff for x in vals), summary["negative_groups"], section)
        check.compare(sum(abs(x) <= cutoff for x in vals), summary["zero_groups"], section)
    loo = [avg(vals[:i] + vals[i + 1:]) for i in range(len(vals))]
    check.compare(min(loo), summary["leave_one_group_gain_range"][0], section)
    check.compare(max(loo), summary["leave_one_group_gain_range"][1], section)
    require(summary["p_value"] is None and summary["confidence_interval"] is None, f"{section}: inferential fields")


def write_json(path, value):
    finite_tree(value)
    path.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")


def write_csv(path, data):
    require(bool(data), f"Empty output {path}")
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]))
        w.writeheader()
        w.writerows(data)


def component_row(name, item):
    role = "total" if name == "total_gain" else "subtotal" if name == "within_gain" else "additive"
    return {"source_stage": "B60E", "component": name, "component_role": role,
            "mean_gain": item["mean_gain"], "signed_net_gain_share": item["signed_net_gain_share"],
            "positive_groups": item["positive_groups"], "negative_groups": item["negative_groups"],
            "zero_groups": item["zero_groups"], "groups": item["groups"],
            "leave_one_group_gain_min": item["leave_one_group_gain_range"][0],
            "leave_one_group_gain_max": item["leave_one_group_gain_range"][1]}


def make_figure(out, model_table, contrasts, attribution, genus_table):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "svg.hashsalt": "B60F_20261206", "svg.fonttype": "none",
                         "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlesize": 12, "axes.labelsize": 10})
    fig = plt.figure(figsize=(15.2, 10.2), facecolor="white")
    grid = fig.add_gridspec(2, 6, left=0.105, right=0.975, top=0.845, bottom=0.295,
                           hspace=0.78, wspace=1.2, height_ratios=[1, 1.05])
    colors = {"CF": "#7a838d", "B": "#5675a1", "R": "#058579", "BR": "#b56a1f"}
    display_names = ["CF  No food", "B  Shared food", "R  Own food", "BR  Both"]
    panel_titles = ["A  Mapped mass", "B  Species composition", "C  Measured-wing diversity"]
    xlabels = ["Mean squared error", "Mean squared Hellinger error", "Mean squared Rao-Q error"]
    panel_data = []
    for i, ep in enumerate(ENDPOINTS):
        ax = fig.add_subplot(grid[0, 2 * i:2 * i + 2])
        data = [r for r in model_table if r["endpoint"] == ep]
        vals = [r["error"] for r in data]
        ax.axvline(vals[0], color="#adb3ba", linewidth=1, linestyle=(0, (3, 3)), zorder=0)
        ax.scatter(vals, range(4), s=62, c=[colors[r["model_label"]] for r in data], zorder=3)
        for j, r in enumerate(data):
            label = f"{r['error']:.6f}" if i else f"{r['error']:.4f}"
            ax.annotate(label, (r["error"], j), xytext=(7, 0), textcoords="offset points",
                        va="center", fontsize=10, color="#253343")
        ax.set_yticks(range(4), display_names)
        ax.set_ylim(3.65, -0.65)
        ax.set_xlim(0, max(vals) * 1.44)
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.grid(axis="x", alpha=0.18, zorder=0)
        ax.set_xlabel(xlabels[i])
        ax.set_title(panel_titles[i], loc="left", fontweight="bold", pad=33)
        units = "12 species | 58 areas | 11 groups" if i == 0 else ("12 species | 27 areas | 6 groups" if i == 1 else "8 species | 27 areas | 6 groups")
        ax.text(0, 1.075, units, transform=ax.transAxes, fontsize=9.5, color="#526170")
        focal = next(r for r in contrasts if r["comparison"] == "own_food_given_shared" and r["endpoint"] == ep)
        foot = f"B to BR: {focal['relative_error_reduction']:.1%} lower error; {focal['positive_groups']}/{focal['groups']} groups improve"
        ax.text(0, -0.32, foot, transform=ax.transAxes, fontsize=9.5, color="#253343")
        panel_data.append({"panel": "ABC"[i], "endpoint": ep, "models": data,
                           "annotations": [f"{v:.6f}" if i else f"{v:.4f}" for v in vals],
                           "focal_annotation": foot, "axis_starts_at_zero": True})
    ax = fig.add_subplot(grid[1, :3])
    at = [r for key in ADDITIVE for r in attribution if r["component"] == key]
    labels = ["Genus\nproportions", "Congeneric\nallocation", "Overlap\nweight", "Support\ntransitions"]
    vals = [r["mean_gain"] for r in at]
    ax.barh(range(4), vals, color=["#6b86a7", "#058579", "#9aaba9", "#b6bcc2"], height=.56)
    for j, r in enumerate(at):
        label = f"{r['mean_gain']:+.7f}  ({r['signed_net_gain_share']:.1%})"
        ax.annotate(label, (r["mean_gain"], j), xytext=(5, 0), textcoords="offset points", va="center", fontsize=10)
    ax.set_yticks(range(4), labels)
    ax.invert_yaxis()
    ax.set_xlim(0, max(vals) * 1.65)
    ax.xaxis.set_major_locator(MaxNLocator(4))
    ax.grid(axis="x", alpha=.18)
    ax.set_title("D  Exact attribution of the known composition gain", loc="left", fontweight="bold", pad=15)
    ax.set_xlabel("Error reduction (B minus BR); positive = improved")
    ax.text(0, -.32, "Percentages partition the known net gain; no extra accuracy gain.", transform=ax.transAxes, fontsize=9.5)
    panel_data.append({"panel": "D", "components": at, "labels": labels, "additive_components_only": True})
    ax = fig.add_subplot(grid[1, 3:])
    genera = ["Artibeus", "Carollia", "Glossophaga", "Sturnira"]
    gt = [r for g in genera for r in genus_table if r["genus"] == g and r["component"] == "conditional_profile_gain"]
    vals = [r["mean_gain"] for r in gt]
    ax.barh(range(4), vals, height=.56, color=["#058579" if x >= 0 else "#b56a1f" for x in vals])
    ax.axvline(0, color="#5c6670", linewidth=1)
    for j, r in enumerate(gt):
        label = f"{r['mean_gain']:+.7f}  |  {r['positive_groups']}/6 improve"
        ax.text(.0194, j, label, va="center", ha="right", fontsize=9.5)
    ax.set_yticks(range(4), [f"{r['genus']}\n{r['roster_species']} species" for r in gt])
    ax.invert_yaxis()
    ax.set_xlim(-.0048, .020)
    ax.xaxis.set_major_locator(MaxNLocator(4))
    ax.grid(axis="x", alpha=.18)
    ax.set_title("E  Congeneric allocation differs among genera", loc="left", fontweight="bold", pad=15)
    ax.set_xlabel("Conditional-profile contribution to error reduction")
    ax.text(0, -.32, "Both singleton genera have zero within-genus contributions.", transform=ax.transAxes, fontsize=9.5)
    panel_data.append({"panel": "E", "genera": gt, "singletons_omitted_only_from_figure": ["Chiroderma", "Leptonycteris"], "zero_axis": True})
    fig.text(.03, .965, "Beyond shared food: composition improves in 5/6 groups, wing diversity in 3/6", fontsize=18, weight="bold", color="#183244")
    fig.text(.03, .923, "B60C–E synthesis | Existing held-region forecasts | Lower errors are better | No new models or tests", fontsize=12, color="#526170")
    fig.text(.03, .198, "SUPPORT STOP: 6 informative geographic groups < unchanged minimum 8. All results remain descriptive.", fontsize=12, weight="bold", color="#8a4d19")
    fig.text(.03, .156, "Models share the original environment/forest predictors. CF: no food predictor; B: shared documented-food union;", fontsize=10.5, color="#344554")
    fig.text(.03, .133, "R: own-species documented-food fraction; BR: both. The union includes focal food and is not all regional flora.", fontsize=10.5, color="#344554")
    fig.text(.03, .100, "Means give equal weight to geographic groups, then areas within each group. Dashed lines mark CF error, not a threshold.", fontsize=10.5, color="#344554")
    fig.text(.03, .077, "Regional marginal range weights are not abundance or local co-occurrence. Different endpoint scales do not measure relative ecological importance.", fontsize=10.5, color="#344554")
    fig.text(.03, .044, "Source artifacts: B60C 15986602221 · B60D 15986724165 · B60E 15987612986 | No confidence intervals or causal/vertical claims", fontsize=9.5, color="#66727e")
    base = out / "b60f_resource_prediction_synthesis"
    fixed_date = dt.datetime(2026, 12, 6, tzinfo=dt.timezone.utc)
    fig.savefig(base.with_suffix(".png"), dpi=180, facecolor="white", metadata={"Title": "B60F resource prediction synthesis", "Description": "Visualization of completed descriptive B60C/D/E results"})
    fig.savefig(base.with_suffix(".svg"), facecolor="white", metadata={"Date": "2026-12-06", "Title": "B60F resource prediction synthesis", "Description": "Visualization of completed descriptive B60C/D/E results"})
    fig.savefig(base.with_suffix(".pdf"), facecolor="white", metadata={"Title": "B60F resource prediction synthesis", "CreationDate": fixed_date, "ModDate": fixed_date})
    plt.close(fig)
    return {"figure": base.name, "panel_data": panel_data, "new_scores": False, "rendering_library": "matplotlib", "matplotlib_version": matplotlib.__version__}


def run(c_path, d_path, e_path, out_path):
    out = Path(out_path)
    out.mkdir(parents=True, exist_ok=True)
    require(not any(out.iterdir()), "Output directory must be empty")
    archives, result, receipts = {}, {}, {}
    for stage, path in zip(SOURCES, (c_path, d_path, e_path)):
        archives[stage], result[stage], receipts[stage] = read_archive(path, stage)
    c, d, e = result["B60C"], result["B60D"], result["B60E"]
    check = Checks()
    require(c["primary_transfer_status"] == d["primary_transfer_status"] == e["broad_transfer_status"] == "SUPPORT_STOP", "Source support decisions changed")
    require(c["all_new_scores_descriptive"] and d["all_new_scores_descriptive"] and e["all_attributions_descriptive"], "Source descriptive flags changed")
    require(not c["primary_transfer_adopted"] and not d["primary_transfer_adopted"], "Source adoption flag changed")
    require(d["shared_union_includes_focal_species"] and d["shared_union_not_rebuilt_for_fixed_rosters"] and not d["background_is_all_regional_flora"], "Food union definition changed")
    c_groups = rows(archives["B60C"], "group_errors.csv")
    d_models = rows(archives["B60D"], "group_model_errors.csv")
    d_groups = rows(archives["B60D"], "group_contrasts.csv")
    e_groups = rows(archives["B60E"], "group_components.csv")
    e_genus_groups = rows(archives["B60E"], "genus_group_components.csv")
    require((len(c_groups), len(d_models), len(d_groups), len(e_groups), len(e_genus_groups)) == (33, 132, 66, 6, 36), "Source table cardinalities")
    d_lookup = {(r["endpoint"], int(r["level2"]), r["model"]): r for r in d_models}
    require(len(d_lookup) == 132, "Duplicate D model/group keys")
    for r in c_groups:
        for model in ("CF", "CFR"):
            other = d_lookup[(r["endpoint"], int(r["level2"]), model)]
            for key in ("all_areas", "eligible_areas", "degenerate_areas", "status"):
                check.compare(r[key], other[key], "C_D_group_keys")
            check.compare(number(r[model + "_error"]), number(other["error"]), "C_D_group_errors")
    model_table = []
    for ep in ENDPOINTS:
        for model, label in MODELS.items():
            s = d["endpoint_model_summaries"][ep][model]
            rr = [r for r in d_models if r["endpoint"] == ep and r["model"] == model and r["status"] == "DESCRIPTIVE"]
            check.compare(avg([number(r["error"]) for r in rr]), s["error"], "D_model_summaries")
            check.compare(len(rr), s["groups"], "D_model_summaries")
            check.compare(sum(int(r["eligible_areas"]) for r in rr), s["areas"], "D_model_summaries")
            require(s["degenerate_areas"] == 0, "Prediction degeneracy")
            if model in ("CF", "CFR"):
                check.compare(s["error"], c["endpoint_summaries"][ep][model + "_error"], "C_D_mean_errors")
            model_table.append({"source_stage": "B60D", "endpoint": ep, "model": model,
                                "model_label": label, "error": s["error"], "areas": s["areas"], "groups": s["groups"], "status": s["status"]})
    group_table, contrast_table = [], []
    for stage, comparison, role, baseline, candidate in COMPARISONS:
        rr = c_groups if stage == "B60C" else [r for r in d_groups if r["comparison"] == comparison]
        for r in rr:
            before = number(r[baseline + "_error"] if stage == "B60C" else r["baseline_error"])
            after = number(r[candidate + "_error"] if stage == "B60C" else r["candidate_error"])
            gain = number(r["gain"])
            if r["status"] == "DESCRIPTIVE":
                require(before is not None and after is not None and gain is not None, "Missing eligible score")
                check.compare(before - after, gain, "Existing_group_contrast_identity")
            else:
                require(r["status"] == "NO_OBSERVED_WEIGHT" and int(r["eligible_areas"]) == 0 and before is after is gain is None, "Undefined group was altered")
            group_table.append({"source_stage": stage, "comparison": comparison, "role": role, "baseline": baseline,
                                "candidate": candidate, "endpoint": r["endpoint"], "level2": int(r["level2"]),
                                "all_areas": int(r["all_areas"]), "eligible_areas": int(r["eligible_areas"]),
                                "degenerate_areas": int(r["degenerate_areas"]), "status": r["status"],
                                "baseline_error": before, "candidate_error": after, "gain": gain})
        for ep in ENDPOINTS:
            s = c["endpoint_summaries"][ep] if stage == "B60C" else d["comparisons"][comparison]["endpoint_summaries"][ep]
            vals = [r["gain"] for r in group_table if r["source_stage"] == stage and r["comparison"] == comparison and r["endpoint"] == ep and r["status"] == "DESCRIPTIVE"]
            summarize_gains(vals, s, check, "Existing_contrast_summaries")
            before = s["CF_error"] if stage == "B60C" else s["baseline_error"]
            after = s["CFR_error"] if stage == "B60C" else s["candidate_error"]
            check.compare(before - after, s["gain"], "Existing_mean_contrast_identity")
            check.compare(s["gain"] / before, s["relative_error_reduction"], "Existing_relative_reduction")
            contrast_table.append({"source_stage": stage, "comparison": comparison, "role": role,
                                   "baseline": baseline, "candidate": candidate, "endpoint": ep,
                                   "baseline_error": before, "candidate_error": after, "gain": s["gain"],
                                   "relative_error_reduction": s["relative_error_reduction"], "positive_groups": s["positive_groups"],
                                   "groups": s["groups"], "areas": s["areas"],
                                   "leave_one_group_gain_min": s["leave_one_group_gain_range"][0],
                                   "leave_one_group_gain_max": s["leave_one_group_gain_range"][1], "status": s["status"]})
    require(len(group_table) == len({(r["source_stage"], r["comparison"], r["endpoint"], r["level2"]) for r in group_table}) == 99, "Integrated group key duplication")
    attribution = []
    for component in COMPONENTS:
        s = e["component_summaries"][component]
        summarize_gains([number(r[component]) for r in e_groups], s, check, "E_component_summaries", e=True)
        check.compare(s["mean_gain"] / e["component_summaries"]["total_gain"]["mean_gain"], s["signed_net_gain_share"], "E_signed_shares")
        attribution.append(component_row(component, s))
    focal = next(r for r in contrast_table if r["comparison"] == "own_food_given_shared" and r["endpoint"] == ENDPOINTS[1])
    check.compare(e["component_summaries"]["total_gain"]["mean_gain"], focal["gain"], "D_E_composition_mean")
    for model in ("B", "BR"):
        raw = next(k for k, v in MODELS.items() if v == model)
        check.compare(e["model_summaries"][model]["species_error"], d["endpoint_model_summaries"][ENDPOINTS[1]][raw]["error"], "D_E_model_errors")
    for r in e_groups:
        dr = next(x for x in group_table if x["comparison"] == "own_food_given_shared" and x["endpoint"] == ENDPOINTS[1] and x["level2"] == int(r["level2"]))
        check.compare(number(r["total_gain"]), dr["gain"], "D_E_composition_groups")
        check.compare(math.fsum(number(r[k]) for k in ADDITIVE), number(r["total_gain"]), "E_additive_identity_groups")
    check.compare(math.fsum(e["component_summaries"][k]["mean_gain"] for k in ADDITIVE), e["component_summaries"]["total_gain"]["mean_gain"], "E_additive_identity_mean")
    genus_table = []
    for genus, data in e["genus_summaries"].items():
        for component in COMPONENTS:
            s = data["component_summaries"][component]
            vals = [number(r[component]) for r in e_genus_groups if r["genus"] == genus]
            summarize_gains(vals, s, check, "E_genus_summaries", e=True)
            check.compare(s["mean_gain"] / e["component_summaries"]["total_gain"]["mean_gain"], s["signed_net_gain_share"], "E_genus_signed_shares")
            if data["roster_species"] == 1 and component not in ("total_gain", "genus_gain"):
                check.compare(s["mean_gain"], 0.0, "E_singleton_zero")
            row = component_row(component, s)
            row.update({"genus": genus, "roster_species": data["roster_species"], "areas": 27,
                        "common_positive_units": data["common_positive_units"], "observed_absent_units": data["observed_absent_units"]})
            genus_table.append(row)
    for component in COMPONENTS:
        check.compare(math.fsum(r["mean_gain"] for r in genus_table if r["component"] == component), e["component_summaries"][component]["mean_gain"], "E_genus_sum")
    support_rows = rows(archives["B60E"], "area_support.csv")
    require(len(support_rows) == len({r["area"] for r in support_rows}) == 58, "Area support uniqueness")
    support_table = []
    for group in GROUPS:
        rr = [r for r in support_rows if int(r["level2"]) == group]
        empty = sum(number(r["observed_total"]) == 0 for r in rr)
        positive = len(rr) - empty
        wing = next(r for r in d_models if r["endpoint"] == ENDPOINTS[2] and r["model"] == "CF" and int(r["level2"]) == group)
        require(positive == int(wing["eligible_areas"]), "Wing/composition area support mismatch")
        for r in rr:
            require(int(r["roster_species"]) == 12, "Roster size changed")
            require((number(r["observed_total"]) == 0) == (r["status"] == "OBSERVED_EMPTY"), "Empty-status mismatch")
        support_table.append({"level2": group, "all_areas": len(rr), "observed_empty_areas": empty,
                              "composition_eligible_areas": positive, "wing_eligible_areas": int(wing["eligible_areas"]),
                              "informative_composition_group": positive > 0, "informative_wing_group": int(wing["eligible_areas"]) > 0})
    require(tuple(r["level2"] for r in support_table if r["informative_composition_group"]) == INFORMATIVE, "Informative group set changed")
    for value, expected in ((sum(r["all_areas"] for r in support_table), 58), (sum(r["observed_empty_areas"] for r in support_table), 31),
                            (sum(r["composition_eligible_areas"] for r in support_table), 27), (len(e["genus_summaries"]), 6)):
        check.compare(value, expected, "Fixed_support_census")
    for key in ("fruit", "minimum_informative_geographic_groups"):
        require(c["support"][key] == d["support"][key], "C/D support changed")
    require(c["support"]["minimum_informative_geographic_groups"] == e["support"]["minimum_informative_groups"] == 8, "Minimum group gate changed")
    require(e["support"]["fixed_species"] == 12 and e["support"]["retained_groups"] == 6 and c["support"]["fruit"]["wing_species"] == 8, "Source census changed")
    tables = {"model_errors.csv": model_table, "fixed_contrasts.csv": contrast_table,
              "composition_attribution.csv": attribution, "genus_attribution.csv": genus_table,
              "group_contrasts.csv": group_table, "support_by_group.csv": support_table}
    claim_ledger = []
    for r in contrast_table:
        source_key = (f"/endpoint_summaries/{r['endpoint']}/relative_error_reduction" if r["source_stage"] == "B60C"
                      else f"/comparisons/{r['comparison']}/endpoint_summaries/{r['endpoint']}/relative_error_reduction")
        population = "fixed8 measured-wing species" if r["endpoint"] == ENDPOINTS[2] else "fixed12 species"
        claim_ledger.append({"claim_id": f"{r['source_stage']}_{r['comparison']}_{r['endpoint']}",
                             "statement": "Saved relative error reduction", "contrast": r["comparison"], "endpoint": r["endpoint"],
                             "population": population, "estimate": r["relative_error_reduction"],
                             "baseline": r["baseline"], "denominator": r["baseline_error"],
                             "improving_groups": r["positive_groups"], "source_stage": r["source_stage"],
                             "source_file": "result.json", "source_sha256": SOURCES[r["source_stage"]]["result_sha256"],
                             "source_key": source_key, "status": "DESCRIPTIVE_KNOWN_RESULT",
                             "interpretation_limit": f"{r['role']}; {r['areas']} areas in {r['groups']} groups; no new independent replication; endpoint scales differ"})
    for r in attribution:
        claim_ledger.append({"claim_id": f"B60E_{r['component']}", "statement": f"Saved signed net-gain share ({r['component_role']})",
                             "contrast": "own_food_given_shared", "endpoint": r["component"], "population": "fixed12 species in six genera",
                             "estimate": r["signed_net_gain_share"], "baseline": "CF_background",
                             "denominator": e["component_summaries"]["total_gain"]["mean_gain"],
                             "improving_groups": r["positive_groups"], "source_stage": "B60E", "source_file": "result.json",
                             "source_sha256": SOURCES["B60E"]["result_sha256"],
                             "source_key": f"/component_summaries/{r['component']}/signed_net_gain_share", "status": "DESCRIPTIVE_KNOWN_ATTRIBUTION",
                             "interpretation_limit": "Share of known net gain, not additional accuracy or variance explained; total/within subtotal are not additive peers"})
    tables["claim_ledger.csv"] = claim_ledger
    for name, table in tables.items():
        write_csv(out / name, table)
    figure_data = make_figure(out, model_table, contrast_table, attribution, genus_table)
    write_json(out / "figure_data.json", figure_data)
    checks = check.result()
    write_json(out / "cross_stage_checks.json", checks)
    here = Path(__file__).resolve()
    protocol = here.with_name("STAGE_B60F_RESOURCE_PREDICTION_SYNTHESIS_PROTOCOL.md")
    require(protocol.is_file(), "Frozen synthesis protocol missing beside script")
    shutil.copyfile(here, out / here.name)
    shutil.copyfile(protocol, out / "PROTOCOL.md")
    source_receipts = {"sources": receipts, "analysis_sha256": sha(here.read_bytes()),
                       "protocol_sha256": sha(protocol.read_bytes()), "protocol_commit": os.environ.get("B60F_PROTOCOL_COMMIT"),
                       "workflow_commit": os.environ.get("GITHUB_SHA"), "source_archive_count": 3,
                       "source_manifest_entries_verified": sum(s["manifest_entries"] for s in SOURCES.values())}
    write_json(out / "source_receipts.json", source_receipts)
    summary = {"stage": "B60F", "synthesis_status": "COMPLETE_DESCRIPTIVE_SYNTHESIS", "known_results_only": True,
               "new_models_fit": False, "new_endpoint_scores": False, "new_hypothesis_tests": False,
               "new_independent_geographic_groups": 0, "broad_transfer_status": "SUPPORT_STOP",
               "independent_ecological_replications_added": 0,
               "minimum_informative_groups": 8, "retained_informative_groups": 6, "all_results_descriptive": True,
               "source_receipts": source_receipts, "checks": checks,
               "model_definitions": d["model_definitions"], "background_is_all_regional_flora": False,
               "shared_union_includes_focal_species": True, "shared_union_not_rebuilt_for_fixed_rosters": True,
               "averaging": "Equal geographic groups; equal eligible areas within each group. No pooling of stages.",
               "model_errors": model_table, "fixed_contrasts": contrast_table,
               "composition_attribution": attribution, "genus_attribution": genus_table,
               "support_by_group": support_table, "table_row_counts": {k: len(v) for k, v in tables.items()},
               "claim_limits": ["The 72.0% figure partitions a known net gain; it is not an extra accuracy gain or variance explained.",
                                "Conditional wing-Q gain improves only 3/6 groups; B and BR have larger wing-Q error than CF.",
                                "Signed genus contributions retain all 27 areas and six groups; negative and zero contributions are preserved.",
                                "Deleting a group is a sensitivity summary, not a confidence interval or independent validation.",
                                "Mapped marginal range weights do not measure local co-occurrence, abundance, actual height or causal resource effects.",
                                "Additional partitions do not add geography. Reaching eight groups alone would not establish independence or transfer.",
                                "Prior unsupported strict food-identity null and foliage/height conclusions are unchanged."]}
    write_json(out / "result.json", summary)
    manifest = {"files_sha256": {p.name: sha(p.read_bytes()) for p in sorted(out.iterdir()) if p.is_file()},
                "stage": "B60F", "interpretation": "Hashes of all outputs except this manifest"}
    write_json(out / "output_manifest.json", manifest)
    print(json.dumps({"stage": "B60F", "status": summary["synthesis_status"], "checks": checks,
                      "table_rows": summary["table_row_counts"], "output_files": len(list(out.iterdir()))}, sort_keys=True))


if __name__ == "__main__":
    require(len(sys.argv) == 5, "Usage: SCRIPT B60C_ZIP B60D_ZIP B60E_ZIP OUTDIR")
    run(*sys.argv[1:])
