"""Render manuscript figures exclusively from immutable, saved summaries.

No model is fitted, no hypothesis test is run, and no simulated data are made.
After actually viewing the three generated PNGs, use --record-visual-review to
record that review against their exact hashes without regenerating the figures.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
import numpy as np
import pandas as pd
from PIL import Image


HERE = Path(__file__).resolve().parent
FIGURES = HERE / "figures"
AUDIT = HERE / "FIGURE_BUILD_AUDIT.json"
BLUE = "#176B93"
GREEN = "#287D61"
ORANGE = "#B25A36"
SLATE = "#61717C"
GREY = "#A3AEB5"
DARK = "#24323D"
REGIONS = ["Europe", "North America", "East Asia", "South America", "Africa", "Australasia"]
GENERATED = ["fig1_structure_composition", "fig2_food_geography", "figS2_aggregation_order"]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def close(actual, expected, label, atol=2e-14):
    np.testing.assert_allclose(actual, expected, atol=atol, rtol=2e-12,
                               err_msg=label)


def source_integrity():
    manifest = read_json(HERE / "sources/manifest.json")
    verified = {}
    for entry in manifest["files"]:
        path = HERE / entry["local_path"]
        assert path.stat().st_size == entry["bytes"], f"Source length changed: {path}"
        actual = sha(path)
        assert actual == entry["sha256"], f"Source hash changed: {path}"
        verified[entry["local_path"]] = actual
    return verified


def assert_reported_number(number, text, label, decimals):
    # Reports also concatenate region codes and signed decimals (e.g. EA-.494562).
    tokens = re.findall(r"(?<![\d.])[-+]?(?:\d+\.\d+|\.\d+|\d+)(?:[eE][-+]?\d+)?", text)
    tolerance = .51 * 10. ** (-decimals)
    assert any(abs(float(token) - number) <= tolerance for token in tokens), \
        f"Number absent from locked report at declared precision: {label}={number}"


def load_and_check():
    locked = source_integrity()
    inputs = read_json(HERE / "figure_inputs.json")
    reports = {key: (HERE / "sources" / name).read_text()
               for key, name in [("richness", "macro_b58b.md"), ("plant", "macro_b58e.md")]}
    assert len(inputs["structure_overall"]) == 2
    assert [(r["regions"], r["cells"]) for r in inputs["structure_overall"]] == [(6, 3774), (4, 3119)]
    for item, key in zip(inputs["structure_overall"], ("richness", "plant")):
        assert item["lower"] <= item["estimate"] <= item["upper"]
        for field in ("estimate", "lower", "upper"):
            assert_reported_number(item[field], reports[key], f"{key}/{field}", 9)
    assert [r["region"] for r in inputs["structure_regions"]] == REGIONS
    for item in inputs["structure_regions"]:
        for key in ("richness", "plant"):
            if item[key] is not None:
                assert_reported_number(item[key], reports[key], f"{item['region']}/{key}", 6)
    assert sum(item["plant"] is None for item in inputs["structure_regions"]) == 2
    for item in inputs["resource_lineages"]:
        source = (HERE / item["source"]).read_text()
        assert_reported_number(item["relative_mse_reduction_percent"], source,
                               item["label"], item["reported_decimal_places"])

    synthesis = read_json(HERE / "sources/macro_b60f_result.json")
    assert synthesis["all_results_descriptive"] is True
    assert synthesis["new_models_fit"] is False and synthesis["new_hypothesis_tests"] is False
    assert synthesis["broad_transfer_status"] == "SUPPORT_STOP"
    assert synthesis["retained_informative_groups"] == 6 < synthesis["minimum_informative_groups"] == 8
    errors = {r["model_label"]: r for r in synthesis["model_errors"]
              if r["endpoint"] == "hellinger_composition_fixed12"}
    assert set(errors) == {"CF", "B", "R", "BR"}
    assert all(r["areas"] == 27 and r["groups"] == 6 for r in errors.values())
    components = {r["component"]: r for r in synthesis["composition_attribution"]}
    component_names = ["genus_gain", "conditional_profile_gain", "overlap_weight_gain", "genus_support_transition_gain"]
    assert all(components[key]["component_role"] == "additive" for key in component_names)
    net = errors["B"]["error"] - errors["BR"]["error"]
    close(net, components["total_gain"]["mean_gain"], "B to BR equals saved total gain")
    close(sum(components[key]["mean_gain"] for key in component_names), net, "Four additive components sum to net gain")
    close(sum(components[key]["signed_net_gain_share"] for key in component_names), 1., "Net gain shares sum to one")
    for key in component_names:
        close(components[key]["signed_net_gain_share"], components[key]["mean_gain"] / net,
              f"Signed net gain fraction: {key}")
    focal = [r for r in synthesis["fixed_contrasts"]
             if r["endpoint"] == "hellinger_composition_fixed12" and r["role"] == "focal"]
    assert len(focal) == 1
    close(focal[0]["gain"], net, "Fixed contrast net gain")
    close(focal[0]["relative_error_reduction"], net / errors["B"]["error"], "Fixed contrast relative reduction")
    comp_csv = pd.read_csv(HERE / "sources/macro_b60f_composition_attribution.csv", float_precision="round_trip").set_index("component")
    for key, row in components.items():
        for field in ("mean_gain", "signed_net_gain_share", "groups", "positive_groups", "negative_groups", "zero_groups"):
            close(row[field], comp_csv.loc[key, field], f"JSON/CSV component agreement: {key}/{field}")
    genera = [r for r in synthesis["genus_attribution"] if r["component"] == "conditional_profile_gain"]
    assert [r["genus"] for r in genera] == ["Artibeus", "Carollia", "Chiroderma", "Glossophaga", "Leptonycteris", "Sturnira"]
    assert len(genera) == 6 and sum(r["roster_species"] for r in genera) == 12
    assert sum(r["mean_gain"] < 0 for r in genera) == 2
    assert sum(r["mean_gain"] == 0 for r in genera) == 2
    assert all(r["mean_gain"] == 0. for r in genera if r["roster_species"] == 1)
    close(sum(r["mean_gain"] for r in genera), components["conditional_profile_gain"]["mean_gain"],
          "All genus contributions sum to pure conditional-profile term")
    genus_csv = pd.read_csv(HERE / "sources/macro_b60f_genus_attribution.csv", float_precision="round_trip")
    genus_csv = genus_csv[genus_csv.component.eq("conditional_profile_gain")].set_index("genus")
    for row in genera:
        for field in ("mean_gain", "signed_net_gain_share", "groups", "areas", "roster_species"):
            close(row[field], genus_csv.loc[row["genus"], field], f"JSON/CSV genus agreement: {row['genus']}/{field}")

    aggregation = read_json(HERE / "sources/aggregation_ext8.json")
    regional = []
    for name in REGIONS:
        row = aggregation["source"]["regions"][name.replace(" ", "_")]
        assert row["gate"] is True
        regional.append({"region": name, "n": row["complete_parents"],
                         "fhd_C_minus_A": row["means"]["relative_C_minus_A"],
                         "low_A_minus_C": row["means"]["low_A_minus_C"]})
    assert [r["n"] for r in regional] == [30, 30, 29, 28, 30, 30]
    assert sum(r["n"] for r in regional) == aggregation["source"]["complete_parents"] == 177
    source = (HERE / "sources/aggregation_ext8.md").read_text()
    for row in regional:
        for field in ("fhd_C_minus_A", "low_A_minus_C"):
            assert_reported_number(row[field], source, f"Aggregation/{row['region']}/{field}", 6)
    checks = {
        "locked_manifest_files_verified": len(locked),
        "overall_intervals": "Reported spatial bootstrap limits retained; supports and statuses differ",
        "regional_structure_points": {"richness": 6, "plant_fraction": 4, "missing_plant_fraction": 2,
                                      "invented_intervals": 0, "missing_values_plotted_as_zero": 0},
        "resource_percentages_checked_against_locked_decisions": True,
        "fixed12_composition_errors": {key: errors[key]["error"] for key in ("CF", "B", "R", "BR")},
        "focal_B_to_BR_gain": net,
        "focal_B_to_BR_relative_error_reduction": net / errors["B"]["error"],
        "additive_components_sum_to_saved_net_gain": True,
        "conditional_species_profile_net_gain_share": components["conditional_profile_gain"]["signed_net_gain_share"],
        "attribution_is_additional_accuracy_or_variance_explained": False,
        "composition_and_genus_JSON_CSV_numeric_agreement": True,
        "genus_contributions": genera,
        "negative_genus_contributions_preserved": 2,
        "singleton_zero_contributions_preserved": 2,
        "fixed12_support": {"species": 12, "areas": 27, "groups": 6, "minimum_groups": 8,
                            "broad_transfer_status": "SUPPORT_STOP", "descriptive": True},
        "aggregation_regional_data": regional,
        "aggregation_estimand": "C-A combines aggregation and height normalization; not a Jensen gap",
        "aggregation_intervals_inferred": 0,
    }
    return inputs, errors, components, genera, regional, checks, locked


def style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9., "axes.labelsize": 9.,
        "axes.titlesize": 10., "axes.titleweight": "semibold", "axes.labelcolor": DARK,
        "text.color": DARK, "xtick.color": DARK, "ytick.color": DARK,
        "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "axes.edgecolor": "#9BA8AE", "axes.linewidth": .65,
        "savefig.facecolor": "white", "figure.facecolor": "white",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "svg.hashsalt": "forest_structure_resources_fixed_outputs_20261206",
    })


def clean(ax, zero=True):
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", length=3)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#E4E8EB", linewidth=.65)
    if zero:
        ax.axvline(0., color="#8B979E", linewidth=.8, zorder=1)


def save(fig, name):
    for extension in ("pdf", "svg", "png"):
        kwargs = {"bbox_inches": "tight", "pad_inches": .12}
        if extension == "png":
            kwargs["dpi"] = 300
        if extension == "pdf":
            kwargs["metadata"] = {"Title": name, "Creator": "Matplotlib; fixed saved result summaries"}
        fig.savefig(FIGURES / f"{name}.{extension}", **kwargs)
    plt.close(fig)


def figure1(inputs):
    fig = plt.figure(figsize=(7.6, 6.5))
    ax = fig.add_axes([.34, .64, .60, .23])
    regional_ax = fig.add_axes([.34, .17, .60, .33])
    fig.suptitle("Foliage diversity and mapped bat assemblages", x=.51, y=.975,
                 fontsize=13., fontweight="semibold")
    colors = [BLUE, GREEN]
    labels = []
    for y, row, color in zip([1., 0.], inputs["structure_overall"], colors):
        ax.errorbar(row["estimate"], y,
                    xerr=[[row["estimate"] - row["lower"]], [row["upper"] - row["estimate"]]],
                    fmt="o", markersize=6, color=color, elinewidth=1.8, capsize=3.2,
                    markeredgecolor="white", markeredgewidth=.65, zorder=3)
        ax.text(row["estimate"], y + .20, f"{row['estimate']:+.3f}", color=color,
                ha="center", va="bottom", fontsize=9.)
        label = row["label"].replace("Mean plant diet fraction", "Mean plant diet fraction")
        labels.append(f"{label}\n{row['regions']} regions · {row['cells']:,} cells\n{row['status']}")
    ax.set_yticks([1., 0.], labels)
    ax.set_ylim(-.52, 1.62)
    ax.set_xlim(-.46, .74)
    ax.set_xticks([-.4, -.2, 0., .2, .4, .6])
    ax.set_xlabel("Standardized partial slope on foliage diversity")
    ax.set_title("A  Overall associations", loc="left", pad=12)
    clean(ax)

    ybase = np.arange(len(REGIONS))[::-1]
    for j, (key, color, offset) in enumerate(zip(("richness", "plant"), colors, (.12, -.12))):
        for y, row in zip(ybase, inputs["structure_regions"]):
            if row[key] is None:
                regional_ax.text(1.23, y + offset, "not estimated", ha="right", va="center",
                                 fontsize=7.7, color=GREY)
                continue
            regional_ax.scatter(row[key], y + offset, s=31, color=color,
                                marker="o" if j == 0 else "D", edgecolors="white", linewidth=.5, zorder=3)
    regional_ax.set_yticks(ybase, REGIONS)
    regional_ax.set_ylim(-.6, 5.6)
    regional_ax.set_xlim(-.65, 1.30)
    regional_ax.set_xticks([-.5, 0., .5, 1.])
    regional_ax.set_xlabel("Regional standardized partial slope")
    regional_ax.set_title("B  Regional estimates", loc="left", pad=28)
    handles = [Line2D([], [], color=BLUE, marker="o", linestyle="", markersize=5, label="Mapped richness"),
               Line2D([], [], color=GREEN, marker="D", linestyle="", markersize=4.5, label="Plant diet fraction")]
    regional_ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(-.015, 1.015),
                       ncol=2, frameon=False, fontsize=8., handletextpad=.4, columnspacing=1.3)
    clean(regional_ax)
    fig.text(.055, .060, "Overall intervals are saved spatial bootstrap summaries; the two responses have different supports and standardizations.", fontsize=8.)
    fig.text(.055, .035, "Regional intervals are not supplied here. Missing diet results are not zero; effect magnitudes are not directly compared.", fontsize=8.)
    save(fig, "fig1_structure_composition")


def figure2(inputs, errors, components, genera):
    fig = plt.figure(figsize=(8.6, 8.1))
    axes = [fig.add_axes(pos) for pos in ([.18, .62, .31, .235], [.65, .62, .31, .235],
                                        [.18, .22, .31, .255], [.65, .22, .31, .255])]
    a, b, c, d = axes
    fig.suptitle("Food geography adds information, with uneven contributions", x=.52, y=.975,
                 fontsize=12.7, fontweight="semibold")
    a.set_title("A  Resource gains across lineages", loc="left", pad=12, fontsize=9.5)
    y = np.array([1.1, .1])
    values = [row["relative_mse_reduction_percent"] for row in inputs["resource_lineages"]]
    a.barh(y, values, height=.30, color=[BLUE, GREEN], zorder=2)
    for yy, row in zip(y, inputs["resource_lineages"]):
        value = row["relative_mse_reduction_percent"]
        a.text(value + .65, yy, f"{value:.2f}%", va="center", fontsize=9., fontweight="semibold")
        a.text(0., yy - .29,
               f"{row['groups_improved']}/{row['held_groups']} groups; {row['species_improved']}/{row['species']} species improve",
               va="center", fontsize=7.8, color=SLATE)
    a.set_yticks(y, [f"New World\n14 species · 7 genera\n58 held areas",
                    f"Old World\n34 species · 15 genera\n47 held areas"])
    a.set_xlim(0., 37.)
    a.set_ylim(-.55, 1.70)
    a.set_xticks([0, 10, 20, 30])
    a.set_xlabel("Range-map MSE reduction (%)", fontsize=8.6)
    a.text(0., -.36, "Separate cohorts; no lineage-effect test.", transform=a.transAxes, fontsize=7.8, color=SLATE)
    clean(a)

    labels = ["CF", "B", "R", "BR"]
    ev = np.array([errors[key]["error"] for key in labels])
    b.scatter(np.arange(4), ev, s=38, color=[GREY, BLUE, GREEN, DARK], zorder=4)
    for x, value in enumerate(ev):
        b.text(x, value + .00055, f"{value:.4f}", ha="center", va="bottom", fontsize=8.)
    b.annotate("", xy=(2.96, ev[3] - .00015), xytext=(1.03, ev[1] - .0004),
               arrowprops={"arrowstyle": "->", "color": BLUE, "lw": 1.1,
                           "connectionstyle": "arc3,rad=0.18", "shrinkB": 4.})
    gain_percent = 100. * (ev[1] - ev[3]) / ev[1]
    b.text(.5, .965, f"B → BR: {gain_percent:.2f}% lower error", ha="center", va="top",
           transform=b.transAxes, fontsize=8.2, color=BLUE)
    b.set_xticks(np.arange(4), labels)
    b.set_xlim(-.48, 3.48)
    b.set_ylim(.1035, .123)
    b.set_yticks([.105, .110, .115, .120])
    b.yaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    b.set_ylabel("Composition prediction error", fontsize=8.5)
    b.set_title("B  Fixed 12-species composition", loc="left", pad=12, fontsize=9.5)
    b.text(0., -.36, "27 areas · 6 geographic groups", transform=b.transAxes, fontsize=7.8, color=SLATE)
    b.spines[["top", "right"]].set_visible(False)
    b.grid(axis="y", color="#E4E8EB", linewidth=.65)
    b.set_axisbelow(True)

    names = ["genus_gain", "conditional_profile_gain", "overlap_weight_gain", "genus_support_transition_gain"]
    descriptions = ["Genus\ncomposition", "Conditional\nspecies profile", "Overlap\nweighting", "Support\ntransitions"]
    cv = [components[key]["mean_gain"] * 1000. for key in names]
    positions = np.arange(4)[::-1]
    c.barh(positions, cv, height=.42, color=[SLATE, GREEN, GREY, GREY], zorder=2)
    for yy, key, value in zip(positions, names, cv):
        share = components[key]["signed_net_gain_share"] * 100.
        if value == 0.:
            c.scatter([0.], [yy], marker="o", s=20, facecolor="white", edgecolor=SLATE,
                      zorder=3, clip_on=False)
        c.text(value + (.30 if value == 0. else .12), yy, f"{value:.3f} ({share:.2f}%)",
               va="center", fontsize=7.7)
    c.set_yticks(positions, descriptions)
    c.set_ylim(-.55, 3.65)
    c.set_xlim(0., 9.5)
    c.set_xticks([0., 2., 4., 6., 8.])
    c.set_xlabel("Net error reduction (×10⁻³)", fontsize=8.5)
    c.set_title("C  Components of the B → BR gain", loc="left", pad=12, fontsize=9.5)
    c.text(0., -.31, "72.04% is a share of net gain,\nnot an additional accuracy gain.",
           transform=c.transAxes, fontsize=7.8, color=SLATE, va="top")
    clean(c)

    positions = np.arange(6)[::-1]
    gv = np.array([row["mean_gain"] * 1000. for row in genera])
    d.barh(positions, gv, height=.48,
           color=[GREEN if value > 0 else ORANGE if value < 0 else GREY for value in gv], zorder=2)
    for yy, row, value in zip(positions, genera, gv):
        if value == 0.:
            d.scatter([0.], [yy], s=22, facecolor="white", edgecolor=SLATE, zorder=3)
            d.text(.45, yy, "0 · singleton", va="center", fontsize=7.6, color=SLATE)
        else:
            d.text(value + .15 if value > 0 else value - .15, yy,
                   f"{value:+.3f}", ha="left" if value > 0 else "right", va="center", fontsize=7.7)
    d.set_yticks(positions, [f"{row['genus']} ({row['roster_species']})" for row in genera])
    d.tick_params(axis="y", labelsize=8.)
    d.set_ylim(-.60, 5.65)
    d.set_xlim(-6.0, 11.0)
    d.set_xticks([-4., 0., 4., 8.])
    d.set_xlabel("Signed profile contribution (×10⁻³)", fontsize=8.3)
    d.set_title("D  Species-profile term by genus", loc="left", pad=12, fontsize=9.5)
    d.text(0., -.31, "All six genera retained; parentheses give species counts.\nSigned contributions sum to 5.693 × 10⁻³.",
           transform=d.transAxes, fontsize=7.6, color=SLATE, va="top")
    clean(d)
    fig.text(.035, .075, "CF: retained environment and structure; B: CF + shared food union; R: CF + species food; BR: CF + both.", fontsize=7.9)
    fig.text(.035, .052, "B–D describe a fixed 12-species comparison. Six groups remain below the eight-group requirement for broad transfer.", fontsize=7.9)
    fig.text(.035, .029, "Bars and points are saved predictive summaries. No confidence intervals or new significance tests are inferred.", fontsize=7.9)
    save(fig, "fig2_food_geography")


def figure_s2(regional):
    fig = plt.figure(figsize=(8.3, 5.4))
    a = fig.add_axes([.22, .255, .30, .52])
    b = fig.add_axes([.63, .255, .30, .52])
    fig.suptitle("Vegetation summaries depend on aggregation and normalization", x=.51, y=.965,
                 fontsize=12., fontweight="semibold")
    y = np.arange(6)[::-1]
    series = [(a, "fhd_C_minus_A", BLUE, .038), (b, "low_A_minus_C", GREEN, .105)]
    for ax, key, color, limit in series:
        values = [row[key] for row in regional]
        ax.hlines(y, np.zeros(6), values, color=color, linewidth=1.2, alpha=.7)
        ax.scatter(values, y, s=35, color=color, edgecolor="white", linewidth=.6, zorder=3)
        for yy, value in zip(y, values):
            ax.text(value + limit * .025, yy, f"{value:.4f}", va="center", fontsize=8.2)
        ax.set_ylim(-.55, 5.55)
        ax.set_xlim(0., limit)
        ax.set_yticks(y)
        clean(ax)
    a.set_yticklabels([f"{row['region']}\nn = {row['n']} parent cells" for row in regional], fontsize=8.3)
    b.set_yticklabels([])
    a.set_xticks([0., .01, .02, .03])
    b.set_xticks([0., .025, .05, .075, .10])
    a.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    b.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    a.set_xlabel("Mean difference in relative FHD", fontsize=8.5)
    b.set_xlabel("Mean difference in relative\nlow-density thickness", fontsize=8.5)
    a.set_title("A  Relative foliage diversity\nProfile first − shot first", loc="left", pad=13, fontsize=9.3)
    b.set_title("B  Relative low-density thickness\nShot first − profile first", loc="left", pad=13, fontsize=9.3)
    fig.text(.045, .125, "Profile first − shot first (source C − A) combines aggregation and height normalization; it is not a Jensen gap.", fontsize=8.2)
    fig.text(.045, .091, "Regional means over 177 complete two-window parent cells; no intervals are supplied in the saved summary.", fontsize=8.2)
    fig.text(.045, .057, "Two windows do not constitute a complete cell census. Low density is a vegetation metric, not measured flight space.", fontsize=8.2)
    save(fig, "figS2_aggregation_order")


def output_checks():
    outputs = {}
    for name in GENERATED:
        for extension in ("pdf", "svg", "png"):
            path = FIGURES / f"{name}.{extension}"
            entry = {"sha256": sha(path), "bytes": path.stat().st_size}
            if extension == "svg":
                entry["editable_text_elements"] = path.read_text().count("<text")
                assert entry["editable_text_elements"] > 0, f"SVG text outlined: {name}"
            if extension == "png":
                with Image.open(path) as image:
                    entry["pixel_dimensions"] = list(image.size)
                    entry["dpi"] = list(image.info.get("dpi", []))
                    assert min(image.size) >= 1300
            if extension == "pdf" and shutil.which("pdffonts"):
                font_report = subprocess.check_output(["pdffonts", str(path)], text=True)
                assert "Type 3" not in font_report, f"Bitmap/Type3 PDF font: {name}"
                assert "TrueType" in font_report, f"No TrueType font in PDF: {name}"
                entry["pdf_font_check"] = "Embedded TrueType; no Type 3 fonts"
            outputs[str(path.relative_to(HERE))] = entry
    return outputs


def record_visual_review():
    audit = read_json(AUDIT)
    for name in GENERATED:
        key = f"figures/{name}.png"
        assert sha(HERE / key) == audit["outputs"][key]["sha256"], "PNG changed since build"
    source_integrity()
    audit["visual_review"] = {
        "status": "PASS",
        "reviewed_utc": datetime.now(timezone.utc).isoformat(),
        "reviewed_pngs": [f"figures/{name}.png" for name in GENERATED],
        "checks": ["All panels viewed at rendered resolution",
                   "Panel titles, axis labels, legends and footer notes are legible and not clipped",
                   "Negative genus contributions and the two singleton zero rows remain visible",
                   "Missing regional plant-diet results are labelled and have no zero-valued marker",
                   "Different response supports, descriptive status, and six-of-eight support limit are visible",
                   "Aggregation differences have explicit directions and exact regional parent-cell counts"],
        "scope": "Manual visual inspection of the exact PNG hashes recorded above; no numeric outputs changed",
    }
    AUDIT.write_text(json.dumps(audit, indent=2, allow_nan=False) + "\n")
    print("Visual review recorded for the three unchanged PNGs.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record-visual-review", action="store_true",
                        help="Use only after manually viewing all three PNGs; records review without rebuilding.")
    args = parser.parse_args()
    if args.record_visual_review:
        record_visual_review()
        return
    FIGURES.mkdir(parents=True, exist_ok=True)
    inputs, errors, components, genera, regional, checks, locked = load_and_check()
    style()
    figure1(inputs)
    figure2(inputs, errors, components, genera)
    figure_s2(regional)
    outputs = output_checks()
    assert source_integrity() == locked, "A locked source was changed during rendering"
    audit = {
        "status": "NUMERIC_AND_FORMAT_CHECKS_PASS",
        "built_utc": datetime.now(timezone.utc).isoformat(),
        "models_fit": 0, "new_simulations": 0, "new_hypothesis_tests": 0,
        "input_summary_sha256": sha(HERE / "figure_inputs.json"),
        "source_manifest_sha256": sha(HERE / "sources/manifest.json"),
        "build_script_sha256": sha(Path(__file__)),
        "source_hashes_verified_before_and_after": locked,
        "numeric_checks": checks,
        "formats": {"pdf_fonttype": 42, "svg_fonttype": "none", "png_dpi": 300},
        "outputs": outputs,
        "copied_fig3_and_figS1": "Unmodified; hashes checked against immutable source manifest",
        "visual_review": {"status": "PENDING_MANUAL_INSPECTION"},
    }
    AUDIT.write_text(json.dumps(audit, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"status": audit["status"], "sources_verified": len(locked),
                      "outputs_created": list(outputs), "visual_review": audit["visual_review"]}, indent=2))


if __name__ == "__main__":
    main()
