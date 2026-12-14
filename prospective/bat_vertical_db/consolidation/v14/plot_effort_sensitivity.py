#!/usr/bin/env python3
"""Draw the two prespecified v14 effort-sensitivity figures after verification.

This script does not fit, resample, select scenarios, or compute new analyses.
Every plotted value comes from a SHA-verified released comparison table. PNG
and vector PDF exports share the same plotting objects.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


HERE = Path(__file__).resolve().parent
MODES = (
    ("leave_landscape", "Forest held out", "109 pairs / 13 forests"),
    ("leave_landscape_and_panel_species", "Forest + all panel species held out", "73 pairs / 11 forests"),
    ("leave_landscape_and_panel_genera", "Forest + all panel genera held out", "73 pairs / 11 forests"),
)
PRIMARY = (
    ("traits_beyond_diet", "Traits beyond diet\nD → TD"),
    ("diet_beyond_traits", "Diet beyond traits\nT → TD"),
)
SCENARIOS = (
    ("ratio_5_7", "5/7", "#0072B2", "s", -.18),
    ("nominal_6_7", "6/7 (archived nominal)", "#555555", "D", 0.),
    ("ratio_1", "1", "#D55E00", "o", .18),
)
METRICS = (
    ("absolute_error_reduction", "MAE reduction (percentage points)", 100.),
    ("logscore_gain", "Log predictive score improvement", 1.),
)


def require(ok, message):
    if not bool(ok):
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text())


def read_csv(path):
    with Path(path).open(newline="") as stream:
        return list(csv.DictReader(stream))


def checked_inputs(readback):
    """Do not parse any predictive table before the joint verification gate."""
    execution = read_json(readback/"execution_completeness.json")
    require(execution["status"] == "COMPLETE_ALL_288_DIAGNOSTICS_PASSED"
            and execution["expected_fits"] == execution["diagnostic_passed_fits"] == 288
            and execution["performance_released"] is True, "All 288 fits must pass before plotting")
    verification = read_json(readback/"numerical_readback.json")
    require(verification["status"] == "PASS_ALL_288_FITS_AND_PAIRED_EFFORT_SCORES"
            and verification["fits_verified"] == 288
            and verification["new_prediction_rows_verified"] == 2912
            and verification["baseline_prediction_rows_verified"] == 1456,
            "Independent numerical readback must pass before plotting")
    require(verification["verifier_sha256"] == sha(HERE/"verify_effort_sensitivity.py"), "Verifier implementation changed")
    scoring = read_json(readback/"scoring_receipt.json")
    require(scoring["status"] == "COMPLETE_GUARIBAS_EFFORT_SENSITIVITY"
            and scoring["performance_released"] is True, "Completed scoring receipt")
    require(scoring["scorer_sha256"] == sha(HERE/"summarize_effort_sensitivity.py"), "Scorer implementation changed")
    require(scoring["outputs"] == verification["verified_score_outputs"], "Scoring and verification refer to different files")
    for name, pin in verification["verified_score_outputs"].items():
        require(Path(name).name == name and sha(readback/name) == pin, "Verified result changed: " + name)
    summary = read_json(readback/"summary.json")
    require(summary["status"] == "COMPLETE_GUARIBAS_EFFORT_SENSITIVITY"
            and summary["new_independent_ecological_holdouts"] == 0, "Scientific result identity")
    comparisons = read_csv(readback/"model_comparison.csv")
    local = read_csv(readback/"per_landscape_comparisons.csv")
    expected = {(s, m, c) for s, *_ in SCENARIOS for m, *_ in MODES for c, _ in PRIMARY}
    selected = [r for r in comparisons if r["target_group"] == "all_forests"
                and r["comparison"] in {c for c, _ in PRIMARY}]
    indexed = {(r["scenario_id"], r["mode"], r["comparison"]): r for r in selected}
    require(set(indexed) == expected and len(selected) == len(indexed) == 18, "Complete prespecified primary figure roster")
    return comparisons, local, dict(
        scoring_receipt_sha256=sha(readback/"scoring_receipt.json"),
        independent_readback_sha256=sha(readback/"numerical_readback.json"),
        inputs={name: sha(readback/name) for name in (
            "model_comparison.csv", "per_landscape_comparisons.csv", "summary.json", "execution_completeness.json")})


def style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "axes.titlesize": 11,
        "axes.labelsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 10,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.spines.left": False, "axes.edgecolor": "#B5B5B5",
        "axes.labelcolor": "#222222", "text.color": "#222222",
        "xtick.color": "#444444", "ytick.color": "#333333",
        "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.facecolor": "white",
    })


def legend(fig, y):
    handles = [Line2D([], [], color=color, marker=marker, linewidth=1.5,
                      markersize=6, label=label) for _, label, color, marker, _ in SCENARIOS]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.59, y), ncol=3,
               frameon=False, title="Guaribas upper/lower net effort ratio", fontsize=10, title_fontsize=10)


def axis_base(ax):
    ax.axvline(0., color="#555555", linewidth=1.05, linestyle=(0, (3, 3)), zorder=1)
    ax.grid(axis="x", color="#DEDEDE", linewidth=.65, zorder=0)
    ax.tick_params(axis="y", length=0, pad=10)
    ax.tick_params(axis="x", labelbottom=True)
    ax.set_axisbelow(True)


def save_figure(fig, out, stem, title):
    paths = []
    for extension in ("png", "pdf"):
        path = out/(stem+"."+extension)
        metadata = ({"Software": "BatVerticalDB v14 verified comparison plot"} if extension == "png" else
                    {"Title": title, "Creator": "Matplotlib / BatVerticalDB v14", "CreationDate": None, "ModDate": None})
        fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=.18, metadata=metadata)
        paths.append(path)
    plt.close(fig)
    return paths


def primary_figure(comparisons, out):
    table = {(r["scenario_id"], r["mode"], r["comparison"]): r for r in comparisons
             if r["target_group"] == "all_forests" and r["comparison"] in {c for c, _ in PRIMARY}}
    require(len(table) == 18, "Primary plotting table must contain all 18 rows")
    fig, axes = plt.subplots(3, 2, figsize=(12.8, 10.6), sharex="col", sharey=True)
    fig.subplots_adjust(left=.235, right=.98, top=.825, bottom=.18, hspace=.54, wspace=.2)
    fig.suptitle("Sensitivity to the Guaribas effort interpretation", x=.59, y=.985, fontsize=17, fontweight="bold")
    fig.text(.59, .946, "Identical targets across effort interpretations within each holdout condition", ha="center", fontsize=11)
    legend(fig, .925)
    extents = [[], []]
    for i, (mode, title, size) in enumerate(MODES):
        for j, (metric, label, factor) in enumerate(METRICS):
            ax = axes[i, j]
            axis_base(ax)
            ax.set_title(title+"\n"+size, loc="left", pad=10, fontsize=10.5)
            for c, (comparison, _) in enumerate(PRIMARY):
                for scenario, _, color, marker, dodge in SCENARIOS:
                    row = table[scenario, mode, comparison]
                    values = [float(row[metric+"_"+suffix])*factor for suffix in (
                        "mean", "descriptive_paired_bootstrap_lower_95", "descriptive_paired_bootstrap_upper_95")]
                    mean, lower, upper = values
                    require(np.isfinite(values).all() and lower <= upper, "Finite ordered descriptive interval")
                    y = c+dodge
                    ax.hlines(y, lower, upper, color=color, linewidth=1.5, zorder=3)
                    ax.vlines([lower, upper], y-.035, y+.035, color=color, linewidth=1., zorder=3)
                    ax.scatter(mean, y, color=color, marker=marker, s=39, edgecolors="white", linewidths=.45, zorder=4)
                    extents[j].extend((mean, lower, upper))
            ax.set_yticks(range(2), [label for _, label in PRIMARY])
            ax.set_ylim(1.45, -.45)
            if i == 2:
                ax.set_xlabel(label, labelpad=9)
    for column in range(2):
        lo, hi = min(0., min(extents[column])), max(0., max(extents[column]))
        padding = .07*max(hi-lo, .01)
        axes[0, column].set_xlim(lo-padding, hi+padding)
    fig.text(.235, .055,
             "Points: equal-forest means. Bars: descriptive paired forest-bootstrap 95% intervals (10,000 resamples).\n"
             "Positive values favor adding the named information. D: plant-diet fraction; T: five wing/acoustic traits.\n"
             "Recorded capture allocation; retrospective sensitivity analysis with no new independent ecological holdouts.",
             ha="left", va="center", fontsize=9, color="#444444", linespacing=1.55)
    return save_figure(fig, out, "bat_vertical_v14_effort_primary_comparisons", "Guaribas effort sensitivity: primary comparisons")


def forest_figure(local, out):
    mode = "leave_landscape_and_panel_genera"
    selected = [r for r in local if r["target_group"] == "all_forests" and r["mode"] == mode
                and r["comparison"] == "traits_beyond_diet"]
    table = {(r["scenario_id"], r["landscape_id"]): r for r in selected}
    forests = sorted({r["landscape_id"] for r in selected})
    require(len(forests) == 11 and len(table) == len(selected) == 33
            and set(table) == {(s, f) for s, *_ in SCENARIOS for f in forests}, "Complete 11-forest sensitivity figure")
    require("Guaribas_SEMA3" in forests, "Focal forest missing")
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 8.4), sharey=True)
    fig.subplots_adjust(left=.235, right=.98, top=.79, bottom=.18, wspace=.22)
    fig.suptitle("Genus holdout: traits beyond diet", x=.59, y=.985, fontsize=17, fontweight="bold")
    fig.text(.59, .943, "D → TD in each forest under all three effort interpretations", ha="center", fontsize=11)
    legend(fig, .921)
    focal = forests.index("Guaribas_SEMA3")
    for j, (metric, label, factor) in enumerate(METRICS):
        ax = axes[j]
        axis_base(ax)
        ax.axhspan(focal-.44, focal+.44, color="#FFF0CC", zorder=.2)
        values = []
        for i, forest in enumerate(forests):
            for scenario, _, color, marker, dodge in SCENARIOS:
                row = table[scenario, forest]
                source = "absolute_fraction_error_reduction" if metric == "absolute_error_reduction" else "logscore_gain"
                value = float(row[source])*factor
                require(np.isfinite(value), "Finite forest gain")
                ax.scatter(value, i+dodge, color=color, marker=marker, s=39, edgecolors="white", linewidths=.45, zorder=4)
                values.append(value)
        lo, hi = min(0., min(values)), max(0., max(values))
        padding = .08*max(hi-lo, .01)
        ax.set_xlim(lo-padding, hi+padding)
        ax.set_ylim(len(forests)-.45, -.55)
        labels = ["Guaribas_SEMA3\n(effort changed)" if f == "Guaribas_SEMA3" else f for f in forests]
        ax.set_yticks(range(len(forests)), labels)
        ax.set_xlabel(label, labelpad=10)
    for tick in axes[0].get_yticklabels():
        if "Guaribas" in tick.get_text():
            tick.set_fontweight("bold")
    fig.text(.235, .055,
             "Each symbol is one forest's point estimate; no per-forest confidence intervals are implied.\n"
             "The focal forest is highlighted. Other forests keep their own effort offsets; their training sets may include Guaribas.\n"
             "All models are refitted under each alternative. Forests are shown alphabetically; no outcome-based selection.",
             ha="left", va="center", fontsize=9, color="#444444", linespacing=1.55)
    return save_figure(fig, out, "bat_vertical_v14_effort_genus_by_forest", "Guaribas effort sensitivity: genus holdout by forest")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--readback-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path)
    args = parser.parse_args()
    comparisons, local, pins = checked_inputs(args.readback_dir)
    out = args.out_dir or args.readback_dir/"figures"
    out.mkdir(parents=True, exist_ok=True)
    style()
    paths = [*primary_figure(comparisons, out), *forest_figure(local, out)]
    receipt = dict(status="COMPLETE_FROM_INDEPENDENTLY_VERIFIED_V14_RESULTS",
                   generated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                   plotter_sha256=sha(__file__), matplotlib_version=matplotlib.__version__, **pins,
                   outputs={p.name: dict(sha256=sha(p), bytes=p.stat().st_size) for p in paths},
                   figure_count=2, png_count=2, pdf_count=2, png_dpi=300,
                   scenario_order=[s for s, *_ in SCENARIOS],
                   primary_contrasts=[c for c, _ in PRIMARY],
                   plotted_all_forest_comparison_rows=18, plotted_forest_point_rows=33,
                   analysis_computed=False, model_fitted=False,
                   interval_policy="Paired descriptive forest-bootstrap 95% intervals for aggregate means; no per-forest intervals",
                   rendering_notes="MAE fractions multiplied by 100 to percentage points; log predictive scores retain natural-log units; zero lines on every panel")
    (out/"figure_receipt.json").write_text(json.dumps(receipt, indent=2, ensure_ascii=False)+"\n")
    print(json.dumps(dict(status=receipt["status"], figure_count=2, files=[str(p) for p in paths])))


if __name__ == "__main__":
    main()
