#!/usr/bin/env python3
"""Render completed v13 comparisons from scorer outputs, without fitting.

The overview is released only after all four models pass every supported fold
in all three modes. Dots represent forests; bars are descriptive forest-level
bootstrap intervals. PNG and PDF outputs include a source-hash receipt.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


HERE = Path(__file__).resolve().parent
MODELS = ("B", "T", "D", "TD")
MODES = ("leave_landscape", "leave_landscape_and_panel_species",
         "leave_landscape_and_panel_genera")
MODE_LABELS = {
    "leave_landscape": "Held-out forest",
    "leave_landscape_and_panel_species": "Held-out forest + focal-panel taxa",
    "leave_landscape_and_panel_genera": "Held-out forest + focal-panel genera",
}
MODEL_LABELS = ("B\nBaseline", "T\nTraits", "D\nDiet", "TD\nTraits + diet")
COLORS = {"B": "#858585", "T": "#0072B2", "D": "#D55E00", "TD": "#7A5195"}
PRIMARY = (("traits_beyond_diet", "Traits beyond diet\nTD minus D", "#0072B2"),
           ("diet_beyond_traits", "Diet beyond traits\nTD minus T", "#D55E00"))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def style():
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9.5,
        "axes.labelsize": 10, "axes.titlesize": 11.2,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#666666", "axes.linewidth": 0.7,
        "xtick.color": "#333333", "ytick.color": "#333333",
        "text.color": "#222222", "axes.labelcolor": "#222222",
        "pdf.fonttype": 42, "ps.fonttype": 42,
        "savefig.facecolor": "white", "figure.facecolor": "white",
    })


def save_figure(fig, out, stem, title):
    files = []
    for suffix in ("png", "pdf"):
        path = out / (stem + "." + suffix)
        options = {"dpi": 320} if suffix == "png" else {"metadata": {
            "Title": title, "Subject": "Retrospective recorded-capture model comparison",
            "Creator": "plot_expansion.py", "CreationDate": None, "ModDate": None}}
        fig.savefig(path, **options)
        files.append(dict(name=path.name, path=str(path), bytes=path.stat().st_size, sha256=sha(path)))
    plt.close(fig)
    return files


def draw_changes(ax, entries, labels, colors, metric, factor=1.0):
    ax.grid(axis="x", color="#e8e8e8", linewidth=.65)
    ax.set_axisbelow(True)
    ax.axvline(0, color="#6B6B6B", linestyle=(0, (3, 3)), linewidth=.85)
    for y, (entry, color) in enumerate(zip(entries, colors)):
        stats = entry[metric]
        values = np.array([r[metric if metric == "logscore_gain" else "absolute_fraction_error_reduction"]
                           for r in entry["per_landscape"]]) * factor
        jitter = np.linspace(-.12, .12, len(values))
        mean = stats["mean"] * factor
        lo = stats["descriptive_paired_bootstrap_lower_95"] * factor
        hi = stats["descriptive_paired_bootstrap_upper_95"] * factor
        require(np.isfinite([mean, lo, hi, *values]).all() and lo <= hi, "Invalid matched-target change")
        require(abs(values.mean() - mean) < 1e-10, "Forest changes do not reproduce mean")
        ax.scatter(values, y + jitter, color=color, alpha=.45, s=24, edgecolors="white", linewidths=.35, zorder=2)
        ax.hlines(y, lo, hi, color=color, linewidth=2.1, zorder=3)
        ax.scatter(mean, y, color=color, marker="D", s=54, edgecolors="#333333", linewidths=.5, zorder=4)
        places = 2 if factor == 100 else 3
        ax.annotate(f"{mean:+.{places}f} [{lo:+.{places}f}, {hi:+.{places}f}]", (mean, y),
                    xytext=(0, -16), textcoords="offset points", ha="center", fontsize=8,
                    bbox={"facecolor": "white", "edgecolor": "none", "alpha": .9, "pad": .5})
    ax.set_yticks(range(len(entries)), labels)
    ax.set_ylim(-.4, len(entries) - .25)
    ax.invert_yaxis()
    ax.margins(x=.22)


def matched_figure(summary, out):
    expansion = summary["expansion_evaluation"]
    require(expansion["status"] == "COMPLETE_MATCHED_AND_DESCRIPTIVE_EXPANSION_EVALUATION", "Missing expansion analysis")
    fig, axes = plt.subplots(3, 2, figsize=(12, 11.6), gridspec_kw={"width_ratios": [1, 1.16]})
    fig.subplots_adjust(left=.12, right=.965, top=.835, bottom=.13, hspace=.65, wspace=.5)
    fig.suptitle("Prediction changes after expanding training forests", x=.075, y=.974,
                 ha="left", fontsize=16, fontweight="bold")
    fig.text(.075, .937, "BatVerticalDB v13 versus v12 | Identical original targets within each holdout mode", fontsize=10.7)
    fig.text(.075, .906, "Secondary comparisons use the same rows, panels and forest weights in both versions.",
             fontsize=9.5, color="#555555")
    for i, mode in enumerate(MODES):
        info = expansion["matched_v12_targets"][mode]
        require(info["status"] == "COMPLETE_MATCHED_TARGETS", "Incomplete matched targets")
        left, right = axes[i]
        changes = {r["model"]: r for r in info["model_changes"]}
        draw_changes(left, [changes[m] for m in MODELS], ["B  Baseline", "T  Traits", "D  Diet", "TD  Traits + diet"],
                     [COLORS[m] for m in MODELS], "absolute_fraction_error_reduction", factor=100)
        left.set_xlabel("MAE reduction: v12 minus v13 (percentage points)")
        left.set_title(f"{chr(65+i*2)}  {MODE_LABELS[mode]}", loc="left", fontweight="bold", pad=28)
        left.text(0, 1.045, f"{len(info['landscapes'])} original forests · {info['test_rows']} identical pairs",
                  transform=left.transAxes, fontsize=9, color="#555555")
        contrasts = {r["name"]: r for r in info["contrast_changes"]}
        draw_changes(right, [contrasts[name] for name, _, _ in PRIMARY], [label for _, label, _ in PRIMARY],
                     [color for _, _, color in PRIMARY], "logscore_gain")
        right.set_xlabel("Change in log-score increment: v13 minus v12")
        right.set_title(f"{chr(66+i*2)}  Change in incremental information", loc="left", fontweight="bold", pad=28)
        right.text(0, 1.045, "Positive values mean a larger v13 increment", transform=right.transAxes,
                   fontsize=9, color="#555555")
    handles = [Line2D([], [], marker="o", color="none", markerfacecolor="#777777", markeredgecolor="white", markersize=6,
                      label="Individual original forest"),
               Line2D([], [], marker="D", color="none", markerfacecolor="#777777", markeredgecolor="#333333", markersize=6,
                      label="Equal-forest mean"),
               Line2D([], [], color="#777777", linewidth=2, label="Descriptive 95% paired forest bootstrap interval")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(.07, .063), ncol=3, frameon=False, fontsize=8.6)
    fig.text(.075, .041, "The 18 added-forest rows and newly supported BDFFP genus targets are excluded from these matched comparisons.",
             fontsize=8.7, color="#555555")
    fig.text(.075, .022, "Retrospective prediction changes; descriptive intervals do not establish independent validation or causal ecological effects.",
             fontsize=8.7, color="#555555")
    return save_figure(fig, out, "bat_vertical_v13_matched_targets", "BatVerticalDB v13 matched original targets")


def added_figure(summary, out):
    expansion = summary["expansion_evaluation"]
    forests = expansion["added_forest_ids"]
    require(len(forests) == 4, "Expected four added forests")
    fig, axes = plt.subplots(3, 1, figsize=(11.3, 10.5))
    fig.subplots_adjust(left=.10, right=.96, top=.835, bottom=.16, hspace=.6)
    fig.suptitle("Additional forest targets: descriptive prediction results", x=.075, y=.974,
                 ha="left", fontsize=15.5, fontweight="bold")
    fig.text(.075, .937, "18 archival pairs in four forests | Count threshold and source gates retained", fontsize=10.7)
    fig.text(.075, .906, "Previously exposed records; these forests are additional to the v12 cohort, not independently new data.",
             fontsize=9.4, color="#555555")
    for i, mode in enumerate(MODES):
        info, ax = expansion["added_forests"][mode], axes[i]
        require(info["test_rows"] == 18 and info["landscapes"] == forests, "Added-forest denominator changed")
        contrasts = {r["name"]: r for r in info["comparisons"]}
        ax.grid(axis="y", color="#e8e8e8", linewidth=.65)
        ax.set_axisbelow(True)
        ax.axhline(0, color="#6B6B6B", linestyle=(0, (3, 3)), linewidth=.85)
        for j, (name, _, color) in enumerate(PRIMARY):
            contrast = contrasts[name]
            by_forest = {r["landscape_id"]: r["logscore_gain"] for r in contrast["per_landscape"]}
            values = np.array([by_forest[f] for f in forests])
            shift = -.11 if j == 0 else .11
            ax.scatter(np.arange(4) + shift, values, color=color, s=45, edgecolors="white", linewidths=.45, zorder=3)
            stats = contrast["logscore_gain"]
            lo, hi = stats["descriptive_paired_bootstrap_lower_95"], stats["descriptive_paired_bootstrap_upper_95"]
            require(abs(values.mean() - stats["mean"]) < 1e-11, "Added-forest aggregate differs")
            ax.vlines(4.5 + shift, lo, hi, color=color, linewidth=2.1)
            ax.scatter(4.5 + shift, stats["mean"], color=color, marker="D", s=57, edgecolors="#333333", linewidths=.5, zorder=4)
        ax.axvline(3.75, color="#dddddd", linewidth=.8)
        ax.set_xticks([0, 1, 2, 3, 4.5], [f.replace("_", " ") for f in forests] + ["Equal-forest\nmean and 95% interval"])
        ax.set_xlim(-.4, 5.1)
        ax.set_ylabel("Predictive log-score gain")
        ax.set_title(f"{chr(65+i)}  {MODE_LABELS[mode]}", loc="left", fontweight="bold", pad=12)
        ax.margins(y=.23)
    handles = [Line2D([], [], marker="o", color="none", markerfacecolor=color, markeredgecolor="white", markersize=7,
                      label=label.replace("\n", ": ")) for _, label, color in PRIMARY]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(.07, .068), ncol=2, frameon=False, fontsize=9.2)
    fig.text(.075, .044, "Each new-model holdout excludes the target forest and all its rows; strict modes also purge the entire focal-panel taxon set.",
             fontsize=8.7, color="#555555")
    fig.text(.075, .022, "The mean interval resamples only four forests and is descriptive. Newly supported old BDFFP targets are reported separately.",
             fontsize=8.7, color="#555555")
    return save_figure(fig, out, "bat_vertical_v13_added_forests", "BatVerticalDB v13 additional forest targets")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--readback-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path)
    args = parser.parse_args()
    root = args.readback_dir.resolve()
    out = args.out_dir.resolve() if args.out_dir else root / "figures"
    summary = json.loads((root / "summary.json").read_text())
    receipt = json.loads((root / "scoring_receipt.json").read_text())
    require(summary["models"] == list(MODELS), "Wrong model roster")
    require(summary["status"] == "COMPLETE_DEVELOPMENT_FIT_AND_RETROSPECTIVE_CV", "Comparison is incomplete")
    source_tables = ("summary.json", "per_landscape_scores.csv", "model_comparison.csv",
                     "matched_model_changes.csv", "matched_contrast_changes.csv", "matched_per_landscape_changes.csv",
                     "target_group_comparisons.csv", "target_group_per_landscape_comparisons.csv")
    for name in source_tables:
        require(sha(root / name) == receipt["outputs"][name], "Scorer output changed: " + name)
    scores = read_csv(root / "per_landscape_scores.csv")
    mode_data = {}
    for mode in MODES:
        info = summary["retrospective_cv"][mode]
        require(info["complete"] is True and info["aggregate_scores_released"] is True,
                "An incomplete holdout mode cannot be plotted as complete")
        forests = info["landscapes"]
        lookup = {(r["model"], r["landscape_id"]): r for r in scores if r["mode"] == mode}
        require(set(lookup) == {(m, f) for m in MODELS for f in forests}, "Missing model/forest scores")
        require(len([r for r in scores if r["mode"] == mode]) == len(lookup), "Duplicate model/forest scores")
        errors = np.array([[float(lookup[m, f]["absolute_fraction_error"]) for f in forests] for m in MODELS])
        require(np.isfinite(errors).all() and ((errors >= 0) & (errors <= 1)).all(), "Invalid MAE")
        for i, model in enumerate(MODELS):
            require(abs(errors[i].mean() - info["model_scores"][model]["absolute_fraction_error"]) < 1e-11,
                    "MAE aggregation differs from scoring output")
        comparisons = {c["name"]: c for c in info["comparisons"]}
        require(set(comparisons) == {"diet_beyond_traits", "traits_beyond_diet", "traits_without_diet", "diet_without_traits"},
                "Expected fixed contrast roster")
        for name, _, _ in PRIMARY:
            c = comparisons[name]
            require(c["role"] == "primary", "Primary contrast classification changed")
            direct = np.array([float(lookup[c["added_model"], f]["log_predictive_density"])
                               - float(lookup[c["previous_model"], f]["log_predictive_density"]) for f in forests])
            require(abs(direct.mean() - c["logscore_gain"]["mean"]) < 1e-11,
                    "Predictive increment differs from raw forest scores")
        mode_data[mode] = (info, forests, errors, comparisons)
    style()
    fig, axes = plt.subplots(3, 2, figsize=(12.0, 10.7),
                             gridspec_kw={"width_ratios": [1.0, 1.17]})
    fig.subplots_adjust(left=.075, right=.975, bottom=.145, top=.825, hspace=.67, wspace=.48)
    fig.suptitle("Trait and diet prediction across the expanded forest cohort", x=.075, y=.974,
                 ha="left", fontsize=16, fontweight="bold")
    fig.text(.075, .935, "BatVerticalDB v13 | 109 pairs / 13 forests | Common rows and folds for B, T, D and TD", fontsize=10.8)
    fig.text(.075, .904, "Count threshold and source gates retained; unused GEDI-availability filter removed.",
             fontsize=9.6, color="#555555")
    for row_i, mode in enumerate(MODES):
        info, forests, errors, contrasts = mode_data[mode]
        left, right = axes[row_i]
        jitter = np.linspace(-.13, .13, len(forests))
        left.grid(axis="y", color="#e8e8e8", linewidth=.65)
        left.set_axisbelow(True)
        means = errors.mean(axis=1) * 100
        for i, model in enumerate(MODELS):
            left.scatter(i + jitter, errors[i] * 100, color=COLORS[model], alpha=.45,
                         s=27, linewidths=.35, edgecolors="white", zorder=2)
            left.scatter(i, means[i], color=COLORS[model], marker="D", s=58,
                         edgecolors="#333333", linewidths=.55, zorder=4)
            left.annotate(f"{means[i]:.1f}", (i, means[i]), xytext=(0, 8), textcoords="offset points",
                          ha="center", fontsize=9.2, zorder=5,
                          bbox={"facecolor": "white", "edgecolor": "none", "alpha": .88, "pad": .5})
        left.set_xticks(range(4), MODEL_LABELS)
        left.set_xlim(-.46, 3.46)
        left.set_ylim(0, max(10, float(errors.max()) * 115))
        left.set_ylabel("MAE (percentage points)")
        left.set_title(f"{chr(65 + row_i * 2)}  {MODE_LABELS[mode]}", loc="left", fontweight="bold", pad=28)
        left.text(0, 1.045, f"{len(forests)} forests · {info['expected_supported_test_rows']} pairs · "
                  f"{info['expected_supported_panel_folds']} panels", transform=left.transAxes,
                  fontsize=9, color="#555555")
        right.set_axisbelow(True)
        right.grid(axis="x", color="#e8e8e8", linewidth=.65)
        right.axvline(0, color="#6B6B6B", linestyle=(0, (3, 3)), linewidth=.85)
        for y, (name, label, color) in enumerate(PRIMARY):
            c = contrasts[name]
            stats = c["logscore_gain"]
            values = np.array([p["logscore_gain"] for p in c["per_landscape"]])
            mean = stats["mean"]
            lo, hi = (stats[k] for k in ("descriptive_paired_bootstrap_lower_95", "descriptive_paired_bootstrap_upper_95"))
            require(np.isfinite([mean, lo, hi]).all() and lo <= mean <= hi, "Invalid descriptive interval")
            right.scatter(values, y + jitter, color=color, alpha=.5, s=27,
                          edgecolors="white", linewidths=.35, zorder=2)
            right.hlines(y, lo, hi, color=color, linewidth=2.2, zorder=3)
            right.scatter(mean, y, color=color, marker="D", s=57, edgecolors="#333333", linewidths=.55, zorder=4)
            right.annotate(f"{mean:+.3f}  [{lo:+.3f}, {hi:+.3f}]", (mean, y), xytext=(0, -19),
                           textcoords="offset points", ha="center", fontsize=8.8,
                           bbox={"facecolor": "white", "edgecolor": "none", "alpha": .9, "pad": .5})
        right.set_yticks(range(2), [label for _, label, _ in PRIMARY])
        right.set_ylim(-.38, 1.57)
        right.invert_yaxis()
        right.margins(x=.18)
        right.set_xlabel("Predictive log-score gain (higher is better)")
        right.set_title(f"{chr(66 + row_i * 2)}  Added predictive information", loc="left", fontweight="bold", pad=28)
        right.text(0, 1.045, "Positive values favor the added information", transform=right.transAxes,
                   fontsize=9, color="#555555")
    handles = [Line2D([], [], marker="o", color="none", markerfacecolor="#7A7A7A", markeredgecolor="white", markersize=6, label="Individual forest"),
               Line2D([], [], marker="D", color="none", markerfacecolor="#7A7A7A", markeredgecolor="#333333", markersize=6, label="Equal-forest mean"),
               Line2D([], [], color="#7A7A7A", linewidth=2, label="Descriptive 95% paired forest bootstrap interval")]
    fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(.07, .071), ncol=3, frameon=False, fontsize=8.8)
    fig.text(.075, .044, "Recorded upper/lower capture allocation; retrospective evaluation. Diet is a source-coded plant fraction.",
             fontsize=8.7, color="#555555")
    fig.text(.075, .024, "Modes cover different forests and taxa. Intervals do not establish independent confirmation or causal effects.",
             fontsize=8.7, color="#555555")
    out.mkdir(parents=True, exist_ok=True)
    files = []
    for suffix in ("png", "pdf"):
        path = out / ("bat_vertical_v13_expanded_cohort." + suffix)
        options = {"dpi": 320} if suffix == "png" else {"metadata": {"Title": "BatVerticalDB v13 trait and diet prediction",
                   "Subject": "Retrospective recorded-capture model comparison", "Creator": "plot_expansion.py", "CreationDate": None, "ModDate": None}}
        fig.savefig(path, **options)
        files.append(dict(name=path.name, path=str(path), bytes=path.stat().st_size, sha256=sha(path)))
    plt.close(fig)
    files.extend(matched_figure(summary, out))
    files.extend(added_figure(summary, out))
    record = dict(status="COMPLETE_FIGURE_FROM_RELEASED_SCORING_OUTPUTS", plotter_sha256=sha(Path(__file__)),
                  source_hashes={name: sha(root / name) for name in ("scoring_receipt.json", *source_tables)},
                  modes=list(MODES), models=list(MODELS), figures=files, model_fitted=False,
                  interval_interpretation="Descriptive paired forest resampling; not independent confirmation")
    (out / "figure_receipt.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    print(json.dumps(dict(status=record["status"], figures=[f["name"] for f in files])))


if __name__ == "__main__":
    main()
