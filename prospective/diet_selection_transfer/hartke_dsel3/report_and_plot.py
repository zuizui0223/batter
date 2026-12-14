#!/usr/bin/env python3
"""Plot frozen DSEL3 results, recomputing summaries from context-level losses.

This reporting script does not fit models, filter observations, or select
settings. The plotted setting is the prospectively specified primary analysis.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
import numpy as np
import pandas as pd


MODEL_ORDER = ["U", "A", "D", "H", "L", "M", "S", "S0", "P"]
MODEL_LABELS = {
    "U": "U   Uniform",
    "A": "A   Current resources",
    "D": "D   Mean diet history",
    "H": "H   Hellinger diet history",
    "L": "L   Last observed diet",
    "M": "M   Equal resource + diet mixture",
    "S": "S   Current resources × learned correction",
    "S0": "S0   Past resources × learned correction",
    "P": "P   Other-colony diet history",
}
COLONIES = ["BE", "FL", "NP"]
COLONY_COLORS = {"BE": "#087F8C", "FL": "#C78017", "NP": "#7955A0"}
COLONY_MARKERS = {"BE": "o", "FL": "s", "NP": "^"}


def file_sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    scores_path = args.results / "scores.tsv"
    summary_path = args.results / "summary_scores.tsv"
    scores = pd.read_csv(scores_path, sep="\t")
    reference = pd.read_csv(summary_path, sep="\t")
    # Equal rounds within colony, followed by equal colonies. No pooled
    # eight-context mean, because BE has two targets and FL/NP each have three.
    colony = scores.groupby(["setting", "colony", "model"], sort=True)[["H2", "TV"]].mean()
    aggregate = colony.groupby(["setting", "model"])[["H2", "TV"]].mean()
    expected = reference.set_index(["setting", "model"])[["H2", "TV"]].sort_index()
    assert aggregate.index.equals(expected.index)
    errors = (aggregate - expected).abs()
    max_errors = {metric: float(errors[metric].max()) for metric in ["H2", "TV"]}
    assert max(max_errors.values()) < 1e-12, max_errors
    aggregate.reset_index().to_csv(args.output / "aggregation_recomputed.tsv", sep="\t", index=False, float_format="%.17g")

    primary = colony.loc["primary"]
    means = aggregate.loc["primary"]
    primary_scores = scores[scores.setting == "primary"]
    n_rounds = primary_scores.groupby("colony").test_round.nunique().to_dict()
    assert n_rounds == {"BE": 2, "FL": 3, "NP": 3}
    assert primary_scores.n_categories.unique().tolist() == [335]

    reductions = []
    for col in COLONIES:
        for model, comparator in [("H", "P"), ("S", "S0")]:
            ml = float(primary.loc[(col, model), "H2"])
            bl = float(primary.loc[(col, comparator), "H2"])
            reductions.append({"setting": "primary", "colony": col, "model": model, "comparator": comparator,
                               "n_future_contexts": n_rounds[col], "H2_model": ml, "H2_comparator": bl,
                               "absolute_error_reduction": bl - ml,
                               "relative_error_reduction_percent": 100.0 * (bl - ml) / bl})
    reduction_df = pd.DataFrame(reductions)
    reduction_path = args.output / "colony_relative_error_reductions.tsv"
    reduction_df.to_csv(reduction_path, sep="\t", index=False, float_format="%.17g")

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 11, "axes.labelsize": 11.5,
        "axes.titlesize": 13, "axes.titleweight": "bold", "xtick.labelsize": 10.5,
        "ytick.labelsize": 11, "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.7, "axes.edgecolor": "#777777", "svg.fonttype": "none",
        "savefig.facecolor": "white", "figure.facecolor": "white",
    })
    fig = plt.figure(figsize=(16, 7.9))
    grid = fig.add_gridspec(1, 2, left=0.255, right=0.977, top=0.81, bottom=0.255,
                            width_ratios=[1.45, 1.0], wspace=0.38)
    ax_a, ax_b = fig.add_subplot(grid[0]), fig.add_subplot(grid[1])

    # A: each colored marker is a colony mean; the black diamond is the
    # equal-colony mean. No confidence intervals or independent-replicate bars.
    y_values = np.arange(len(MODEL_ORDER))
    y_offsets = {"BE": -0.14, "FL": 0.0, "NP": 0.14}
    for col in COLONIES:
        values = [float(primary.loc[(col, model), "H2"]) for model in MODEL_ORDER]
        ax_a.scatter(values, y_values + y_offsets[col], s=46, c=COLONY_COLORS[col],
                     marker=COLONY_MARKERS[col], alpha=0.95, edgecolors="white", linewidths=0.6, zorder=3)
    mean_values = [float(means.loc[model, "H2"]) for model in MODEL_ORDER]
    ax_a.scatter(mean_values, y_values, s=35, color="#171717", marker="D", edgecolors="white", linewidths=0.5, zorder=4)
    for y, value in zip(y_values, mean_values):
        ax_a.text(0.965, y, f"{value:.3f}", ha="right", va="center", fontsize=10.5, color="#333333")
    ax_a.text(0.965, -0.76, "Mean", ha="right", va="bottom", fontsize=10, color="#555555")
    ax_a.set_yticks(y_values, [MODEL_LABELS[model] for model in MODEL_ORDER])
    ax_a.set_ylim(len(MODEL_ORDER) - 0.48, -0.68)
    ax_a.set_xlim(0, 0.99)
    ax_a.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax_a.grid(axis="x", color="#E5E5E5", linewidth=0.7, zorder=0)
    ax_a.tick_params(axis="y", length=0, pad=11)
    ax_a.spines["left"].set_visible(False)
    ax_a.set_xlabel("Squared Hellinger error  (lower is better)", labelpad=10)
    ax_a.set_title("A   Prediction error", loc="left", pad=24)
    for tick, model in zip(ax_a.get_yticklabels(), MODEL_ORDER):
        if model in ["H", "S", "S0"]:
            tick.set_fontweight("bold")

    # B: positive values mean the first model lowers the comparator's error.
    contrast_style = {
        "H": {"comparator": "P", "color": "#1665A0", "marker": "o", "offset": -0.15,
              "label": "H vs P: own vs other-colony history"},
        "S": {"comparator": "S0", "color": "#B35538", "marker": "s", "offset": 0.15,
              "label": "S vs S0: current vs past resources"},
    }
    for model, style in contrast_style.items():
        subset = reduction_df[reduction_df.model == model].set_index("colony")
        for y, col in enumerate(COLONIES):
            value = float(subset.loc[col, "relative_error_reduction_percent"])
            ypos = y + style["offset"]
            ax_b.scatter([value], [ypos], s=72, marker=style["marker"], color=style["color"],
                         edgecolors="white", linewidths=0.8, zorder=3)
            # Place labels away from zero, leaving marker and axis unobscured.
            shift = 1.4 if value >= 0 else -1.4
            ax_b.text(value + shift, ypos, f"{value:+.1f}%", ha="left" if value >= 0 else "right",
                      va="center", color=style["color"], fontsize=11, fontweight="medium")
    ax_b.axvline(0, color="#525252", linewidth=1.1, zorder=1)
    ax_b.set_xlim(-30, 34)
    ax_b.set_ylim(2.6, -0.6)
    ax_b.set_yticks(range(3), [f"{col}  ({n_rounds[col]} rounds)" for col in COLONIES])
    ax_b.xaxis.set_major_locator(MultipleLocator(10))
    ax_b.grid(axis="x", color="#E5E5E5", linewidth=0.7, zorder=0)
    ax_b.tick_params(axis="y", length=0, pad=9)
    ax_b.spines["left"].set_visible(False)
    ax_b.set_xlabel("Error reduction relative to comparator (%)", labelpad=10)
    ax_b.set_title("B   Colony-level error reductions", loc="left", pad=24)
    ax_b.text(0.5, -0.205, "Positive values indicate lower prediction error.", transform=ax_b.transAxes,
              ha="center", va="top", fontsize=10, color="#555555")

    legend_a = [Line2D([], [], color=COLONY_COLORS[col], marker=COLONY_MARKERS[col], linestyle="None",
                       markersize=6.5, label=col) for col in COLONIES]
    legend_a.append(Line2D([], [], color="#171717", marker="D", linestyle="None", markersize=5.5, label="Equal-colony mean"))
    ax_a.legend(handles=legend_a, loc="upper left", bbox_to_anchor=(-0.01, -0.205), ncol=4,
                frameon=False, fontsize=10, handletextpad=0.4, columnspacing=1.2, borderaxespad=0)
    legend_b = [Line2D([], [], color=style["color"], marker=style["marker"], linestyle="None",
                       markersize=6.5, label=style["label"]) for style in contrast_style.values()]
    ax_b.legend(handles=legend_b, loc="upper left", bbox_to_anchor=(-0.04, 1.02), frameon=False,
                fontsize=9.3, handletextpad=0.5, borderaxespad=0)

    fig.text(0.03, 0.948, "Plecotus: dietary history and contemporaneous resource information",
             fontsize=18, weight="bold", color="#172832", ha="left", va="top")
    fig.text(0.03, 0.900, "Future-round diet prediction, conditional on insect traps collected in the same interval",
             fontsize=12.5, color="#47525A", ha="left", va="top")
    fig.text(0.03, 0.091,
             "Primary analysis: 3 colonies · 8 future colony-rounds · 335 families. Taxon detections are not prey abundance or biomass.",
             fontsize=10.5, color="#444444", ha="left", va="top")
    fig.text(0.03, 0.055,
             "Means weight rounds equally within colonies, then colonies equally. Dots show colony means; no confidence intervals are displayed.",
             fontsize=10.5, color="#444444", ha="left", va="top")

    image_paths = [args.output / "batter_dsel3_prediction_comparison.png", args.output / "batter_dsel3_prediction_comparison.svg"]
    for path in image_paths:
        fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)
    receipt = {
        "generated_utc": datetime.now(timezone.utc).isoformat(), "script_sha256": file_sha(Path(__file__)),
        "scores_sha256": file_sha(scores_path), "summary_sha256": file_sha(summary_path),
        "n_context_model_scores": len(scores), "n_recomputed_summaries": len(aggregate),
        "max_absolute_difference_from_saved_summary": max_errors,
        "primary_colonies": COLONIES, "primary_future_contexts": sum(n_rounds.values()), "primary_families": 335,
        "aggregation": "mean over rounds within colony, then equal mean across colonies",
        "refitted_models": False, "new_outcome_tests": False,
        "outputs": [{"name": p.name, "bytes": p.stat().st_size, "sha256": file_sha(p)} for p in image_paths + [reduction_path]],
    }
    (args.output / "plot_aggregation_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(receipt, indent=2))
    print(reduction_df.to_string(index=False))


if __name__ == "__main__":
    main()
