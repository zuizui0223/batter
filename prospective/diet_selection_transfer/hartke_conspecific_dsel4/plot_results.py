#!/usr/bin/env python3
"""Plot completed DSEL4 summaries; no model fitting or new statistical tests.

Example:
    python plot_results.py --results results --output figures
Requires Python 3, NumPy and Matplotlib. Inputs are the three existing files
colony_scores.tsv, summary_scores.tsv and result.json. SVG text stays editable.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MultipleLocator
import numpy as np


MODELS = ["SELF", "SAME", "OTHER", "SPECIES_POOL", "GLOBAL_POOL", "LAST", "U"]
MODEL_LABELS = [
    "SELF\nOwn colony", "SAME\nOther conspecific colony",
    "OTHER\nHeterospecific donors", "SPECIES_POOL\nBoth conspecific colonies",
    "GLOBAL_POOL\nAll four colonies", "LAST\nPrevious own round",
    "U\nUniform distribution",
]
COLONIES = ["BE", "FL", "NP", "WI"]
COLORS = {"BE": "#56B4E9", "FL": "#0072B2", "NP": "#E69F00", "WI": "#D55E00"}
MARKERS = {"BE": "o", "FL": "s", "NP": "^", "WI": "v"}
CONTRASTS = [
    ("SELF", "SAME", "SELF vs SAME", "#6B4C9A", "o", -0.15),
    ("SAME", "OTHER", "SAME vs OTHER", "#007F78", "s", 0.15),
]
STEM = "batter_dsel4_prediction_comparison"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def primary_rows(path: Path) -> list[dict]:
    with path.open(newline="") as stream:
        return [row for row in csv.DictReader(stream, delimiter="\t")
                if row["setting"] == "primary"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path(__file__).parent / "results")
    parser.add_argument("--output", type=Path, default=Path(__file__).parent / "figures")
    parser.add_argument("--dpi", type=int, default=240)
    args = parser.parse_args()
    paths = {name: args.results / name for name in
             ["colony_scores.tsv", "summary_scores.tsv", "result.json"]}
    colony_rows = primary_rows(paths["colony_scores.tsv"])
    summary_rows = primary_rows(paths["summary_scores.tsv"])
    result = json.loads(paths["result.json"].read_text())
    h2 = {(row["colony"], row["model"]): float(row["H2"]) for row in colony_rows}
    means = {row["model"]: float(row["H2"]) for row in summary_rows}
    if set(h2) != {(c, m) for c in COLONIES for m in MODELS} or set(means) != set(MODELS):
        raise ValueError("The primary summaries must contain exactly four colonies and seven models.")
    if len(colony_rows) != 28 or len(summary_rows) != 7:
        raise ValueError("Duplicate primary summary rows are not allowed.")
    contrast_rows = {(row["model"], row["comparator"]): row
                     for row in result["primary_contrasts"]}
    support = result["primary_support"]

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 11,
        "axes.labelsize": 11.5, "axes.labelcolor": "#262D35",
        "text.color": "#202831", "xtick.color": "#46515D", "ytick.color": "#26323D",
        "axes.edgecolor": "#9BA5AE", "axes.linewidth": 0.7,
        "svg.fonttype": "none", "svg.hashsalt": "DSEL4-frozen-primary-20261214",
        "savefig.facecolor": "white", "figure.facecolor": "white",
    })
    fig = plt.figure(figsize=(16, 9.5))
    ax_a = fig.add_axes([0.135, 0.295, 0.395, 0.465])
    ax_b = fig.add_axes([0.655, 0.295, 0.300, 0.465])
    fig.text(0.055, 0.955, "Dietary transfer within and across species", fontsize=22, weight="bold")
    fig.text(0.055, 0.915,
             "DSEL4  |  Primary Hellinger-loss comparison  |  4 colonies · 2 species · 8 target contexts",
             fontsize=12, color="#4B5967")
    fig.text(0.055, 0.855, "A", fontsize=16, weight="bold")
    fig.text(0.080, 0.855, "Prediction error for seven fixed models", fontsize=14, weight="bold")
    fig.text(0.605, 0.855, "B", fontsize=16, weight="bold")
    fig.text(0.630, 0.855, "Planned contrasts by colony", fontsize=14, weight="bold")

    # Four slightly displaced colony points per model; a black diamond is the mean.
    rows = np.arange(len(MODELS))
    for y in rows[::2]:
        ax_a.axhspan(y - 0.47, y + 0.47, color="#F4F6F8", zorder=0)
    for colony, offset in zip(COLONIES, [-0.23, -0.09, 0.09, 0.23]):
        ax_a.scatter([h2[colony, m] for m in MODELS], rows + offset,
                     color=COLORS[colony], marker=MARKERS[colony], s=55,
                     edgecolor="white", linewidth=0.6, zorder=3)
    ax_a.scatter([means[m] for m in MODELS], rows, marker="D", color="#16232F",
                 edgecolor="white", linewidth=0.8, s=84, zorder=4)
    for y, model in enumerate(MODELS):
        ax_a.text(1.045, y, f"{means[model]:.3f}", transform=ax_a.get_yaxis_transform(),
                  va="center", ha="left", fontsize=11, weight="bold")
    ax_a.text(1.045, -0.67, "Mean", transform=ax_a.get_yaxis_transform(),
              ha="left", fontsize=10, color="#55616C")
    ax_a.set(yticks=rows, yticklabels=MODEL_LABELS, ylim=(6.6, -0.7), xlim=(0, 0.90))
    ax_a.set_xlabel(r"Squared Hellinger loss, $H^2$  (lower is better)", labelpad=12)
    ax_a.xaxis.set_major_locator(MultipleLocator(0.1))
    ax_a.tick_params(axis="y", length=0, labelsize=10.5, pad=12)
    ax_a.grid(axis="x", color="#DCE2E7", linewidth=0.7, zorder=0)
    handles_a = [Line2D([], [], color=COLORS[c], marker=MARKERS[c], linestyle="None",
                         markersize=6.5, label=c) for c in COLONIES]
    handles_a.append(Line2D([], [], color="#16232F", marker="D", linestyle="None",
                           markersize=7, label="Overall mean"))
    fig.legend(handles=handles_a, loc="upper left", bbox_to_anchor=(0.130, 0.820),
               ncol=5, frameon=False, columnspacing=1.0, handletextpad=0.35, fontsize=10.4)

    # All contrasts are arithmetic differences between the existing summary values.
    y_positions = [0, 1, 2, 3, 4.35]
    ax_b.axhspan(1.57, 2.43, color="#FFF2EE", zorder=0)
    ax_b.axhline(3.70, color="#ABB4BD", linewidth=0.8)
    ax_b.axvline(0, color="#596572", linestyle=(0, (4, 3)), linewidth=1.25, zorder=1)
    plot_contrasts = []
    for focal, comparator, label, color, marker, offset in CONTRASTS:
        gains = [h2[c, comparator] - h2[c, focal] for c in COLONIES]
        gains.append(means[comparator] - means[focal])
        for i, (y, gain) in enumerate(zip(y_positions, gains)):
            yy = y + offset
            ax_b.plot([0, gain], [yy, yy], color=color, alpha=0.55,
                      linewidth=2.2 if i < 4 else 3.0, zorder=2)
            ax_b.scatter(gain, yy, color=color, marker=marker,
                         s=58 if i < 4 else 86, edgecolor="white", linewidth=0.6, zorder=3)
            ax_b.text(gain + (0.004 if gain >= 0 else -0.004), yy, f"{gain:+.3f}",
                      va="center", ha="left" if gain >= 0 else "right",
                      fontsize=10.3, color=color, weight="bold" if i == 4 else "normal")
            plot_contrasts.append({"colony": COLONIES[i] if i < 4 else "Overall",
                                   "focal": focal, "comparator": comparator, "H2_gain": gain})
    ax_b.text(0.007, 1.85, "NP reversal: SELF is worse", va="center", fontsize=9.4,
              color="#963F2A", weight="bold")
    ax_b.set(yticks=y_positions, yticklabels=COLONIES + ["Overall"],
             ylim=(4.92, -0.65), xlim=(-0.043, 0.146))
    ax_b.set_xlabel(r"Absolute $H^2$ gain (comparator − focal; loss units)", labelpad=12, fontsize=10.8)
    ax_b.xaxis.set_major_locator(MultipleLocator(0.025))
    ax_b.xaxis.set_major_formatter(FuncFormatter(lambda x, _: "0" if abs(x) < 1e-12 else f"{x:+.3f}"))
    ax_b.tick_params(axis="y", length=0, pad=11, labelsize=12)
    ax_b.tick_params(axis="x", labelsize=9.5)
    ax_b.grid(axis="x", color="#E1E6EB", linewidth=0.65, zorder=0)
    handles_b = [Line2D([], [], color=color, marker=marker, linewidth=2, markersize=6,
                         label=label) for _, _, label, color, marker, _ in CONTRASTS]
    fig.legend(handles=handles_b, loc="upper left", bbox_to_anchor=(0.645, 0.820),
               ncol=2, frameon=False, columnspacing=1.25, handletextpad=0.5, fontsize=10.5)
    ax_b.text(0.5, 1.025, "Positive values favor the first model", transform=ax_b.transAxes,
              ha="center", fontsize=10, color="#55616C")
    for ax in [ax_a, ax_b]:
        ax.set_axisbelow(True)
        ax.spines[["top", "right", "left"]].set_visible(False)

    local = contrast_rows["SELF", "SAME"]
    transfer = contrast_rows["SAME", "OTHER"]
    gain_note = (
        f"Overall absolute H² gain: SELF vs SAME {local['H2_gain']:+.4f} "
        f"({local['H2_colony_wins']}/4 colony means improve);  "
        f"SAME vs OTHER {transfer['H2_gain']:+.4f} "
        f"({transfer['H2_colony_wins']}/4 colony means improve)."
    )
    notes = [
        (0.204, gain_note, 11.5, "bold", "#26323D"),
        (0.160, f"Primary data: {support['n_categories']} family categories; "
         f"{support['n_common_positive_EP']} single-pellet samples (EP) across "
         f"{support['n_common_contexts']} colony–round contexts; "
         f"{support['n_scored_contexts']} targets in rounds 6–7 "
         f"({support['n_target_selected_samples']} EP).", 10.6, "normal", "#4B5967"),
        (0.130, "Training: rounds 3–5 → round 6; rounds 3–6 → round 7. "
         "Colony points average two target losses; overall means weight colonies equally.",
         10.6, "normal", "#4B5967"),
        (0.100, "BE / FL: Plecotus austriacus; NP / WI: Plecotus auritus. "
         "SAME uses one conspecific donor; OTHER averages two heterospecific donors.",
         10.6, "normal", "#4B5967"),
        (0.061, "Retrospective comparison using the same source data; 4 colonies and 2 species. "
         "No confidence intervals; no causal species or vertical-mechanism inference.",
         10.7, "bold", "#26323D"),
        (0.028, "Source: Hartke et al., Zenodo 10.5281/zenodo.17831245. "
         "Primary setting: ε = 0.02; diet history only; existing outputs plotted without refitting.",
         9.6, "normal", "#687581"),
    ]
    for y, note, size, weight, color in notes:
        fig.text(0.055, y, note, fontsize=size, weight=weight, color=color)

    args.output.mkdir(parents=True, exist_ok=True)
    metadata = {"Title": "DSEL4: Dietary transfer within and across species",
                "Description": "Frozen primary retrospective comparison; source summary values only."}
    png = args.output / f"{STEM}.png"
    svg = args.output / f"{STEM}.svg"
    fig.savefig(png, dpi=args.dpi, metadata={"Title": metadata["Title"]})
    fig.savefig(svg, metadata={**metadata, "Date": None})
    plt.close(fig)
    receipt = {
        "figure": STEM, "setting": "primary", "script_sha256": sha256(Path(__file__)),
        "protocol_commit": result["protocol_commit"],
        "analysis_code_sha256": result["executed_code_sha256"],
        "inputs": {name: {"path": str(path.resolve()), "sha256": sha256(path)}
                   for name, path in paths.items()},
        "outputs": {path.name: {"bytes": path.stat().st_size, "sha256": sha256(path)}
                    for path in [png, svg]},
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "matplotlib": matplotlib.__version__},
        "size_inches": [16, 9.5], "png_dpi": args.dpi,
        "panel_A_x_limits": [0, 0.90], "panel_B_x_limits": [-0.043, 0.146],
        "contrast_definition": "comparator H2 minus focal H2 in absolute loss units, not a percentage; positive favors focal",
        "points": "two target losses averaged within colony; overall equals mean of four colonies",
        "primary_support": support, "plotted_contrasts": plot_contrasts,
        "new_fits_or_statistical_tests": False,
    }
    receipt_path = args.output / f"{STEM}_receipt.json"
    receipt_path.write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({"png": str(png), "svg": str(svg), "receipt": str(receipt_path)}, indent=2))


if __name__ == "__main__":
    main()
