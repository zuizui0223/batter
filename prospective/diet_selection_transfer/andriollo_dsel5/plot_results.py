#!/usr/bin/env python3
"""Draw the completed DSEL5 primary results; no fits or statistical tests.

python plot_results.py --results /path/to/dsel5_results --output /path/to/figures
Only saved summary tables are read. SVG text is editable.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, MultipleLocator
import pandas as pd

STEM = "batter_dsel5_external_transfer"
MODELS = ["MATCHED", "POOL", "SWAPPED", "U"]
LABELS = ["MATCHED\nCorrect species", "POOL\nBoth species", "SWAPPED\nOther species", "U\nUniform distribution"]
SPECIES = ["Plecotus auritus", "Plecotus austriacus"]
COLORS = {SPECIES[0]: "#0072B2", SPECIES[1]: "#D55E00"}
MARKERS = {SPECIES[0]: "o", SPECIES[1]: "^"}
ROOSTS = ["Collex", "Hermance", "Butin", "Choulex", "Presinge", "Sappey", "Satigny"]
Y = [0, 1, 3, 4, 5, 6, 7]
CONTRASTS = [("POOL", "MATCHED vs POOL", "#6B4C9A", "o", -0.15),
             ("SWAPPED", "MATCHED vs SWAPPED", "#007F78", "s", 0.15)]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path(__file__).parent / "results")
    parser.add_argument("--output", type=Path, default=Path(__file__).parent / "figures")
    parser.add_argument("--dpi", type=int, default=240)
    args = parser.parse_args()
    names = ["colony_scores.tsv", "species_scores.tsv", "summary_scores.tsv",
             "summary_equal_colony_descriptive.tsv", "comparisons.tsv", "result.json"]
    paths = {name: args.results / name for name in names}
    tables = {name: pd.read_csv(paths[name], sep="\t") for name in names if name.endswith(".tsv")}
    result = json.loads(paths["result.json"].read_text())
    primary = {name: frame.loc[frame.setting.eq("primary")] for name, frame in tables.items()}
    colony = primary["colony_scores.tsv"].set_index(["colony", "model"])
    species = primary["species_scores.tsv"].set_index(["species", "model"])
    overall = primary["summary_scores.tsv"].set_index("model")
    equal_roost = primary["summary_equal_colony_descriptive.tsv"].set_index("model")
    comparisons = primary["comparisons.tsv"].set_index("comparator")
    assert len(colony) == 28 and len(species) == 8 and len(overall) == 4
    support = result["primary_support"]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
        "text.color": "#202831", "axes.labelcolor": "#26323D",
        "xtick.color": "#4B5967", "ytick.color": "#26323D",
        "axes.edgecolor": "#9BA5AE", "axes.linewidth": 0.7,
        "svg.fonttype": "none", "svg.hashsalt": "DSEL5-primary-frozen-20261214",
        "figure.facecolor": "white", "savefig.facecolor": "white"})
    fig = plt.figure(figsize=(16.5, 10))
    ax_a = fig.add_axes([0.130, 0.300, 0.350, 0.485])
    ax_b = fig.add_axes([0.635, 0.300, 0.320, 0.485])
    fig.text(.055, .958, "Species matching did not beat the pooled profile", fontsize=22, weight="bold")
    fig.text(.055, .918, "DSEL5  |  External-study transfer  |  Fixed source-only predictors  |  Primary Hellinger loss",
             fontsize=12, color="#4B5967")
    fig.text(.055, .862, "A", fontsize=16, weight="bold")
    fig.text(.080, .862, "Four fixed predictors", fontsize=14, weight="bold")
    fig.text(.585, .862, "B", fontsize=16, weight="bold")
    fig.text(.610, .862, "Planned contrasts in seven target roosts", fontsize=14, weight="bold")

    for y in [0, 2]:
        ax_a.axhspan(y - .44, y + .44, color="#F3F6F8", zorder=0)
    for sp, offset in zip(SPECIES, [-.17, .17]):
        ax_a.scatter([species.loc[(sp, model), "H2"] for model in MODELS],
                     [i + offset for i in range(4)], color=COLORS[sp], marker=MARKERS[sp],
                     s=72, edgecolor="white", linewidth=.6, zorder=3)
    ax_a.scatter([overall.loc[model, "H2"] for model in MODELS], range(4),
                 color="#16232F", marker="D", s=88, edgecolor="white", linewidth=.7, zorder=4)
    for y, model in enumerate(MODELS):
        ax_a.text(1.055, y, f"{overall.loc[model, 'H2']:.3f}", transform=ax_a.get_yaxis_transform(),
                  va="center", ha="left", fontsize=11.5, weight="bold")
    ax_a.text(1.055, -.60, "Overall", transform=ax_a.get_yaxis_transform(), fontsize=10, color="#55616C")
    ax_a.set(yticks=range(4), yticklabels=LABELS, ylim=(3.55, -.65), xlim=(0, .95))
    ax_a.tick_params(axis="y", length=0, pad=12, labelsize=11)
    ax_a.xaxis.set_major_locator(MultipleLocator(.1))
    ax_a.set_xlabel(r"Squared Hellinger loss, $H^2$  (lower is better)", fontsize=11.5, labelpad=12)
    handles_a = [Line2D([], [], linestyle="None", color=COLORS[sp], marker=MARKERS[sp],
                         markersize=7, label=r"$P. " + sp.split()[1] + "$") for sp in SPECIES]
    handles_a.append(Line2D([], [], linestyle="None", color="#16232F", marker="D", markersize=7,
                           label="Species-balanced mean"))
    fig.legend(handles=handles_a, frameon=False, loc="upper left", bbox_to_anchor=(.125, .836),
               ncol=3, columnspacing=1.1, handletextpad=.35, fontsize=10.2)

    ax_b.axhspan(2.52, 7.48, color="#FFF4EF", zorder=0)
    ax_b.axvline(0, color="#596572", linestyle=(0, (4, 3)), linewidth=1.3, zorder=1)
    ax_b.axhline(1.78, color="#B1BBC4", linewidth=.8)
    plotted = []
    for comparator, label, color, marker, offset in CONTRASTS:
        for roost, y in zip(ROOSTS, Y):
            gain = float(colony.loc[(roost, comparator), "H2"] - colony.loc[(roost, "MATCHED"), "H2"])
            yy = y + offset
            ax_b.plot([0, gain], [yy, yy], color=color, alpha=.55, linewidth=2.1, zorder=2)
            ax_b.scatter(gain, yy, color=color, marker=marker, s=54, edgecolor="white", linewidth=.5, zorder=3)
            ax_b.text(gain + (.006 if gain >= 0 else -.006), yy, f"{gain:+.3f}",
                      ha="left" if gain >= 0 else "right", va="center", fontsize=9.7, color=color)
            plotted.append({"colony": roost, "focal_model": "MATCHED", "comparator": comparator, "absolute_H2_gain": gain})
    ax_b.text(-.198, -.58, r"$P. austriacus$  ·  2 roosts", fontsize=10.5, weight="bold", color="#92420C")
    ax_b.text(-.198, 2.34, r"$P. auritus$  ·  5 roosts", fontsize=10.5, weight="bold", color="#245B7E")
    ax_b.set(yticks=Y, yticklabels=ROOSTS, ylim=(7.63, -1.02), xlim=(-.205, .225))
    ax_b.tick_params(axis="y", length=0, pad=10, labelsize=11)
    ax_b.xaxis.set_major_locator(MultipleLocator(.1))
    ax_b.xaxis.set_major_formatter(FuncFormatter(lambda x, _: "0" if abs(x) < 1e-12 else f"{x:+.2f}"))
    ax_b.set_xlabel(r"Absolute $H^2$ gain (comparator − MATCHED; loss units)", fontsize=10.6, labelpad=12)
    handles_b = [Line2D([], [], color=color, marker=marker, linewidth=2, markersize=6, label=label)
                 for _, label, color, marker, _ in CONTRASTS]
    fig.legend(handles=handles_b, frameon=False, loc="upper left", bbox_to_anchor=(.625, .836),
               ncol=2, columnspacing=1.0, handletextpad=.4, fontsize=10)
    ax_b.text(.5, 1.012, "Positive values favor MATCHED", transform=ax_b.transAxes,
              ha="center", fontsize=10, color="#55616C")
    for ax in [ax_a, ax_b]:
        ax.grid(axis="x", color="#DDE3E8", linewidth=.65, zorder=0)
        ax.set_axisbelow(True)
        ax.spines[["top", "right", "left"]].set_visible(False)

    gain_pool, gain_swapped = comparisons.loc["POOL", "H2_gain"], comparisons.loc["SWAPPED", "H2_gain"]
    notes = [
        (.218, f"Primary overall: MATCHED vs POOL {gain_pool:+.4f}; MATCHED vs SWAPPED {gain_swapped:+.4f} "
         "(absolute H² gains, not percentages).", 11.7, "bold", "#26323D"),
        (.181, "Primary roost pattern: 2 austriacus improve; 5 auritus reverse. "
         "The species-level directions persist in all 9 fixed settings.", 11, "normal", "#4B5967"),
        (.146, "Primary weights: equal dates within roost → equal roosts within species → equal weights for both species. "
         "Descriptive means; no confidence intervals.", 10.5, "normal", "#4B5967"),
        (.113, f"Weighting boundary: equal-roost means reverse MATCHED vs SWAPPED "
         f"({equal_roost.loc['MATCHED', 'H2']:.4f} vs {equal_roost.loc['SWAPPED', 'H2']:.4f}); "
         "the primary species weights were fixed before scoring.", 10.5, "normal", "#4B5967"),
        (.080, f"Training: {support['n_source_EP']} German single-pellet samples / {support['n_source_contexts']} contexts (2022). "
         f"Evaluation: {support['n_target_samples']} community pools / {support['n_target_colonies']} roosts / 2 species "
         "in the Geneva region (2015).", 10.5, "normal", "#4B5967"),
        (.044, "Retrospective external-study transfer, Germany 2022 → Geneva-region 2015; "
         "not a chronological forecast or a causal species-effect test.", 10.8, "bold", "#26323D"),
        (.017, f"Data: Hartke (Zenodo 17831245), Andriollo (Zenodo 5076026). "
         f"Fixed family-union vocabulary K = {support['n_categories']}; ε = 0.02. "
         "Saved results only; no refitting.", 9.6, "normal", "#687581")
    ]
    for y, label, size, weight, color in notes:
        fig.text(.055, y, label, fontsize=size, weight=weight, color=color)
    args.output.mkdir(parents=True, exist_ok=True)
    png, svg = args.output/f"{STEM}.png", args.output/f"{STEM}.svg"
    title = "DSEL5: species matching did not beat the pooled profile"
    fig.savefig(png, dpi=args.dpi, metadata={"Title": title})
    fig.savefig(svg, metadata={"Title": title, "Date": None,
        "Description": "Existing DSEL5 primary results; species-balanced means and absolute loss contrasts."})
    plt.close(fig)
    receipt = {"figure": STEM, "script_sha256": sha(__file__), "protocol_commit": result["protocol_commit"],
        "executed_analysis_code_sha256": result["executed_code_sha256"],
        "inputs": {name: {"path": str(path.resolve()), "sha256": sha(path)} for name, path in paths.items()},
        "outputs": {path.name: {"bytes": path.stat().st_size, "sha256": sha(path)} for path in [png, svg]},
        "python": platform.python_version(), "matplotlib": matplotlib.__version__, "pandas": pd.__version__,
        "figure_size_inches": [16.5, 10], "png_dpi": args.dpi,
        "panel_A_x_limits": [0, .95], "panel_B_x_limits": [-.205, .225],
        "contrast_units": "Absolute H2 loss units: comparator minus MATCHED, not percentages",
        "primary_weights": "equal dates within roost, equal roosts within species, equal species",
        "plotted_roost_contrasts": plotted, "new_fits_or_tests": False}
    (args.output/f"{STEM}_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps({"png": str(png), "svg": str(svg), "script_sha256": receipt["script_sha256"]}, indent=2))


if __name__ == "__main__":
    main()
