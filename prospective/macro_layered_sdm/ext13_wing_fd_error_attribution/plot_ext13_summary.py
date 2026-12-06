#!/usr/bin/env python3
"""Render frozen EXT13 CSV values; no fitting, selection, or new endpoint."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import platform

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd


SCOPES = [
    "Africa", "Australasia", "East_Asia", "Europe",
    "North_America", "South_America", "global",
]
LABELS = [
    "Africa", "Australasia", "East Asia", "Europe",
    "North America", "South America", "Global (equal regions)",
]
COMPONENTS = [
    ("BF_mean_gain", "BF · mean", "#3477B7", None),
    ("BF_covariance_gain", "BF · covariance", "#B9D2EB", "///"),
    ("BG_mean_gain", "BG · mean", "#CA8521", None),
    ("BG_covariance_gain", "BG · covariance", "#F0D4A8", "///"),
    ("WG_mean_gain", "WG · mean", "#23857A", None),
    ("WG_covariance_gain", "WG · covariance", "#AFDAD3", "///"),
]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=Path("ext13_work/results"))
    parser.add_argument("--out", type=Path, default=Path("ext13_work/presentation"))
    args = parser.parse_args()
    source = args.source.resolve()
    out = args.out.resolve()
    if out == source:
        raise ValueError("Presentation output must be separate from frozen results")
    out.mkdir(parents=True, exist_ok=True)

    regional_path = source / "region_global_decomposition.csv"
    diagnostics_path = source / "species_prediction_diagnostics.csv"
    inputs = {
        "region_global_decomposition.csv": {
            "path": str(regional_path), "sha256": sha256(regional_path),
        },
        "species_prediction_diagnostics.csv": {
            "path": str(diagnostics_path), "sha256": sha256(diagnostics_path),
        },
    }
    regional = pd.read_csv(regional_path, float_precision="round_trip").set_index("scope")
    diagnostics = pd.read_csv(diagnostics_path, float_precision="round_trip")
    if regional.index.duplicated().any() or set(regional.index) != set(SCOPES):
        raise ValueError("Expected exactly the six frozen regions and global row")
    if diagnostics.duplicated(["scope", "model"]).any():
        raise ValueError("Duplicate frozen diagnostic rows")
    regional = regional.loc[SCOPES]
    diagnostics = diagnostics.set_index(["scope", "model"])
    expected_index = {(scope, model) for scope in SCOPES for model in ["TAX", "PHY"]}
    if set(diagnostics.index) != expected_index:
        raise ValueError("Expected TAX and PHY for all seven frozen scopes")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "axes.labelcolor": "#243247",
        "text.color": "#17283D",
        "axes.edgecolor": "#BCC5D0",
        "xtick.color": "#45566B",
        "ytick.color": "#243247",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "svg.fonttype": "none",
        "svg.hashsalt": "EXT13-frozen-forecast-presentation-v1",
        "hatch.linewidth": 0.65,
    })
    fig = plt.figure(figsize=(14.6, 13.2), facecolor="white")
    fig.text(.16, .971, "Wing diversity forecast error: an exact accounting",
             fontsize=22, fontweight="bold", va="top")
    fig.text(.16, .937,
             "EXT13  |  Fixed EXT12 predictions · TAX → PHY · 7,976 scored range cells · 6 held-out regions",
             fontsize=11.5, color="#53647A", va="top")
    fig.text(.16, .890, "A   Signed contributions to diversity forecast error gain",
             fontsize=14, fontweight="bold", va="bottom")
    ax = fig.add_axes([.16, .53, .735, .335])
    y = np.arange(len(SCOPES))
    ax.axhspan(5.55, 6.45, color="#F0F4F8", zorder=0)
    pos = np.zeros(len(SCOPES))
    neg = np.zeros(len(SCOPES))
    handles = []
    for column, label, color, hatch in COMPONENTS:
        values = regional[column].to_numpy(dtype=float)
        if not np.isfinite(values).all():
            raise ValueError(f"Nonfinite source column {column}")
        left = np.where(values >= 0, pos, neg)
        edge = "#5D7084" if hatch else "white"
        ax.barh(y, values, left=left, height=.58, color=color,
                edgecolor=edge, linewidth=.45, hatch=hatch, zorder=3)
        pos += np.where(values >= 0, values, 0)
        neg += np.where(values < 0, values, 0)
        handles.append(Patch(facecolor=color, edgecolor=edge, linewidth=.5,
                             hatch=hatch, label=label))
    gain = regional["total_gain"].to_numpy(dtype=float)
    ax.scatter(gain, y, s=69, marker="D", c="#152235", edgecolor="white",
               linewidth=.9, zorder=5)
    handles.append(Line2D([], [], marker="D", color="none", markerfacecolor="#152235",
                          markeredgecolor="white", markersize=8, label="Net gain"))
    ax.axvline(0, color="#36475E", linewidth=1.05, zorder=2)
    ax.set_yticks(y, LABELS)
    ax.set_ylim(6.58, -.62)
    ax.set_xlim(-.42, 1.16)
    ax.set_xticks([-.4, -.2, 0, .2, .4, .6, .8, 1.0])
    ax.tick_params(axis="y", length=0, pad=12)
    ax.tick_params(axis="x", length=3)
    ax.grid(axis="x", color="#E6EBF1", linewidth=.65, zorder=1)
    ax.set_xlabel("Signed contribution to Q MSE gain  (positive favors PHY)", labelpad=11)
    ax.get_yticklabels()[-1].set_fontweight("bold")
    ax.text(1.035, 1.03, "Net gain", transform=ax.transAxes,
            ha="left", va="bottom", fontsize=10.5, color="#53647A")
    for row, value in enumerate(gain):
        ax.text(1.035, row, f"{value:+.4f}", transform=ax.get_yaxis_transform(),
                ha="left", va="center", fontsize=11,
                fontweight="bold" if row == 6 else "normal",
                color="#236245" if value >= 0 else "#9F3340")
    fig.legend(handles=handles, ncol=4, mode="expand", frameon=False,
               bbox_to_anchor=(.16, .469, .795, .02), loc="upper left",
               borderaxespad=0, fontsize=10.6, handlelength=2.2,
               handleheight=1.2, columnspacing=1.5, labelspacing=.75)
    fig.text(.16, .407,
             "BF: different families  |  BG: same family, different genera  |  WG: same genus",
             fontsize=10.6, color="#53647A", va="top")

    fig.text(.16, .364, "B   Species-level point prediction errors",
             fontsize=14, fontweight="bold", va="bottom")
    model_style = {
        "TAX": {"color": "#506173", "marker": "o", "s": 45},
        "PHY": {"color": "#B23B63", "marker": "^", "s": 53},
    }
    bottom_axes = [
        fig.add_axes([.16, .128, .35, .195]),
        fig.add_axes([.605, .128, .35, .195]),
    ]
    columns = ["equal_active_species_MSE", "cell_induced_species_MSE"]
    titles = ["Equal active species", "Same geographic weights as Q"]
    plotted_diagnostics = []
    for axis, column, title in zip(bottom_axes, columns, titles):
        axis.axhspan(5.55, 6.45, color="#F0F4F8", zorder=0)
        tax = np.array([diagnostics.loc[(scope, "TAX"), column] for scope in SCOPES])
        phy = np.array([diagnostics.loc[(scope, "PHY"), column] for scope in SCOPES])
        if not np.isfinite(tax).all() or not np.isfinite(phy).all():
            raise ValueError(f"Nonfinite diagnostic column {column}")
        axis.hlines(y, np.minimum(tax, phy), np.maximum(tax, phy), color="#ADB9C7",
                    linewidth=1.5, zorder=2)
        for model, values in [("TAX", tax), ("PHY", phy)]:
            axis.scatter(values, y, **model_style[model], edgecolor="white",
                         linewidth=.6, zorder=3, label=model)
        axis.set_title(title, fontsize=12, pad=12, loc="left")
        axis.set_yticks(y, LABELS if axis is bottom_axes[0] else [""] * len(SCOPES))
        axis.set_ylim(6.58, -.62)
        axis.set_xlim(.27, .86)
        axis.set_xticks([.3, .4, .5, .6, .7, .8])
        axis.tick_params(axis="y", length=0, pad=12, labelsize=10)
        axis.tick_params(axis="x", length=3, labelsize=10)
        axis.grid(axis="x", color="#E6EBF1", linewidth=.65, zorder=1)
        if axis is bottom_axes[0]:
            axis.get_yticklabels()[-1].set_fontweight("bold")
        for row, scope in enumerate(SCOPES):
            plotted_diagnostics.append({
                "scope": scope, "metric": column,
                "TAX": float(tax[row]), "PHY": float(phy[row]),
            })
    legend_handles = [
        Line2D([], [], marker=style["marker"], linestyle="none", color=style["color"],
               markeredgecolor="white", markersize=8, label=model)
        for model, style in model_style.items()
    ]
    fig.legend(handles=legend_handles, ncol=2, frameon=False,
               bbox_to_anchor=(.79, .370), loc="lower left", borderaxespad=0,
               fontsize=11, handletextpad=.4, columnspacing=1.6)
    fig.text(.56, .083, "Point MSE (two-axis average; lower is better)",
             fontsize=11, ha="center", va="center")
    fig.text(.16, .047,
             "Q is the sum over two standardized wing axes. Geographic weights: equal cells within blocks, then equal blocks and regions.",
             fontsize=9.6, color="#53647A", va="top")
    fig.text(.16, .028,
             "Signed terms are an exact error accounting, not causal effects or explained variance. Original EXT12 adoption decision is unchanged.",
             fontsize=9.6, color="#53647A", va="top")

    # Verify the separate legend/title areas in rendered figure coordinates.
    fig.canvas.draw()
    png_path = out / "wing_fd_error_attribution.png"
    svg_path = out / "wing_fd_error_attribution.svg"
    fig.savefig(png_path, dpi=190, facecolor="white", metadata={"Software": "EXT13 presentation-only renderer"})
    fig.savefig(svg_path, facecolor="white", metadata={"Date": None, "Creator": "EXT13 presentation-only renderer"})
    plt.close(fig)

    for entry in inputs.values():
        if sha256(Path(entry["path"])) != entry["sha256"]:
            raise RuntimeError("Frozen source CSV changed during rendering")
    plot_columns = [column for column, _, _, _ in COMPONENTS] + ["total_gain"]
    metadata = {
        "stage": "B59-EXT13",
        "role": "presentation only; direct rendering of already frozen output CSVs",
        "new_fits": 0, "new_tests": 0, "new_endpoints": 0,
        "original_production_outputs_modified": False,
        "source_csvs": inputs,
        "scope_order": SCOPES,
        "component_order": [column for column, _, _, _ in COMPONENTS],
        "plotted_values": {
            "panel_A": regional[plot_columns].reset_index().to_dict(orient="records"),
            "panel_B": plotted_diagnostics,
        },
        "display_only": {
            "gain_labels_decimal_places": 4,
            "panel_A_units": "TAX minus PHY Q MSE; positive favors PHY",
            "panel_B_units": "point MSE averaged over two standardized wing axes",
            "classes": {"BF": "different families", "BG": "same family, different genera", "WG": "same genus"},
            "solid_bars": "conditional-mean pair-distance contribution",
            "hatched_bars": "predictive-covariance pair-distance contribution",
            "net_gain": "sum of the six signed contributions",
        },
        "script": {"path": str(Path(__file__).resolve()), "sha256": sha256(Path(__file__))},
        "software": {"python": platform.python_version(), "numpy": np.__version__,
                     "pandas": pd.__version__, "matplotlib": matplotlib.__version__},
        "outputs": [{"path": str(path), "sha256": sha256(path)} for path in [png_path, svg_path]],
    }
    (out / "plot_metadata.json").write_text(json.dumps(metadata, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps({"status": "PRESENTATION_RENDERED", "directory": str(out),
                      "script_sha256": metadata["script"]["sha256"], "outputs": metadata["outputs"]}, indent=2))


if __name__ == "__main__":
    main()
