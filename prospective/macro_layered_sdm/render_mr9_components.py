"""Render frozen MR9 resource-component summaries without recomputing results.

Usage: python render_mr9_components.py OUTPUT_DIRECTORY

The input is OUTPUT_DIRECTORY/component_summary.csv. The renderer selects
resource summaries for the primary and representative targets, preserves the
separate geographic domains, and draws no inferential intervals or tests.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np
import pandas as pd


REQUIRED = {
    "lineage", "scope", "metric", "target", "component", "mean_absolute",
    "absolute_fraction", "mean_absolute_delta", "cancellation_ratio",
    "n_contrasts", "n_groups", "n_pairs", "n_bats",
    "original_weight_retained", "status",
}
LINEAGES = {"new_world": "New World · Phyllostomidae",
            "old_world": "Old World · Pteropodidae"}
SCOPES = {
    "within_group": {
        "heading": "Within the same broad region",
        "subheading": "Full mapped window · shared-pair mass retained",
        "components": ["context", "weight", "composition"],
        "group_unit": "broad groups",
    },
    "archived_cross_group": {
        "heading": "Across broad regions",
        "subheading": "Archived MR4 window · common lists and pairs",
        "components": ["context", "weight"],
        "group_unit": "group pairs",
    },
}
LABELS = {
    "context": "Resource context\n(shared pairs)",
    "weight": "Relative\nco-range weights",
    "composition": "Pair membership /\neligibility*",
}
INK = "#243746"
MUTED = "#566875"
PRIMARY = "#27858a"
GRID = "#e1e8ec"


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def read_summary(path: Path) -> pd.DataFrame:
    d = pd.read_csv(path)
    require(REQUIRED <= set(d.columns),
            f"Missing summary columns: {sorted(REQUIRED - set(d.columns))}")
    keys = ["lineage", "scope", "metric", "target", "component"]
    require(not d.duplicated(keys).any(), "Duplicate component-summary key")
    d = d[d.metric.eq("resource") & d.target.isin(["primary", "representative"])].copy()
    require(set(d.lineage) == set(LINEAGES), "Expected both lineages")
    require(set(d.scope) == set(SCOPES), "Expected both separate geographic scopes")
    require(d.status.isin(["COMPUTED", "NO_SUPPORTED_SENSITIVITY"]).all(),
            "Unexpected computation status")
    valid = d.status.eq("COMPUTED")
    require(np.isfinite(d.loc[valid, "mean_absolute"]).all(),
            "Computed components must be finite")
    require(d.loc[valid, "mean_absolute"].ge(-1e-12).all(),
            "Absolute components cannot be negative")
    require(d.loc[valid, "n_contrasts"].gt(0).all(),
            "Computed components require contrasts")
    for column in ["absolute_fraction", "cancellation_ratio",
                   "original_weight_retained"]:
        values = d.loc[valid, column].dropna()
        require(values.between(-1e-10, 1 + 1e-10).all(),
                f"{column} outside its [0, 1] range")
    return d


def selection(d: pd.DataFrame, lineage: str, scope: str, target: str) -> pd.DataFrame:
    q = d[d.lineage.eq(lineage) & d.scope.eq(scope) & d.target.eq(target)].copy()
    components = SCOPES[scope]["components"]
    require(set(q.component) == set(components),
            f"Missing or unexpected {lineage}/{scope}/{target} components")
    for column in ["status", "n_contrasts", "n_groups", "n_pairs", "n_bats",
                   "mean_absolute_delta", "cancellation_ratio",
                   "original_weight_retained"]:
        require(q[column].nunique(dropna=False) == 1,
                f"Inconsistent summary field {column}: {lineage}/{scope}/{target}")
    return q.set_index("component").loc[components]


def numeric_label(value: float) -> str:
    # Preserve small nonzero values; they must not be printed as actual zero.
    return "0" if value == 0 else f"{value:.3g}"


def support_note(q: pd.DataFrame, target: str, scope: str) -> str:
    row = q.iloc[0]
    name = "Primary" if target == "primary" else "Representative"
    if row.status != "COMPUTED":
        return f"{name}: no supported subset; no values plotted"
    coverage = (f"{100 * row.original_weight_retained:.1f}% retained"
                if pd.notna(row.original_weight_retained) else "retention unavailable")
    group_unit = SCOPES[scope]["group_unit"]
    if int(row.n_groups) == 1:
        group_unit = group_unit.removesuffix("s")
    return (f"{name}: {int(row.n_contrasts):,} area pairs · "
            f"{int(row.n_groups)} {group_unit} · {coverage}")


def draw_panel(fig: plt.Figure, rect: list[float], d: pd.DataFrame,
               lineage: str, scope: str, header_y: float) -> None:
    ax = fig.add_axes(rect)
    primary = selection(d, lineage, scope, "primary")
    representative = selection(d, lineage, scope, "representative")
    primary_ok = primary.iloc[0].status == "COMPUTED"
    representative_ok = representative.iloc[0].status == "COMPUTED"
    left = rect[0]
    fig.text(left, header_y, LINEAGES[lineage], ha="left", va="baseline",
             color=INK, fontsize=13.5, fontweight="bold")
    fig.text(left, header_y - 0.025, support_note(primary, "primary", scope),
             ha="left", color=MUTED, fontsize=9.5)
    fig.text(left, header_y - 0.048,
             support_note(representative, "representative", scope),
             ha="left", color=MUTED, fontsize=9.5,
             fontstyle="normal" if representative_ok else "italic")

    components = SCOPES[scope]["components"]
    x = np.arange(len(components), dtype=float)
    values = []
    if primary_ok:
        values.extend(primary.mean_absolute.to_numpy(float))
    if representative_ok:
        values.extend(representative.mean_absolute.to_numpy(float))
    maximum = max(values, default=0.0)
    scale = maximum if maximum > 0 else 0.01
    ax.set_ylim(0, 1.25 * scale)
    ax.set_xlim(-0.60, len(components) - 0.40)
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, linewidth=0.7)
    ax.xaxis.grid(False)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color("#b9c8d1")
        ax.spines[side].set_linewidth(0.75)
    ax.tick_params(axis="both", colors=MUTED, labelsize=10, length=3)
    ax.tick_params(axis="x", length=0, pad=10)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _pos: numeric_label(value)))
    ax.set_xticks(x, [LABELS[component] for component in components], fontsize=10.4)
    ax.set_ylabel("Mean absolute component\n(Jaccard-distance units)",
                  color=MUTED, fontsize=10.1, labelpad=9)

    if primary_ok:
        y = primary.mean_absolute.to_numpy(float)
        ax.bar(x, y, width=0.58, color=PRIMARY, edgecolor="white", linewidth=0.6,
               zorder=3)
        for index, value in enumerate(y):
            ax.text(index - 0.06, value + 0.035 * scale, numeric_label(value),
                    color=INK, ha="center", va="bottom", fontsize=10.5, zorder=6)
        if maximum == 0:
            ax.text(0.5, 0.55, "All reported components are zero",
                    transform=ax.transAxes, ha="center", color=MUTED, fontsize=11)
    else:
        ax.text(0.5, 0.50, "No supported primary comparison",
                transform=ax.transAxes, ha="center", color=MUTED,
                fontsize=11, fontstyle="italic")
    if representative_ok:
        ax.scatter(x + 0.17, representative.mean_absolute.to_numpy(float),
                   marker="D", s=59, facecolors="white", edgecolors=INK,
                   linewidths=1.5, zorder=5, clip_on=False)


def render(d: pd.DataFrame, out: Path) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.unicode_minus": True, "svg.fonttype": "none",
        "svg.hashsalt": "mr9-resource-components-v1",
    })
    fig = plt.figure(figsize=(14.5, 11.4), facecolor="white")
    fig.text(0.080, 0.976, "MR9  |  Components of regional resource differences",
             ha="left", va="top", color=INK, fontsize=22, fontweight="bold")
    fig.text(0.080, 0.936,
             "Exact descriptive decomposition of raw mean distances. "
             "Bars show primary results; hollow diamonds show the fixed representativeness sensitivity.",
             ha="left", color=MUTED, fontsize=10.6)
    for index, (_scope, settings) in enumerate(SCOPES.items()):
        center = [0.275, 0.755][index]
        fig.text(center, 0.901, settings["heading"], ha="center", color=INK,
                 fontsize=13.7, fontweight="bold")
        fig.text(center, 0.879, settings["subheading"], ha="center",
                 color=MUTED, fontsize=10.3)
    for row, lineage in enumerate(LINEAGES):
        for column, scope in enumerate(SCOPES):
            rect = [[0.080, 0.550, 0.390, 0.230],
                    [0.560, 0.550, 0.390, 0.230],
                    [0.080, 0.170, 0.390, 0.230],
                    [0.560, 0.170, 0.390, 0.230]][row * 2 + column]
            draw_panel(fig, rect, d, lineage, scope, [0.851, 0.471][row])
    handles = [
        Patch(facecolor=PRIMARY, edgecolor="none", label="Primary absolute magnitude"),
        Line2D([0], [0], marker="D", linestyle="none", markersize=7,
               markerfacecolor="white", markeredgecolor=INK, markeredgewidth=1.5,
               label="Representative sensitivity (when supported)"),
    ]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.52, 0.094),
               frameon=False, ncol=2, fontsize=10.5, labelcolor=INK,
               columnspacing=3.0, handlelength=1.8)
    fig.text(0.080, 0.065,
             "Retained percentages refer to original candidate-comparison weight. "
             "Sensitivity subsets are reweighted within their retained geographic groups.",
             fontsize=9.3, color=MUTED)
    fig.text(0.080, 0.047,
             "*Membership / eligibility also includes changes in common-pair "
             "opportunity mass. The archived cross-region analysis estimates only context and weights.",
             fontsize=9.3, color=MUTED)
    fig.text(0.080, 0.029,
             "Components can oppose and cancel. Absolute magnitudes are accounting "
             "quantities, not explained variance or causal shares; repeated area pairs are not independent samples.",
             fontsize=9.3, color=MUTED)
    fig.text(0.080, 0.011,
             "Panels use separate vertical scales and different comparison populations. "
             "Read numerical values within each panel; no tests, error bars, or cross-panel effect comparison are implied.",
             fontsize=9.3, color=MUTED)
    stem = out / "mr9_resource_components"
    fig.savefig(stem.with_suffix(".png"), dpi=180, facecolor="white",
                metadata={"Software": "MR9 frozen-summary component renderer"})
    fig.savefig(stem.with_suffix(".svg"), facecolor="white",
                metadata={"Date": None, "Creator": "MR9 frozen-summary component renderer"})
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_directory", type=Path)
    args = parser.parse_args()
    summary = read_summary(args.output_directory / "component_summary.csv")
    render(summary, args.output_directory)
    print("MR9 resource components rendered: mr9_resource_components.{png,svg}")


if __name__ == "__main__":
    main()
