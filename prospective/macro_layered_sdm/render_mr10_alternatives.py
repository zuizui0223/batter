"""Render frozen MR10 resource-coverage portability summaries.

Usage: python render_mr10_alternatives.py --output-dir OUTPUT_DIRECTORY

Reads summary.csv and displays only the full resource domain, coverage K,
focal-first weighting, and informative / representative subsets. It does not
reconstruct scores, alternative rankings, losses, or scientific summaries.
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
    "domain", "lineage", "scope", "metric", "subset", "weighting", "n_cases",
    "n_focals", "n_strata", "n_area_pairs", "original_candidate_weight_retained",
    "rankable_weight_retained", "strict_switch_rate", "overlap_change_rate",
    "unchanged_rate", "material_switch_rate", "conservative_loss_mean",
    "uniform_tie_loss_mean", "small_focal_resource_rate", "top_tie_rate",
}
LINEAGES = {"new_world": "New World", "old_world": "Old World"}
SCOPES = {
    "within": "Within broad region · primary · fixed external diets",
    "cross": "Across broad regions · archived MR4 supplement · joint exclusions",
}
METRICS = {
    "strict_switch_rate": {
        "title": "Strict switch of the top alternative",
        "ylabel": "Weighted strict-switch rate (%)",
        "suffix": "%",
    },
    "conservative_loss_mean": {
        "title": "Conservative transfer loss",
        "ylabel": "Conservative coverage loss\n(percentage points)",
        "suffix": " pp",
    },
}
INK = "#243746"
MUTED = "#526774"
PRIMARY = "#27858a"
SENSITIVITY = "#a75b23"
GRID = "#e0e8ed"


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def read_summary(path: Path) -> pd.DataFrame:
    d = pd.read_csv(path)
    require(REQUIRED <= set(d.columns),
            f"Missing summary columns: {sorted(REQUIRED - set(d.columns))}")
    key = ["domain", "lineage", "scope", "metric", "subset", "weighting"]
    require(not d.duplicated(key).any(), "Duplicate summary key")
    d = d[d.domain.eq("resource") & d.metric.eq("coverage") &
          d.weighting.eq("focal_first") &
          d.subset.isin(["informative", "representative"])].copy()
    require(len(d) == 8, "Expected two lineages x two scopes x two subsets")
    require(set(d.lineage) == set(LINEAGES), "Expected both lineages")
    require(set(d.scope) == set(SCOPES), "Expected both separate scopes")
    require(d.n_cases.ge(0).all(), "Negative support count")
    valid = d.n_cases.gt(0)
    plotted = list(METRICS)
    require(np.isfinite(d.loc[valid, plotted]).all().all(),
            "Supported summaries require finite rates and losses")
    require(d.loc[~valid, plotted].isna().all().all(),
            "Unsupported rates must be missing, not zero")
    bounded = plotted + ["original_candidate_weight_retained",
                         "rankable_weight_retained"]
    for column in bounded:
        values = d[column].dropna()
        require(values.between(-1e-12, 1 + 1e-12).all(),
                f"{column} outside [0, 1]")
    return d


def get_row(d: pd.DataFrame, scope: str, lineage: str, subset: str) -> pd.Series:
    q = d[d.scope.eq(scope) & d.lineage.eq(lineage) & d.subset.eq(subset)]
    require(len(q) == 1, f"Expected one {scope}/{lineage}/{subset} summary")
    return q.iloc[0]


def fmt(value: float) -> str:
    return "0" if value == 0 else f"{value:.3g}"


def support_text(row: pd.Series, representative: bool = False) -> str:
    if row.n_cases == 0:
        return "Unsupported" if representative else "0 · no informative K"
    text = f"{int(row.n_cases):,} / {int(row.n_focals)}"
    return text + (f" / {int(row.n_strata)}" if representative else "")


def percent(value: float) -> str:
    return "—" if pd.isna(value) else f"{100 * value:.1f}%"


def draw_panel(fig: plt.Figure, rect: list[float], d: pd.DataFrame,
               scope: str, metric: str, upper: float) -> None:
    ax = fig.add_axes(rect)
    settings = METRICS[metric]
    ax.set(xlim=(-0.55, 1.55), ylim=(0, upper))
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, linewidth=0.7)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color("#bdccd4")
        ax.spines[side].set_linewidth(0.75)
    ax.tick_params(axis="both", labelsize=10, colors=MUTED, length=3)
    ax.tick_params(axis="x", length=0, pad=9)
    ax.set_xticks([0, 1], list(LINEAGES.values()), fontsize=11)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _pos: fmt(value)))
    if metric == "strict_switch_rate" and upper > 100:
        ax.set_yticks([0, 25, 50, 75, 100])
    ax.set_ylabel(settings["ylabel"], color=MUTED, fontsize=10.3, labelpad=10)
    for x, lineage in enumerate(LINEAGES):
        primary = get_row(d, scope, lineage, "informative")
        representative = get_row(d, scope, lineage, "representative")
        if primary.n_cases == 0:
            require(representative.n_cases == 0,
                    "Representative subset cannot exist without informative cases")
            ax.text(x, upper * 0.43, "No informative K\ncomparisons",
                    ha="center", va="center", color=MUTED,
                    fontsize=10.4, fontstyle="italic", linespacing=1.5)
            continue
        value = 100 * float(primary[metric])
        ax.bar(x, value, width=0.50, color=PRIMARY, edgecolor="white",
               linewidth=0.6, zorder=3)
        ax.text(x - 0.055, value + 0.028 * upper,
                fmt(value) + settings["suffix"], ha="center", va="bottom",
                fontsize=11.5, color=INK, zorder=6)
        if representative.n_cases > 0:
            ax.scatter(x + 0.16, 100 * float(representative[metric]),
                       marker="D", s=62, facecolors="white",
                       edgecolors=SENSITIVITY, linewidths=1.6,
                       clip_on=False, zorder=5)


def draw_support_table(fig: plt.Figure, d: pd.DataFrame) -> None:
    ax = fig.add_axes([0.080, 0.108, 0.870, 0.119])
    ax.axis("off")
    rows = []
    for scope in SCOPES:
        for lineage, label in LINEAGES.items():
            primary = get_row(d, scope, lineage, "informative")
            representative = get_row(d, scope, lineage, "representative")
            rows.append([
                ("Within" if scope == "within" else "Archived cross") + " · " + label,
                support_text(primary),
                str(int(primary.n_strata)) if primary.n_cases > 0 else "—",
                percent(primary.original_candidate_weight_retained),
                percent(primary.rankable_weight_retained),
                support_text(representative, representative=True),
            ])
    headers = ["Population", "Informative\ncases / focal species", "Strata",
               "Original weight\nretained", "Rankable weight\nretained",
               "Representative\ncases / focal species / strata"]
    table = ax.table(cellText=rows, colLabels=headers, cellLoc="center",
                     colLoc="center", loc="center", bbox=[0, 0, 1, 1],
                     colWidths=[0.245, 0.185, 0.070, 0.135, 0.135, 0.230])
    table.auto_set_font_size(False)
    table.set_fontsize(9.0)
    for (row, column), cell in table.get_celld().items():
        cell.set_edgecolor("#d6e0e6")
        cell.set_linewidth(0.45)
        cell.get_text().set_color(INK if row == 0 else MUTED)
        if row == 0:
            cell.set_facecolor("#eaf0f4")
            cell.get_text().set_fontweight("bold")
            cell.set_height(0.26)
        else:
            cell.set_facecolor("#f7f9fb" if row in [3, 4] else "white")
            cell.set_height(0.185)
        if column == 0:
            cell.get_text().set_ha("left")
            cell.PAD = 0.07


def render(d: pd.DataFrame, out: Path) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.unicode_minus": True, "svg.fonttype": "none",
        "svg.hashsalt": "mr10-resource-alternatives-v1",
    })
    fig = plt.figure(figsize=(14.5, 11.4), facecolor="white")
    fig.text(0.080, 0.976, "MR10  |  Geographic portability of resource-covering alternatives",
             ha="left", va="top", color=INK, fontsize=21, fontweight="bold")
    fig.text(0.080, 0.936,
             "K = shared native-listed food taxa / focal native-listed food taxa. "
             "External reference diets and the alternative pool are fixed within each area-pair comparison.",
             ha="left", color=MUTED, fontsize=10.5)
    for index, settings in enumerate(METRICS.values()):
        fig.text([0.275, 0.755][index], 0.893, settings["title"],
                 ha="center", color=INK, fontsize=13.5, fontweight="bold")
    upper = {}
    for metric in METRICS:
        values = d.loc[d.n_cases.gt(0), metric].dropna()
        maximum = float(values.max()) * 100 if len(values) else 0
        upper[metric] = maximum * 1.30 if maximum > 0 else 1.0
    for row_index, (scope, heading) in enumerate(SCOPES.items()):
        fig.text(0.080, [0.853, 0.553][row_index], heading,
                 ha="left", color=INK, fontsize=12.5, fontweight="bold")
        for column, metric in enumerate(METRICS):
            rect = [[0.080, 0.610, 0.390, 0.205],
                    [0.560, 0.610, 0.390, 0.205],
                    [0.080, 0.310, 0.390, 0.205],
                    [0.560, 0.310, 0.390, 0.205]][row_index * 2 + column]
            draw_panel(fig, rect, d, scope, metric, upper[metric])
    handles = [
        Patch(facecolor=PRIMARY, edgecolor="none", label="Informative full-resource domain"),
        Line2D([0], [0], marker="D", linestyle="none", markersize=7,
               markerfacecolor="white", markeredgecolor=SENSITIVITY,
               markeredgewidth=1.6, label="Representative sensitivity (when supported)"),
    ]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.52, 0.261),
               frameon=False, ncol=2, fontsize=10.2, labelcolor=INK,
               columnspacing=3.0, handlelength=1.8)
    draw_support_table(fig, d)
    fig.text(0.080, 0.083,
             "Strict switch requires disjoint top sets. Changed-but-overlapping "
             "top sets retain at least one optimal alternative and are not forced switches.",
             fontsize=9.3, color=MUTED)
    fig.text(0.080, 0.065,
             "Conservative loss averages both directions and uses the best destination "
             "choice among source-area ties: a lower bound in percentage points of recorded-resource coverage.",
             fontsize=9.3, color=MUTED)
    fig.text(0.080, 0.047,
             "Representative sensitivity: ≥3 alternatives and ≥3 focal resources "
             "at each endpoint, with informative scores. Focal-first weights balance focal species, strata, then area pairs.",
             fontsize=9.3, color=MUTED)
    fig.text(0.080, 0.029,
             "Strata are broad groups (within) or broad-group pairs (cross). "
             "Retained weights use original candidate or rankable denominators; repeated cases are not independent.",
             fontsize=9.3, color=MUTED)
    fig.text(0.080, 0.011,
             "Flat scores do not establish a stable optimum. Missing values are not zeros. "
             "Scopes remain separate; no confidence intervals, observed behavioral change, or biological compensation is inferred.",
             fontsize=9.3, color=MUTED)
    stem = out / "mr10_resource_alternatives"
    fig.savefig(stem.with_suffix(".png"), dpi=180, facecolor="white",
                metadata={"Software": "MR10 frozen-summary alternatives renderer"})
    fig.savefig(stem.with_suffix(".svg"), facecolor="white",
                metadata={"Date": None, "Creator": "MR10 frozen-summary alternatives renderer"})
    plt.close(fig)


def read_tie_summary(path: Path) -> pd.DataFrame:
    """Select the frozen common K/J support for the requested NW supplement."""
    d = pd.read_csv(path)
    q = d[d.domain.eq("resource") & d.lineage.eq("new_world") &
          d.scope.eq("within") & d.subset.eq("common_informative") &
          d.weighting.eq("focal_first") &
          d.metric.isin(["coverage", "jaccard"])].copy()
    require(len(q) == 2 and set(q.metric) == {"coverage", "jaccard"},
            "Expected paired K/J common-informative summaries")
    for name, expected in [("n_cases", 397), ("n_focals", 24), ("n_strata", 6)]:
        require(q[name].eq(expected).all(), f"Frozen tie-figure support: {name}")
    for name in ["n_area_pairs", "original_candidate_weight_retained",
                 "rankable_weight_retained"]:
        require(q[name].nunique(dropna=False) == 1,
                f"Tie figure must compare the same support: {name}")
    fractions = ["unchanged_rate", "overlap_change_rate", "strict_switch_rate"]
    require(np.isfinite(q[fractions + ["top_tie_rate"]]).all().all(),
            "Tie figure requires finite source percentages")
    require(np.allclose(q[fractions].sum(axis=1), 1, atol=1e-10, rtol=0),
            "Top-set outcome percentages must close")
    return q.set_index("metric").loc[["coverage", "jaccard"]]


def render_tie_interpretation(q: pd.DataFrame, out: Path) -> None:
    """Display reported common-support outcomes and K-only tie assumptions."""
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.unicode_minus": True, "svg.fonttype": "none",
        "svg.hashsalt": "mr10-resource-alternatives-v1",
    })
    fig = plt.figure(figsize=(14.2, 6.7), facecolor="white")
    fig.text(0.060, 0.966, "MR10  |  Tie sets change the meaning of a ranking switch",
             ha="left", va="top", fontsize=21, fontweight="bold", color=INK)
    fig.text(0.060, 0.900,
             "Similar top-set change frequencies; set-valued ties alter whether "
             "a switch is forced.", ha="left", fontsize=12.0, color=MUTED)
    fig.text(0.060, 0.852,
             "New World · within broad region · common informative support: "
             "397 focal-species × area-pair cases, 24 focal species, 6 strata · focal-first weights",
             ha="left", fontsize=10.4, color=MUTED)
    fig.text(0.080, 0.791, "A  |  Top-set outcomes on the same comparisons",
             fontsize=12.7, fontweight="bold", color=INK)
    fig.text(0.695, 0.791, "B  |  Coverage K only",
             fontsize=12.7, fontweight="bold", color=INK)
    ax = fig.add_axes([0.080, 0.285, 0.520, 0.465])
    classes = [
        ("unchanged_rate", "Unchanged", "#d8e2e8"),
        ("overlap_change_rate", "Changed, overlapping", "#e2b477"),
        ("strict_switch_rate", "Strict (disjoint)", PRIMARY),
    ]
    positions = {"coverage": 1.10, "jaccard": 0.15}
    for metric, y in positions.items():
        source = q.loc[metric]
        left = 0.0
        for field, _label, color in classes:
            value = 100 * float(source[field])
            middle = left + value / 2
            ax.barh(y, value, left=left, height=0.30, color=color,
                    edgecolor="white", linewidth=1.0, zorder=3)
            if value >= 12:
                ax.text(middle, y, f"{value:.2f}%", ha="center", va="center",
                        fontsize=11, color="white" if field == "strict_switch_rate" else INK,
                        zorder=4)
            else:
                ax.annotate(f"{value:.2f}%", xy=(middle, y + 0.14),
                            xytext=(min(middle, 96.0), y + 0.36),
                            ha="center", va="center", fontsize=10.5, color=INK,
                            arrowprops={"arrowstyle": "-", "color": MUTED,
                                        "linewidth": 0.85}, zorder=5)
            left += value
        ax.text(0, y - 0.31,
                f"Top tie at either endpoint: {100 * source.top_tie_rate:.2f}%",
                ha="left", va="center", fontsize=10.1, color=MUTED)
    ax.set(xlim=(0, 100), ylim=(-0.40, 1.70))
    ax.set_yticks([1.10, 0.15], ["Coverage K", "Jaccard"], fontsize=11)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("Weighted share of the common comparison set (%)",
                  fontsize=10.3, color=MUTED, labelpad=7)
    ax.tick_params(axis="y", length=0, pad=8, colors=INK)
    ax.tick_params(axis="x", length=3, colors=MUTED, labelsize=9.8)
    for side in ["top", "left", "right"]:
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#bdccd4")

    bx = fig.add_axes([0.695, 0.285, 0.250, 0.465])
    coverage = q.loc["coverage"]
    losses = 100 * coverage[["conservative_loss_mean", "uniform_tie_loss_mean"]].to_numpy(float)
    require(np.isfinite(losses).all() and (losses >= 0).all() and
            losses[1] >= losses[0] - 1e-10, "Reported K tie-loss bounds")
    ymax = max(float(losses.max()) * 1.25, 1.0)
    bx.bar([0, 1], losses, width=0.55, color=[PRIMARY, "#c78a48"],
           edgecolor="white", linewidth=0.6, zorder=3)
    for x, value in enumerate(losses):
        bx.text(x, value + 0.035 * ymax, f"{value:.3f} pp", ha="center",
                va="bottom", fontsize=11.2, color=INK)
    bx.set(xlim=(-0.60, 1.60), ylim=(0, ymax))
    bx.set_xticks([0, 1], ["Best case over\nsource-area ties",
                          "Uniform choice\namong source ties"], fontsize=10.1)
    bx.set_ylabel("Mean bidirectional coverage loss (pp)",
                  fontsize=10.1, color=MUTED, labelpad=8)
    bx.tick_params(axis="x", length=0, pad=9, colors=MUTED)
    bx.tick_params(axis="y", length=3, colors=MUTED, labelsize=9.8)
    bx.yaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
    bx.set_axisbelow(True)
    bx.yaxis.grid(color=GRID, linewidth=0.7)
    for side in ["top", "right"]:
        bx.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        bx.spines[side].set_color("#bdccd4")
    fig.legend(handles=[Patch(facecolor=color, edgecolor="none", label=label)
                        for _field, label, color in classes],
               loc="center", bbox_to_anchor=(0.335, 0.178), ncol=3,
               frameon=False, fontsize=9.8, labelcolor=INK,
               handlelength=1.6, columnspacing=1.7)
    fig.text(0.060, 0.120,
             "Panel A holds focal comparisons, alternative pools and weights fixed "
             "between score definitions. Changed but intersecting top sets retain a shared optimal candidate.",
             fontsize=9.6, color=MUTED)
    fig.text(0.060, 0.078,
             "Panel B compares tie-selection assumptions for K only. Uniform choice "
             "assumes equal selection among source-area maximizers; it is not observed behavior.",
             fontsize=9.6, color=MUTED)
    fig.text(0.060, 0.036,
             "Loss is in percentage points of documented native-resource coverage. "
             "Repeated cases are not independent; these results do not establish realized substitution or predictive accuracy.",
             fontsize=9.6, color=MUTED)
    stem = out / "mr10_tie_interpretation"
    fig.savefig(stem.with_suffix(".png"), dpi=180, facecolor="white",
                metadata={"Software": "MR10 common-support tie interpretation renderer"})
    fig.savefig(stem.with_suffix(".svg"), facecolor="white",
                metadata={"Date": None, "Creator": "MR10 common-support tie interpretation renderer"})
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    summary = read_summary(args.output_dir / "summary.csv")
    render(summary, args.output_dir)
    tie_summary = read_tie_summary(args.output_dir / "summary.csv")
    render_tie_interpretation(tie_summary, args.output_dir)
    print("MR10 figures rendered: mr10_resource_alternatives.{png,svg}; "
          "mr10_tie_interpretation.{png,svg}")


if __name__ == "__main__":
    main()
