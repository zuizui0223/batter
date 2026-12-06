"""Render frozen MR11 multi-area resource-coverage summaries.

Usage: python render_mr11_multi_area.py --output-dir OUTPUT_DIRECTORY

Reads summary.csv. The figure uses resource-domain coverage K, focal-first
weights, and informative / representative subsets. No scientific summaries,
candidate selections, source areas, scores, or losses are recomputed.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import FuncFormatter, MaxNLocator
import numpy as np
import pandas as pd


REQUIRED = {
    "domain", "lineage", "metric", "subset", "weighting", "source_cohorts",
    "rankable_cohorts", "n_cohorts", "n_focals", "n_groups", "n_unique_areas",
    "n_cohort_areas", "original_weight_retained", "rankable_weight_retained",
    "joint_optimum_rate", "all_top_sets_identical_rate", "changing_sets_with_joint_rate",
    "no_joint_with_disjoint_pair_rate", "all_pairs_shared_but_no_joint_rate",
    "minimum_mean_loss_mean", "minimum_worst_loss_mean", "mean_area_optimum_score",
    "best_fixed_mean_score", "flat_area_fraction_mean", "small_resource_cohort_rate",
}
LINEAGES = {"new_world": "New World", "old_world": "Old World"}
CLASSES = [
    ("all_top_sets_identical_rate", "Identical top sets", "#d8e2e8"),
    ("changing_sets_with_joint_rate", "Changing sets, joint optimum", "#27858a"),
    ("no_joint_with_disjoint_pair_rate", "No joint optimum; disjoint pair", "#d99d54"),
    ("all_pairs_shared_but_no_joint_rate", "Every pair overlaps; no joint optimum", "#8964a8"),
]
OBJECTIVES = [
    ("minimum_mean_loss_mean", "Mean-loss objective", "#27858a"),
    ("minimum_worst_loss_mean", "Worst-area-loss objective", "#d99d54"),
]
INK = "#243746"
MUTED = "#526774"
GRID = "#e0e8ed"


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def read_summary(path: Path) -> pd.DataFrame:
    d = pd.read_csv(path)
    require(REQUIRED <= set(d.columns),
            f"Missing summary columns: {sorted(REQUIRED - set(d.columns))}")
    keys = ["domain", "lineage", "metric", "subset", "weighting"]
    require(not d.duplicated(keys).any(), "Duplicate summary key")
    d = d[d.domain.eq("resource") & d.metric.eq("coverage") &
          d.weighting.eq("focal_first") &
          d.subset.isin(["informative", "representative"])].copy()
    require(len(d) == 4 and set(d.lineage) == set(LINEAGES),
            "Expected two lineages x informative/representative subsets")
    require(d.n_cohorts.ge(0).all(), "Negative cohort count")
    good = d.n_cohorts.gt(0)
    value_columns = ([field for field, _label, _color in CLASSES] +
                     [field for field, _label, _color in OBJECTIVES] +
                     ["joint_optimum_rate", "mean_area_optimum_score", "best_fixed_mean_score"])
    require(np.isfinite(d.loc[good, value_columns]).all().all(),
            "Supported summaries require finite values")
    require(d.loc[~good, value_columns].isna().all().all(),
            "Unsupported values must be missing, not zero")
    for column in value_columns + ["original_weight_retained", "rankable_weight_retained"]:
        require(d[column].dropna().between(-1e-12, 1 + 1e-12).all(),
                f"{column} outside [0, 1]")
    fields = [field for field, _label, _color in CLASSES]
    require(np.allclose(d.loc[good, fields].sum(axis=1), 1, atol=1e-10, rtol=0),
            "Top-set classes must close")
    require(np.allclose(d.loc[good, "joint_optimum_rate"],
                        d.loc[good, "all_top_sets_identical_rate"] +
                        d.loc[good, "changing_sets_with_joint_rate"],
                        atol=1e-10, rtol=0), "Joint-optimum class identity")
    require((d.loc[good, "minimum_mean_loss_mean"] <=
             d.loc[good, "minimum_worst_loss_mean"] + 1e-12).all(),
            "Mean-objective loss cannot exceed worst-area-objective loss")
    require(np.allclose(d.loc[good, "mean_area_optimum_score"] -
                        d.loc[good, "best_fixed_mean_score"],
                        d.loc[good, "minimum_mean_loss_mean"],
                        atol=1e-10, rtol=0), "Reported mean-coverage identity")
    return d


def get_row(d: pd.DataFrame, lineage: str, subset: str) -> pd.Series:
    q = d[d.lineage.eq(lineage) & d.subset.eq(subset)]
    require(len(q) == 1, f"Expected one {lineage}/{subset} summary")
    return q.iloc[0]


def percentage(value: float, digits: int = 1) -> str:
    return "—" if pd.isna(value) else f"{100 * value:.{digits}f}%"


def number(value: float) -> str:
    return "0" if value == 0 else f"{value:.3g}"


def small_label(value: float) -> str:
    return f"{value:.2g}%" if value < 1 else f"{value:.1f}%"


def draw_classes(fig: plt.Figure, d: pd.DataFrame) -> None:
    ax = fig.add_axes([0.155, 0.405, 0.425, 0.385])
    positions = {("new_world", "informative"): 3.20,
                 ("new_world", "representative"): 2.50,
                 ("old_world", "informative"): 1.10,
                 ("old_world", "representative"): 0.40}
    ticks, labels = [], []
    for (lineage, subset), y in positions.items():
        row = get_row(d, lineage, subset)
        ticks.append(y)
        labels.append(("NW" if lineage == "new_world" else "OW") + " · " + subset +
                      f" (n={int(row.n_cohorts)})")
        if row.n_cohorts == 0:
            ax.text(50, y, "Unsupported subset — no values", ha="center",
                    va="center", color=MUTED, fontstyle="italic", fontsize=9.9)
            continue
        left = 0.0
        callouts = []
        for field, _label, color in CLASSES:
            width = 100 * float(row[field])
            midpoint = left + width / 2
            ax.barh(y, width, left=left, height=0.33, color=color,
                    edgecolor="white", linewidth=0.8, zorder=3)
            if width >= 10:
                ax.text(midpoint, y, f"{width:.1f}%", ha="center", va="center",
                        color="white" if color in ["#27858a", "#8964a8"] else INK,
                        fontsize=10.1, zorder=4)
            elif width > 0:
                callouts.append((midpoint, small_label(width)))
            left += width
        if callouts:
            coordinates = np.clip([x for x, _label in callouts], 5, 95)
            for i in range(1, len(coordinates)):
                coordinates[i] = max(coordinates[i], coordinates[i - 1] + 11)
            if coordinates[-1] > 95:
                coordinates[-1] = 95
                for i in range(len(coordinates) - 2, -1, -1):
                    coordinates[i] = min(coordinates[i], coordinates[i + 1] - 11)
            for (midpoint, label), text_x in zip(callouts, coordinates):
                ax.annotate(label, xy=(midpoint, y + 0.15),
                            xytext=(text_x, y + 0.36), ha="center", va="center",
                            fontsize=9.3, color=INK,
                            arrowprops={"arrowstyle": "-", "color": MUTED,
                                        "linewidth": 0.75}, zorder=5)
    ax.set(xlim=(0, 100), ylim=(-0.20, 3.85))
    ax.set_yticks(ticks, labels, fontsize=9.7)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Weighted share of supported cohorts (%)", fontsize=10.0,
                  color=MUTED, labelpad=7)
    ax.tick_params(axis="y", length=0, pad=8, colors=INK)
    ax.tick_params(axis="x", length=3, colors=MUTED, labelsize=9.5)
    for side in ["top", "left", "right"]:
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#bdccd4")
    fig.legend(handles=[Patch(facecolor=color, edgecolor="none", label=label)
                        for _field, label, color in CLASSES],
               loc="center", bbox_to_anchor=(0.327, 0.316), ncol=2,
               frameon=False, fontsize=9.2, labelcolor=INK,
               handlelength=1.5, columnspacing=1.3, labelspacing=0.9)


def draw_losses(fig: plt.Figure, d: pd.DataFrame) -> None:
    ax = fig.add_axes([0.720, 0.405, 0.230, 0.385])
    cols = [field for field, _label, _color in OBJECTIVES]
    values = d.loc[d.n_cohorts.gt(0), cols].to_numpy(float)
    maximum = float(np.nanmax(values)) * 100 if values.size else 0
    upper = max(maximum * 1.30, 0.01)
    for index, lineage in enumerate(LINEAGES):
        primary = get_row(d, lineage, "informative")
        representative = get_row(d, lineage, "representative")
        if primary.n_cohorts == 0:
            require(representative.n_cohorts == 0, "Subset without informative parent")
            ax.text(index, upper * 0.45, "No informative\ncohorts", ha="center",
                    va="center", color=MUTED, fontstyle="italic", fontsize=10.0)
            continue
        for offset, (field, _label, color) in zip([-0.18, 0.18], OBJECTIVES):
            x = index + offset
            value = float(primary[field]) * 100
            ax.bar(x, value, width=0.29, color=color, edgecolor="white",
                   linewidth=0.6, zorder=3)
            value_label = f"{value:.3f}" if value >= 0.001 else number(value)
            ax.text(x - 0.015, value + 0.03 * upper, value_label,
                    ha="center", va="bottom", color=INK, fontsize=9.8, zorder=6)
            if representative.n_cohorts > 0:
                ax.scatter(x + 0.035, 100 * float(representative[field]),
                           marker="D", s=48, facecolors="white", edgecolors=INK,
                           linewidths=1.4, zorder=5, clip_on=False)
    ax.set(xlim=(-0.60, 1.60), ylim=(0, upper))
    ax.set_xticks([0, 1], list(LINEAGES.values()), fontsize=10.3)
    ax.set_ylabel("Mean minimized coverage loss\n(percentage points)",
                  fontsize=10.0, color=MUTED, labelpad=9)
    ax.tick_params(axis="x", length=0, pad=8, colors=MUTED)
    ax.tick_params(axis="y", length=3, colors=MUTED, labelsize=9.5)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda value, _pos: number(value)))
    ax.set_axisbelow(True)
    ax.yaxis.grid(color=GRID, linewidth=0.7)
    for side in ["top", "right"]:
        ax.spines[side].set_visible(False)
    for side in ["left", "bottom"]:
        ax.spines[side].set_color("#bdccd4")
    handles = [Patch(facecolor=color, edgecolor="none", label=label)
               for _field, label, color in OBJECTIVES]
    handles.append(Line2D([0], [0], marker="D", linestyle="none", markersize=6.5,
                          markerfacecolor="white", markeredgecolor=INK,
                          markeredgewidth=1.4, label="Representative sensitivity"))
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.824, 0.316),
               ncol=1, frameon=False, fontsize=9.2, labelcolor=INK,
               handlelength=1.5, labelspacing=0.6)


def draw_support(fig: plt.Figure, d: pd.DataFrame) -> None:
    ax = fig.add_axes([0.060, 0.163, 0.890, 0.102])
    ax.axis("off")
    rows = []
    for lineage, label in LINEAGES.items():
        primary = get_row(d, lineage, "informative")
        representative = get_row(d, lineage, "representative")
        rep = (f"{int(representative.n_cohorts)} / {int(representative.n_focals)} / "
               f"{int(representative.n_groups)}") if representative.n_cohorts > 0 else "Unsupported"
        rows.append([
            label,
            f"{int(primary.source_cohorts)} → {int(primary.rankable_cohorts)} → {int(primary.n_cohorts)}",
            f"{int(primary.n_focals)} / {int(primary.n_groups)}" if primary.n_cohorts > 0 else "—",
            percentage(primary.original_weight_retained) + " / " + percentage(primary.rankable_weight_retained),
            rep, percentage(primary.mean_area_optimum_score), percentage(primary.best_fixed_mean_score),
        ])
    headers = ["Lineage", "Cohorts\nsource → rankable → informative", "Focals /\ngroups",
               "Original / rankable\nweight retained", "Representative\ncohorts / focals / groups",
               "Mean local\noptimum K", "Best fixed\nmean K"]
    table = ax.table(cellText=rows, colLabels=headers, cellLoc="center", colLoc="center",
                     loc="center", bbox=[0, 0, 1, 1],
                     colWidths=[0.10, 0.21, 0.10, 0.17, 0.18, 0.12, 0.12])
    table.auto_set_font_size(False)
    table.set_fontsize(9.0)
    for (row, column), cell in table.get_celld().items():
        cell.set_edgecolor("#d6e0e6")
        cell.set_linewidth(0.45)
        cell.set_facecolor("#eaf0f4" if row == 0 else "white")
        cell.get_text().set_color(INK if row == 0 else MUTED)
        if row == 0:
            cell.set_height(0.40)
            cell.get_text().set_fontweight("bold")
        else:
            cell.set_height(0.30)


def render(d: pd.DataFrame, out: Path) -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.unicode_minus": True, "svg.fonttype": "none",
        "svg.hashsalt": "mr11-multi-area-resource-v1",
    })
    fig = plt.figure(figsize=(14.5, 9.0), facecolor="white")
    fig.text(0.060, 0.971, "MR11  |  One resource-covering alternative across all source areas",
             ha="left", va="top", color=INK, fontsize=21, fontweight="bold")
    fig.text(0.060, 0.920,
             "Source areas and the candidate pool stay fixed within each focal-species × "
             "broad-region cohort. All source areas contribute, including flat-score areas.",
             ha="left", color=MUTED, fontsize=10.7)
    fig.text(0.080, 0.864, "A  |  Multi-area top-set classes",
             fontsize=13.2, fontweight="bold", color=INK)
    fig.text(0.080, 0.833, "Resource coverage K · informative and representative subsets",
             fontsize=10.3, color=MUTED)
    fig.text(0.690, 0.864, "B  |  Cost of one fixed candidate",
             fontsize=13.2, fontweight="bold", color=INK)
    fig.text(0.690, 0.833, "Separate objectives may select different species",
             fontsize=10.1, color=MUTED)
    draw_classes(fig, d)
    draw_losses(fig, d)
    draw_support(fig, d)
    fig.text(0.060, 0.121,
             "All optima and losses use the cohort's globally common candidate pool, "
             "not its full area-specific alternatives. Small regret does not imply high absolute resource coverage.",
             fontsize=9.5, color=MUTED)
    fig.text(0.060, 0.090,
             "Worst-area bars average each cohort's minimized worst-area loss. "
             "Mean and worst-area objectives can choose different species; both are in-sample lower bounds, not prediction.",
             fontsize=9.5, color=MUTED)
    fig.text(0.060, 0.059,
             "Informative cohorts have ≥3 source areas and ≥3 varying-score areas. "
             "Representative also requires ≥3 common candidates and ≥3 focal resources in every source area.",
             fontsize=9.5, color=MUTED)
    fig.text(0.060, 0.028,
             "Focal-first weights balance species and represented groups; source "
             "areas retain equal weights. Repeated cohorts are not independent; no confidence intervals or realized replacement claim.",
             fontsize=9.5, color=MUTED)
    stem = out / "mr11_multi_area_resource_coverage"
    fig.savefig(stem.with_suffix(".png"), dpi=180, facecolor="white",
                metadata={"Software": "MR11 frozen-summary multi-area renderer"})
    fig.savefig(stem.with_suffix(".svg"), facecolor="white",
                metadata={"Date": None, "Creator": "MR11 frozen-summary multi-area renderer"})
    plt.close(fig)


def true_flag(series: pd.Series) -> pd.Series:
    return series.astype(str).str.strip().str.lower().eq("true")


def load_nonjoint_cases(out: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    cohorts = pd.read_csv(out / "metric_cohorts.csv", dtype={"group": str})
    needed = {"cohort_id", "domain", "lineage", "group", "focal", "metric",
              "is_informative", "joint_optimum", "source_areas", "common_alternatives",
              "n_source_areas", "n_common_alternatives", "n_varying_areas",
              "minimum_mean_loss", "minimum_worst_loss", "minimum_mean_set",
              "minimum_worst_set", "representative_eligible"}
    require(needed <= set(cohorts.columns), "Exception cohort schema")
    # Select the complete exception set, without species names or outcome sizes.
    base = cohorts[cohorts.domain.eq("resource") & cohorts.metric.eq("coverage") &
                   true_flag(cohorts.is_informative)].copy()
    joint_flags = base.joint_optimum.astype(str).str.lower()
    require(joint_flags.isin(["true", "false"]).all(),
            "Every informative cohort requires a joint-optimum flag")
    q = base[joint_flags.eq("false")].copy()
    require(not q.cohort_id.duplicated().any(), "Unique exception cohorts")
    q = q.sort_values(["lineage", "group", "focal"]).reset_index(drop=True)
    if q.empty:
        return q, pd.DataFrame(), pd.DataFrame()
    cells = pd.read_csv(out / "alternative_area_scores.csv", dtype={"group": str})
    maxima = pd.read_csv(out / "metric_area_scores.csv", dtype={"group": str})
    cells = cells[cells.cohort_id.isin(q.cohort_id)].copy()
    maxima = maxima[maxima.cohort_id.isin(q.cohort_id) &
                    maxima.metric.eq("coverage")].copy()
    require(not cells.duplicated(["cohort_id", "alternative", "area"]).any(),
            "Unique candidate-area exception cells")
    require(not maxima.duplicated(["cohort_id", "area"]).any(),
            "Unique saved area top sets")
    for cohort in q.itertuples():
        areas = str(cohort.source_areas).split("|")
        alternatives = str(cohort.common_alternatives).split("|")
        z = cells[cells.cohort_id.eq(cohort.cohort_id)]
        tops = maxima[maxima.cohort_id.eq(cohort.cohort_id)]
        require(len(areas) == cohort.n_source_areas and
                len(alternatives) == cohort.n_common_alternatives,
                "Saved source dimensions")
        require(set(z.area) == set(areas) and set(tops.area) == set(areas) and
                set(z.alternative) == set(alternatives) and
                len(z) == len(areas) * len(alternatives), "Complete exception matrices")
        require(np.isfinite(z.coverage).all() and z.coverage.between(0, 1).all(),
                "Exception coverage cell bounds")
        require(z.groupby("area").focal_n.nunique().eq(1).all() and
                z.groupby("area").area_name.nunique().eq(1).all(),
                "Partner-invariant area labels and focal counts")
        for record in tops.itertuples():
            top_set = set(str(record.top_set).split("|"))
            require(bool(top_set) and top_set <= set(alternatives), "Stored area maximizers")
            marked = z[z.area.eq(record.area) & z.alternative.isin(top_set)]
            require(np.allclose(marked.coverage, record.area_optimum_score,
                                atol=1e-12, rtol=0), "Stored maximum-score identity")
        for name in ["minimum_mean_set", "minimum_worst_set"]:
            chosen = set(str(getattr(cohort, name)).split("|"))
            require(bool(chosen) and chosen <= set(alternatives), "Stored fixed-candidate identities")
    return q, cells, maxima


def species_label(value: str) -> str:
    return value[:1].upper() + value[1:]


def short_area_name(value: str) -> str:
    replacements = {"Brazil West-Central": "Brazil W-C", "Brazil Northeast": "Brazil NE",
                    "Brazil Southeast": "Brazil SE", "Brazil North": "Brazil N",
                    "Brazil South": "Brazil S", "French Guiana": "Fr. Guiana",
                    "Bangladesh": "Banglad.",
                    "East Himalaya": "E. Him.", "West Himalaya": "W. Him."}
    return replacements.get(value, value)


def save_nonjoint(fig: plt.Figure, out: Path) -> None:
    stem = out / "mr11_nonjoint_cases"
    fig.savefig(stem.with_suffix(".png"), dpi=180, facecolor="white",
                metadata={"Software": "MR11 complete exception atlas renderer"})
    fig.savefig(stem.with_suffix(".svg"), facecolor="white",
                metadata={"Date": None, "Creator": "MR11 complete exception atlas renderer"})
    plt.close(fig)


def render_nonjoint_cases(out: Path) -> None:
    cohorts, cells, maxima = load_nonjoint_cases(out)
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.unicode_minus": True, "svg.fonttype": "none",
        "svg.hashsalt": "mr11-multi-area-resource-v1",
    })
    count = len(cohorts)
    if count == 0:
        fig = plt.figure(figsize=(11, 4), facecolor="white")
        fig.text(0.07, 0.80, "MR11  |  No informative coverage exceptions",
                 fontsize=20, color=INK, fontweight="bold")
        fig.text(0.07, 0.52,
                 "No informative full-resource K cohort lacks a joint optimum.\n"
                 "No heatmap examples have been selected or substituted.",
                 fontsize=13, color=MUTED, linespacing=1.8)
        save_nonjoint(fig, out)
        return
    ncols = min(2, count)
    nrows = (count + ncols - 1) // ncols
    row_sizes = [int(cohorts.iloc[r * ncols:(r + 1) * ncols].n_common_alternatives.max())
                 for r in range(nrows)]
    row_heights = [2.30 + 0.36 * rows for rows in row_sizes]
    height = 1.50 + sum(row_heights) + 2.20
    fig = plt.figure(figsize=(16, height), facecolor="white")
    count_word = {1: "one", 2: "two", 3: "three", 4: "four"}.get(count, str(count))
    fig.text(0.055, 1 - 0.30 / height,
             f"MR11  |  All {count_word} informative coverage exceptions",
             ha="left", va="top", color=INK, fontsize=23, fontweight="bold")
    fig.text(0.055, 1 - 0.91 / height,
             "Every informative full-resource K cohort without a joint optimum is shown; "
             "every source area and every globally common candidate is retained.",
             ha="left", color=MUTED, fontsize=11.4)
    cmap = plt.get_cmap("viridis")
    top = height - 1.50
    image = None
    for index, cohort in enumerate(cohorts.itertuples()):
        row_index, column = divmod(index, ncols)
        header = top - sum(row_heights[:row_index])
        panel_left = [0.055, 0.545][column]
        areas = str(cohort.source_areas).split("|")
        alternatives = str(cohort.common_alternatives).split("|")
        z = cells[cells.cohort_id.eq(cohort.cohort_id)]
        tops = maxima[maxima.cohort_id.eq(cohort.cohort_id)].set_index("area")
        matrix = z.pivot(index="alternative", columns="area", values="coverage").loc[alternatives, areas]
        meta = z[["area", "area_name", "focal_n"]].drop_duplicates().set_index("area").loc[areas]
        mean_set = set(str(cohort.minimum_mean_set).split("|"))
        worst_set = set(str(cohort.minimum_worst_set).split("|"))
        fig.text(panel_left, header / height,
                 f"{chr(65 + index)}  |  {species_label(cohort.focal)} · L2 {cohort.group}",
                 fontsize=14.0, fontweight="bold", color=INK)
        fig.text(panel_left, (header - 0.29) / height,
                 f"Minimum mean gap: {100 * cohort.minimum_mean_loss:.3f} pp   ·   "
                 f"Minimax gap: {100 * cohort.minimum_worst_loss:.3f} pp",
                 fontsize=10.5, color=MUTED)
        matrix_height = 0.36 * len(alternatives)
        matrix_bottom = header - 0.70 - matrix_height
        ax = fig.add_axes([panel_left + 0.135, matrix_bottom / height,
                           0.295, matrix_height / height])
        image = ax.imshow(matrix.to_numpy(float), cmap=cmap, vmin=0, vmax=1,
                          aspect="auto", interpolation="nearest")
        row_labels = []
        for alternative in alternatives:
            flags = []
            if alternative in mean_set:
                flags.append("M")
            if alternative in worst_set:
                flags.append("W")
            row_labels.append(species_label(alternative) +
                              (" [" + ",".join(flags) + "]" if flags else ""))
        ax.set_yticks(range(len(alternatives)), row_labels, fontsize=9.5)
        column_labels = []
        for area in areas:
            record = meta.loc[area]
            label = f"{area}\n{short_area_name(str(record.area_name))}\nn={int(record.focal_n)}"
            if record.focal_n < 3:
                label += "*"
            column_labels.append(label)
        ax.set_xticks(range(len(areas)), column_labels,
                      fontsize=8.6 if len(areas) >= 7 else 9.1)
        ax.tick_params(axis="both", length=0, pad=7, colors=INK)
        ax.set_xticks(np.arange(-0.5, len(areas), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(alternatives), 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=0.65, alpha=0.65)
        ax.tick_params(which="minor", length=0)
        for spine in ax.spines.values():
            spine.set_visible(False)
        for j, area in enumerate(areas):
            top_set = set(str(tops.loc[area, "top_set"]).split("|"))
            for i, alternative in enumerate(alternatives):
                value = float(matrix.loc[alternative, area])
                label = f"{value:.2f}" + (" ★" if alternative in top_set else "")
                ax.text(j, i, label, ha="center", va="center",
                        fontsize=9.1 if len(areas) >= 7 else 9.9,
                        color="white" if value < 0.58 else INK)
            if meta.loc[area, "focal_n"] < 3:
                ax.add_patch(Rectangle((j - 0.5, -0.5), 1, len(alternatives),
                                       facecolor="none", edgecolor="#b44b40",
                                       linewidth=2.0, linestyle=":"))
                ax.get_xticklabels()[j].set_color("#a13e34")
        note_y = matrix_bottom - 0.88
        fig.text(panel_left, note_y / height,
                 f"{len(areas)} source areas · {len(alternatives)} common candidates · "
                 f"{int(cohort.n_varying_areas)} varying-score areas",
                 fontsize=9.8, color=MUTED)
        representative = str(cohort.representative_eligible).lower() == "true"
        reasons = []
        if len(alternatives) < 3:
            reasons.append(f"only {len(alternatives)} common candidates")
        small = meta[meta.focal_n < 3]
        reasons.extend(f"{area} has {int(record.focal_n)} focal resource " +
                       ("taxon" if record.focal_n == 1 else "taxa")
                       for area, record in small.iterrows())
        note = "Representative subset: included" if representative else (
            "Representative excluded: " + "; ".join(reasons))
        fig.text(panel_left, (note_y - 0.25) / height, note,
                 fontsize=9.8, color="#a13e34" if len(small) else MUTED)
        if mean_set != worst_set:
            fig.text(panel_left, (note_y - 0.54) / height,
                     "M: " + "; ".join(species_label(v) for v in sorted(mean_set)),
                     fontsize=9.8, color=INK)
            fig.text(panel_left, (note_y - 0.80) / height,
                     "W: " + "; ".join(species_label(v) for v in sorted(worst_set)),
                     fontsize=9.8, color=INK)
    cax = fig.add_axes([0.215, 1.78 / height, 0.575, 0.14 / height])
    bar = fig.colorbar(image, cax=cax, orientation="horizontal", ticks=[0, 0.25, 0.5, 0.75, 1])
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=9.6, length=3, colors=MUTED)
    bar.set_label("K · fraction of focal native-listed recorded food taxa covered", color=INK,
                  fontsize=10.3, labelpad=6)
    fig.text(0.055, 1.09 / height,
             "★  Local K maximum, including ties      [M]  Minimum mean-loss candidate      "
             "[W]  Minimum worst-area-loss candidate      n = focal local resource taxa",
             fontsize=10.1, color=INK)
    fig.text(0.055, 0.74 / height,
             "Cells are rounded for display; starred maxima and selected-candidate "
             "identities come directly from saved MR11 output. Red dotted columns retain fewer than 3 focal resource taxa.",
             fontsize=9.6, color=MUTED)
    fig.text(0.055, 0.42 / height,
             "The mean-loss and minimax objectives may select different species. "
             "Gaps are in-sample recorded-resource coverage losses, not observed dietary changes or biological compensation.",
             fontsize=9.6, color=MUTED)
    save_nonjoint(fig, out)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    d = read_summary(args.output_dir / "summary.csv")
    render(d, args.output_dir)
    render_nonjoint_cases(args.output_dir)
    print("MR11 figures rendered: mr11_multi_area_resource_coverage.{png,svg}; "
          "mr11_nonjoint_cases.{png,svg}")


if __name__ == "__main__":
    main()
