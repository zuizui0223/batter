"""Render the MR8 descriptive atlas from its frozen area summary.

Usage: python render_mr8_atlas.py OUTPUT_DIRECTORY GEOJSON_PATH

This renderer does not estimate effects, reconstruct diets, or change support.
It uses the already-computed paired area metrics in area_summary.csv. GeoJSON
is drawn directly with matplotlib, including polygon holes and date-line wraps.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.cm import ScalarMappable
from matplotlib.patches import Patch, PathPatch
from matplotlib.path import Path as MplPath
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd


REQUIRED = {
    "lineage", "group", "area", "area_name", "n_pairs", "n_bats", "n_eff",
    "co_incidences", "coverage_of_all_opportunity", "wing_distance",
    "resource_distance", "wing_rank", "resource_rank", "rank_gap",
    "thin_support", "single_pair",
}
REGIONS = {
    "new_world": {"name": "New World", "family": "Phyllostomidae",
                  "extent": (-120.0, -32.0, -57.0, 34.0)},
    "old_world": {"name": "Old World", "family": "Pteropodidae",
                  "extent": (-20.0, 151.0, -36.0, 50.0)},
}
INK = "#253746"
MUTED = "#52636e"
NO_DATA = "#e2e6e8"
OCEAN = "#f5f9fc"
SINGLE = "#753b85"


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def parse_bool(series: pd.Series, name: str) -> pd.Series:
    values = series.astype(str).str.strip().str.lower()
    require(values.isin(["true", "false"]).all(), f"Invalid {name} flag")
    return values.eq("true")


def read_summary(path: Path) -> pd.DataFrame:
    d = pd.read_csv(path, dtype={"lineage": str, "group": str, "area": str})
    require(REQUIRED <= set(d.columns),
            f"Missing area-summary columns: {sorted(REQUIRED - set(d.columns))}")
    require(not d.duplicated(["lineage", "area"]).any(), "Duplicate lineage-area")
    require(set(d.lineage) == set(REGIONS), "Expected both separate lineages")
    for name in ["thin_support", "single_pair"]:
        d[name] = parse_bool(d[name], name)
    matched = d.n_pairs.gt(0)
    require(d.loc[matched, ["wing_rank", "resource_rank", "rank_gap"]]
            .notna().all().all(), "Matched areas require computed map metrics")
    require(np.allclose(d.loc[matched, "rank_gap"],
                        d.loc[matched, "resource_rank"] -
                        d.loc[matched, "wing_rank"], atol=1e-10, rtol=0),
            "Rank-gap sign is resource minus wing")
    require((d.single_pair == d.n_pairs.eq(1)).all(), "Single-pair flag mismatch")
    require((d.loc[matched, "thin_support"] ==
             (d.loc[matched, "n_pairs"].lt(5) |
              d.loc[matched, "n_bats"].lt(4))).all(), "Thin-support flag mismatch")
    for name in ["wing_rank", "resource_rank", "coverage_of_all_opportunity"]:
        values = d[name].dropna()
        require(values.between(-1e-10, 1 + 1e-10).all(), f"{name} outside [0, 1]")
    return d


def unwrap_ring(ring: list, outer_center: float | None = None) -> np.ndarray:
    xy = np.asarray(ring, dtype=float)[:, :2].copy()
    require(xy.ndim == 2 and xy.shape[1] == 2, "Polygon coordinates")
    xy[:, 0] = np.rad2deg(np.unwrap(np.deg2rad(xy[:, 0])))
    if outer_center is not None:
        xy[:, 0] += 360 * round((outer_center - float(xy[:, 0].mean())) / 360)
    if not np.array_equal(xy[0], xy[-1]):
        xy = np.vstack([xy, xy[0]])
    return xy


def ring_area(xy: np.ndarray) -> float:
    return float(np.sum(xy[:-1, 0] * xy[1:, 1] -
                        xy[1:, 0] * xy[:-1, 1]) / 2)


def polygon_path(rings: list, shift: float) -> MplPath:
    outer = unwrap_ring(rings[0])
    center = float(outer[:, 0].mean())
    vertices, codes = [], []
    for index, ring in enumerate(rings):
        xy = outer.copy() if index == 0 else unwrap_ring(ring, center)
        if len(xy) < 4:
            continue
        # Nonzero fill: outer CCW, holes CW, independent of source orientation.
        area = ring_area(xy)
        if (index == 0 and area < 0) or (index > 0 and area > 0):
            xy = xy[::-1].copy()
        xy[:, 0] += shift
        command = np.full(len(xy), MplPath.LINETO, dtype=np.uint8)
        command[0] = MplPath.MOVETO
        command[-1] = MplPath.CLOSEPOLY
        vertices.append(xy)
        codes.append(command)
    require(bool(vertices), "Empty polygon path")
    return MplPath(np.vstack(vertices), np.concatenate(codes))


def geometry_paths(geo: dict, extent: tuple) -> dict[str, list[MplPath]]:
    west, east, south, north = extent
    result = {}
    for feature in geo["features"]:
        code = str(feature["properties"]["LEVEL3_COD"])
        geometry = feature["geometry"]
        require(geometry["type"] in ["Polygon", "MultiPolygon"],
                "Unsupported geometry type")
        polygons = ([geometry["coordinates"]] if geometry["type"] == "Polygon"
                    else geometry["coordinates"])
        paths = []
        for rings in polygons:
            outer = unwrap_ring(rings[0])
            if outer[:, 1].max() < south or outer[:, 1].min() > north:
                continue
            for shift in [-360.0, 0.0, 360.0]:
                x = outer[:, 0] + shift
                if x.max() < west or x.min() > east:
                    continue
                paths.append(polygon_path(rings, shift))
        if paths:
            result[code] = paths
    return result


def longitude(value: float, _position: int) -> str:
    if abs(value) < 1e-10:
        return "0°"
    return f"{abs(value):.0f}°{'W' if value < 0 else 'E'}"


def latitude(value: float, _position: int) -> str:
    if abs(value) < 1e-10:
        return "0°"
    return f"{abs(value):.0f}°{'S' if value < 0 else 'N'}"


def setup_axes(ax: plt.Axes, lineage: str, first_column: bool) -> None:
    west, east, south, north = REGIONS[lineage]["extent"]
    ax.set(xlim=(west, east), ylim=(south, north))
    ax.set_aspect("equal", adjustable="box")
    ax.set_facecolor(OCEAN)
    ax.set_xticks(np.arange(-120, -20, 20) if lineage == "new_world"
                  else np.arange(0, 151, 30))
    ax.set_yticks([value for value in np.arange(-40, 41, 20)
                  if south <= value <= north])
    # Tick placement must not expand the geometry-culling extent.
    ax.set(xlim=(west, east), ylim=(south, north))
    ax.xaxis.set_major_formatter(FuncFormatter(longitude))
    ax.yaxis.set_major_formatter(FuncFormatter(latitude))
    ax.tick_params(length=0, pad=4, labelsize=8.5, colors=MUTED,
                   labelleft=first_column)
    ax.set_axisbelow(True)
    ax.grid(color="#d3dde3", linewidth=0.45, alpha=0.72)
    for spine in ax.spines.values():
        spine.set_color("#c6d2da")
        spine.set_linewidth(0.7)
    if first_column:
        ax.text(0.018, 0.025,
                REGIONS[lineage]["name"] + "\n" + REGIONS[lineage]["family"],
                transform=ax.transAxes, ha="left", va="bottom", color=INK,
                fontsize=10.5, linespacing=1.35,
                bbox={"boxstyle": "round,pad=0.35", "facecolor": "white",
                      "edgecolor": "none", "alpha": 0.88}, zorder=20)


def draw_panel(ax: plt.Axes, rows: pd.DataFrame, paths: dict,
               metric: str, cmap, norm, support_panel: bool = False) -> None:
    lookup = rows.set_index("area")
    for code, pieces in paths.items():
        row = lookup.loc[code] if code in lookup.index else None
        valid = row is not None and pd.notna(row[metric])
        if valid and support_panel:
            valid = pd.notna(row.coverage_of_all_opportunity)
            if metric == "n_pairs":
                valid = valid and row.n_pairs > 0
        elif valid:
            valid = row.n_pairs > 0
        face = cmap(norm(float(row[metric]))) if valid else NO_DATA
        for path in pieces:
            ax.add_patch(PathPatch(path, facecolor=face, edgecolor="#6f7d86",
                                   linewidth=0.37, zorder=2, rasterized=False))
    # Draw flags after all fills, so a neighboring area's fill cannot hide them.
    for code, row in lookup.iterrows():
        if code not in paths or row.n_pairs <= 0:
            continue
        if row.thin_support:
            for path in paths[code]:
                ax.add_patch(PathPatch(path, facecolor="none", edgecolor="#263746",
                                       linewidth=0, hatch="///", alpha=0.46,
                                       zorder=3))
        if row.single_pair:
            for path in paths[code]:
                ax.add_patch(PathPatch(path, facecolor="none", edgecolor=SINGLE,
                                       linewidth=1.0, zorder=4))


def colorbar(fig: plt.Figure, position: list, cmap, norm,
             label: str, ticks: list, ticklabels: list | None = None) -> None:
    axis = fig.add_axes(position)
    bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=axis,
                       orientation="horizontal", ticks=ticks)
    if ticklabels is not None:
        bar.ax.set_xticklabels(ticklabels)
    bar.ax.tick_params(labelsize=9, length=3, color=MUTED, labelcolor=MUTED)
    bar.outline.set_visible(False)
    bar.set_label(label, fontsize=10, color=INK, labelpad=6)


def save(fig: plt.Figure, stem: Path) -> None:
    fig.savefig(stem.with_suffix(".png"), dpi=180, facecolor="white",
                metadata={"Software": "MR8 frozen-summary atlas renderer"})
    fig.savefig(stem.with_suffix(".svg"), facecolor="white",
                metadata={"Date": None, "Creator": "MR8 frozen-summary atlas renderer"})
    plt.close(fig)


def legend(fig: plt.Figure, no_data_label: str, y: float = 0.092) -> None:
    handles = [
        Patch(facecolor=NO_DATA, edgecolor="#6f7d86", label=no_data_label),
        Patch(facecolor="white", edgecolor="#263746", hatch="///",
              label="Thin support: <5 pairs or <4 species"),
        Patch(facecolor="white", edgecolor=SINGLE, linewidth=1.2,
              label="Single species pair"),
    ]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(0.52, y),
               frameon=False, ncol=3, fontsize=10, labelcolor=INK,
               handlelength=2.0, handleheight=1.4, columnspacing=2.2)


def render_atlas(d: pd.DataFrame, paths: dict, out: Path) -> None:
    fig = plt.figure(figsize=(18, 13.2), facecolor="white")
    grid = fig.add_gridspec(2, 3, left=0.060, right=0.985, top=0.866,
                           bottom=0.205, hspace=0.18, wspace=0.085,
                           height_ratios=[1.8, 1.0])
    seq = plt.get_cmap("viridis")
    div = plt.get_cmap("RdBu_r")
    norm, gap_norm = colors.Normalize(0, 1), colors.Normalize(-1, 1)
    specs = [
        ("wing_rank", seq, norm, "Wing-trait disparity"),
        ("resource_rank", seq, norm, "Resource disparity"),
        ("rank_gap", div, gap_norm, "Resource rank − wing rank"),
    ]
    for row_index, lineage in enumerate(REGIONS):
        for column, (metric, cmap, scale, _title) in enumerate(specs):
            ax = fig.add_subplot(grid[row_index, column])
            setup_axes(ax, lineage, column == 0)
            draw_panel(ax, d[d.lineage == lineage], paths[lineage], metric,
                       cmap, scale)
    fig.text(0.060, 0.968, "MR8  |  Matched-pair geography", fontsize=24,
             fontweight="bold", color=INK, ha="left", va="top")
    fig.text(0.060, 0.930,
             "Wing and resource metrics use identical species pairs and weights "
             "within each area; species composition can differ between areas.",
             fontsize=12.1, color=MUTED, ha="left")
    for x, (_, _, _, title) in zip([0.204, 0.522, 0.840], specs):
        fig.text(x, 0.892, title, ha="center", fontsize=14,
                 fontweight="bold", color=INK)
    colorbar(fig, [0.087, 0.157, 0.240, 0.014], seq, norm,
             "Within-lineage percentile · larger = more disparate",
             [0, 0.5, 1], ["0", "50", "100"])
    colorbar(fig, [0.404, 0.157, 0.240, 0.014], seq, norm,
             "Within-lineage percentile · larger = more disparate",
             [0, 0.5, 1], ["0", "50", "100"])
    colorbar(fig, [0.720, 0.157, 0.240, 0.014], div, gap_norm,
             "Blue: wing ranks higher    Red: resource ranks higher",
             [-1, -0.5, 0, 0.5, 1], ["−100", "−50", "0", "+50", "+100"])
    legend(fig, "No matched pair")
    fig.text(0.060, 0.056,
             "Percentile differences are in percentage points. TDWG level-3 "
             "areas; ranks are calculated separately for each lineage, with tied ranks averaged.",
             fontsize=10.3, color=MUTED)
    fig.text(0.060, 0.034,
             "The rank gap compares geographic order only; it is not a trait–resource "
             "effect size. These are matched-pair summaries, not whole-community functional diversity.",
             fontsize=10.3, color=MUTED)
    fig.text(0.060, 0.012,
             "Mapped ranges and native plant checklists describe opportunity, "
             "not verified local co-occurrence or feeding.",
             fontsize=10.3, color=MUTED)
    save(fig, out / "mr8_matched_pair_atlas")


def render_support(d: pd.DataFrame, paths: dict, out: Path) -> None:
    fig = plt.figure(figsize=(14, 12.5), facecolor="white")
    grid = fig.add_gridspec(2, 2, left=0.073, right=0.980, top=0.860,
                           bottom=0.225, hspace=0.18, wspace=0.10,
                           height_ratios=[1.8, 1.0])
    pair_cmap = plt.get_cmap("cividis")
    coverage_cmap = plt.get_cmap("viridis")
    maximum = max(1, int(d.n_pairs.max()))
    pair_norm = colors.Normalize(0, maximum)
    coverage_norm = colors.Normalize(0, 1)
    specs = [("n_pairs", pair_cmap, pair_norm),
             ("coverage_of_all_opportunity", coverage_cmap, coverage_norm)]
    for row_index, lineage in enumerate(REGIONS):
        for column, (metric, cmap, scale) in enumerate(specs):
            ax = fig.add_subplot(grid[row_index, column])
            setup_axes(ax, lineage, column == 0)
            draw_panel(ax, d[d.lineage == lineage], paths[lineage], metric,
                       cmap, scale, support_panel=True)
    fig.text(0.073, 0.965, "MR8  |  Coverage of the matched comparison",
             fontsize=22, fontweight="bold", color=INK, ha="left", va="top")
    fig.text(0.073, 0.926,
             "Trait and resource values share the same retained pairs; "
             "mapped regions differ in how much of the eligible opportunity they retain.",
             fontsize=11.1, color=MUTED)
    fig.text(0.287, 0.888, "Unique matched species pairs", ha="center",
             fontsize=13.5, fontweight="bold", color=INK)
    fig.text(0.759, 0.888, "Retained co-range opportunity", ha="center",
             fontsize=13.5, fontweight="bold", color=INK)
    step = 5 if maximum >= 10 else 1
    ticks = list(range(0, maximum + 1, step))
    if ticks[-1] != maximum:
        ticks.append(maximum)
    colorbar(fig, [0.110, 0.178, 0.355, 0.015], pair_cmap, pair_norm,
             "Species pairs · repeated across regions", ticks)
    colorbar(fig, [0.580, 0.178, 0.355, 0.015], coverage_cmap, coverage_norm,
             "Retained share of eligible co-range weight", [0, 0.25, 0.5, 0.75, 1],
             ["0%", "25%", "50%", "75%", "100%"])
    legend(fig, "No plotted value (definitions below)", y=0.105)
    fig.text(0.073, 0.069,
             "Gray in pair map: no matched pair. Gray in coverage map: no eligible "
             "opportunity; 0% means eligible opportunity exists but no pair is retained.",
             fontsize=9.7, color=MUTED)
    fig.text(0.073, 0.049,
             "Retained weight requires measured wings for both species and "
             "nonempty regional native-resource lists; denominator: all eligible external-diet pair opportunities.",
             fontsize=9.7, color=MUTED)
    fig.text(0.073, 0.029,
             "Weight is the number of shared mapped-range cells. The effective "
             "pair count (n_eff) and exact values are retained in area_summary.csv.",
             fontsize=9.7, color=MUTED)
    fig.text(0.073, 0.009,
             "A colored botanical area is not evidence that every mapped cell "
             "contains the species or that the listed plants are locally consumed.",
             fontsize=9.7, color=MUTED)
    save(fig, out / "mr8_support_atlas")


def render_raw(d: pd.DataFrame, paths: dict, out: Path) -> None:
    """Map the already-computed raw area means on their distinct scales."""
    fig = plt.figure(figsize=(14, 12.5), facecolor="white")
    grid = fig.add_gridspec(2, 2, left=0.073, right=0.980, top=0.860,
                           bottom=0.225, hspace=0.18, wspace=0.10,
                           height_ratios=[1.8, 1.0])
    wing_cmap = plt.get_cmap("cividis")
    resource_cmap = plt.get_cmap("viridis")
    maximum = float(d.loc[d.n_pairs.gt(0), "wing_distance"].max())
    require(np.isfinite(maximum) and maximum > 0, "Raw wing scale")
    wing_norm = colors.Normalize(0, maximum)
    resource_norm = colors.Normalize(0, 1)
    specs = [("wing_distance", wing_cmap, wing_norm),
             ("resource_distance", resource_cmap, resource_norm)]
    for row_index, lineage in enumerate(REGIONS):
        for column, (metric, cmap, scale) in enumerate(specs):
            ax = fig.add_subplot(grid[row_index, column])
            setup_axes(ax, lineage, column == 0)
            draw_panel(ax, d[d.lineage == lineage], paths[lineage], metric,
                       cmap, scale)
    fig.text(0.073, 0.965, "MR8  |  Raw matched-pair disparity",
             fontsize=22, fontweight="bold", color=INK, ha="left", va="top")
    fig.text(0.073, 0.926,
             "Within each area, both means use the same pairs and shared-range "
             "cell weights. The two columns have different units and color scales.",
             fontsize=11.1, color=MUTED)
    fig.text(0.287, 0.888, "Wing-trait distance", ha="center",
             fontsize=13.5, fontweight="bold", color=INK)
    fig.text(0.759, 0.888, "Regional resource dissimilarity", ha="center",
             fontsize=13.5, fontweight="bold", color=INK)
    wing_ticks = np.linspace(0, maximum, 5)
    colorbar(fig, [0.110, 0.178, 0.355, 0.015], wing_cmap, wing_norm,
             "Mean pair RMS distance in standardized log(AR), log(WL)",
             wing_ticks.tolist(), [f"{value:.2f}" for value in wing_ticks])
    colorbar(fig, [0.580, 0.178, 0.355, 0.015], resource_cmap, resource_norm,
             "Mean pair Jaccard dissimilarity: 1 − regional overlap",
             [0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.50", "0.75", "1.00"])
    legend(fig, "No matched pair", y=0.105)
    fig.text(0.073, 0.069,
             "Wing axes use the frozen standardization of 264 measured species; "
             "the wing color scale is shared between lineage panels, without a pooled test.",
             fontsize=9.7, color=MUTED)
    fig.text(0.073, 0.049,
             "Resource distance is based on documented external food lists "
             "filtered by native plant checklists. Regional reference-list exclusions can also differ.",
             fontsize=9.7, color=MUTED)
    fig.text(0.073, 0.029,
             "Larger values mean greater disparity within the corresponding "
             "metric; the raw magnitudes cannot be subtracted or directly compared across columns.",
             fontsize=9.7, color=MUTED)
    fig.text(0.073, 0.009,
             "These are matched-pair opportunity summaries, not whole-community "
             "functional diversity, verified local co-occurrence, or observed local feeding.",
             fontsize=9.7, color=MUTED)
    save(fig, out / "mr8_raw_disparity_atlas")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_directory", type=Path)
    parser.add_argument("geojson_path", type=Path)
    args = parser.parse_args()
    d = read_summary(args.output_directory / "area_summary.csv")
    geo = json.loads(args.geojson_path.read_text())
    codes = [str(f["properties"]["LEVEL3_COD"]) for f in geo["features"]]
    require(len(codes) == len(set(codes)), "Unique source geometry codes")
    require(set(d.area) <= set(codes), "Area summary has no matching geometry")
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.unicode_minus": True, "svg.hashsalt": "mr8-frozen-atlas-v1",
        "hatch.linewidth": 0.4, "svg.fonttype": "none",
    })
    paths = {lineage: geometry_paths(geo, settings["extent"])
             for lineage, settings in REGIONS.items()}
    render_atlas(d, paths, args.output_directory)
    render_support(d, paths, args.output_directory)
    render_raw(d, paths, args.output_directory)
    print("MR8 maps rendered: mr8_matched_pair_atlas.{png,svg}; "
          "mr8_support_atlas.{png,svg}; mr8_raw_disparity_atlas.{png,svg}")


if __name__ == "__main__":
    main()
