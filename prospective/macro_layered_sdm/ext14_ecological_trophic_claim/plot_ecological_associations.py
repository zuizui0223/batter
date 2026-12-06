#!/usr/bin/env python3
"""Plot archived B58E estimates read out by EXT14; no fitting or new intervals.

Usage:
    python plot_ecological_associations.py --results results --output presentation

The two panels have different responses, response standard deviations and
geographic support. Their coefficients are not compared or subtracted.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


SOURCE_ARCHIVE_SHA256 = "21239b35813c27bc69813f263398b0e9f650f85fe17e262db934feb6471e4465"
FULL_ORDER = ("total", "plant", "invertebrate", "vertebrate", "unknown")
CONDITIONAL_ORDER = ("total", "family", "genus_within_family", "species_within_genus")
FULL_REGIONS = ("Africa", "Australasia", "East_Asia", "Europe", "North_America", "South_America")
CONDITIONAL_REGIONS = ("Africa", "East_Asia", "North_America", "South_America")
LABELS = {
    "total": "Total", "plant": "Plant", "invertebrate": "Invertebrate",
    "vertebrate": "Vertebrate", "unknown": "Unknown diet",
    "family": "Family reference", "genus_within_family": "Genus within family",
    "species_within_genus": "Species within genus",
}
TEXT = "#25343F"
MUTED = "#5D6871"
BLUE = "#0072B2"
GREY = "#7A858E"


def require(condition: bool, message: str) -> None:
    if not bool(condition):
        raise ValueError(message)


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def file_record(path: Path) -> dict:
    return {"file": path.name, "bytes": path.stat().st_size, "sha256": digest(path)}


def signed(value: float) -> str:
    """Display rounding only; original floating point values remain unchanged."""
    return f"{value:+.3f}".replace("-", "\N{MINUS SIGN}")


def read_table(path: Path, order: tuple[str, ...], regions: tuple[str, ...], cells: int):
    table = pd.read_csv(path)
    required = {"scope", "component", "F", "ci95_lower", "ci95_upper",
                "cells", "regions", "positive_regions", "source_path", "units", "interval_scope"}
    require(required.issubset(table.columns), f"Missing required columns in {path.name}")
    require(len(table) == len(order) * (1 + len(regions)), f"Unexpected row count in {path.name}")
    require(set(table.component) == set(order), f"Unexpected components in {path.name}")
    require(set(table.scope) == {"global", *regions}, f"Unexpected geographic support in {path.name}")
    require(not table.duplicated(["scope", "component"]).any(), f"Duplicate rows in {path.name}")
    numerical = table[["F", "ci95_lower", "ci95_upper", "cells", "regions"]].to_numpy(float)
    require(np.isfinite(numerical).all(), f"Missing or non-finite plotted values in {path.name}")
    require((table.ci95_lower <= table.ci95_upper).all(), f"Reversed intervals in {path.name}")
    global_rows = table.loc[table.scope.eq("global")].set_index("component").loc[list(order)]
    require((global_rows.cells == cells).all(), f"Global cell count mismatch in {path.name}")
    require((global_rows.regions == len(regions)).all(), f"Global regional count mismatch in {path.name}")
    for component in order:
        local = table.loc[table.component.eq(component) & ~table.scope.eq("global")]
        require(set(local.scope) == set(regions), f"Regional rows missing for {component}")
        require((local.regions == 1).all(), f"Regional count must equal one for {component}")
        require(int(local.cells.sum()) == cells, f"Regional cell counts do not sum for {component}")
        require(abs(float(local.F.mean()) - float(global_rows.loc[component, "F"])) <= 1e-12,
                f"Stored equal-region point estimate differs for {component}")
        require(int((local.F > 0).sum()) == int(global_rows.loc[component, "positive_regions"]),
                f"Saved positive-region count differs for {component}")
    return table, global_rows


def panel(fig, rect, summary, order, region_count, xlim, ticks, xlabel):
    ax = fig.add_axes(rect)
    positions = np.arange(4, 4-len(order), -1)
    ax.set_xlim(*xlim)
    ax.set_ylim(-.5, 4.5)
    ax.set_xticks(ticks)
    for j, (component, y) in enumerate(zip(order, positions)):
        if j % 2 == 0:
            ax.axhspan(y-.43, y+.43, color="#F5F7F8", linewidth=0, zorder=0)
        row = summary.loc[component]
        color = TEXT if component == "total" else GREY if component in {"unknown", "species_within_genus"} else BLUE
        lo, hi, estimate = float(row.ci95_lower), float(row.ci95_upper), float(row.F)
        require(xlim[0] <= lo <= hi <= xlim[1], f"Plot would clip interval for {component}")
        require(xlim[0] <= estimate <= xlim[1], f"Plot would clip estimate for {component}")
        # Draw the original endpoints directly: never repair, truncate or recalculate them.
        ax.hlines(y+.03, lo, hi, color=color, linewidth=2.3, zorder=3)
        ax.vlines([lo, hi], y-.055, y+.115, color=color, linewidth=1.25, zorder=3)
        ax.scatter([estimate], [y+.03], s=62 if component == "total" else 51,
                   marker="D" if component == "total" else "o", color=color,
                   edgecolor="white", linewidth=.65, zorder=4)
        ax.text(-.045, y+.14, LABELS[component], transform=ax.get_yaxis_transform(),
                ha="right", va="center", fontsize=10.2,
                weight="bold" if component == "total" else "normal", clip_on=False)
        ax.text(-.045, y-.17, signed(estimate), transform=ax.get_yaxis_transform(),
                ha="right", va="center", fontsize=9.0, color=MUTED, clip_on=False)
        ax.text(1.125, y+.03, f"{int(row.positive_regions)}/{region_count}",
                transform=ax.get_yaxis_transform(), ha="center", va="center",
                fontsize=10, color=TEXT, clip_on=False)
    ax.axvline(0, color="#6B7781", linewidth=.95, linestyle=(0, (3, 3)), zorder=1)
    ax.grid(axis="x", color="#E2E7EB", linewidth=.6, zorder=0)
    ax.set_yticks([])
    ax.tick_params(axis="x", length=3, color="#AEB8C1", labelsize=9)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#B6C0C8")
    ax.spines["bottom"].set_linewidth(.65)
    ax.set_xlabel(xlabel, fontsize=9.5, labelpad=9)
    ax.text(1.125, 1.035, "Positive\npoint estimates", transform=ax.transAxes,
            ha="center", va="bottom", fontsize=8.1, color=MUTED, clip_on=False)
    return ax


def render(results: Path, output: Path, source_receipt: Path, dpi: int = 300) -> dict:
    require(50 <= dpi <= 1200, "PNG dpi must be between 50 and 1200")
    full_path = results / "full_roster_associations.csv"
    conditional_path = results / "conditional_plant_associations.csv"
    full_table, full = read_table(full_path, FULL_ORDER, FULL_REGIONS, 3774)
    conditional_table, conditional = read_table(conditional_path, CONDITIONAL_ORDER, CONDITIONAL_REGIONS, 3119)
    receipt = json.loads(source_receipt.read_text())
    require(receipt["successful_run"]["sha256"] == SOURCE_ARCHIVE_SHA256, "Wrong original archive receipt")
    require(receipt["successful_run"]["zip_crc"] == "PASS", "Unverified original archive CRC")
    require(receipt["status"] == "ORIGINAL_COMPONENT_JOINT_BOOTSTRAP_NOT_SAVED", "Wrong uncertainty receipt")
    require(((full.ci95_lower <= 0) & (full.ci95_upper >= 0)).all(), "Full-roster saved zero-crossing statement changed")
    negative_plant = conditional_table.loc[
        conditional_table.component.eq("total") & ~conditional_table.scope.eq("global") & conditional_table.F.lt(0), "scope"
    ].tolist()
    require(negative_plant == ["East_Asia"], "Conditional regional exception differs from archived result")
    require(float(conditional.loc["total", "ci95_lower"]) > 0, "Conditional plant mean interval differs from archived result")

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "text.color": TEXT,
        "axes.labelcolor": TEXT, "xtick.color": MUTED, "ytick.color": TEXT,
        "svg.fonttype": "none", "svg.hashsalt": "B59-EXT14-archived-readout", "pdf.fonttype": 42,
        "savefig.facecolor": "white", "figure.facecolor": "white",
    })
    fig = plt.figure(figsize=(14.4, 8.0))
    fig.text(.035, .955, "Forest structure: richness allocation and diet composition",
             fontsize=18, weight="bold")
    fig.text(.035, .913,
             "Archived B58E associations  |  Post-outcome readout  |  Original marginal 95% bootstrap intervals",
             fontsize=10.5, color=MUTED)
    fig.text(.035, .845, "A", fontsize=15, weight="bold")
    fig.text(.062, .846, "Full mapped richness allocation", fontsize=12, weight="bold")
    fig.text(.062, .811, "3,774 cells  |  6 regional windows  |  All mapped species", fontsize=9.5, color=MUTED)
    fig.text(.535, .845, "B", fontsize=15, weight="bold")
    fig.text(.562, .846, "Conditional plant-diet composition", fontsize=12, weight="bold")
    fig.text(.562, .811, "3,119 cells  |  4 regional windows  |  Known-diet species", fontsize=9.5, color=MUTED)

    panel(fig, [.171, .355, .252, .382], full, FULL_ORDER, 6,
          (-.82, .60), [-.75, -.5, -.25, 0, .25, .5],
          "Association coefficient (common log-richness SD)")
    panel(fig, [.693, .355, .238, .382], conditional, CONDITIONAL_ORDER, 4,
          (-.27, .72), [-.2, 0, .2, .4, .6],
          "Association coefficient (plant-score response SD)")
    fig.text(.062, .263, "All five marginal intervals include zero.", fontsize=10.2, weight="bold")
    fig.text(.562, .263, "Plant-score mean: positive interval; 3 of 4 regional estimates positive.",
             fontsize=9.5, weight="bold")
    fig.text(.562, .235, "East Asia has a negative point estimate; regional signs are descriptive.",
             fontsize=9.0, color=MUTED)

    caption_lines = [
        "Points and whiskers show saved equal-region means and marginal intervals. Counts show positive regional point estimates; labels round coefficients to three decimals (full precision in tables).",
        "A: diet-fraction allocations sum to log(1 + mapped richness) and share its SD; these components are not independent guild-richness slopes. Unknown diet is classification status.",
        "B: conditional mean reported plant-diet score among classifiable species, adjusting for richness, coverage and the original covariates; response SD and geographic support differ from A.",
        "This readout is post hoc. No joint contrast interval is available. An interval crossing zero does not establish no effect; neither panel identifies a causal food-resource or flight-space pathway.",
    ]
    for y, line in zip([.170, .136, .102, .068], caption_lines):
        fig.text(.035, y, line, fontsize=8.5, color=MUTED)
    fig.text(.035, .026,
             "Source: B58E artifact 15970036152 (run 47607681357). Range overlap defines potential assemblages, not realized local occupancy or vertical coexistence.",
             fontsize=8.2, color=MUTED)

    output.mkdir(parents=True, exist_ok=True)
    png = output / "forest_trophic_evidence.png"
    svg = output / "forest_trophic_evidence.svg"
    fig.savefig(png, dpi=dpi, metadata={
        "Title": "EXT14: archived richness allocation and plant-diet composition",
        "Description": "Post-outcome readout; original marginal intervals, distinct responses and support; no new test or joint contrast interval.",
    })
    fig.savefig(svg, metadata={
        "Title": "EXT14: archived richness allocation and plant-diet composition",
        "Description": "Source hashes and exact plotted values are recorded in plot_metadata.json.", "Date": None,
    })
    plt.close(fig)
    metadata = {
        "stage": "B59-EXT14", "status": "COMPLETE", "scope": "Presentation of archived readout only",
        "post_outcome": True, "new_model_fit": False, "new_test": False,
        "new_interval": False, "new_bootstrap": False, "joint_contrast_interval": None,
        "joint_contrast_interval_status": "JOINT_DRAWS_NOT_ARCHIVED",
        "script": file_record(Path(__file__).resolve()),
        "data_files": {p.name: file_record(p) for p in (full_path, conditional_path)},
        "source_receipt": file_record(source_receipt),
        "original_source": {
            "artifact_id": 15970036152, "run_id": 47607681357,
            "executed_commit": "25fbcc95b37a06d46eba61531d05824dc25ed301",
            "archive_sha256": SOURCE_ARCHIVE_SHA256,
        },
        "panel_A": {
            "cells": 3774, "regions": list(FULL_REGIONS), "component_order": list(FULL_ORDER),
            "response": "Additive allocation of log(1 + full mapped richness)",
            "standardization": "The common total-response SD within the original region/draw",
            "not_independent_guild_slopes": True,
            "exact_plotted_values": full.reset_index().to_dict(orient="records"),
            "x_limits": [-.82, .60], "zero_crossing": "All five saved global marginal intervals contain zero",
        },
        "panel_B": {
            "cells": 3119, "regions": list(CONDITIONAL_REGIONS), "component_order": list(CONDITIONAL_ORDER),
            "response": "Conditional mean reported plant-diet score among classifiable species",
            "standardization": "Original plant-score response SD, distinct from panel A",
            "exact_plotted_values": conditional.reset_index().to_dict(orient="records"),
            "x_limits": [-.27, .72], "negative_regional_total_point_estimate": negative_plant,
        },
        "figure": {
            "inches": [14.4, 8.0], "png_dpi": dpi,
            "caption": caption_lines,
            "point_display_decimals": 3, "raw_values_modified": False,
            "axes": "Separate linear axes for distinct responses; no axis break; no interval clipping",
            "positive_region_counts": "Copied from original saved summary; checked against literal regional F > 0",
        },
        "checks": {
            "source_archive_receipt_pin": True, "CSV_row_and_support_counts": True,
            "stored_regional_mean_agreement": True, "original_positive_region_counts": True,
            "finite_ordered_intervals": True, "no_clipped_intervals": True,
        },
        "outputs": {p.name: file_record(p) for p in (png, svg)},
    }
    (output / "plot_metadata.json").write_text(json.dumps(metadata, indent=2, allow_nan=False)+"\n")
    return metadata


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=root / "results")
    parser.add_argument("--output", type=Path, default=root / "presentation")
    parser.add_argument("--source-receipt", type=Path, default=root / "b58e_saved_draw_audit.json")
    parser.add_argument("--dpi", type=int, default=300, help="PNG resolution; 300 for release, 100 for visual preview")
    args = parser.parse_args()
    result = render(args.results, args.output, args.source_receipt, args.dpi)
    print(json.dumps({"status": result["status"], "outputs": result["outputs"]}, indent=2))
