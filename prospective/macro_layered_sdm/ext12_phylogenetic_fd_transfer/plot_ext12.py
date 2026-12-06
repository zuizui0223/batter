#!/usr/bin/env python3
"""Render the frozen EXT12 primary results, without fitting or selecting models.

Usage:
    python plot_ext12.py --results results --land ne_110m_land.geojson

Basemap source (Natural Earth, public domain):
https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_110m_land.geojson
The downloaded land geometry is pinned by SHA256 below. All scientific values
come from the four named primary output files, not the basemap.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Patch, Polygon
import numpy as np
import pandas as pd
from pyproj import Transformer

LAND_URL = "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_110m_land.geojson"
LAND_SHA = "9e0729ee253ca7d7a5c4ae9395fb1902264c5377c52e224d13dd85010e2835d9"
MODELS = ("IID", "TAX", "PHY")
COLORS = {"IID": "#8B939D", "TAX": "#0072B2", "PHY": "#D55E00"}
LABELS = {"IID": "IID: unstructured", "TAX": "TAX: taxonomic", "PHY": "PHY: phylogenetic"}
REGIONS = ("Africa", "Australasia", "East_Asia", "Europe", "North_America", "South_America")


def digest(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def render(results: Path, land_path: Path) -> dict:
    result_path = results / "result.json"
    region_path = results / "region_scores.csv"
    cell_path = results / "primary_cell_predictions.csv.gz"
    map_path = results / "native_grid_predictions.npz"
    report = json.loads(result_path.read_text())
    assert report["status"] == "COMPLETE"
    agg = report["aggregate_scores"]["primary"]
    scores = pd.read_csv(region_path)
    scores = scores.loc[scores.arm.eq("primary")].set_index("region").loc[list(REGIONS)]
    cells = pd.read_csv(cell_path)
    assert len(scores) == 6 and len(cells) == agg["cells"] == 7976
    assert cells.parent_id.is_unique and not cells.duplicated(["row", "col"]).any()
    assert set(cells.range_window) == set(REGIONS)
    assert int(scores.cells.sum()) == len(cells)
    assert all(np.isclose(scores[f"{m}_MSE"].mean(), agg[m]["MSE"], atol=1e-12, rtol=0) for m in MODELS)

    with np.load(map_path, allow_pickle=False) as z:
        grid = z["values"].copy()
        bands = list(z["bands"])
        transform = z["transform"].astype(float)
        epsg = int(z["epsg"])
    assert epsg == 6933 and grid.shape == (8, 142, 360)
    a, b, x0, d, e, y0 = transform
    assert b == d == 0 and a > 0 and e < 0
    mask = np.isfinite(grid[bands.index("observed_Q")])
    assert mask.sum() == len(cells)
    rows, cols = cells.row.to_numpy(int), cells.col.to_numpy(int)
    for name in ("observed_Q", "IID_Q", "TAX_Q", "PHY_Q"):
        band = grid[bands.index(name)]
        assert np.array_equal(np.isfinite(band), mask)
        assert np.allclose(band[rows, cols], cells[name], atol=1e-12, rtol=0)
    error = grid[bands.index("observed_Q")] - grid[bands.index("PHY_Q")]
    vmax = float(np.ceil(np.nanmax(np.abs(error)) * 2) / 2)
    assert vmax == 4.5
    assert digest(land_path) == LAND_SHA, "Basemap checksum mismatch"
    land = json.loads(land_path.read_text())
    projection = Transformer.from_crs(4326, epsg, always_xy=True)

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10,
        "axes.labelcolor": "#222A32", "text.color": "#222A32",
        "axes.edgecolor": "#BDC3C9", "axes.linewidth": .6,
        "xtick.color": "#48515A", "ytick.color": "#48515A",
        "xtick.labelsize": 9, "ytick.labelsize": 10,
        "svg.fonttype": "none", "pdf.fonttype": 42,
        "savefig.facecolor": "white", "figure.facecolor": "white",
    })
    fig = plt.figure(figsize=(14.0, 7.25))
    fig.text(.035, .955, "Wing diversity transfer varies among regions", fontsize=19, weight="bold")
    fig.text(.035, .909,
             "Traits of every species in the held region excluded from training  |  7,976 mapped cells  |  243 active taxa",
             fontsize=10.5, color="#59636D")

    # A. Direct display of all six frozen primary regional scores on one linear axis.
    ax = fig.add_axes([.119, .265, .355, .515])
    fig.text(.035, .838, "A", fontsize=15, weight="bold")
    fig.text(.063, .838, "Regional prediction error", fontsize=12, weight="bold")
    fig.text(.063, .807, "Mean squared error (MSE); lower is better", fontsize=9.5, color="#59636D")
    yy = np.arange(len(REGIONS))
    offsets = {"IID": -.225, "TAX": 0., "PHY": .225}
    for i in range(len(REGIONS)):
        if i % 2 == 0:
            ax.axhspan(i-.47, i+.47, color="#F5F6F7", zorder=0, linewidth=0)
    for m in MODELS:
        vals = scores[f"{m}_MSE"].to_numpy()
        ax.barh(yy+offsets[m], vals, height=.19, color=COLORS[m], linewidth=0, zorder=3)
        for y, val in zip(yy+offsets[m], vals):
            ax.text(val+.065, y, f"{val:.3f}", va="center", fontsize=8.4,
                    color="#303841", weight="bold" if m == "PHY" else "normal")
    ax.set_yticks(yy, [r.replace("_", " ") for r in REGIONS])
    ax.set_ylim(len(REGIONS)-.5, -.5)
    ax.set_xlim(0, 8.55)
    ax.set_xticks(np.arange(0, 9, 2))
    ax.grid(axis="x", color="#E2E5E8", linewidth=.65, zorder=1)
    ax.tick_params(axis="y", length=0, pad=7)
    ax.tick_params(axis="x", length=3)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.set_xlabel("MSE of wing Rao Q", labelpad=8, fontsize=10)
    fig.legend([Patch(facecolor=COLORS[m]) for m in MODELS], [LABELS[m] for m in MODELS],
               loc="lower left", bbox_to_anchor=(.064, .144), frameon=False,
               ncol=3, handlelength=1.15, handleheight=.7, columnspacing=1.2, fontsize=8.5)
    fig.text(.063, .126,
             "Equal-region mean MSE:  IID 2.840  |  TAX 1.511  |  PHY 1.299",
             fontsize=9.2, color="#48515A")

    # B. The native equal-area raster; no interpolation or unsupported cells.
    fig.text(.520, .838, "B", fontsize=15, weight="bold")
    fig.text(.548, .838, "Geographic phylogenetic prediction error", fontsize=12, weight="bold")
    fig.text(.548, .807, "Observed − predicted wing Rao Q  |  primary support only", fontsize=9.5, color="#59636D")
    mp = fig.add_axes([.548, .365, .420, .401])
    for feature in land["features"]:
        geom = feature["geometry"]
        polygons = [geom["coordinates"]] if geom["type"] == "Polygon" else geom["coordinates"]
        for poly in polygons:
            xy = np.asarray(poly[0])
            x, y = projection.transform(xy[:, 0], xy[:, 1])
            mp.add_patch(Polygon(np.column_stack([x, y]), closed=True,
                                 facecolor="#EFF1F2", edgecolor="#AAB2B9", linewidth=.35, zorder=1))
    cmap = LinearSegmentedColormap.from_list("blue_white_orange", ["#2166AC", "#FCFCFA", "#B35806"], N=256)
    cmap.set_bad((1, 1, 1, 0))
    ny, nx = error.shape
    im = mp.imshow(np.ma.masked_invalid(error), origin="upper", interpolation="none",
                   extent=(x0, x0+nx*a, y0+ny*e, y0),
                   cmap=cmap, norm=Normalize(-vmax, vmax), zorder=2, rasterized=True)
    mp.set_xlim(*projection.transform([-180, 180], [0, 0])[0])
    ylo, yhi = projection.transform([0, 0], [-55, 75])[1]
    mp.set_ylim(ylo, yhi)
    mp.set_aspect("equal")
    lon_ticks = [-120, -60, 0, 60, 120]
    lat_ticks = [-30, 0, 30, 60]
    mp.set_xticks(projection.transform(lon_ticks, [0]*len(lon_ticks))[0],
                  ["120°W", "60°W", "0°", "60°E", "120°E"])
    mp.set_yticks(projection.transform([0]*len(lat_ticks), lat_ticks)[1],
                  ["30°S", "0°", "30°N", "60°N"])
    mp.grid(color="#BFC6CC", linewidth=.35, alpha=.5, zorder=0)
    mp.tick_params(length=2.5, labelsize=8)
    for spine in mp.spines.values():
        spine.set_color("#CCD1D5")
        spine.set_linewidth(.45)
    cax = fig.add_axes([.603, .304, .310, .019])
    cbar = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[-4, -2, 0, 2, 4])
    cbar.outline.set_visible(False)
    cbar.ax.tick_params(labelsize=8, length=2.5)
    fig.text(.603, .265, "Overprediction", ha="left", fontsize=9, color="#2166AC")
    fig.text(.913, .265, "Underprediction", ha="right", fontsize=9, color="#B35806")
    fig.text(.603, .240, "negative: observed < predicted", ha="left", fontsize=8, color="#59636D")
    fig.text(.913, .240, "positive: observed > predicted", ha="right", fontsize=8, color="#59636D")
    fig.text(.548, .188, "PHY has lower mean MSE; regional wins: 4 of 6 against each baseline.",
             fontsize=9.0, weight="bold")
    fig.text(.548, .157, "Broad regional transfer screen: not met.", fontsize=10, color="#88431F", weight="bold")

    fig.text(.035, .074,
             "Primary score: equal cells within 8 × 8 grid blocks, then equal blocks within regions; the overall mean weights regions equally.",
             fontsize=8.5, color="#59636D")
    fig.text(.035, .049,
             "Rao Q uses the sum of squared distances in standardized log aspect ratio and log wing loading. Range overlap defines potential assemblages.",
             fontsize=8.5, color="#59636D")
    fig.text(.035, .024,
             "Measured trait subset only; no local occupancy or height prediction. Native EPSG:6933 cells shown without interpolation. Basemap: Natural Earth, public domain.",
             fontsize=8.0, color="#6A737C")

    png, svg = results / "wing_fd_transfer.png", results / "wing_fd_transfer.svg"
    fig.savefig(png, dpi=300, metadata={"Title":"EXT12: regional wing diversity transfer", "Description":"Frozen primary results; no models refitted."})
    fig.savefig(svg, metadata={"Title":"EXT12: regional wing diversity transfer", "Description":"Frozen primary results; source metadata in plot_metadata.json.", "Date":None})
    plt.close(fig)
    metadata = {
        "stage":"B59-EXT12", "scope":"Frozen primary result visualization only; no effect refitting or roster selection",
        "data_files":{p.name:{"sha256":digest(p),"bytes":p.stat().st_size} for p in (result_path, region_path, cell_path, map_path)},
        "panel_A":{"arm":"primary", "models":list(MODELS), "regions":list(REGIONS), "axis":"linear, starts at zero, no axis break", "labels":"MSE rounded to 3 decimals; full precision in region_scores.csv", "regional_MSE":{r:{m:float(scores.loc[r,f"{m}_MSE"]) for m in MODELS} for r in REGIONS}},
        "panel_B":{"metric":"observed_Q minus PHY_Q", "positive":"underprediction", "negative":"overprediction", "epsg":epsg, "cells":int(mask.sum()), "error_min":float(np.nanmin(error)), "error_max":float(np.nanmax(error)), "color_limits":[-vmax,vmax], "clipped_cells":0, "interpolation":"none", "unsupported_cells":"not shown"},
        "basemap":{"url":LAND_URL,"local_file":land_path.name,"sha256":LAND_SHA,"bytes":land_path.stat().st_size,"license":"Natural Earth public domain","role":"context only; no analytical input"},
        "outputs":{p.name:{"sha256":digest(p),"bytes":p.stat().st_size} for p in (png,svg)},
        "checks":{"primary_row_and_region_counts":True,"region_aggregate_MSE_replay":True,"native_raster_CSV_value_agreement":True,"only_primary_support_pixels":True,"unclipped_error_scale":True},
    }
    (results / "plot_metadata.json").write_text(json.dumps(metadata,indent=2,allow_nan=False)+"\n")
    return metadata


if __name__ == "__main__":
    root = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", type=Path, default=root / "results")
    ap.add_argument("--land", type=Path, default=root / "ne_110m_land.geojson")
    args = ap.parse_args()
    print(json.dumps(render(args.results,args.land),indent=2,allow_nan=False))
