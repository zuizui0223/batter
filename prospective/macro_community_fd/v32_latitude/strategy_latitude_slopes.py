"""Within-region descriptive slopes for V32 potential-map category proportions.

python strategy_latitude_slopes.py primary_cells.npz broad_cells.npz strategy_latitude_slopes.csv

The three responses are percentages, from cell Y_raw prior to all model projections.
One observation is a native cell. Within each region, every block gets the same
total weight, shared equally among its cells. Leave-one-block ranges evaluate
the sensitivity of these finite-map summaries; they are not confidence intervals.
"""
import argparse
import csv
from pathlib import Path

import numpy as np

AIR = "dphy_invertebrate_A"
TREE = "dphy_plant_Ar"


def weighted_slopes(moments):
    """Return slopes from weighted block means of x, x*x, y and x*y."""
    m = moments.mean(axis=0)
    variance = m[1] - m[0] ** 2
    assert variance > 0
    return (m[5:8] - m[0] * m[2:5]) / variance


def audit(path, name, matched_keys=None):
    raw = np.load(path, allow_pickle=False)
    y = raw["Y_raw"]
    labels = raw["labels"].tolist()
    assert len(labels) == len(set(labels)) == 12
    assert np.all(np.isfinite(y)) and y.min() >= -1e-12 and y.max() <= 1 + 1e-12
    assert np.allclose(y.sum(axis=1), 1, atol=1e-12, rtol=0)
    region, coords, latitude = raw["reg"], raw["rc"], raw["lat"]
    assert np.unique(coords, axis=0).shape == coords.shape
    assert np.isfinite(latitude).all() and np.max(np.abs(latitude)) <= 90
    if matched_keys is not None:
        mask = np.array([(str(r), int(row), int(col)) in matched_keys
                         for r, (row, col) in zip(region, coords)])
        y, region, coords, latitude = y[mask], region[mask], coords[mask], latitude[mask]
    air, tree = (y[:, labels.index(v)] * 100 for v in [AIR, TREE])
    responses = np.column_stack([air, tree, air - tree])
    x = np.abs(latitude) / 10
    moment = np.column_stack([x, x*x, responses, x[:, None]*responses])
    rows = []
    for grain in [5, 10]:
        for r in sorted(set(region)):
            select = region == r
            _, idx, counts = np.unique(coords[select] // grain, axis=0,
                                       return_inverse=True, return_counts=True)
            f = np.zeros((len(counts), moment.shape[1]))
            np.add.at(f, idx, moment[select])
            f /= counts[:, None]
            slope = weighted_slopes(f)
            # Independent direct weighted least-squares check.
            md = np.column_stack([np.ones(select.sum()), x[select]])
            weight = 1 / np.sqrt(counts[idx])
            direct = np.linalg.lstsq(md * weight[:, None],
                                    responses[select] * weight[:, None], rcond=None)[0][1]
            assert np.allclose(slope, direct, rtol=1e-10, atol=1e-10)
            assert np.isclose(slope[2], slope[0] - slope[1])
            delete = np.array([weighted_slopes(np.delete(f, i, axis=0)) for i in range(len(f))])
            for j, label in enumerate([AIR, TREE, "air_invert_minus_tree_plant"]):
                signedlat = latitude[select]
                rows.append(dict(cohort=name, grain=grain, region=str(r), category=label,
                                 cells=int(select.sum()), blocks=len(f),
                                 signed_lat_min=float(min(signedlat)), signed_lat_max=float(max(signedlat)),
                                 abs_lat_min=float(min(abs(signedlat))), abs_lat_max=float(max(abs(signedlat))),
                                 fraction_percent_equal_block_mean=float(f[:,2+j].mean()),
                                 slope_pp_per_10_deg_abs_lat=float(slope[j]),
                                 min_leave_one_block_slope=float(delete[:,j].min()),
                                 max_leave_one_block_slope=float(delete[:,j].max())))
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("primary", type=Path)
    p.add_argument("broad", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--matched-output", type=Path,
                   help="Restrict both maps to their common region, row and column keys.")
    args = p.parse_args()
    rows = audit(args.primary, "primary") + audit(args.broad, "broad")
    def write(rows, path):
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    write(rows, args.output)
    if args.matched_output:
        keys = []
        for path in (args.primary, args.broad):
            data = np.load(path, allow_pickle=False)
            keys.append(set((str(r), int(row), int(col))
                            for r, (row, col) in zip(data["reg"], data["rc"])))
        overlap = set.intersection(*keys)
        rows = audit(args.primary, "primary", overlap) + audit(args.broad, "broad", overlap)
        write(rows, args.matched_output)

