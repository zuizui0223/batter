"""DB v2 counts, GEDI heights on the native and map grids, and analysis cohort."""

import hashlib
import io
import json
import sqlite3
import subprocess
import sys
import zipfile
from contextlib import closing
from pathlib import Path

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from pyproj import CRS, Transformer

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "dbv2_forest_structure"
sys.path.insert(0, str(PRIOR))
from data import DATABASE, KEY, ROOT, SDM, STRATEGY, contrasts, read, recurring

GEOM = (
    ROOT
    / "prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/all_pair_layer_transfer"
)
ARCHIVE_SHA = "c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3"
NPZ_SHA = "1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77"
GEDI = HERE / "site_profiles.csv"


def save(df, name):
    df.to_csv(HERE / (name + ".csv"), index=False, float_format="%.12g", lineterminator="\n")


def grid():
    ds = Dataset(SDM / "bat_divergence_layer_sdm.nc")
    assert CRS.from_wkt(ds["crs"].crs_wkt).to_epsg() == 6933
    return ds


def extract(archive):
    raw = Path(archive).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == ARCHIVE_SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        blob = z.read("gedi_absolute_profiles.npz")
    assert hashlib.sha256(blob).hexdigest() == NPZ_SHA
    with np.load(io.BytesIO(blob), allow_pickle=False) as f:
        r, c, p, ct = (f[k] for k in ["row", "col", "mean_PAVD", "count"])
        valid = f["complete"] & np.isfinite(p).all(axis=1) & (ct > 0).all(axis=1)
        dx, _, x0, _, dy, y0 = f["transform"]
        assert f["epsg"] == 6933 and np.array_equal(f["height_edges_m"], np.arange(0, 81, 5))
    nx = x0 + (c + 0.5) * dx
    ny = y0 + (r + 0.5) * dy
    loc = {(rr, cc): i for i, (rr, cc) in enumerate(zip(r, c)) if valid[i]}
    with grid() as ds:
        x, y = ds["x"][:], ds["y"][:]
        hx, hy = x[1] - x[0], y[0] - y[1]
    with closing(sqlite3.connect(DATABASE.as_uri() + "?mode=ro", uri=True)) as db:
        sites = pd.read_sql("select forest,lon,lat from sites", db)
        old = pd.read_sql("select * from gedi_profile_band order by forest,height_lo_m", db)
    source = GEOM.relative_to(ROOT).as_posix() + "/wing_convergence/gedi_profile_results.json"
    old_capture = json.loads(
        subprocess.check_output(
            ["git", "-C", str(ROOT), "cat-file", "blob", "351719c93b12b1a2e7df69d113f5a5666ce0512b:" + source]
        )
    )["sites"]
    tr = Transformer.from_crs(4326, 6933, always_xy=True)
    rows = []
    audit = []
    for s in sites.itertuples():
        if not np.isfinite(s.lon + s.lat):
            audit.append((s.forest, "coordinates missing", None, None, None))
            continue
        px, py = tr.transform(s.lon, s.lat)
        key = (int(np.floor((py - y0) / dy)), int(np.floor((px - x0) / dx)))
        if key not in loc:
            audit.append((s.forest, "no complete native profile", *key, None))
            continue
        i = loc[key]
        j = int(np.floor((px - x[0]) / hx + 0.5))
        k = int(np.floor((y[0] - py) / hy + 0.5))
        gx = x[0] + j * hx
        gy = y[0] - k * hy
        ox = np.maximum(0, np.minimum(nx + dx / 2, gx + hx / 2) - np.maximum(nx - dx / 2, gx - hx / 2))
        oy = np.maximum(0, np.minimum(ny - dy / 2, gy + hy / 2) - np.maximum(ny + dy / 2, gy - hy / 2))
        area = ox * oy
        use = valid & (area > 0)
        coverage = area[use].sum() / (hx * hy)
        assert 0 < coverage <= 1 + 1e-9
        coarse = np.average(p[use], axis=0, weights=area[use])
        for band, (small, large) in enumerate(zip(p[i], coarse)):
            rows.append(
                (
                    s.forest,
                    key[0],
                    key[1],
                    k,
                    j,
                    band * 5,
                    (band + 1) * 5,
                    small,
                    large,
                    int(ct[i, band]),
                    use.sum(),
                    coverage,
                )
            )
        audit.append((s.forest, "both profiles", *key, coverage))
    table = pd.DataFrame(
        rows,
        columns=[
            "forest",
            "native_row",
            "native_col",
            "sdm_row",
            "sdm_col",
            "lo",
            "hi",
            "p12",
            "p96",
            "shots12",
            "cells96",
            "area_coverage96",
        ],
    )
    pivot = table.pivot(index="forest", columns="lo", values="p12")
    for s in old_capture:
        np.testing.assert_array_equal(pivot.loc[s["forest"]], s["profile"])
    for forest, g in old.groupby("forest"):
        np.testing.assert_allclose(pivot.loc[forest], g.pavd, atol=1e-12)
    assert len(old_capture) == 11 and len(old) == 80
    save(table, "site_profiles")
    save(
        pd.DataFrame(audit, columns=["forest", "status", "native_row", "native_col", "area_coverage96"]),
        "profile_coverage",
    )


def inputs(cut=5, clean=False):
    from data import FLAGS

    field, traits, cov, sites, _ = read()
    data, panels = contrasts(field, cut, clean)
    idx = traits.index.intersection(cov.index)
    profiles = pd.read_csv(GEDI)
    features = {}
    for grain in ["p12", "p96"]:
        t = profiles.pivot(index="forest", columns="lo", values=grain)
        features[grain] = np.sqrt(t.div(t.sum(axis=1), axis=0))
    fs = features["p12"].index
    canopy = pd.read_csv(GEOM / "sdm_forest_inputs.csv").set_index("forest").canopy
    obs = (
        field[field.species.isin(idx) & field.forest.isin(fs) & field.records.ge(cut)]
        .dropna(subset=STRATEGY)
        .copy()
    )
    if clean:
        obs = obs[[v not in FLAGS for v in zip(obs.method, obs.forest)]]
    obs = obs[obs.method.ne("capture") | obs.forest.isin(canopy.index)].copy()
    obs["strategy"] = obs[STRATEGY].astype(str).agg("|".join, axis=1)
    obs = obs[
        obs.groupby(["method", "forest", "condition", "strategy"]).species.transform("size") >= 2
    ].copy()
    obs["canopy"] = obs.forest.map(canopy)
    scale = np.minimum(obs.records, 30) / obs.records
    h = obs.high * scale + 0.5
    l = obs.low * scale + 0.5
    obs["y"] = np.log(h / l / obs.effort_ratio)
    obs["v"] = 1 / h + 1 / l
    dyads = recurring(
        data[data.a.isin(idx) & data.b.isin(idx) & data.forest.isin(fs)].dropna(subset=["structure"])
    )
    assert not dyads.duplicated(KEY).any()
    eligible = set(zip(obs.method, obs.forest, obs.species))
    assert all(
        (r.method, r.forest, r.a) in eligible and (r.method, r.forest, r.b) in eligible
        for r in dyads.itertuples()
    )
    return field, obs, dyads, panels, traits, cov, sites, features
