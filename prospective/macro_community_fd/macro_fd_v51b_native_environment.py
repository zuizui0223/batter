"""V51B native GEDI forest-availability census; no species maps or response scores."""
import hashlib
import json
import os
from pathlib import Path

import numpy as np
import requests
import rasterio
from pyproj import Transformer

from macro_fd_v5_structure import BIO, GEDI, check_overlap, climate, download, edges
from macro_fd_v4_global_ranges import REGIONS as REGION_BOXES
from macro_fd_v16_batamp_structure import CLIM_HASH, ENV_HASH
from macro_fd_v51b_support_core import REGIONS, selftest

ROOT = Path(__file__).resolve().parent
OUT = Path("macro_fd_v51b_environment_result.json")
MASK = Path("macro_fd_v51b_availability.npz")


def save(out):
    OUT.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print("V51B_ENV", out["status"], flush=True)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def native_gedi(out):
    if not os.getenv("EARTHDATA_TOKEN"):
        raise RuntimeError("existing Earthdata credential unavailable")
    import earthaccess
    auth = earthaccess.login(strategy="environment", persist=False)
    if not auth.authenticated:
        raise RuntimeError("Earthdata session not authenticated")
    session = earthaccess.get_requests_https_session()
    r = requests.get("https://cmr.earthdata.nasa.gov/search/granules.json",
                     params={"collection_concept_id": "C3043630107-ORNL_CLOUD", "page_size": 2000}, timeout=45)
    r.raise_for_status()
    entries = r.json()["feed"]["entry"]
    out["GEDI"] = {"doi": "10.3334/ORNLDAAC/2339", "metrics": {}}
    arr, valid, ref = [], [], None
    for metric in GEDI:
        name = f"gediv002_{metric}_vf_20190417_20230316_12000m.tif"
        hits = [a for a in entries if a.get("title", "").endswith(name)]
        assert len(hits) == 1, "source inventory mismatch"
        e = hits[0]
        urls = sorted({v["href"] for v in e.get("links", []) if v.get("href", "").startswith("https://")
                       and v["href"].endswith(".tif") and not v.get("inherited") and "/data#" in v.get("rel", "")})
        assert len(urls) == 1, "ambiguous source URL"
        out["status"] = "DOWNLOAD_" + metric
        save(out)
        p = Path(name)
        receipt = download(session, urls[0], p, 200 * 1024**2)
        assert receipt["sha256"] == ENV_HASH[metric], "source hash mismatch"
        receipt.update(granule_id=e.get("id"), title=e.get("title"))
        out["GEDI"]["metrics"][metric] = receipt
        with rasterio.open(p) as s:
            assert s.crs.to_epsg() == 6933 and s.shape == (965, 2881)
            assert s.transform.a == 12000 and s.transform.e == -12000 and s.count == 8
            grid = (s.shape, s.transform, s.crs)
            if ref is None:
                ref = grid
            assert grid == ref
            lookup = {}
            for j, desc in enumerate(s.descriptions, 1):
                tags = s.tags(j)
                labels = {str(x).lower().strip().replace(" ", "_") for x in
                          [desc or "", tags.get("name", ""), tags.get("long_name", ""), tags.get("DESCRIPTION", "")]}
                if labels & {"mean", "arithmetic_mean"}:
                    assert "mean" not in lookup
                    lookup["mean"] = j
                if labels & {"countf", "shot_count", "count", "number_of_shots"}:
                    assert "count" not in lookup
                    lookup["count"] = j
            assert set(lookup) == {"mean", "count"} and len(set(lookup.values())) == 2
            assert all(s.scales[j-1] == 1 and s.offsets[j-1] == 0 for j in lookup.values())
            a, c = s.read([lookup["mean"], lookup["count"]], masked=True).astype(float).filled(np.nan)
            g = np.isfinite(a) & np.isfinite(c) & (a >= 0) & (c >= 10) & (abs(c - np.rint(c)) < 1e-5)
            if metric in ("cover-a0", "pavd-bot-frac"):
                g &= a <= 1
            arr.append(a)
            valid.append(g)
            receipt.update(descriptions=list(s.descriptions), band_lookup=lookup, native_valid=int(g.sum()))
        p.unlink()
    common = np.logical_and.reduce(valid)
    out["GEDI"]["common_native_pixels"] = int(common.sum())
    assert common.sum() == 749456, "V34/V50 native common-pixel replay mismatch"
    return arr, common, ref


def run(out):
    selftest()
    check_overlap()
    arr, valid, ref = native_gedi(out)
    shape, t, crs = ref
    tx, ty = edges(t, shape)
    out["status"] = "CLIMATE_NATIVE_GRID"
    save(out)
    clim, coverage = climate(out, tx, ty)
    prior = json.loads((ROOT / "MACRO_FD_V32_REGIONAL_POOL_TRANSFER_RESULT.json").read_text())
    assert out["climate"]["sha256"] == CLIM_HASH and out["climate"]["members"] == prior["climate"]["members"]
    assert clim.shape == (shape[0]*shape[1], len(BIO))
    climate_ok = ((coverage >= .5) & np.isfinite(clim).all(1)).reshape(shape)
    del clim, coverage

    # Match the original region boxes using cell centers and require full cells in the GEDI latitude domain.
    inv = Transformer.from_crs(crs, 4326, always_xy=True)
    xc = t.c + (np.arange(shape[1]) + .5) * t.a
    yc = t.f + (np.arange(shape[0]) + .5) * t.e
    lon = np.asarray(inv.transform(xc, np.zeros_like(xc))[0])
    lat = np.asarray(inv.transform(np.zeros_like(yc), yc)[1])
    ye = t.f + np.arange(shape[0]+1)*t.e
    lat_edges = np.asarray(inv.transform(np.zeros_like(ye), ye)[1])
    assert np.isfinite(lon).all() and np.isfinite(lat_edges).all()
    lat_ok = (np.maximum(lat_edges[:-1], lat_edges[1:]) <= 51.6) & (np.minimum(lat_edges[:-1], lat_edges[1:]) >= -51.6)
    region = np.full(shape, -1, dtype=np.int8)
    assert set(REGIONS) == set(REGION_BOXES)
    for j, r in enumerate(REGIONS):
        lo, hi, bot, top = REGION_BOXES[r]
        mask = ((lat >= bot) & (lat < top))[:, None] & ((lon >= lo) & (lon <= hi))[None, :]
        assert np.all(region[mask] == -1), "overlapping region boxes"
        region[mask] = j
    forest = (arr[0] > 5) & (arr[1] >= .3) & (arr[2] > 0)
    available = valid & climate_ok & lat_ok[:, None] & forest & (region >= 0)
    out["grid"] = {"shape": list(shape), "epsg": crs.to_epsg(), "transform": list(t)[:6],
                   "pixel_area_km2": 144, "region_order": list(REGIONS)}
    out["census"] = {}
    for j, r in enumerate(REGIONS):
        reg = region == j
        n = int((available & reg).sum())
        out["census"][r] = {"native_cells": int(reg.sum()),
                            "GEDI_common": int((reg & valid).sum()),
                            "climate_GEDI_latitude": int((reg & valid & climate_ok & lat_ok[:, None]).sum()),
                            "available_forest_cells": n, "available_grid_area_km2": n*144}
    row, col = np.nonzero(available)
    codes = region[row, col]
    assert len(row) > 0 and len(row) == sum(x["available_forest_cells"] for x in out["census"].values())
    np.savez_compressed(MASK, row=row.astype(np.int32), col=col.astype(np.int32), region=codes,
                        transform=np.array(list(t)[:6], dtype=np.float64), shape=np.array(shape),
                        regions=np.array(REGIONS), epsg=np.array(6933))
    out["mask"] = {"file": MASK.name, "bytes": MASK.stat().st_size, "sha256": digest(MASK),
                   "cells": int(len(row)), "canonical_row_col_region_sha256":
                       hashlib.sha256(np.c_[row, col, codes].astype("<i4").tobytes()).hexdigest()}
    out["status"] = "ENVIRONMENT_MASK_COMPLETE"
    save(out)


def main():
    out = {"status": "START", "contract": "14ce7c23a229a6d8beda5926bdf6a860981a5ba6",
           "scope": "outcome-blind availability mask; no polygon loading or ecological contrasts"}
    save(out)
    try:
        run(out)
    except Exception as e:
        out["last_status"] = out["status"]
        out["status"] = "ENVIRONMENT_SOURCE_STOP"
        out["error_type"] = type(e).__name__
        if isinstance(e, (AssertionError, ValueError)):
            out["validation"] = str(e)[:200]
        save(out)
        raise


if __name__ == "__main__":
    main()
