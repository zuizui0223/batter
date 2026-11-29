"""Decompose the fixed V32 climate and regional-mean predictions on the original held-out cells."""
import hashlib
import json
import tempfile
import zipfile
from pathlib import Path

import numpy as np
import requests
from pyproj import Transformer

import macro_fd_v32_regional_pool_transfer as v32

ROOT = Path(__file__).resolve().parent
OUT = Path("v32_strategy_components")
DIMS = (3, 4)
LABELS = [diet + "_" + layer for diet in v32.COARSE for layer in v32.STRATA]
MIRROR = ("https://raw.githubusercontent.com/tanyalama/project_canada_lynx_wgs/"
          "53b2fbfbda6b886080a4518ee92186a069d91ed0/lfmm/current_wc2.1_10m_bio/")

def load_climate(receipt, tx, ty, original):
    # V32 and V17 consumed these same native rasters. Preserve the per-file digests.
    with tempfile.TemporaryDirectory() as tmp:
        archive = Path(tmp) / "verified.zip"
        with zipfile.ZipFile(archive, "w") as z:
            for name, digest in original["members"].items():
                source = requests.get(MIRROR + name, timeout=(15, 90))
                source.raise_for_status()
                assert hashlib.sha256(source.content).hexdigest() == digest
                z.writestr(name, source.content)
        climate, coverage = v32.climate(receipt, tx, ty, archive=archive)
    for k in ("native_shape", "common_valid_pixels", "range_cells_ge50pct", "members"):
        assert receipt["climate"][k] == original[k]
    return climate, coverage

def components(error):
    e = error.reshape(-1, *DIMS)
    assert np.allclose(e.sum(axis=(1, 2)), 0, atol=1e-12)
    diet = e.sum(axis=2)
    strata = e.sum(axis=1)
    interaction = e - diet[:, :, None] / 4 - strata[:, None, :] / 3
    norms = np.column_stack([np.sum(diet**2, axis=1) / 4,
                             np.sum(strata**2, axis=1) / 3,
                             np.sum(interaction**2, axis=(1, 2))])
    sq = error**2
    assert np.allclose(norms.sum(1), sq.sum(1), atol=1e-12)
    return np.column_stack([sq, norms, diet**2, strata**2])

def audit_cohort(tag, names, ranges, table, wing, regions, coords, lon, lat,
                 climate, coverage, mask, threshold, archived):
    common = tag != "broad"
    P, keep, support = v32.select(ranges, names, table, regions, coords,
                                 climate, coverage, threshold, mask=mask)
    prior = archived["cohorts"][tag]
    for k in ("cells", "regions", "admitted_regions", "species"):
        assert support[k] == prior[k]
    Z, scale = v32.encode(table, wing, common)
    groups = np.unique([s.split("_")[0] for s in table.index], return_inverse=True)[1]
    X, rc, reg = climate[keep], coords[keep], regions[keep]
    Y = (P @ Z[:, :12]) * scale
    assert np.allclose(Y.sum(1), 1)
    # Each row is mapped functional composition and public environmental variables for
    # a coarse grid cell. No local occurrences, bat coordinates, or species IDs included.
    np.savez_compressed(OUT / (tag + "_cells.npz"), Y_raw=Y, rc=rc, reg=reg, lat=lat[keep],
                        lon=lon[keep], X=X, climate_order=["bio1","bio4","bio5","bio6","bio12","bio15"],
                        labels=LABELS, scale=scale)
    results = {"cells": support["cells"], "species": len(table), "scale": scale, "grains": {}}
    for grain in (5, 10):
        data = {}
        weights = {}
        scoring = np.zeros(len(reg), int)
        def observe(region, fold, ix, observed, target_mean, analog, weight):
            assert np.max(np.abs(Y[ix] - observed * scale)) < 1e-12
            scoring[ix] += 1
            if region not in data:
                data[region] = np.zeros((2, 12 + 3 + 3 + 4))
                weights[region] = 0.
            for i, pred in enumerate((target_mean, analog)):
                data[region][i] += weight @ components(observed-pred)
            weights[region] += weight.sum()

        source = v32.evaluate(X, P, Z, scale, reg, rc, groups, [], common, grain, observer=observe)
        assert (scoring == 1).all() and all(abs(w-1) < 1e-10 for w in weights.values())
        old = prior["tests"]["climate"][str(grain)]
        strategy = prior["domain_order"].index("strategy")
        maxdiff = 0.
        for region in sorted(data):
            for i, model in enumerate(("T", "A")):
                maxdiff = max(maxdiff, abs(data[region][i, :12].sum()-old["regions"][region]["MSE"][model][strategy]))
            for model in v32.MODELS:
                newscore = np.array(source["regions"][region]["MSE"][model])
                prior_score = np.array(old["regions"][region]["MSE"][model])
                maxdiff = max(maxdiff, np.max(np.abs(newscore - prior_score)))
        assert maxdiff < 1e-9, (tag, grain, maxdiff)
        mean = np.mean(list(data.values()), axis=0)
        results["grains"][str(grain)] = {
            "max_region_replay_error": maxdiff, "T_A_equal_region": mean.tolist(),
            "T_A_by_region": {r: s.tolist() for r, s in data.items()},
        }
    return results

def main():
    OUT.mkdir(exist_ok=True)
    archive = json.loads((ROOT/"MACRO_FD_V32_REGIONAL_POOL_TRANSFER_RESULT.json").read_text())
    receipt = {}
    names, ranges, shape, crs, transform = v32.read_ranges(receipt)
    assert len(names) == 1141
    wing = v32.wing(receipt)
    a, b, _ = v32.acquire(receipt)
    broad = v32.mapping(a, b, names, wing, receipt).sort_index()
    wingmatched = broad.loc[broad.index.intersection(wing.index)].sort_index()
    assert (len(wingmatched),len(broad)) == (234,1034)
    coords = np.array(np.unravel_index(np.arange(ranges.shape[1]), shape)).T
    rev = Transformer.from_crs(crs, 4326, always_xy=True)
    x = transform.c + (coords[:,1] + .5) * transform.a
    lon, lat = rev.transform(x, transform.f + (coords[:,0]+.5)*transform.e)
    regions = np.full(len(coords), "other", dtype="U24")
    for r, (lo, hi, bot, top) in v32.REGIONS.items():
        q = (lon>=lo)&(lon<=hi)&(lat>=bot)&(lat<top)
        assert np.all(regions[q]=="other")
        regions[q] = r
    tx,ty = v32.edges(transform,shape)
    climate, coverage = load_climate(receipt, tx, ty, archive["climate"])
    out = {"source_v32":"e53b2015447af920c17405d5f752e6b501446c69",
           "columns": LABELS + ["diet_projection", "stratum_projection", "interaction_projection"] + v32.COARSE + v32.STRATA,
           "units":"All squared errors in original V32 strategy units. Multiply by scale squared to express errors in squared probability units.",
           "design":"Post hoc decomposition; predictions, folds, weights and cohorts fixed. Marginal projections partition the joint Euclidean squared error in a balanced 3 by 4 trait table. Standalone marginal errors use unaveraged diet and stratum sums.", "cohorts":{}}
    for cohort, table, threshold in [("primary",wingmatched,.2),("higher_coverage",wingmatched,.5),("broad",broad,.8)]:
        mask=None
        if cohort=="broad":
            veg, vc = v32.gedi(receipt, tx, ty)
            assert {k:v["sha256"] for k,v in receipt["GEDI"]["metrics"].items()}==v32.ENV_HASH
            assert receipt["GEDI"]["common_native_pixels"]==749456
            _, la = rev.transform(np.zeros(len(coords)),transform.f+coords[:,0]*transform.e)
            _, lb = rev.transform(np.zeros(len(coords)),transform.f+(coords[:,0]+1)*transform.e)
            mask=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)&(vc>=.5)&np.isfinite(veg).all(1)
        out["cohorts"][cohort] = audit_cohort(cohort,names,ranges,table,wing,regions,coords,lon,lat,climate,coverage,mask,threshold,archive)
        (OUT/"component_scores.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
        print("SCORED",cohort,flush=True)

if __name__=="__main__":
    main()
