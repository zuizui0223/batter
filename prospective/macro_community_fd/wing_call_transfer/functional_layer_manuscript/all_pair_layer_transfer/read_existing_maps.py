"""Read the saved map values and re-score the archived held-forest predictions."""
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from netCDF4 import Dataset

PAPER = Path(__file__).resolve().parents[1]


def data(group, name):
    return np.ma.filled(group[name][:].astype(float), np.nan)


def check_mass(volume, target, axis, exact_mask=True):
    mask = np.isfinite(volume).any(axis=axis)
    if exact_mask:
        np.testing.assert_array_equal(mask, np.isfinite(target))
    else:
        assert np.isfinite(target[mask]).all()
    total = np.nansum(volume, axis=axis)
    residual = np.abs(total[mask] - target[mask]).max()
    assert residual < 2e-6
    return residual


def height():
    atlas = PAPER / "height_sdm"
    with Dataset(atlas/"forest_height_sdm.nc") as nc:
        horizontal = data(nc, "climate_score")
        print("11 bands above ground, m:", data(nc, "height_bounds").astype(int).tolist())
        for name in [k for k in nc.variables if k.endswith("suitability")]:
            v = data(nc, name)
            finite = np.isfinite(v)
            err = check_mass(v, horizontal, 1, exact_mask=name not in
                             {"phylogeny_suitability", "wing_call_phylogeny_suitability"})
            print(name, "species,cells,species-cells,voxels",
                  finite.any(axis=(1,2,3)).sum(), finite.any(axis=(0,1)).sum(),
                  finite.any(axis=1).sum(), finite.sum(),
                  "min,max,mass error", np.nanmin(v), np.nanmax(v), err)
    f = pd.read_csv(atlas/"forest_validation.csv").query("assumption=='band'").copy()
    def log_loss(row):
        obs = np.fromstring(row.observed, sep="|")
        pred = np.fromstring(row.predicted, sep="|")
        return -obs @ np.log(pred)
    f["recalculated"] = f.apply(log_loss, axis=1)
    assert (f.log_loss - f.recalculated).abs().max() < 2e-6
    means = f.groupby(["forest","model"]).recalculated.mean().unstack()
    print("forest-equal loss", means.mean().to_dict(), "better than flat",
          means.lt(means.flat, axis=0).sum().to_dict())
    ranks = pd.read_csv(atlas/"pair_evolution/forest_pairs.csv").query("min_count>=5").copy()
    valid = ranks.observed_gap.ne(0) & ranks.heldout_gap.ne(0)
    ranks = ranks[valid]
    ranks["replay"] = np.sign(ranks.observed_gap)==np.sign(ranks.heldout_gap)
    np.testing.assert_allclose(ranks.replay, ranks.rank_score)
    print("forest-equal rank", len(ranks), ranks.groupby("forest").replay.mean().mean())
    f = pd.read_csv(atlas/"climate_validation.csv")
    print("80 map-label folds", len(f), f.groupby("species").balanced_log_loss.mean().mean())
    t = pd.read_csv(atlas/"trait_validation.csv")
    print("trait-complete mean loss", t.groupby(["model","forest"]).log_loss.mean().groupby("model").mean().to_dict())
    v = pd.read_csv(atlas/"v2_pr104_potential_cells.csv")
    err = (v.H-v.lower_QBM-v.upper_QBM).abs().max()
    assert err < 2e-9
    print("Europe two-layer species,cells,rows,max error",
          v.species.nunique(), v.cell_id.nunique(), len(v), err)


def plant():
    with Dataset(PAPER/"plant_wing_height/plant_forest_layers.nc") as nc:
        h = data(nc, "horizontal_score")
        for model, volume in zip(nc["model"][:], data(nc, "relative_suitability")):
            err = check_mass(volume, h, 0)
            print("plant two-layer", model, "species/sites/site-cells/species site-cells",
                  np.isfinite(h).any(axis=(1,2,3)).sum(), np.isfinite(h).any(axis=(0,2,3)).sum(),
                  np.isfinite(h).any(axis=0).sum(), np.isfinite(h).sum(),
                  "min,max,residual", np.nanmin(volume), np.nanmax(volume), err)


def temporal():
    path = PAPER / "spacetime_niche"
    with Dataset(path/"conditional_height_time.nc") as nc:
        for name,g in nc.groups.items():
            v = data(g,"height_probability")
            valid = np.isfinite(v).any(axis=1)
            np.testing.assert_array_equal(np.isfinite(v), np.broadcast_to(valid[:,None], v.shape))
            np.testing.assert_array_equal(valid, np.broadcast_to(valid[0], valid.shape))
            assert np.all(data(g, "gedi_shots")[valid[0]] >= 3)
            err = check_mass(v, np.where(valid, 1., np.nan), 1)
            print(name, "height centers", data(g,"height").tolist(), "phase",data(g,"phase").tolist(),
                  "cells, finite entries",valid[0].sum(),np.isfinite(v).sum(),
                  "min,max,residual",np.nanmin(v),np.nanmax(v),err)
    f = pd.read_csv(path/"night_scores.csv").query("setting=='all_cells_100m' and offset_m==0")
    print(f[["panel","scored_fixes","animals","animal_nights","baseline","time_foliage"]].to_string(index=False))


def sisters():
    path = PAPER.parent / "sister_vertical_contact"
    def overlap(a,b):
        return np.minimum(a/a.sum(), b/b.sum()).sum()
    with rasterio.open(path/"sister_layer_scenarios.tif") as src:
        for r in pd.read_csv(path/"layer_overlap.csv").itertuples():
            bands = src.read(list(range(r.first_band,r.first_band+4)),masked=True).astype(float)
            mask = ~np.ma.getmaskarray(bands)
            np.testing.assert_array_equal(mask,np.broadcast_to(mask[0],mask.shape))
            assert mask[0].sum()==r.cells
            a,b = bands.data[:,mask[0]].reshape(2,2,-1)
            d_h,d_z = overlap(a.sum(0),b.sum(0)),overlap(a,b)
            np.testing.assert_allclose([d_h,d_z],[r.horizontal_D,r.two_layer_D],atol=1e-6)
            print(r.a,r.b,r.model,r.cells,"horizontal/layer D",d_h,d_z)


if __name__=="__main__":
    height()
    plant()
    temporal()
    sisters()
