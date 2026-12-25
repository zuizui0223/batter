"""Attach joint pair-order predictions to the archived two-layer atlas support."""
from collections import defaultdict

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from scipy.special import expit, ndtr
from threadpoolctl import threadpool_limits

from rank_forecast import BASE, OUT, contrast, inputs, make_predictor, normal_grid, reference_orders, sample, write

VARIABLES = {
    "p_b_higher": "Probability B has a higher equal-effort upper-layer capture fraction than A in a new forest",
    "mean_gap_pp": "Expected upper-layer capture fraction of B minus A, percentage points",
    "log_odds_difference": "Mean upper-to-lower capture log odds of B minus A",
    "log_odds_lo95": "Lower 2.5 percentile of the new-forest latent log odds difference",
    "log_odds_hi95": "Upper 97.5 percentile of the new-forest latent log odds difference",
    "p_reverse": "Probability of the opposite latent rank to the training forest mean; missing if no direction",
}


def numeric(ds, name, dims, values, unit="1"):
    x = ds.createVariable(name, values.dtype, dims)
    x.units = unit
    x[:] = values


def project(train, kernel):
    pairs = pd.read_csv(BASE / "map_pair_overlap.csv.gz")
    ref = reference_orders(train).reindex(pd.MultiIndex.from_frame(pairs[["a", "b"]]))
    nref = ref["size"].fillna(0).to_numpy(dtype="i2")
    sign = np.sign(ref["mean"].where(ref["mean"].abs() > 1e-12, 0.)).to_numpy(dtype="i1")
    fits = {m: make_predictor(train, kernel, m) for m in ["BM","canopy_BM"]}
    nodes, weights = normal_grid()
    filename = OUT / "pair_rank_sdm.nc"
    with Dataset(BASE / "bat_layer_sdm.nc") as atlas, Dataset(filename, "w") as ds:
        names = list(atlas["species"][:])
        ti = train.drop_duplicates("species").set_index("species").loc[names].tip.to_numpy()
        a, b = (np.array([names.index(s) for s in pairs[col]]) for col in ["a", "b"])
        horizontal = atlas["horizontal_suitability"][:]
        supported = ~np.ma.getmaskarray(horizontal)
        yy, xx = np.nonzero(supported.any(axis=0))
        support = supported[:, yy, xx]
        mask = support[a] & support[b]
        assert np.array_equal(mask.sum(axis=1), pairs.shared_cells)
        lat, lon = [atlas[k][:].data[yy, xx] for k in ["lat","lon"]]
        h = atlas["woody_canopy_height"][:].data[yy, xx].astype(float)
        ds.title = "Pairwise rank diagnostic of the Neotropical two-layer bat capture SDM"
        ds.response = "Local relative capture-layer use conditional on common map support; not pair co-occurrence"
        ds.support = "Indexed common cells of the source EPSG:6933 grid at about 96.5 km; missing outside support"
        ds.reference = "Direction of equal-forest mean observed effort-adjusted fraction difference in training forests"
        ds.createDimension("model", len(fits))
        ds.createDimension("pair", len(pairs))
        ds.createDimension("cell", len(yy))
        for k, dim, vals in [("model","model",list(fits)), ("species_a","pair",pairs.a),
                             ("species_b","pair",pairs.b)]:
            ds.createVariable(k, str, (dim,))[:] = np.asarray(vals, dtype=object)
        numeric(ds, "reference_forests", ("pair",), nref)
        numeric(ds, "reference_sign_b_minus_a", ("pair",), sign)
        numeric(ds, "evaluated_forests_prior_table", ("pair",), pairs.scored_forests.to_numpy(dtype="i2"))
        for k, v, unit in [("lat",lat,"degrees_north"),("lon",lon,"degrees_east"),
                           ("grid_y",yy.astype("i2"),"1"),("grid_x",xx.astype("i2"),"1"),
                           ("x",atlas["x"][:].data[xx],"m"),("y",atlas["y"][:].data[yy],"m"),
                           ("canopy_height",h,"m")]:
            numeric(ds, k, ("cell",), v, unit)
        crs = ds.createVariable("crs", "i4")
        crs.setncatts({k: atlas["crs"].getncattr(k) for k in atlas["crs"].ncattrs()})
        focal = []
        for key, label in VARIABLES.items():
            var = ds.createVariable(key,"f4",("model","pair","cell"),zlib=True,complevel=4,
                                    chunksizes=(1,32,min(128,len(yy))), fill_value=-9999.)
            var.long_name = label
            var.units = "percentage points" if key == "mean_gap_pp" else "1"
            var.coordinates = "lat lon"
            var.grid_mapping = "crs"
        for model_id, (model, fit) in enumerate(fits.items()):
            values = {k: np.full(mask.shape, np.nan, dtype="f4") for k in VARIABLES}
            cell_groups = defaultdict(list)
            for cell, height in enumerate(h):
                cell_groups[height if model == "canopy_BM" else 0.].append(cell)
            for height, cells in cell_groups.items():
                frame = pd.DataFrame({"tip":ti, "canopy":height})
                eta, cov = fit(frame, joint=True)
                mean, sd = contrast(eta, cov, a, b)
                marginal_q = expit(eta[:, None] + np.sqrt(np.diag(cov))[:, None]*nodes) @ weights
                high = ndtr(mean/sd)
                stats = [high, 100*(marginal_q[b]-marginal_q[a]), mean,
                         mean-1.95996398454*sd, mean+1.95996398454*sd,
                         np.where(sign>0,1-high,np.where(sign<0,high,np.nan))]
                for key, arr in zip(VARIABLES, stats):
                    values[key][:, cells] = np.where(mask[:, cells], arr[:, None], np.nan)
            for key, arr in values.items():
                ds[key][model_id] = np.ma.masked_invalid(arr)
            for partner in ["carollia_perspicillata", "uroderma_bilobatum"]:
                idx = pairs.index[(pairs.a=="artibeus_lituratus") & (pairs.b==partner)].item()
                s = mask[idx]
                focal.append((model,pairs.a[idx],partner,int(s.sum()),int(nref[idx]),int(sign[idx]),
                              *np.quantile(1-values["p_b_higher"][idx,s],[0,.5,1]),
                              np.median(-values["mean_gap_pp"][idx,s]),
                              np.median(values["p_reverse"][idx,s])))
    columns = ("model a b shared_cells reference_forests reference_sign_b_minus_a "
               "p_a_higher_min p_a_higher_median p_a_higher_max median_gap_a_minus_b_pp median_p_reverse").split()
    write(pd.DataFrame(focal, columns=columns), "focal_pairs.csv")


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        field, kernel = inputs()
        project(sample(field, 5), kernel)
