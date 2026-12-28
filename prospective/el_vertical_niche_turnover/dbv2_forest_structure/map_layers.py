"""Match field dyads to the actual SDM cells and separate held-forest scores."""

from itertools import combinations

import netCDF4 as nc
import numpy as np
import pandas as pd
from pyproj import Transformer

from data import KEY, SDM, STRATEGY


def compare_map(data, panels, sites):
    keys = ["a", "b", "forest"]
    field = data.query("method=='capture'").copy()
    with nc.Dataset(SDM / "bat_divergence_layer_sdm.nc") as ds:
        model = list(ds["scenario"][:]).index("brownian")
        names = list(ds["species"][:])
        alloc = ds["upper_fraction"][model].filled(np.nan)
        horiz = ds["horizontal_suitability"][:].filled(np.nan)
        layers = ds["relative_suitability"][model].filled(np.nan)
        valid = np.isfinite(alloc) & np.isfinite(horiz)
        assert np.max(abs((layers.sum(axis=1) - horiz)[valid])) < 2e-6
        alloc = np.where(horiz > 0, alloc, np.nan)
        tr = Transformer.from_crs("EPSG:4326", ds["crs"].crs_wkt, always_xy=True)
        x, y = ds["x"][:], ds["y"][:]
    rows = []
    for r in field.itertuples():
        site = sites.loc[r.forest]
        value = np.nan
        status = "no coordinates"
        if np.isfinite(site.lat) and np.isfinite(site.lon):
            px, py = tr.transform(site.lon, site.lat)
            j, i = np.argmin(abs(x - px)), np.argmin(abs(y - py))
            status = "out of domain"
            if (
                abs(x[j] - px) <= abs(x[1] - x[0]) / 2
                and abs(y[i] - py) <= abs(y[1] - y[0]) / 2
                and r.a in names
                and r.b in names
            ):
                value = 100 * (alloc[names.index(r.b), i, j] - alloc[names.index(r.a), i, j])
                status = "both supported" if np.isfinite(value) else "no joint positive cell"
        rows.append((r.a, r.b, r.forest, r.delta, value, status))
    result = pd.DataFrame(rows, columns=keys + ["observed", "map_delta", "support"])
    joined = panels.merge(field[KEY], on=KEY, validate="many_to_one")
    retained = pd.read_csv(SDM / "sdm_held_pairs.csv.gz").query("cut==5 and split=='forest'")
    join = joined.merge(retained, on=keys + ["condition"], validate="one_to_one", how="left")
    summaries = []
    for label, g in [
        ("all", join),
        (
            "mapped_high_overlap",
            join[join.projection_support.eq(True) & join.climate_D.ge(0.8) & join.Jaccard.gt(0)],
        ),
    ]:
        g = g.dropna(subset=["brownian"]).groupby(keys, as_index=False).brownian.mean()
        forests = g.groupby("forest").brownian.mean()
        summaries.append(
            {
                "scope": label,
                "cells": len(g),
                "pairs": len(g[["a", "b"]].drop_duplicates()),
                "forests": len(forests),
                "gain_nats_per_record": forests.mean(),
                "forests_positive": (forests > 0).sum(),
            }
        )
    return result, pd.DataFrame(summaries)


def native_comparison(bands, field):
    g = bands.pivot(index=["forest", "species"], columns="stratum", values="count").reset_index()
    assert bands.groupby(["forest", "species"]).effort_m2_hour.nunique().eq(1).all()
    g = g.merge(field[["species", *STRATEGY]].drop_duplicates(), on="species", validate="many_to_one").dropna(
        subset=STRATEGY
    )
    g = g[g.lower + g.upper >= 5].copy()
    g["endpoints"] = 100 * g.upper / (g.upper + g.lower)
    g["all_layers"] = 100 * g.upper / (g.upper + g.middle + g.lower)
    rows = []
    for (forest, *_), part in g.sort_values("species").groupby(["forest", *STRATEGY]):
        for a, b in combinations(part.itertuples(), 2):
            rows.append(
                (
                    forest,
                    a.species,
                    b.species,
                    b.endpoints - a.endpoints,
                    b.all_layers - a.all_layers,
                    a.middle,
                    b.middle,
                    a.lower + a.upper + a.middle,
                    b.lower + b.upper + b.middle,
                )
            )
    out = pd.DataFrame(
        rows,
        columns=[
            "forest",
            "a",
            "b",
            "endpoint_delta",
            "three_layer_top_delta",
            "middle_a",
            "middle_b",
            "total_a",
            "total_b",
        ],
    )
    out["in_both_forests"] = out.groupby(["a", "b"]).forest.transform("size") == 2
    return out
