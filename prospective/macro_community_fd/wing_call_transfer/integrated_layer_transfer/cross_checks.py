"""Align the external test rosters, score focal capture overlap, and check the mapped domain."""
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import transform
from scipy.spatial import Delaunay
from scipy.stats import fisher_exact

from transfer import HERE, layers, measures, shuffle_p

SISTERS = HERE.parent / "sister_species_layers"
FOCAL = {"phyllostomus_elongatus", "phyllostomus_hastatus"}


def matched_species():
    data = pd.read_csv(HERE / "predictions.csv").query(
        "source == 'external' and suite == 'observed' and model == 'other_forest' and cutoff == 5"
    )
    common = set.intersection(*(set(g.species) for _, g in data.groupby("forest")))
    rows = []
    for (forest, effort), g in data.groupby(["forest", "effort"]):
        for name, selected in [
            ("all", g),
            ("without_focal_pair", g[~g.species.isin(FOCAL)]),
            ("same_species_both_forests", g[g.species.isin(common)]),
            ("drop_historical_T_saurophila", g[g.species.ne("tonatia_saurophila")]),
        ]:
            selected = selected.sort_values("species")
            y, p = selected.observed, selected.predicted
            baseline = measures(y, np.full(len(y), .5))
            score = measures(y, p)
            rows.append(dict(forest=forest, effort=effort, roster=name, species=len(y),
                             expected_zero_mae=baseline["gap_mae"], other_forest_mae=score["gap_mae"],
                             concordance=score["concordance"], label_shuffle_p=shuffle_p(y,p,1014)))
    pd.DataFrame(rows).to_csv(HERE / "matched_forests.csv", index=False, float_format="%.10g")


def sister_overlap():
    s = pd.read_csv(HERE / "sister_layers.csv").query("cutoff == 5").copy()
    s["layer_overlap"] = 1 - s.signed_gap.abs()
    # Conditioning on the margins removes the common within-forest effort ratio.
    # Published aggregate captures can include clustering across nights and nets.
    s["fisher_two_sided_count_only"] = [fisher_exact([[r.upper_a, r.lower_a],[r.upper_b, r.lower_b]]).pvalue
                                        for r in s.itertuples()]
    s.to_csv(HERE / "sister_overlap.csv", index=False, float_format="%.10g")


def mapped_support():
    field, _, _ = layers.inputs()
    train = layers.eligible(field, "capture", layers.FOOD, 5)
    coords = ["forest","lat","lon","temp","rain"]
    sites = pd.concat([field.loc[field.forest.eq("BDFFP"),coords],
                       pd.read_csv(HERE / "external.csv")[coords]]).drop_duplicates("forest")
    # Coordinates of the independent isotope stations from the authors' Methods.
    isotope = pd.DataFrame([("Tiputini",-38.31/60,-(76+8.92/60)),
                            ("La_Selva",10+25/60+52/3600,-(84+12/3600))],columns=coords[:3])
    sites = pd.concat([sites.assign(method="capture"),isotope.assign(method="isotope")],ignore_index=True)
    climates = train[["temp","rain"]].drop_duplicates().to_numpy()
    climates[:,1] = np.log1p(climates[:,1])
    hull = Delaunay(climates)
    rows = []
    with rasterio.open(SISTERS / "phyllostomus_layers.tif") as raster:
        for site in sites.itertuples():
            xs, ys = transform("EPSG:4326", raster.crs, [site.lon], [site.lat])
            point = (xs[0], ys[0])
            i, j = raster.index(*point)
            values = dict(zip(raster.descriptions, next(raster.sample([point], masked=True))))
            supported = not any(np.ma.is_masked(values[name]) for name in ["elongatus_horizontal","hastatus_horizontal"])
            mapped = not any(np.ma.is_masked(v) for k,v in values.items() if not k.endswith("horizontal"))
            point_hull = (bool(hull.find_simplex([[site.temp,np.log1p(site.rain)]])[0]>=0)
                          if pd.notna(site.temp) and pd.notna(site.rain) else None)
            rows.append(dict(forest=site.forest, method=site.method, row=i, column=j, lon=site.lon, lat=site.lat,
                             horizontal_mapped=bool(supported),
                             field_climate_in_hull=point_hull,
                             vertical_mapped=mapped))
    pd.DataFrame(rows).to_csv(HERE / "map_support.csv", index=False)


if __name__ == "__main__":
    matched_species()
    sister_overlap()
    mapped_support()
