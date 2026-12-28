"""Sensitivity to the field footprint, using forest structure within survey-centred discs."""
from argparse import ArgumentParser
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from pyproj import Geod
from rasterio.vrt import WarpedVRT
from rasterio.windows import from_bounds

from forecast import DONORS,HERE,PAIR,allocation,donor_data,save
from map_forests import height_prediction

GEOD = Geod(ellps="WGS84")


def extract(cache, sites):
    rows = []
    with ExitStack() as files:
        tree = files.enter_context(rasterio.open(cache / "consensus_full_class_2.tif"))
        tiles = {}
        for north, index in [(True,1),(False,4)]:
            src = files.enter_context(rasterio.open(cache / f"{index}.tif"))
            tiles[north] = files.enter_context(WarpedVRT(src,crs=tree.crs,transform=tree.transform,
                            width=tree.width,height=tree.height,src_nodata=0,nodata=0))
        for point in sites.itertuples():
            box = from_bounds(point.lon-.12,point.lat-.12,point.lon+.12,point.lat+.12,tree.transform)
            window = box.round_offsets().round_lengths()
            cover = tree.read(1,window=window)
            height = tiles[point.lat>0].read(1,window=window)
            ii,jj = np.indices(cover.shape)
            longitude = tree.transform.c+(jj+window.col_off+.5)*tree.transform.a
            latitude = tree.transform.f+(ii+window.row_off+.5)*tree.transform.e
            _,_,distance = GEOD.inv(np.full_like(longitude,point.lon),np.full_like(latitude,point.lat),
                                    longitude,latitude)
            weights = np.cos(np.deg2rad(latitude))
            for km in (1,3,5,10):
                valid = (distance<=1000*km) & (cover<=100)
                selected = valid & (cover>=50) & (height>0)
                rows.append(dict(forest=point.forest,site=point.site,radius_km=km,source_pixels=valid.sum(),
                    eligible_pixels=selected.sum(),
                    evergreen=np.average(cover[valid],weights=weights[valid]) if valid.any() else np.nan,
                    height=np.average(height[selected],weights=weights[selected]) if selected.any() else np.nan))
    save(rows,"local_environment.csv")


def run(cache):
    sites = pd.read_csv(HERE / "site_support.csv")
    if cache: extract(cache,sites)
    env = pd.read_csv(HERE / "local_environment.csv")
    data = donor_data()
    d = data[data.species.isin(PAIR)].copy()
    d["q"] = allocation(d.low,d.high,d.effort_ratio)
    y = d.pivot(index="forest",columns="species",values="q").loc[DONORS,PAIR].to_numpy()
    scores = []
    sites_out = []
    obs = pd.read_csv(HERE / "sister_forecasts.csv").query("model=='three_forests'")
    for radius, group in env.groupby("radius_km"):
        train = group.set_index("forest").loc[DONORS]
        x = train.height.to_numpy()
        for model,penalty in [("constant",None),("height_0",0),("height_25",25),("height_100",100),
                              ("constant_masked_donors",None),("height_25_masked_donors",25)]:
            dgroup = group.copy()
            # Field data establish forest captures at each donor even when the surrounding landscape is mixed.
            use = (train.evergreen.to_numpy()>=50) if model.endswith("masked_donors") else np.ones(len(x),bool)
            use &= np.isfinite(x) if penalty is not None else True
            donor_support = use.sum()>=2
            valid = (group.evergreen >= 50) & donor_support
            if not donor_support:
                q = np.full((len(group),2),np.nan)
            elif penalty is not None:
                valid &= group.height.between(x[use].min(),x[use].max())
                q = height_prediction(x[use],y[use],group.height,penalty)
            else:
                q = np.broadcast_to(y[use].mean(axis=0),(len(group),2))
            dgroup["supported"] = valid
            dgroup["q_a"],dgroup["q_b"] = q[:,0],q[:,1]
            for forest, sub in dgroup[~dgroup.forest.isin(DONORS)].groupby("forest"):
                good = sub[sub.supported]
                for row in sub.itertuples():
                    sites_out.append(dict(model=model,radius_km=radius,forest=forest,site=row.site,
                              supported=row.supported,pred_q_a=row.q_a if row.supported else np.nan,
                              pred_q_b=row.q_b if row.supported else np.nan))
                full = len(good)==len(sub)
                # No effort-by-station weights available for the two species in Iwokrama.
                lower = (good.q_b.min()-good.q_a.max()) if full else np.nan
                upper = (good.q_b.max()-good.q_a.min()) if full else np.nan
                label = "Paracou_all" if forest=="Paracou" else "Iwokrama_pooled"
                rows = obs[obs.target.eq(label) & obs.observation.isin(
                    ["corrected","published_rate","min_compatible_corrected","max_compatible_corrected"])]
                for row in rows.itertuples():
                    err_low = max(lower-row.observed_gap,row.observed_gap-upper,0) if full else np.nan
                    err_high = max(abs(lower-row.observed_gap),abs(upper-row.observed_gap)) if full else np.nan
                    scores.append(dict(model=model,radius_km=radius,forest=forest,observation=row.observation,
                        locations=len(sub),supported=len(good),donor_count=use.sum(),donors_supported=donor_support,gap_min=lower,gap_max=upper,
                        observed_gap=row.observed_gap,error_min=err_low,error_max=err_high))
    save(scores,"local_scores.csv")
    save(sites_out,"local_predictions.csv")


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--source-cache",type=Path)
    run(ap.parse_args().source_cache)
