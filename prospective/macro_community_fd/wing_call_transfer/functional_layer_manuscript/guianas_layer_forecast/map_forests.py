"""Fit a conditional, two-layer geographic forecast on a forest mask using Brazil only."""
from argparse import ArgumentParser
from contextlib import ExitStack
from hashlib import md5, sha256
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
import rasterio
from rasterio.vrt import WarpedVRT
from rasterio.warp import transform, transform_bounds
from rasterio.windows import Window, bounds, from_bounds

from forecast import BASE, DONORS, HERE, PAIR, allocation, donor_data, save

OLD = BASE / "sister_species_layers/phyllostomus_layers.tif"
NODATA = -9999.


def prep_environment(cache):
    cover_path = cache / "consensus_full_class_2.tif"
    assert sha256(cover_path.read_bytes()).hexdigest() == "1917bcc1e42c3aefbceaa0cee6c1a4521f346a020c6fe2732e6abd04bd16144c"
    archive_path = cache / "Canopy Height.zip"
    checksum = md5()
    with archive_path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(chunk)
    assert checksum.hexdigest() == "20df72b89c5eeebcecdbaf5cb6fa4f6d"
    with ZipFile(archive_path) as archive:
        for i in (1,4):
            key = f"Canopy Height/00083/{i}.tif"
            (cache / f"{i}.tif").write_bytes(archive.read(key))
    with ExitStack() as files:
        original = files.enter_context(rasterio.open(OLD))
        cover = files.enter_context(rasterio.open(cover_path))
        ht = []
        for i in (1,4):
            tile = files.enter_context(rasterio.open(cache / f"{i}.tif"))
            ht.append(files.enter_context(WarpedVRT(tile, crs=cover.crs, transform=cover.transform,
                          width=cover.width, height=cover.height, src_nodata=0, nodata=0)))
        r,c = np.where(original.read(1)!=original.nodata)
        out = []
        for row,col in zip(r,c):
            cell = Window(int(col),int(row),1,1)
            box = transform_bounds(original.crs,cover.crs,*bounds(cell,original.transform))
            floatwin = from_bounds(*box,cover.transform)
            first = np.ceil(np.array([floatwin.col_off,floatwin.row_off])-.5).astype(int)
            last = np.ceil(np.array([floatwin.col_off+floatwin.width,floatwin.row_off+floatwin.height])-.5).astype(int)
            win = Window(*first,*(last-first))
            evergreen = cover.read(1,window=win)
            # The tiles overlap by a fraction of one pixel at the equator. Use the tile for the centre's hemisphere.
            lat = cover.transform.f+(np.arange(win.height)+win.row_off+.5)*cover.transform.e
            height = np.zeros_like(evergreen,dtype=float)
            for index, active in enumerate((lat>=0,lat<0)):
                if active.any():
                    height[active] = ht[index].read(1,window=win)[active]
            area = np.broadcast_to(np.cos(np.deg2rad(lat))[:,None],evergreen.shape)
            valid = evergreen <= 100
            wooded = valid & (evergreen>=50) & (height>0) & np.isfinite(height)
            out.append(dict(row=row,column=col,evergreen=np.average(evergreen[valid],weights=area[valid]) if valid.any() else np.nan,
                            height=np.average(height[wooded],weights=area[wooded]) if wooded.any() else np.nan,
                            eligible_fraction=area[wooded].sum()/area.sum(),fine_pixels=evergreen.size))
        save(out,"environment.csv")


def height_prediction(x,y,targets,penalty):
    centered = x-x.mean()
    slope = (centered[:,None]*(y-y.mean(axis=0))).sum(axis=0) / (centered@centered+penalty)
    return np.clip(y.mean(axis=0)+(np.asarray(targets)[:,None]-x.mean())*slope,0,1)


def main():
    sites = pd.read_csv(HERE / "site_coordinates.csv")
    previous = pd.read_csv(BASE / "integrated_layer_transfer/map_support.csv")
    brazil = previous[previous.forest.isin(DONORS)][["forest","lat","lon"]].assign(
        site="study_coordinate",coordinate_source="integrated_layer_transfer/map_support.csv")
    sites = pd.concat([brazil,sites],ignore_index=True)
    env = pd.read_csv(HERE / "environment.csv")
    with rasterio.open(OLD) as src:
        profile = src.profile.copy()
        coords = transform("EPSG:4326",src.crs,sites.lon.tolist(),sites.lat.tolist())
        sites["row"],sites["column"] = rasterio.transform.rowcol(src.transform,*coords)
        site_idx = (sites.row.to_numpy(),sites.column.to_numpy())
        sites["old_horizontal"] = src.read(1)[site_idx] != src.nodata
        sites["old_vertical"] = src.read(3)[site_idx] != src.nodata
        h = np.stack([src.read(i)[env.row,env.column] for i in (1,8)],axis=1).astype("float64")
        assert (h>0).all() and len(h)==1237 and len(env.drop_duplicates(["row","column"]))==len(h)
    sites = sites.merge(env,on=["row","column"],how="left",validate="many_to_one")
    donors = donor_data()
    focal = donors[donors.species.isin(PAIR)].copy()
    focal["q"] = allocation(focal.low,focal.high,focal.effort_ratio)
    y = focal.pivot(index="forest",columns="species",values="q").loc[DONORS,PAIR].to_numpy()
    x = sites.set_index("forest").loc[DONORS,"height"].to_numpy()
    assert np.isfinite(x).all() and (sites[sites.forest.isin(DONORS)].evergreen>=50).all()
    inside = env.height.between(x.min()-1e-9,x.max()+1e-9).to_numpy()
    sites["height_in_donor_range"] = sites.height.between(x.min()-1e-9,x.max()+1e-9)
    sites["forest_domain"] = sites.evergreen>=50
    save(sites,"site_support.csv")
    predictions = {"constant":np.broadcast_to(y.mean(axis=0),(len(env),2))}
    for penalty in (0,25,100):
        predictions[f"height_ridge_{penalty}"] = height_prediction(x,y,env.height,penalty)
    images = {}
    scores = []
    site_predictions = []
    for name,q in predictions.items():
        supported = np.ones(len(env),bool) if name=="constant" else inside
        for minimum in (25,50,75):
            valid = (env.evergreen>=minimum).to_numpy() & supported
            if not valid.any(): continue
            normalized = h[valid]/h[valid].sum(axis=0)
            horizontal = normalized.min(axis=1).sum()
            joint = np.stack([normalized*q[valid],normalized*(1-q[valid])])
            overlap = joint.min(axis=2).sum()
            assert 0 <= overlap <= horizontal + 1e-8
            scores.append(dict(model=name,forest_threshold=minimum,cells=valid.sum(),horizontal_D=horizontal,
                               two_layer_D=overlap,shared_layer_D=horizontal,
                               constant_on_same_cells_D=(np.minimum(normalized[:,0]*y[:,0].mean(),normalized[:,1]*y[:,1].mean())+
                                  np.minimum(normalized[:,0]*(1-y[:,0].mean()),normalized[:,1]*(1-y[:,1].mean()))).sum()))
            if minimum==50 and name in ("constant","height_ridge_25"):
                for j,sp in enumerate(("elongatus","hastatus")):
                    for layer,frac in [("lower",1-q[:,j]),("upper",q[:,j])]:
                        band=np.full((profile["height"],profile["width"]),NODATA,dtype="float32")
                        band[env.row[valid],env.column[valid]]=h[valid,j]*frac[valid]
                        images[f"{name}_{sp}_{layer}"]=band
            loc = env[["row","column"]].assign(q_a=q[:,0],q_b=q[:,1],mapped=valid)
            for forest, group in sites.merge(loc,on=["row","column"],validate="many_to_one").groupby("forest"):
                unique = group.drop_duplicates(["row","column"])
                available = unique[unique.mapped]
                # Unknown species-specific station weights can range independently over the survey.
                entire = len(available)==len(unique)
                site_predictions.append(dict(model=name,forest_threshold=minimum,forest=forest,locations=len(group),cells=len(unique),
                    mapped_cells=len(available),pool_supported=entire,
                    pooled_gap_min=(available.q_b.min()-available.q_a.max()) if entire else np.nan,
                    pooled_gap_max=(available.q_b.max()-available.q_a.min()) if entire else np.nan))
    profile.update(driver="GTiff",dtype="float32",count=len(images),compress="deflate",nodata=NODATA)
    with rasterio.open(HERE / "paired_forest_layers.tif","w",**profile) as dst:
        for i,(name,image) in enumerate(images.items(),1):
            dst.write(image,i);dst.set_band_description(i,name)
        dst.update_tags(response="climate range score times effort-standardised conditional capture share",
                        support="EarthEnv full v1 evergreen broadleaf mean >=50%; height interpolation for ridge bands only",
                        sources="PHYLACINE, WorldClim, Tuanmu & Jetz 2014 EarthEnv CC BY-NC 4.0, Simard et al. 2011 via Chen & Hong 2026")
    save(scores,"spatial_overlap.csv")
    save(site_predictions,"mapped_forecasts.csv")
    # Three spatial folds in the reference region diagnose the stability of the fitted height relation.
    checks=[]
    for k,forest in enumerate(DONORS):
        keep=np.arange(len(x))!=k
        for penalty in (0,25,100):
            pred=height_prediction(x[keep],y[keep],x[k:k+1],penalty)[0]
            checks.append(dict(forest=forest,penalty=penalty,in_training_range=min(x[keep])<=x[k]<=max(x[keep]),
                      observed_gap=y[k,1]-y[k,0],height_gap=pred[1]-pred[0],constant_gap=np.diff(y[keep].mean(axis=0))[0]))
    save(checks,"donor_height_holdouts.csv")


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("--source-cache",type=Path)
    args=parser.parse_args()
    if args.source_cache: prep_environment(args.source_cache)
    main()
