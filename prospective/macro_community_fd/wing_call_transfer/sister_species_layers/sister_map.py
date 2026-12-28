"""Paired forest-layer scenarios inside the mapped overlap of the two Phyllostomus species."""
from argparse import ArgumentParser
from pathlib import Path
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
import rasterio
from affine import Affine
from scipy.ndimage import binary_dilation
from scipy.spatial import Delaunay
from scipy.special import expit
from rasterio.warp import transform

from extract_sisters import read_ranges
from external_case import SPECIES
from layers import HERE as BASE, FOOD, climate_deviation, eligible, equal_effort_obs, fitted, inputs
from map_layers import range_prediction

HERE=Path(__file__).resolve().parent


def main(work):
    if work is not None:
        with ZipFile(work/"phylacine_release.zip") as z:
            masks=read_ranges(z,SPECIES)
        np.savez_compressed(HERE/"pair_ranges.npz",**masks)
    masks=np.load(HERE/"pair_ranges.npz")
    z=np.load(BASE/"climate_grid.npz")
    xygrid=np.stack([z["temp"],np.log1p(z["rain"])],axis=-1)
    shared=masks[SPECIES[0]] & masks[SPECIES[1]]
    assert shared.sum()==1237
    f,t,cov=inputs()
    train=eligible(f,"capture",FOOD,5)
    assert "Amana" not in set(train.forest)
    climates=train[["temp","rain"]].drop_duplicates().to_numpy()
    climates[:,1]=np.log1p(climates[:,1])
    hull=Delaunay(climates)
    land=np.isfinite(xygrid).all(axis=-1)
    domain=shared & land
    valid=domain.copy()
    valid[domain]=hull.find_simplex(xygrid[domain])>=0
    xy=xygrid[valid]
    fitted_models={name:fitted(train,name,FOOD,cov) for name in ["phylogeny_mass","interaction"]}
    bands={}
    fold_scores=[]
    anchors=[]
    field_sites=f[f.forest.isin(["BDFFP","Amana"])].drop_duplicates("forest")
    for site in field_sites.itertuples():
        x,y=transform("EPSG:4326","EPSG:6933",[site.lon],[site.lat])
        i,j=rasterio.transform.rowcol(Affine(*z["transform"]),x[0],y[0])
        point=np.array([[site.temp,np.log1p(site.rain)]])
        anchors.append(dict(forest=site.forest,field_point_in_training_climate_hull=bool(hull.find_simplex(point)[0]>=0),
                            row=i,column=j,coarse_cell_in_paired_vertical_domain=bool(valid[i,j])))
    for sp in SPECIES:
        # Fit each H on its full mapped range and local background, then restrict pair output.
        presence=masks[sp]
        local=land & binary_dilation(presence,structure=np.ones((3,3)),iterations=10)
        r,c=np.where(local)
        x=xygrid[local].astype(float)
        y=presence[local]
        fold=(r//6+3*(c//6))%5
        for k in range(5):
            test=fold==k
            grid=np.zeros_like(local)
            grid[r[test],c[test]]=True
            learn=~test & ~binary_dilation(grid,structure=np.ones((3,3)))[r,c]
            assert y[test].min()!=y[test].max() and y[learn].min()!=y[learn].max()
            eta=range_prediction(x[learn],y[learn],x[test])
            loss=np.logaddexp(0,eta)-y[test]*eta
            fold_scores.append(dict(species=sp,fold=k,balanced_logloss=(loss[y[test]].mean()+loss[~y[test]].mean())/2))
        h=expit(range_prediction(x,y,xygrid[domain]))
        tag=sp.split("_")[1]
        grid=np.full(domain.shape,-9999,dtype=np.float32)
        grid[domain]=h
        bands[tag+"_horizontal"]=grid
        loc=pd.DataFrame([t.set_index("species").loc[sp].to_dict()]*len(xy))
        loc["temp"],loc["rain"]=xy[:,0],np.expm1(xy[:,1])
        loc=climate_deviation(loc)
        focal=train[train.forest.eq("BDFFP") & train.species.eq(sp)]
        assert len(focal)==1
        scenarios={"observed_BDFFP":float(equal_effort_obs(focal).iloc[0])}
        scenarios.update({name:expit(model(loc)) for name,model in fitted_models.items()})
        for name,q in scenarios.items():
            for layer,weight in [("lower",1-q),("upper",q)]:
                values=np.full_like(grid,-9999)
                values[valid]=grid[valid]*weight
                bands[tag+"_"+name+"_"+layer]=values
    with rasterio.open(HERE/"phyllostomus_layers.tif","w",driver="GTiff",count=len(bands),height=domain.shape[0],
                       width=domain.shape[1],dtype="float32",transform=Affine(*z["transform"]),crs="EPSG:6933",
                       nodata=-9999,compress="deflate") as dst:
        for i,(name,values) in enumerate(bands.items(),1):
            dst.write(values,i)
            dst.set_band_description(i,name)
        dst.update_tags(vertical_axis="conditional closed-forest lower and canopy captures",
                        horizontal="balanced range-label score, PHYLACINE and WorldClim",
                        vertical_support="shared range and convex hull of four capture study climates",
                        calibration="no Amana captures in any model")
    pd.DataFrame(fold_scores).to_csv(HERE/"pair_map_cv.csv",index=False,float_format="%.10g")
    pd.DataFrame(anchors).to_csv(HERE/"pair_map_sites.csv",index=False)
    print("paired horizontal and paired vertical cells:",domain.sum(),valid.sum())


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--work",type=Path)
    main(ap.parse_args().work)
