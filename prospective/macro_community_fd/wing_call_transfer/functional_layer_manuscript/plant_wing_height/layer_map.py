"""Create georeferenced two-layer scenarios and spatially blocked horizontal diagnostics."""
import sys

import numpy as np
import pandas as pd
from affine import Affine
from netCDF4 import Dataset
from pyproj import Transformer
from rasterio.transform import rowcol
from scipy.ndimage import binary_dilation
from scipy.special import expit
from threadpoolctl import threadpool_limits

from analysis import HERE, MODELS, fit_predict, phylogeny, roster
PAPER=HERE.parent
sys.path.insert(0,str(PAPER/"height_sdm"))
from model import horizontal


def balanced_folds_supported(grid,mask):
    land=np.isfinite(grid).all(axis=-1)
    domain=land & binary_dilation(mask,structure=np.ones((3,3)),iterations=10)
    r,c=np.where(domain)
    y=mask[domain]
    fold=(r//6+3*(c//6))%5
    for k in range(5):
        test=fold==k
        cells=np.zeros(land.shape,bool)
        cells[r[test],c[test]]=True
        train=~test & ~binary_dilation(cells,structure=np.ones((3,3)))[r,c]
        if len(np.unique(y[test]))<2 or len(np.unique(y[train]))<2:
            return False
    return True


def nc_file(path,names,sites,canopy,scores,quantiles):
    with Dataset(path,"w") as ds:
        ds.title="Plant-feeding bat conditional forest layers, PHYLACINE plant diet 100 percent"
        ds.description=("Horizontal score discriminates expert range labels at coarse resolution. "
                        "Vertical response is relative mist-net capture at equal effort, conditional on forest structure; "
                        "not occupancy, true foraging altitude, or continuous height. All supported training forests fitted.")
        ds.Conventions="CF-1.8"
        for dim,length in [("site",len(sites)),("north",5),("east",5),("species",len(names)),("model",3),("layer",2),("bound",2)]:
            ds.createDimension(dim,length)
        for dim,vals in [("site",sites),("species",names),("model",MODELS),("layer",["lower","upper"]),("bound",["p025","p975"])]:
            ds.createVariable(dim,str,(dim,))[:]=np.array(vals,dtype=object)
        for dim in ["north","east"]:
            v=ds.createVariable(dim,"i2",(dim,))
            v.units="km"
            v[:]=range(-2,3)
        dims=("site","north","east")
        for name,units,key in [("latitude","degrees_north","lat"),("longitude","degrees_east","lon"),("canopy_height","m","canopy_m")]:
            v=ds.createVariable(name,"f8",dims,fill_value=-9999)
            v.units=units
            v[:]=np.ma.masked_invalid(canopy[key].to_numpy().reshape(len(sites),5,5))
        for name,data,axes in [
            ("relative_suitability",scores,("model","layer","species",*dims)),
            ("upper_fraction_predictive_bounds",quantiles,("model","bound","species",*dims))]:
            v=ds.createVariable(name,"f4",axes,zlib=True,fill_value=-9999)
            v.coordinates="latitude longitude"
            v.units="1"
            v[:]=np.ma.masked_invalid(data.reshape(3,2,len(names),len(sites),5,5))
        h=ds.createVariable("horizontal_score","f4",("species",*dims),zlib=True,fill_value=-9999)
        h.units="1"
        h.coordinates="latitude longitude"
        h[:]=np.ma.masked_invalid(scores[0].sum(axis=0).reshape(len(names),len(sites),5,5))


def main():
    df=roster().dropna(subset=["height"]).copy()
    K=phylogeny()
    names=sorted(df.species.unique())
    cells=pd.read_csv(HERE/"canopy_cells.csv").sort_values(["forest","north","east"])
    sites=sorted(cells.groupby("forest").canopy_m.count().loc[lambda s:s>=20].index)
    cells=cells[cells.forest.isin(sites)].reset_index(drop=True)
    assert len(cells)==len(sites)*25
    climate=np.load(PAPER.parent/"resource_climate_layers/climate_grid.npz")
    grid=np.stack([climate["temp"],np.log1p(climate["rain"])],axis=-1)
    xy=Transformer.from_crs(4326,6933,always_xy=True).transform(cells.lon.to_numpy(),cells.lat.to_numpy())
    rr,cc=rowcol(Affine(*climate["transform"]),*xy)
    masks=np.load(HERE/"range_masks.npz")
    env=cells.canopy_m.between(df.height.min(),df.height.max()) & (cells.valid>=20)
    scores=np.full((3,2,len(names),len(cells)),np.nan)
    intervals=np.full_like(scores,np.nan)
    audit=[]
    for i,name in enumerate(names):
        mapped=masks[name]
        accepted=balanced_folds_supported(grid,mapped)
        record=dict(species=name,range_cells=int(mapped.sum()),cv_supported=accepted,mapped_cells=0)
        if accepted:
            H,cv=horizontal(grid,mapped)
            hs=H[rr,cc]
            valid=env & mapped[rr,cc] & np.isfinite(hs)
            assert (hs[valid]>=0).all() and (hs[valid]<=1).all()
            rec=cells[valid].copy()
            record.update(mapped_cells=int(valid.sum()),horizontal_cv_loss=np.mean([x[3] for x in cv]))
            if not rec.empty:
                rec["species"]=name
                rec["x"]=df[df.species==name].x.iloc[0]
                rec["z"]=(rec.canopy_m-20)/10
                for m,model in enumerate(MODELS):
                    mu,sd=fit_predict(df,rec,K,model,uncertainty=True)
                    q=expit(mu)
                    scores[m,0,i,valid]=hs[valid]*(1-q)
                    scores[m,1,i,valid]=hs[valid]*q
                    intervals[m,0,i,valid]=expit(mu-1.96*sd)
                    intervals[m,1,i,valid]=expit(mu+1.96*sd)
                    assert np.allclose(scores[m,:,i,:].sum(axis=0)[valid],hs[valid])
        audit.append(record)
    pd.DataFrame(audit).to_csv(HERE/"horizontal_audit.csv",index=False,float_format="%.9g")
    cells["structure_in_range"]=env
    cells["training_site"]=cells.forest.isin(df.forest)
    cells["species_mapped"]=np.isfinite(scores[0,0]).sum(axis=0)
    cells.to_csv(HERE/"map_support.csv",index=False,float_format="%.10g")
    path=HERE/"plant_forest_layers.nc"
    nc_file(path,names,sites,cells,scores,intervals)
    with Dataset(path) as ds:
        s=ds["relative_suitability"][:]
        H=ds["horizontal_score"][:]
        assert np.isfinite(s.compressed()).all() and s.min()>=0 and s.max()<=1
        assert np.ma.max(np.ma.abs(s.sum(axis=1)-H[None]))<2e-6
    print("mapped species, forests, geographic cells, species-cells:",
          np.isfinite(scores[0,0]).any(axis=1).sum(),cells[cells.species_mapped>0].forest.nunique(),
          sum(cells.species_mapped>0),cells.species_mapped.sum())


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
