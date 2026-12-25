"""Separate climatic range discrimination from field-calibrated conditional vertical allocation."""
import numpy as np
import pandas as pd
import rasterio
from affine import Affine
from scipy.ndimage import binary_dilation
from scipy.optimize import minimize
from scipy.spatial import Delaunay
from scipy.special import expit

from layers import HERE, SUITES, climate_deviation, eligible, fitted, inputs

FOCAL=["rhinolophus_ferrumequinum","plecotus_auritus","pipistrellus_pipistrellus"]


def range_prediction(train, y, test):
    mu=train.mean(axis=0); sd=train.std(axis=0)
    def basis(values):
        t,p=((values-mu)/sd).T
        return np.column_stack([np.ones(len(t)),t,p,t*t,p*p,t*p])
    x=basis(train);n=len(y)
    w=np.where(y,n/(2*y.sum()),n/(2*(~y).sum()))
    def objective(b):
        eta=x@b;pen=b.copy();pen[0]=0
        return w@(np.logaddexp(0,eta)-y*eta)+pen@pen/2,x.T@(w*(expit(eta)-y))+pen
    sol=minimize(objective,np.zeros(x.shape[1]),jac=True,method="L-BFGS-B",options={"ftol":1e-14,"gtol":1e-8})
    assert sol.success and abs(sol.jac).max()<1e-3
    return basis(test)@sol.x


def main():
    field,traits,cov=inputs()
    cols=SUITES["acoustic"]["joint"]
    tr=eligible(field,"acoustic",cols,5)
    models={k:fitted(tr,k,cols,cov) for k in ["phylogeny_mass","ecology","interaction"]}
    climates=tr[["temp","rain"]].drop_duplicates().to_numpy()
    climates[:,1]=np.log1p(climates[:,1])
    hull=Delaunay(climates)
    results=[];audit=[]
    z=np.load(HERE/"climate_grid.npz")
    climate=np.stack([z["temp"],np.log1p(z["rain"])],axis=-1)
    for sp in FOCAL:
        in_range=z[sp];land=np.isfinite(climate).all(axis=-1)
        # Common local comparison domain: mapped range and a ten-cell 8-neighbour buffer over land.
        domain=land & binary_dilation(in_range,structure=np.ones((3,3)),iterations=10)
        r,c=np.where(domain);xy=climate[domain].astype(float);y=in_range[domain]
        blocks=(r//6+3*(c//6))%5
        for fold in range(5):
            test=blocks==fold
            test_grid=np.zeros(domain.shape,bool);test_grid[r[test],c[test]]=True
            near=binary_dilation(test_grid,structure=np.ones((3,3)))
            train=~test & ~near[r,c]
            assert len(np.unique(y[test]))==2 and len(np.unique(y[train]))==2
            eta=range_prediction(xy[train],y[train],xy[test])
            loss=np.logaddexp(0,eta)-y[test]*eta
            balanced=(loss[y[test]].mean()+loss[~y[test]].mean())/2
            results.append(dict(species=sp,fold=fold,held_presence=int(y[test].sum()),
                                held_background=int((~y[test]).sum()),equal_class_loss=balanced,
                                constant_loss=np.log(2)))
        horizontal=expit(range_prediction(xy,y,xy))
        valid=hull.find_simplex(xy)>=0
        # A coarse atlas is not a forest mask. Layer scores condition on a comparable closed-forest survey.
        rec=traits.set_index("species").loc[sp]
        loc=pd.DataFrame([rec.to_dict()]*int(valid.sum()))
        loc["temp"]=xy[valid,0];loc["rain"]=np.expm1(xy[valid,1]);loc=climate_deviation(loc)
        known_mode=rec["mode"] in set(tr["mode"]);complete=not rec[cols].isna().any()
        outside=[k for k in cols if rec[k]<tr[k].min()-1e-9 or rec[k]>tr[k].max()+1e-9]
        rows,columns=r[valid],c[valid]
        bands={"climate_range_score":np.full(domain.shape,-9999,dtype="float32")}
        bands["climate_range_score"][r,c]=horizontal
        for model,predict in models.items():
            lo=np.full(domain.shape,-9999,dtype="float32");hi=lo.copy()
            if model=="phylogeny_mass" or (known_mode and complete):
                q=expit(predict(loc));h=horizontal[valid]
                lo[rows,columns]=h*(1-q);hi[rows,columns]=h*q
                assert np.allclose(lo[rows,columns]+hi[rows,columns],h,atol=1e-6)
            bands[model+"_lower"]=lo;bands[model+"_upper"]=hi
        out=HERE/(sp+".tif")
        with rasterio.open(out,"w",driver="GTiff",count=len(bands),height=domain.shape[0],width=domain.shape[1],
                           dtype="float32",transform=Affine(*z["transform"]),crs="EPSG:6933",
                           nodata=-9999,compress="deflate") as dst:
            for i,(key,val) in enumerate(bands.items(),1):
                dst.write(val,i);dst.set_band_description(i,key)
            dst.update_tags(species=sp,vertical_axis="relative lower and canopy detector layers; conditional forest scenario",
                            response="balanced range label score times conditional recorded activity fraction; not occupancy")
        audit.append(dict(species=sp,range_cells=int(y.sum()),domain_cells=len(y),climate_supported_cells=int(valid.sum()),
                          ecology_cells=int((bands["ecology_lower"]!=-9999).sum()),observed_vertical_in_joint=sp in set(tr.species),
                          mode_supported=known_mode,trait_axes_outside_training="|".join(outside)))
    pd.DataFrame(results).to_csv(HERE/"horizontal_scores.csv",index=False,float_format="%.10g")
    pd.DataFrame(audit).to_csv(HERE/"raster_support.csv",index=False)


if __name__=="__main__":
    main()
