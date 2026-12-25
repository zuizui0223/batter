"""Project the same one-forest, fixed-roster correction onto native GEDI cells."""
import sys

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from scipy.spatial import Delaunay
from scipy.special import expit
from threadpoolctl import threadpool_limits

from common import ATLANTIC, OUT, VEGETATION, fits, inputs, write
sys.path.insert(0,str(VEGETATION/"layer_overlap"))
from projection import basis, expected_overlap
from structure_sdm import FOCAL


def hull(train,points):
    sites = train[["canopy","profile"]].drop_duplicates()
    return Delaunay(sites.to_numpy()).find_simplex(points,tol=1e-10)>=0


def main():
    panel,k = inputs()
    atl = panel[panel.forest.isin(ATLANTIC)]
    donors = sorted(set(panel.forest)-ATLANTIC)
    traits = panel.drop_duplicates("species").set_index("species")[["tip","log_PF","log_AR"]]
    ref = traits.loc[sorted(atl.species.unique())]
    focal = traits.loc[FOCAL]
    assert len(ref)==16
    base = fits(atl,k)[1]
    cells = pd.read_csv(VEGETATION/"map_environment.csv.gz")
    points = cells[["canopy","profile"]].to_numpy()
    s = atl.drop_duplicates("forest")[["canopy","profile"]]
    center,scale = s.mean().to_numpy(),s.std(ddof=0).to_numpy()
    coords = np.array([(0,0),(1,0),(-1,0),(0,1),(0,-1),(1,1)])
    design = basis(*((points-center)/scale).T)
    A = basis(*coords.T)
    def frame(t,h,u):
        return t.assign(canopy=h,profile=u)
    anchors = center+scale*coords
    moments = [base(frame(focal,h,u),joint=True) for h,u in anchors]
    mu = design@np.linalg.solve(A,np.stack([m for m,_ in moments]))
    cov = (design@np.linalg.solve(A,np.stack([c.ravel() for _,c in moments]))).reshape(-1,len(focal),len(focal))
    def overlap(mean,j,valid):
        return expected_overlap(mean[valid,0],mean[valid,j],cov[valid,0,0],cov[valid,j,j],cov[valid,0,j],order=80)
    stats = []
    with Dataset(VEGETATION/"structure_layer_sdm.nc") as source, Dataset(OUT/"local_layers.nc","w") as ds:
        assert np.allclose(points,np.column_stack([source[a][:] for a in ["canopy","profile"]]))
        assert np.array_equal(cells[["row","col"]],np.column_stack([source[a][:] for a in ["row","col"]]))
        oldnames = list(source["species"][:])
        horizontal = np.ma.stack([source["horizontal_suitability"][oldnames.index(sp)] for sp in FOCAL])
        ds.title = "Two-layer conditional bat capture SDM under eight separate local calibration scenarios"
        ds.method = "Atlantic-only phylogenetic wing-call-canopy-profile SDM, fixed 16-species mean logit update. No update to species logit contrasts or covariance."
        ds.support = "Per donor: within canopy/profile hull of 3 Atlantic sites and donor; species also require inherited horizontal support. inside_atlantic identifies original hull."
        ds.reference_species = "|".join(ref.index)
        ds.horizontal_source = "structure_layer_sdm.nc; horizontal suitability is an index"
        for name,n in [("donor",8),("species",3),("layer",2),("pair",2),("cell",len(cells))]:
            ds.createDimension(name,n)
        for name,dim,vals in [("donor","donor",donors),("species","species",FOCAL),("layer","layer",["lower","upper"]),
                              ("pair_a","pair",[FOCAL[0]]*2),("pair_b","pair",FOCAL[1:])]:
            ds.createVariable(name,str,(dim,))[:] = np.array(vals,dtype=object)
        crs = ds.createVariable("crs","i4")
        crs.setncatts({key:source["crs"].getncattr(key) for key in source["crs"].ncattrs()})
        for name in ["row","col","x","y","lat","lon","canopy","profile"]:
            source_var = source[name]
            v = ds.createVariable(name,source_var.dtype,("cell",),zlib=True)
            v.units = source_var.units
            v[:] = source_var[:]
        ds.createVariable("inside_atlantic","i1",("cell",),zlib=True)[:] = hull(atl,points)
        def raster(name,dims):
            v = ds.createVariable(name,"f4",dims,zlib=True,fill_value=-9999.)
            v.coordinates = "lat lon"
            v.grid_mapping = "crs"
            v.units = "1"
            return v
        raster("horizontal_suitability",("species","cell"))[:] = horizontal
        shift = raster("mean_logit_shift",("donor","cell"))
        upper = raster("median_upper_fraction",("donor","species","cell"))
        suitability = raster("relative_suitability",("donor","species","layer","cell"))
        pairs = raster("expected_overlap",("donor","pair","cell"))
        pair_delta = raster("overlap_change_from_atlantic",("donor","pair","cell"))
        pair_delta.long_name = "Updated minus Atlantic-only expected latent overlap at the same cell"
        for ix,donor in enumerate(donors):
            train = panel[panel.forest.isin(ATLANTIC|{donor})]
            full = fits(train,k)[1]
            def offset(h,u):
                x = frame(ref,h,u)
                return (full(x)-base(x)).mean()
            # Means are affine in the two site covariates; use three independent coordinates.
            ix3 = [0,1,3]
            beta = np.linalg.solve(A[ix3,:3],np.array([offset(*anchors[t]) for t in ix3]))
            correction = design[:,:3]@beta
            supported = hull(train,points)
            valid_cells = np.flatnonzero(supported)
            for idx in valid_cells[np.linspace(0,len(valid_cells)-1,9,dtype=int)]:
                m,v = base(frame(focal,*points[idx]),joint=True)
                assert np.allclose(mu[idx],m) and np.allclose(cov[idx],v)
                assert np.isclose(correction[idx],offset(*points[idx]),atol=1e-10)
            shift[ix] = np.ma.array(correction,mask=~supported)
            adjusted = mu+correction[:,None]
            mask = np.ma.getmaskarray(horizontal)|~supported
            q = np.ma.array(expit(adjusted.T),mask=mask)
            upper[ix] = q
            suitability[ix] = np.ma.stack([horizontal*(1-q),horizontal*q],axis=1)
            for j in [1,2]:
                ok = ~(mask[0]|mask[j])
                vals = overlap(adjusted,j,ok)
                delta = vals-overlap(mu,j,ok)
                d,saved = np.ma.masked_all(len(cells)),np.ma.masked_all(len(cells))
                d[ok],saved[ok] = vals,delta
                pairs[ix,j-1],pair_delta[ix,j-1] = d,saved
                stats.append(dict(donor=donor,a=FOCAL[0],b=FOCAL[j],cells=ok.sum(),inside_atlantic=(ok&hull(atl,points)).sum(),
                                  p10_change=np.quantile(delta,.1),median_change=np.median(delta),p90_change=np.quantile(delta,.9)))
    write(pd.DataFrame(stats),"map_summary.csv")


if __name__=="__main__":
    with threadpool_limits(1):
        main()
