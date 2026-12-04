"""Map a held-forest-tested two-layer relative capture SDM at GEDI profile cells."""
from argparse import ArgumentParser
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from affine import Affine
from netCDF4 import Dataset
from pyproj import Transformer
from scipy.spatial import Delaunay
from scipy.special import expit, ndtr
from threadpoolctl import threadpool_limits

from profiles import OUT, BASE, PROFILE_HASH, write
from validate_profiles import prepared, sample, make_predictor

FOCAL = ["artibeus_lituratus","carollia_perspicillata","uroderma_bilobatum"]


def training():
    field,k = prepared()
    t = pd.read_csv(OUT/"reported_traits.csv").set_index("species")
    for col,src in [("log_AR","aspect.ratio"),("log_PF","peak.f")]:
        field[col] = np.log(field.species.map(t[src].where(t[src]>0)))
    return sample(field.dropna(subset=["profile","log_AR","log_PF"]),5),k


def environment(archive, train):
    with ZipFile(archive) as z:
        raw = z.read("gedi_absolute_profiles.npz")
        assert sha256(raw).hexdigest() == PROFILE_HASH
    with np.load(BytesIO(raw)) as d, Dataset(BASE/"bat_layer_sdm.nc") as atlas:
        tr = Affine(*d["transform"])
        select = (d["regions"][d["region"]]=="South_America") & d["complete"] & d["valid"].all(axis=1)
        ii = np.flatnonzero(select)
        row,col = d["row"][ii],d["col"][ii]
        x,y = tr*(col+.5,row+.5)
        xx,yy = atlas["x"][:],atlas["y"][:]
        dx,dy = xx[1]-xx[0],yy[1]-yy[0]
        c = np.floor((x-xx[0])/dx + .5).astype(int)
        r = np.floor((y-yy[0])/dy + .5).astype(int)
        assert (c>=0).all() and (r>=0).all() and (c<len(xx)).all() and (r<len(yy)).all()
        keep_species = [list(atlas["species"][:]).index(s) for s in sorted(train.species.unique())]
        horizontal = atlas["horizontal_suitability"][:][keep_species]
        within = ~np.ma.getmaskarray(horizontal).all(axis=0)[r,c]
        h = atlas["woody_canopy_height"][:].filled(np.nan)[r,c]
        density = d["mean_PAVD"][ii]
        lo,hi = density[:,:2].mean(axis=1),density[:,3:5].mean(axis=1)
        u = np.divide(hi-lo,hi+lo,out=np.full_like(lo,np.nan),where=(lo+hi)>0)
        hull = Delaunay(train[["canopy","profile"]].drop_duplicates().to_numpy())
        keep = within & np.isfinite(h) & np.isfinite(u)
        keep[keep] = hull.find_simplex(np.column_stack([h[keep],u[keep]]),tol=1e-10)>=0
        lon,lat = Transformer.from_crs(6933,4326,always_xy=True).transform(x,y)
        data = dict(row=row,col=col,x=x,y=y,lat=lat,lon=lon,parent_row=r,parent_col=c,canopy=h,profile=u)
        write(pd.DataFrame(data)[keep],"map_environment.csv.gz")


def project(train, k):
    cells = pd.read_csv(OUT/"map_environment.csv.gz")
    names = sorted(train.species.unique())
    frame = train.drop_duplicates("species").set_index("species").loc[names,["tip","log_AR","log_PF"]]
    fitter = make_predictor(train,k,"canopy_traits",profile_column="profile",profile_traits=["log_PF"])
    sites = train.drop_duplicates("forest")
    center, scale = sites[["canopy","profile"]].mean(),sites[["canopy","profile"]].std(ddof=0)
    def predict(a,b):
        query = frame.assign(canopy=center.canopy+a*scale.canopy,profile=center.profile+b*scale.profile)
        return fitter(query,joint=True)
    # The design is affine in canopy and vegetation. The conditional variance is quadratic.
    coords = [(0,0),(1,0),(-1,0),(0,1),(0,-1),(1,1)]
    def features(a,b):
        return np.stack(np.broadcast_arrays(np.ones_like(a),a,b,a*a,b*b,a*b),axis=-1)
    basis = features(*np.array(coords).T)
    moments = [predict(a,b) for a,b in coords]
    h = (cells.canopy.to_numpy()-center.canopy)/scale.canopy
    u = (cells.profile.to_numpy()-center.profile)/scale.profile
    grid = features(h,u)
    eta = (grid @ np.linalg.solve(basis,np.array([mu for mu,_ in moments]))).T
    pairs = [(names.index(FOCAL[0]),names.index(s)) for s in FOCAL[1:]]
    var = np.array([[cov[i,i]+cov[j,j]-2*cov[i,j] for i,j in pairs] for _,cov in moments])
    pair_var = (grid @ np.linalg.solve(basis,var)).T
    assert np.min(pair_var) >= 1.-1e-8
    for idx in np.linspace(0,len(grid)-1,19,dtype=int):
        mu,cov = predict(h[idx],u[idx])
        assert np.allclose(mu,eta[:,idx],rtol=0,atol=1e-9)
        for pair_id,(i,j) in enumerate(pairs):
            assert abs(pair_var[pair_id,idx]-(cov[i,i]+cov[j,j]-2*cov[i,j]))<1e-9
    with Dataset(BASE/"bat_layer_sdm.nc") as old, Dataset(OUT/"structure_layer_sdm.nc","w") as ds:
        lookup = [list(old["species"][:]).index(s) for s in names]
        horizontal = old["horizontal_suitability"][:][lookup][:,cells.parent_row,cells.parent_col]
        q = np.ma.array(expit(eta),mask=np.ma.getmaskarray(horizontal))
        ds.title = "Vertical vegetation and echolocation in a two-layer Neotropical bat capture SDM"
        ds.response = "Relative range-climate suitability multiplied by median equal-effort layer capture fraction"
        ds.scope = "Full-data projection; 12 km GEDI cell centers, inherited coarse horizontal suitability and canopy; inside joint training canopy/profile convex hull."
        ds.dates = "GEDI multi-year 2019-04-17 to 2023-03-16; capture survey dates vary"
        for key,n in [("species",len(names)),("layer",2),("cell",len(cells)),("pair",len(pairs))]:
            ds.createDimension(key,n)
        for key,dim,vals in [("species","species",names),("layer","layer",["lower","upper"]),
                             ("pair_a","pair",[FOCAL[0]]*len(pairs)),("pair_b","pair",FOCAL[1:])]:
            ds.createVariable(key,str,(dim,))[:] = np.array(vals,dtype=object)
        crs = ds.createVariable("crs","i4")
        crs.setncatts({a:old["crs"].getncattr(a) for a in old["crs"].ncattrs()})
        for col in cells:
            v = ds.createVariable(col,"i4" if col in {"row","col","parent_row","parent_col"} else "f8",("cell",),zlib=True)
            v[:] = cells[col]
            v.units = {"lat":"degrees_north","lon":"degrees_east","x":"m","y":"m","canopy":"m"}.get(col,"1")
        def raster(name,dims,data):
            v = ds.createVariable(name,"f4",dims,zlib=True,complevel=4,fill_value=-9999.)
            v.units="1"
            v.coordinates="lat lon"
            v.grid_mapping="crs"
            v[:] = data
        raster("horizontal_suitability",("species","cell"),horizontal)
        raster("median_upper_fraction",("species","cell"),q)
        raster("relative_suitability",("species","layer","cell"),np.ma.stack([horizontal*(1-q),horizontal*q],axis=1))
        probs = np.ma.stack([np.ma.array(ndtr((eta[i]-eta[j])/np.sqrt(pair_var[n])),
                                       mask=np.ma.getmaskarray(horizontal[i])|np.ma.getmaskarray(horizontal[j]))
                           for n,(i,j) in enumerate(pairs)])
        raster("p_a_higher",("pair","cell"),probs)
        rows = [(a,b,m.count(),*np.quantile(m.compressed(),[0,.1,.5,.9,1]))
                for a,b,m in zip([FOCAL[0]]*2,FOCAL[1:],probs)]
        write(pd.DataFrame(rows,columns="a b cells min p10 median p90 max".split()),"focal_projection.csv")


if __name__=="__main__":
    parser = ArgumentParser()
    parser.add_argument("--archive",type=Path,help="Optional frozen GEDI archive to regenerate the map environment")
    with threadpool_limits(limits=1):
        train,k = training()
        args = parser.parse_args()
        if args.archive:
            environment(args.archive,train)
        project(train,k)
