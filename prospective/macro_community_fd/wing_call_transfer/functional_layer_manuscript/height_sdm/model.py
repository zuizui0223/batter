"""Conditional continuous-height response, spatial climate validation and CF cube."""
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from affine import Affine
from netCDF4 import Dataset
from pyproj import CRS as Projection, Transformer
from scipy.ndimage import binary_dilation
from scipy.optimize import minimize
from scipy.special import expit, logsumexp
from threadpoolctl import threadpool_limits

from prepare import BASE, HERE, CLIMATE, CRS, REGIONS

sys.path.insert(0, str(BASE / "resource_climate_layers"))
from map_layers import range_prediction

EDGES = np.arange(2, 26, 2)
CENTRES = (EDGES[:-1] + EDGES[1:]) / 2
NODES, QUAD = np.polynomial.legendre.leggauss(5)


def basis(z, h, sp, ns, structure):
    t = (z-13.)/10.
    common = np.stack([t, t*t], axis=-1)
    x = np.zeros(t.shape + (2+2*ns+int(structure),))
    x[..., :2] = common
    x[..., 2+2*sp:4+2*sp] = common
    if structure:
        x[..., -1] = t*(h-22.)/10.
    return x


@dataclass
class Panel:
    forest: str
    species: str
    f: np.ndarray
    offset: np.ndarray
    obs: np.ndarray
    levels: np.ndarray


def panels(f, names, structure, bdffp):
    out = []
    for (forest,species), group in f.groupby(["forest","species"]):
        features, offsets, levels = [], [], []
        counts = group["count"].to_numpy()
        for level, row in enumerate(group.itertuples()):
            z = np.fromstring(row.heights_m, sep="|")
            if forest == "BDFFP" and level == 0 and bdffp != "band":
                z = np.array([float(bdffp)])
            features.extend(basis(z,row.canopy_m,names.index(species),len(names),structure))
            offsets.extend([np.log(row.effort/len(z))]*len(z))
            levels.extend([level]*len(z))
        out.append(Panel(forest,species,np.array(features),np.array(offsets),counts/counts.sum(),np.array(levels)))
    return out


def distribution(p, beta):
    score = p.f@beta+p.offset
    masses = np.exp(score-logsumexp(score))
    prob = np.bincount(p.levels, masses)
    return masses, prob


def fit(panels_, ns, structure, covariance=None):
    # Weight each forest equally and species equally within forest.
    counts = pd.Series([p.forest for p in panels_]).value_counts()
    weight = [1/(len(counts)*counts[p.forest]) for p in panels_]
    penalty = np.r_[np.full(2,.02), np.full(2*ns,.03/ns)]
    if structure:
        penalty = np.r_[penalty,.02]
    precision = np.diag(penalty)
    if covariance is not None:
        precision[2:2+2*ns,2:2+2*ns] = .03/ns*np.kron(np.linalg.inv(covariance),np.eye(2))
    def objective(beta):
        grad = precision@beta
        value = .5*grad@beta
        for w, p in zip(weight,panels_):
            mass, prob = distribution(p,beta)
            value -= w*p.obs@np.log(prob)
            grad += w*((mass*(1-(p.obs/prob)[p.levels]))@p.f)
        return value,grad
    opt = minimize(objective,np.zeros(len(penalty)),method="L-BFGS-B",jac=True,
                   options={"ftol":1e-13,"gtol":1e-9,"maxiter":300})
    if not opt.success or np.abs(opt.jac).max()>1e-5:
        raise ValueError(opt.message)
    return opt.x


def validate(f, names):
    rows, estimates = [], {}
    for assumption in ["band","1","8"]:
        for name in ["flat","height","canopy_height"]:
            structure = name=="canopy_height"
            groups = panels(f,names,structure,assumption)
            for forest in sorted(f.forest.unique()):
                train = [p for p in groups if p.forest != forest]
                beta = (np.zeros(groups[0].f.shape[1]) if name=="flat"
                        else fit(train,len(names),structure))
                for p in (p for p in groups if p.forest==forest):
                    assert any(q.species==p.species for q in train)
                    _, pred = distribution(p,beta)
                    rows.append(dict(assumption=assumption,model=name,forest=forest,species=p.species,
                                     n_levels=len(p.obs),log_loss=-p.obs@np.log(pred),
                                     observed="|".join(f"{x:.8f}" for x in p.obs),
                                     predicted="|".join(f"{x:.8f}" for x in pred)))
            if assumption=="band" and name!="flat":
                estimates[name] = fit(groups,len(names),structure)
    out = pd.DataFrame(rows)
    out.to_csv(HERE/"forest_validation.csv",index=False,float_format="%.10g")
    return estimates


def horizontal(climate, mapped):
    land = np.isfinite(climate).all(axis=-1)
    domain = land & binary_dilation(mapped,structure=np.ones((3,3)),iterations=10)
    r,c = np.where(domain)
    x,y = climate[domain],mapped[domain]
    fold = (r//6+3*(c//6))%5
    cv = []
    for k in range(5):
        test = fold==k
        grid = np.zeros(land.shape,bool)
        grid[r[test],c[test]] = True
        train = ~test & ~binary_dilation(grid,structure=np.ones((3,3)))[r,c]
        assert len(np.unique(y[test]))==2 and len(np.unique(y[train]))==2
        eta = range_prediction(x[train],y[train],x[test])
        loss = np.logaddexp(0,eta)-y[test]*eta
        cv.append((k,y[test].sum(),(~y[test]).sum(),.5*(loss[y[test]].mean()+loss[~y[test]].mean())))
    pred = np.full(land.shape,np.nan)
    pred[domain] = expit(range_prediction(x,y,x))
    return pred,cv


def volume(beta, species_index, ns, structure, heights, lower, upper):
    # Integrate the continuous response over each complete 2 m band.
    mask = (EDGES[:-1,None]>=lower-1e-7) & (EDGES[1:,None]<=upper+1e-7) & (EDGES[1:,None]<=heights[None,:])
    z = CENTRES[:,None,None] + NODES[None,None,:]
    t = (z-13.)/10.
    j = 2+2*species_index
    lograte = (beta[0]+beta[j])*t + (beta[1]+beta[j+1])*t*t
    if structure:
        lograte = lograte + beta[-1]*t*(heights[None,:,None]-22.)/10.
    rates = np.where(mask,np.sum(np.exp(lograte)*QUAD,axis=-1),np.nan)
    den = np.nansum(rates,axis=0)
    return np.divide(rates,den,out=np.full_like(rates,np.nan),where=den>0)


def create_cube(names,f,beta,maps,climate,transform,trait_names,trait_beta):
    h, frac = maps["height"],maps["fraction"]
    nr,nc = h.shape
    x = transform.c+(np.arange(nc)+.5)*transform.a
    y = transform.f+(np.arange(nr)+.5)*transform.e
    ll = Transformer.from_crs(CRS,4326,always_xy=True)
    lon, lat = ll.transform(x,np.zeros_like(x))[0],ll.transform(np.zeros_like(y),y)[1]
    results,coverage = [],[]
    with Dataset(HERE/"forest_height_sdm.nc","w",format="NETCDF4") as ds:
        ds.Conventions="CF-1.8"
        ds.title="Relative acoustic activity suitability by species and height above ground"
        ds.comment="Climate range-discrimination score times conditional recorded-activity share in supported height bands. Missing voxels are unscored."
        for d,n in [("species",len(names)),("height",len(CENTRES)),("y",nr),("x",nc),("bounds",2)]:
            ds.createDimension(d,n)
        spvar=ds.createVariable("species",str,("species",))
        spvar[:]=np.asarray(names,object)
        for k,a,std,unit,axis in [("x",x,"projection_x_coordinate","m","X"),("y",y,"projection_y_coordinate","m","Y"),
                                 ("height",CENTRES,"height","m","Z")]:
            v=ds.createVariable(k,"f8",(k,));v[:]=a;v.standard_name=std;v.units=unit;v.axis=axis
        ds["height"].positive="up";ds["height"].bounds="height_bounds"
        ds["height"].long_name="height above ground at the centre of the band"
        ds.createVariable("height_bounds","f4",("height","bounds"))[:]=np.column_stack([EDGES[:-1],EDGES[1:]])
        for k,a,d,unit in [("longitude",lon,"x","degrees_east"),("latitude",lat,"y","degrees_north")]:
            v=ds.createVariable(k,"f8",(d,));v[:]=a;v.standard_name=k;v.units=unit
        grid=ds.createVariable("crs","i4")
        projection=Projection.from_user_input(CRS)
        grid.setncatts(projection.to_cf());grid.spatial_ref=projection.to_wkt()
        grid.GeoTransform=" ".join(str(v) for v in transform.to_gdal())
        def var(k,dims,unit,description):
            v=ds.createVariable(k,"f4",dims,zlib=True,complevel=5,fill_value=-9999.)
            v.units=unit;v.long_name=description;v.grid_mapping="crs";v.coordinates="latitude longitude"
            return v
        for k,arr,unit in [("mean_tree_height",h,"m"),("woody_fraction",frac,"1")]:
            var(k,("y","x"),unit,k.replace("_"," "))[:]=np.ma.masked_invalid(arr)
        horiz=var("climate_score",("species","y","x"),"1","Range-climate score on the supported volume footprint")
        shape4=("species","height","y","x")
        main=var("relative_suitability",shape4,"1","Climate score times canopy-dependent acoustic height-band share")
        ref=var("height_only_suitability",shape4,"1","Climate score times height-only acoustic share on identical support")
        flat=var("uniform_height_suitability",shape4,"1","Climate score divided equally among available height bands")
        trait_vars={k:var(k+"_suitability",shape4,"1","Climate score times height-band share, "+k+" prior; trait-complete subset")
                    for k in trait_beta}
        for si,sp in enumerate(names):
            obs=f[f.species==sp]
            reg=obs.region.unique()
            assert len(reg)==1
            left,right,bottom,top=REGIONS[reg[0]]
            box=(lat[:,None]>=bottom)&(lat[:,None]<=top)&(lon[None,:]>=left)&(lon[None,:]<=right)
            pred,cv=horizontal(climate,maps["ranges"][si])
            results.extend((sp,*row) for row in cv)
            hz=obs.heights_m.map(lambda s:np.fromstring(s,sep="|").mean())
            ok=box & maps["ranges"][si] & np.isfinite(pred) & (frac>=.5)
            ok &= (h>=obs.canopy_m.min()-1e-5)&(h<=obs.canopy_m.max()+1e-5)
            proj = []
            for key in ["canopy_height","height"]:
                share=volume(beta[key],si,len(names),key=="canopy_height",h[ok],hz.min(),hz.max())
                mass=share*pred[ok][None,:]
                layer=np.full((len(CENTRES),nr,nc),np.nan,np.float32)
                layer[:,ok]=mass
                proj.append(layer)
            has=np.any(np.isfinite(proj[0]),axis=0)
            assert has.any(),sp
            assert np.array_equal(np.isfinite(proj[0]),np.isfinite(proj[1]))
            np.testing.assert_allclose(np.nansum(proj[0],axis=0)[has],pred[has],rtol=1e-6)
            horiz[si]=np.ma.masked_where(~has,pred)
            main[si]=np.ma.masked_invalid(proj[0]);ref[si]=np.ma.masked_invalid(proj[1])
            supported=np.isfinite(proj[0])
            uniform=np.full_like(proj[0],np.nan)
            uniform[:,has]=np.where(supported[:,has],pred[has]/supported[:,has].sum(axis=0),np.nan)
            flat[si]=np.ma.masked_invalid(uniform)
            if sp in trait_names:
                for k,params in trait_beta.items():
                    p=volume(params,trait_names.index(sp),len(trait_names),True,h[ok],hz.min(),hz.max())
                    layer=np.full_like(proj[0],np.nan)
                    layer[:,ok]=p*pred[ok][None,:]
                    trait_vars[k][si]=np.ma.masked_invalid(layer)
            coverage.append(dict(species=sp,region=reg[0],forests=obs.forest.nunique(),cells=has.sum(),
                                 voxels=np.isfinite(proj[0]).sum(),canopy_low=obs.canopy_m.min(),canopy_high=obs.canopy_m.max()))
    pd.DataFrame(coverage).to_csv(HERE/"map_coverage.csv",index=False,float_format="%.8g")
    pd.DataFrame(results,columns=["species","fold","mapped","background","balanced_log_loss"]).to_csv(
        HERE/"climate_validation.csv",index=False,float_format="%.10g")


def main():
    f=pd.read_csv(HERE/"observations.csv",dtype={"heights_m":str})
    with np.load(HERE/"map_inputs.npz") as maps,np.load(CLIMATE) as climate:
        names=maps["names"].tolist()
        assert set(names)==set(f.species)
        beta=validate(f,names)
        from traits import trait_models
        trait_names,trait_beta=trait_models(f,panels,fit,distribution)
        grid=np.stack([climate["temp"],np.log1p(climate["rain"])],axis=-1)
        create_cube(names,f,beta,maps,grid,Affine(*climate["transform"]),trait_names,trait_beta)


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
