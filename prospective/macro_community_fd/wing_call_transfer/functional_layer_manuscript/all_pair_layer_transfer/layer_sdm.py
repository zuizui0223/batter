"""Make a geographic two-layer capture SDM and score its vertical component in held forests."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import sys
from types import SimpleNamespace
from zipfile import ZipFile

import numpy as np
import pandas as pd
from affine import Affine
from netCDF4 import Dataset
from pyproj import CRS, Transformer
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize_scalar
from scipy.ndimage import binary_dilation
from scipy.special import expit
from threadpoolctl import threadpool_limits

from analysis import HERE, counted, save, table_gains

BASE = HERE.parent.parent
sys.path.insert(0,str(BASE/"resource_climate_layers"))
from map_layers import range_prediction
sys.path.insert(0,str(BASE/"sister_species_layers"))
from extract_sisters import read_ranges

CANOPY = "canopy_BM"
TRAITS = ["log_AR","log_PF"]
EXTERNAL = {"Pinkaiti","Rio_Itaya","Madre_Selva","Mocoa","Caparu"}


def sites(transform, height, frac):
    old = pd.read_csv(BASE/"resource_climate_layers/field.csv")[["forest","lat","lon"]]
    extra = pd.read_csv(HERE.parent/"guianas_layer_forecast/site_support.csv")[["forest","lat","lon"]]
    field = pd.read_csv(BASE/"sister_vertical_contact/field/paired_counts.csv")[["forest","lat","lon"]]
    new = pd.read_csv(HERE/"new_forests/coordinates.csv")[["forest","lat","lon"]].dropna()
    mocoa = pd.DataFrame([("Mocoa",1+5/60+16/3600,-(76+37/60+53/3600))],columns=field.columns)
    southern = pd.read_csv(HERE.parent/"plant_wing_height/southern_canopy_cells.csv").query("east==0 and north==0")
    coords = pd.concat([old,extra,field,new,mocoa,southern[field.columns]],ignore_index=True)
    coords = coords.groupby("forest")[["lat","lon"]].median().reset_index()
    coords = coords[coords.lat.between(-60,15)&coords.lon.between(-90,-30)].copy()
    proj = Transformer.from_crs(4326,6933,always_xy=True)
    x,y = proj.transform(coords.lon,coords.lat)
    c,r = (~transform)*(x,y)
    r,c = np.floor(r).astype(int),np.floor(c).astype(int)
    coords["canopy"] = height[r,c]
    coords["wood_fraction"] = frac[r,c]
    coords["row"],coords["column"] = r,c
    return coords.dropna()


def make_predictor(train,K,model,trait_columns=None,*,profile_column=None,profile_traits=(),fit_forest_species=False):
    use_canopy = model not in {"BM", "traits"}
    use_traits = model in {"canopy_traits", "traits"}
    columns = TRAITS if trait_columns is None else list(trait_columns)
    tip = train.tip.to_numpy()
    q = K[np.ix_(tip,tip)]
    z = (train.canopy.to_numpy()-25)/5 if use_canopy else np.zeros(len(train))
    forest = train.forest.to_numpy()
    same = forest[:,None]==forest
    same_forest_species = same & (tip[:,None]==tip)
    residual_variance = .5
    V = 9 + 1.5*q + same.astype(float) + residual_variance*same_forest_species + np.diag(train.v)
    if use_canopy:
        V += .25*(1+q)*np.outer(z,z)
    if use_traits:
        trait_table = train.drop_duplicates("species")[columns]
        mu,sd = trait_table.mean().to_numpy(),trait_table.std(ddof=0).replace(0,1.).to_numpy()
        traits = (train[columns].to_numpy()-mu)/sd
        V += .25*(traits@traits.T)*(1+np.outer(z,z))
    if profile_traits and (profile_column is None or not use_traits):
        raise ValueError("Profile by trait effects require a profile and measured traits")
    interacting = [columns.index(name) for name in profile_traits]
    if profile_column is not None:
        if (train.groupby("forest")[profile_column].nunique(dropna=False) != 1).any():
            raise ValueError("The vegetation profile must be shared within each forest")
        sites = train.drop_duplicates("forest")[profile_column].to_numpy()
        center, scale = np.mean(sites), np.std(sites)
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError("Training forests need nonconstant finite vegetation profiles")
        u = (train[profile_column].to_numpy() - center) / scale
        slope = 1 + q
        if profile_traits:
            slope = slope + traits[:,interacting] @ traits[:,interacting].T
        V += .25 * slope * np.outer(u, u)
    if fit_forest_species:
        base_cov = V - residual_variance*same_forest_species
        response = train.y.to_numpy()
        def objective(variance):
            factor = cho_factor(base_cov + variance*same_forest_species,lower=True)
            return 2*np.log(np.diag(factor[0])).sum() + response@cho_solve(factor,response)
        best = minimize_scalar(objective,bounds=(0.,16.),method="bounded",options={"xatol":1e-6})
        if not best.success:
            raise RuntimeError("Could not estimate forest-by-species variance on the training data")
        residual_variance = min((0.,best.x,16.),key=objective)
        V = base_cov + residual_variance*same_forest_species
    L = cho_factor(V,lower=True)
    alpha = cho_solve(L,train.y)
    def predict(te,interval=False,joint=False,*,joint_forests=False):
        k = K[np.ix_(te.tip.to_numpy(),tip)]
        znew = (te.canopy.to_numpy()-25)/5 if use_canopy else np.zeros(len(te))
        cross = 9+1.5*k
        prior = np.full(len(te),9+1.5+1+residual_variance)
        if use_canopy:
            cross += .25*(1+k)*np.outer(znew,z)
            prior += .5*znew**2
        if use_traits:
            tnew = (te[columns].to_numpy()-mu)/sd
            cross += .25*(tnew @ traits.T)*(1+np.outer(znew,z))
            prior += .25*(tnew**2).sum(axis=1)*(1+znew**2)
        if profile_column is not None:
            unew = (te[profile_column].to_numpy() - center) / scale
            slope, slope_diag = 1 + k, 2.
            if profile_traits:
                slope = slope + tnew[:,interacting] @ traits[:,interacting].T
                slope_diag = slope_diag + (tnew[:,interacting]**2).sum(axis=1)
            cross += .25 * slope * np.outer(unew, u)
            prior += .25 * slope_diag * unew**2
        mean = cross@alpha
        if joint or joint_forests:
            tips = te.tip.to_numpy()
            if joint_forests:
                if "forest" not in te or te.forest.isna().any() or te.forest.isin(train.forest).any():
                    raise ValueError("Joint forest predictions require named held-out forests")
                if te.duplicated(["forest","tip"]).any():
                    raise ValueError("Include each forest and species once in the joint prediction")
                if use_canopy and te.groupby("forest").canopy.nunique(dropna=False).gt(1).any():
                    raise ValueError("Canopy must be constant within each forest")
                if profile_column is not None and te.groupby("forest")[profile_column].nunique(dropna=False).gt(1).any():
                    raise ValueError("Vegetation must be constant within each forest")
                forest_cov = np.equal.outer(te.forest.to_numpy(),te.forest.to_numpy()).astype(float)
            elif len(set(tips)) != len(tips) or np.ptp(znew) != 0 or (
                    profile_column is not None and np.ptp(unew) != 0
                ) or ("forest" in te and (te.forest.nunique() != 1 or te.forest.isin(train.forest).any())):
                raise ValueError("Joint predictions require distinct species in one new forest")
            else:
                forest_cov = 1.
            related = K[np.ix_(tips,tips)]
            # Each forest shares an intercept, each distinct species-forest row its own residual.
            covariance = 9 + forest_cov + 1.5*related + residual_variance*np.eye(len(tips))
            if use_canopy:
                covariance += .25*(1+related)*np.outer(znew,znew)
            if use_traits:
                covariance += .25*(tnew @ tnew.T)*(1+np.outer(znew,znew))
            if profile_column is not None:
                slope = 1 + related
                if profile_traits:
                    slope = slope + tnew[:,interacting] @ tnew[:,interacting].T
                covariance += .25 * slope * np.outer(unew, unew)
            assert np.allclose(np.diag(covariance),prior)
            covariance -= cross @ cho_solve(L,cross.T)
            return mean, (covariance + covariance.T)/2
        if not interval:
            return mean
        variance = prior - np.sum(cross*cho_solve(L,cross.T).T,axis=1)
        assert np.min(variance)>-1e-7
        return mean,np.sqrt(np.maximum(variance,0))
    predict.forest_species_variance = residual_variance
    return predict


def validate(f,K):
    scores = []
    for roster,g in [("all",f),("observed_AR_PF",f.dropna(subset=TRAITS))]:
        g=g[g.groupby(["forest","condition"]).forest.transform("size")>=2]
        models=["BM",CANOPY]+(["canopy_traits"] if roster!="all" else [])
        for holdout in ["one_forest","five_together"]:
            test = g if holdout=="one_forest" else g[g.forest.isin(EXTERNAL)]
            for forest,s in test.groupby("forest"):
                tr=g[g.forest!=forest] if holdout=="one_forest" else g[~g.forest.isin(EXTERNAL)]
                if tr.forest.nunique()<3:
                    continue
                for model in models:
                    pred=make_predictor(tr,K,model)(s)
                    local=s.assign(pred=pred)
                    for condition,unit in local.groupby("condition"):
                        for a,b in combinations(unit.itertuples(),2):
                            upper=int(a.high+b.high)
                            r=SimpleNamespace(upper=upper,n_a=int(a.records),n_b=int(b.records),upper_b=int(b.high))
                            if max(0,upper-r.n_a)>=min(upper,r.n_b):
                                continue
                            d=b.pred-a.pred
                            gain=table_gains(r,[d])[0]/(r.n_a+r.n_b)
                            scores.append((roster,holdout,model,forest,condition,a.species,b.species,gain))
    d=pd.DataFrame(scores,columns=["roster","holdout","model","forest","condition","a","b","gain"])
    q=d.groupby(["roster","holdout","model","forest","a","b"]).gain.mean().reset_index()
    save(q.groupby(["roster","holdout","model","forest"]).agg(pairs=("gain","size"),gain=("gain","mean")).reset_index(),
         "sdm_held_forests.csv")


def projection(archive,train,K,names,grid,transform,height,frac):
    roster = sorted(train.species.unique())
    traits = train.drop_duplicates("species").set_index("species")
    with ZipFile(archive) as z:
        masks = read_ranges(z,roster)
    nr,nc=height.shape
    xy=Transformer.from_crs(6933,4326,always_xy=True)
    xx,yy=transform*(np.arange(nc)+.5,np.full(nc,.5))
    _,yy=transform*(np.full(nr,.5),np.arange(nr)+.5)
    lon,lat=xy.transform(*np.meshgrid(xx,yy))
    # Include the full cells containing the outermost survey coordinates.
    rr,cc=np.ogrid[:nr,:nc]
    box=(rr>=train.row.min())&(rr<=train.row.max())&(cc>=train.column.min())&(cc<=train.column.max())
    domain=box & (frac>=.5) & (height>=train.canopy.min()) & (height<=train.canopy.max())
    land=np.isfinite(grid).all(axis=-1)
    matched=train.dropna(subset=TRAITS)
    matched=matched[matched.groupby(["forest","condition"]).forest.transform("size")>=2]
    measured=set(matched.species)
    models=["BM",CANOPY,"canopy_BM_trait_roster","canopy_traits"]
    fitters={m:make_predictor(train,K,m) for m in models[:2]}
    fitters[models[2]]=make_predictor(matched,K,CANOPY)
    fitters[models[3]]=make_predictor(matched,K,"canopy_traits")
    with Dataset(HERE/"bat_layer_sdm.nc","w") as ds:
        ds.Conventions="CF-1.8"
        ds.title="Neotropical bat relative capture suitability conditional on forest layer"
        ds.history="Entire measured Neotropical capture training roster, >=5 records, separate from scored holdouts."
        ds.interpretation="Marginal horizontal range-climate score times equal-effort capture-layer fraction. Layer heights vary among surveys."
        for dim,length in [("model",len(models)),("species",len(roster)),("layer",2),("y",nr),("x",nc),("bound",2)]:
            ds.createDimension(dim,length)
        for d,labels in [("model",models),("species",roster),("layer",["lower","upper"]),("bound",["p025","p975"])]:
            ds.createVariable(d,str,(d,))[:]=np.array(labels,dtype=object)
        for d,v in [("x",xx),("y",yy)]:
            var=ds.createVariable(d,"f8",(d,));var[:]=v;var.units="m"
            var.standard_name="projection_"+d+"_coordinate"
        crs=ds.createVariable("crs","i4");crs.setncatts(CRS.from_epsg(6933).to_cf());crs.spatial_ref=CRS.from_epsg(6933).to_wkt()
        for name,v,units in [("lat",lat,"degrees_north"),("lon",lon,"degrees_east"),
                              ("woody_canopy_height",height,"m"),("woody_fraction",frac,"1")]:
            var=ds.createVariable(name,"f4",("y","x"),zlib=True,fill_value=-9999)
            var[:]=np.ma.masked_invalid(v);var.units=units
        def variable(name,dims):
            v=ds.createVariable(name,"f4",tuple(dims),zlib=True,fill_value=-9999)
            v.units="1";v.coordinates="lat lon";v.grid_mapping="crs"
            return v
        xy_score=variable("horizontal_suitability",["species","y","x"])
        cube=variable("relative_suitability",["model","species","layer","y","x"])
        bounds=variable("upper_fraction_bounds",["model","species","bound","y","x"])
        ds.horizontal_resolution_m=abs(transform.a)
        report=[]
        for i,s in enumerate(roster):
            mask=masks[s]
            local=domain & land & mask
            if not local.any():
                report.append((s,0,np.nan,np.nan,0));continue
            fitting=land & binary_dilation(mask,structure=np.ones((3,3)),iterations=10)
            h=expit(range_prediction(grid[fitting],mask[fitting],grid[local]))
            def full(values):
                tile=np.full(height.shape,np.nan)
                tile[local]=values
                return np.ma.masked_invalid(tile)
            xy_score[i]=full(h)
            test=pd.DataFrame({"tip":traits.at[s,"tip"],"canopy":height[local]})
            for col in TRAITS:
                test[col]=traits.at[s,col]
            trait_cells=0
            for mi,m in enumerate(models):
                if mi>=2 and s not in measured:
                    continue
                # Restrict the trait scenario to its own observed canopy envelope.
                supported = ((test.canopy>=matched.canopy.min()) & (test.canopy<=matched.canopy.max())).to_numpy()
                eta,sd=fitters[m](test,interval=True)
                q=expit(eta)
                if mi==1:
                    qrange=(float(q.min()),float(q.max()))
                if mi>=2:
                    q[~supported]=np.nan
                    eta[~supported]=np.nan
                    trait_cells=int(supported.sum())
                cube[mi,i,0],cube[mi,i,1]=full(h*(1-q)),full(h*q)
                bounds[mi,i,0],bounds[mi,i,1]=full(expit(eta-1.96*sd)),full(expit(eta+1.96*sd))
            report.append((s,int(local.sum()),*qrange,trait_cells))
        save(pd.DataFrame(report,columns=["species","cells","upper_min","upper_max","trait_cells"]),"sdm_map_support.csv")


def main(archive):
    with np.load(HERE/"node_ages.npz") as a:
        names=list(a["names"]);ages=a["ages_ma"]
    K=(1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0)
    with np.load(BASE/"resource_climate_layers/climate_grid.npz") as d:
        grid=np.stack([d["temp"],np.log1p(d["rain"])],axis=-1).astype(float)
        transform=Affine(*d["transform"])
    with np.load(HERE.parent/"height_sdm/map_inputs.npz") as a:
        height,frac=a["height"],a["fraction"]
    f=pd.read_csv(HERE/"field_inventory.csv").query("method=='capture' and records>=5 and tree_match and forest!='PedrasGrandes'")
    coords=sites(transform,height,frac)
    f=f.merge(coords,on="forest",validate="many_to_one")
    f=f[f.groupby(["forest","condition"]).forest.transform("size")>=2]
    f=counted(f)
    assert not coords.duplicated("forest").any()
    save(coords[coords.forest.isin(f.forest)],"sdm_forest_inputs.csv")
    f["tip"]=f.species.map(dict(zip(names,range(len(names)))))
    traits=pd.read_csv(BASE/"sister_vertical_contact/macro_traits/conenna_species.csv").set_index("species")
    for c,t in zip(TRAITS,["aspect.ratio","peak.f"]):
        f[c]=np.log(f.species.map(traits[t].where(traits[t]>0)))
    validate(f,K)
    projection(archive,f,K,names,grid,transform,height,frac)


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("archive",type=Path,help="Original PHYLACINE release zip")
    with threadpool_limits(limits=1):
        main(p.parse_args().archive)
