"""Map posterior mean two-layer overlap throughout both species' supported cells."""
from itertools import combinations

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from scipy.special import expit, ndtr, roots_hermitenorm
from threadpoolctl import threadpool_limits

from overlap import OUT, training, make_predictor, write
from structure_sdm import FOCAL


def basis(h,u):
    return np.stack(np.broadcast_arrays(np.ones_like(h),h,u,h*h,u*u,h*u),axis=-1)


def field_moments(panel,k,cells,names):
    fit = make_predictor(panel,k,"canopy_traits",profile_column="profile",profile_traits=["log_PF"])
    species = panel.drop_duplicates("species").set_index("species").loc[names,["tip","log_AR","log_PF"]]
    sites = panel.drop_duplicates("forest")
    mean,sd = sites[["canopy","profile"]].mean(),sites[["canopy","profile"]].std(ddof=0)
    coords = np.array([(0,0),(1,0),(-1,0),(0,1),(0,-1),(1,1)])
    moments = [fit(species.assign(canopy=mean.canopy+h*sd.canopy,profile=mean.profile+u*sd.profile),joint=True)
               for h,u in coords]
    A = basis(*coords.T)
    h = (cells["canopy"][:].data-mean.canopy)/sd.canopy
    u = (cells["profile"][:].data-mean.profile)/sd.profile
    design = basis(h,u)
    mus = (design@np.linalg.solve(A,np.stack([x for x,_ in moments]))).T
    nc = len(names)
    coeff = np.linalg.solve(A,np.stack([c.ravel() for _,c in moments])).reshape(6,nc,nc)
    var = np.diagonal(coeff,axis1=1,axis2=2).T@design.T
    return mus,var,coeff,design


def expected_overlap(mu_a,mu_b,var_a,var_b,cov,order=20):
    # Logistic is monotone, so sign(qA-qB) = sign(logitA-logitB).
    # E[(qA-qB)sign(logitA-logitB)] uses two smooth one-dimensional expectations.
    nodes,weights = roots_hermitenorm(order)
    weights /= np.sqrt(2*np.pi)
    delta = mu_a-mu_b
    def signed(mu,var,cross,conditional_var):
        assert (conditional_var>0).all()
        z = nodes[:,None]
        return weights @ (expit(mu+np.sqrt(var)*z) *
                          (2*ndtr((delta+cross/np.sqrt(var)*z)/np.sqrt(conditional_var))-1))
    left = signed(mu_a,var_a,var_a-cov,var_b-cov**2/var_a)
    right = signed(mu_b,var_b,cov-var_b,var_a-cov**2/var_b)
    overlap = 1-left+right
    assert np.all((overlap>=-1e-10)&(overlap<=1+1e-10))
    return np.clip(overlap,0,1)


def main():
    panel,k = training()
    roster = set()
    for _,g in panel.groupby(["forest","condition"]):
        roster.update(combinations(sorted(g.species),2))
    pairs = sorted(roster)
    stats = []
    with Dataset(OUT.parent/"structure_layer_sdm.nc") as src, Dataset(OUT/"two_layer_overlap.nc","w") as atlas:
        names = list(src["species"][:])
        eta,var,coeff,design = field_moments(panel,k,src,names)
        q = src["median_upper_fraction"][:]
        assert np.ma.max(abs(expit(eta)-q))<1e-6
        atlas.title = "Expected local two-layer capture overlap of co-recorded Neotropical bat species"
        atlas.response = "E[1 - abs(qA-qB)] under the fitted joint new-forest distribution of equal-effort upper capture fractions"
        atlas.support = "Both species must have native GEDI cell support from structure_layer_sdm.nc. Conditional capture use only."
        atlas.createDimension("pair",len(pairs))
        atlas.createDimension("cell",design.shape[0])
        for kcol,col in [("a",0),("b",1)]:
            atlas.createVariable(kcol,str,("pair",))[:] = np.array([pair[col] for pair in pairs],dtype=object)
        crs = atlas.createVariable("crs","i4")
        crs.setncatts({a:src["crs"].getncattr(a) for a in src["crs"].ncattrs()})
        for key in ["lat","lon","row","col","x","y","canopy","profile"]:
            v = src[key]
            out = atlas.createVariable(key,v.dtype,("cell",),zlib=True)
            out.units = v.units
            out[:] = v[:]
        out = atlas.createVariable("expected_overlap","u2",("pair","cell"),zlib=True,complevel=5,
                                   chunksizes=(1,min(2048,design.shape[0])),fill_value=np.uint16(65535))
        out.scale_factor = np.float64(1e-4)
        out.units = "1"
        out.coordinates = "lat lon"
        out.grid_mapping = "crs"
        out.long_name = "Posterior predictive mean local overlap of latent two-layer capture fractions"
        out.set_auto_maskandscale(False)
        mask = np.ma.getmaskarray(q)
        for index,(a,b) in enumerate(pairs):
            i,j = names.index(a),names.index(b)
            ok = ~(mask[i]|mask[j])
            values = np.full(len(ok),65535,dtype=np.uint16)
            if ok.any():
                cov = design[ok]@coeff[:,i,j]
                d = expected_overlap(eta[i,ok],eta[j,ok],var[i,ok],var[j,ok],cov)
                plugin = 1-abs(q[i,ok].data-q[j,ok].data)
                values[ok] = np.rint(d/out.scale_factor).astype(np.uint16)
                stat = [*np.quantile(d,[0,.1,.5,.9,1]),np.mean(d),np.mean(plugin)]
                if a==FOCAL[0] and b in FOCAL[1:]:
                    other = expected_overlap(eta[i,ok],eta[j,ok],var[i,ok],var[j,ok],cov,order=48)
                    assert np.max(np.abs(d-other))<2e-4
            else:
                stat = [np.nan]*7
            out[index] = values
            stats.append((a,b,int(ok.sum()),*stat))
    write(pd.DataFrame(stats,columns="a b cells minimum p10 median p90 maximum mean mean_from_species_medians".split()),
          "map_pairs.csv")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
